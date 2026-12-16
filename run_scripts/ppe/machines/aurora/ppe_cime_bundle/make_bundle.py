#!/usr/bin/env python3
"""Write a PBS script that runs pre-created E3SM member cases through CIME itself.

Each member is run with `./case.submit --no-batch` from its case_scripts directory, so CIME does
everything it normally does (environment, namelists, input checks, timing/log directories, run ID
and log names, short-term archiving). No Ensemble Launcher and no hand-built mpiexec line.

Several members run at once. The allocation is split into "slots" of nodes_per_member nodes, and
each slot gets its own PBS_NODEFILE listing only its nodes. CIME's mpiexec uses $PBS_NODEFILE as
its host list by default, so each member stays on its own nodes. Members beyond the number of
slots run in waves, round-robin per slot.

    ./make_bundle.py -c ppe_config.yaml                      # writes <work_dir>/qsubmit/qlaunch_cime.sh
    ./make_bundle.py -c ppe_config.yaml --members 1 --nodes 1 -o test_cime.sh
    ./make_bundle.py -c ppe_config.yaml --submit             # ... and runs qsub on it
"""
import argparse
import os
import re
import shlex
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ppeconf

_SAFE_PBS_TOKEN = re.compile(r"^[A-Za-z0-9_.:@+,-]+$")

TEMPLATE = r"""#!/bin/bash
#PBS -r n
#PBS -j oe
#PBS -N ppe_cime
#PBS -l select=@@NODES@@
#PBS -l walltime=@@WALLTIME@@
#PBS -l filesystems=@@FILESYSTEMS@@
#PBS -A @@PROJECT@@
#PBS -q @@QUEUE@@

set -u
cd @@WORK_DIR@@ || exit 1
@@ENV_BLOCK@@
# CIME needs Python >= 3.9; a PBS job does not inherit your login shell's python.
echo "python: $(command -v python3) ($(python3 --version 2>&1))"
python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)' || {
  echo "ERROR: CIME needs Python >= 3.9. Set env.venv (or env.modules) in ppe_config.yaml."
  exit 1
}

NODES_PER_MEMBER=@@NODES_PER_MEMBER@@
TASK_IDS=(@@TASK_IDS@@)
CASE_DIRS=(
@@CASE_DIRS@@
)
LOG_DIR=@@LOG_DIR@@/${PBS_JOBID:-manual}
mkdir -p "$LOG_DIR"
: > "$LOG_DIR/status.txt"

# Split the allocation into one node file per concurrent member ("slot").
mapfile -t ALL_NODES < <(awk '!seen[$0]++' "$PBS_NODEFILE")
NSLOTS=$(( ${#ALL_NODES[@]} / NODES_PER_MEMBER ))
if (( NSLOTS < 1 )); then
  echo "ERROR: ${#ALL_NODES[@]} node(s) allocated but each member needs $NODES_PER_MEMBER"
  exit 1
fi
for (( s = 0; s < NSLOTS; s++ )); do
  printf '%s\n' "${ALL_NODES[@]:s*NODES_PER_MEMBER:NODES_PER_MEMBER}" > "$LOG_DIR/nodes.slot$s"
done
echo "Starting ${#TASK_IDS[@]} members on $NSLOTS slot(s) of $NODES_PER_MEMBER node(s) at $(date)"
echo "Logs: $LOG_DIR"

run_slot() {
  local s=$1 i rc
  # CIME's mpiexec defaults to $PBS_NODEFILE as its host list, so this keeps the member on its slot.
  export PBS_NODEFILE="$LOG_DIR/nodes.slot$s"
  for (( i = s; i < ${#TASK_IDS[@]}; i += NSLOTS )); do
    echo "$(date +%T) slot $s: ${TASK_IDS[i]} starting on $(paste -sd, "$PBS_NODEFILE")"
    ( cd "${CASE_DIRS[i]}" && ./case.submit --no-batch ) > "$LOG_DIR/${TASK_IDS[i]}.out" 2>&1
    rc=$?
    echo "${TASK_IDS[i]} $rc" >> "$LOG_DIR/status.txt"
    echo "$(date +%T) slot $s: ${TASK_IDS[i]} finished rc=$rc"
  done
}

for (( s = 0; s < NSLOTS; s++ )); do
  run_slot "$s" &
done
wait

NFAIL=$(awk '$2 != 0' "$LOG_DIR/status.txt" | wc -l)
NDONE=$(wc -l < "$LOG_DIR/status.txt")
echo "Done at $(date): $NDONE of ${#TASK_IDS[@]} members ran, $NFAIL with non-zero exit"
awk '$2 != 0 {print "  FAILED: " $1 " (rc=" $2 ")"}' "$LOG_DIR/status.txt"
[ "$NFAIL" -eq 0 ] && [ "$NDONE" -eq "${#TASK_IDS[@]}" ]
"""


def pbs_token(name, value):
    value = str(value)
    if not _SAFE_PBS_TOKEN.match(value):
        sys.exit(f"batch.{name} = {value!r} has characters that are not allowed in a #PBS line")
    return value


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--config", default=os.path.join(HERE, "ppe_config.yaml"))
    ap.add_argument("-o", "--output", help="default: <work_dir>/qsubmit/qlaunch_cime.sh")
    ap.add_argument("--members", type=ppeconf.members_arg, help="override the member list, e.g. 0,3,5-8")
    ap.add_argument("--nodes", type=int, help="override the node count (default: nodes_per_member x members)")
    ap.add_argument("--submit", action="store_true", help="run qsub on the generated script")
    args = ap.parse_args()

    cfg = ppeconf.load(args.config)
    b, r = cfg["batch"], cfg["resources"]
    ids = args.members or cfg["member_ids"]
    per = int(r["nodes_per_member"])
    nodes = args.nodes or (b["nodes"] if (not args.members and b.get("nodes")) else per * len(ids))
    if nodes < per:
        sys.exit(f"{nodes} node(s) requested but each member needs {per}")

    q = shlex.quote
    missing = [n for n in ids if not os.path.isdir(ppeconf.case_scripts(cfg, n))]
    if missing:
        print(f"WARNING: {len(missing)} case_scripts dir(s) do not exist yet, e.g. "
              f"{ppeconf.case_scripts(cfg, missing[0])}", file=sys.stderr)

    e = cfg.get("env") or {}
    env_lines = [f"module load {q(m)}" for m in e.get("modules") or []]
    venv = e.get("venv") or ""
    if venv.startswith("$"):
        sys.exit(f"env.venv = {venv} but that variable is not set in your shell")
    if venv:
        env_lines.append(f"source {q(os.path.join(venv, 'bin', 'activate'))}")
    for k, v in (e.get("exports") or {}).items():
        if not re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", str(k)):
            sys.exit(f"env.exports: {k!r} is not a valid variable name")
        env_lines.append(f"export {k}={q(str(v))}")

    wall = int(b["wall_min"])
    log_dir = (cfg.get("bundle") or {}).get("log_dir") or os.path.join(cfg["work_dir"], "bundle_logs")
    subs = {
        "NODES": str(int(nodes)),
        "WALLTIME": f"{wall // 60:02d}:{wall % 60:02d}:00",
        "FILESYSTEMS": pbs_token("filesystems", b["filesystems"]),
        "PROJECT": pbs_token("project", b["project"]),
        "QUEUE": pbs_token("queue", b["queue"]),
        "WORK_DIR": q(cfg["work_dir"]),
        "ENV_BLOCK": "\n".join(env_lines),
        "NODES_PER_MEMBER": str(per),
        "TASK_IDS": " ".join(q(ppeconf.task_id(cfg, n)) for n in ids),
        "CASE_DIRS": "\n".join("  " + q(ppeconf.case_scripts(cfg, n)) for n in ids),
        "LOG_DIR": q(log_dir),
    }
    text = TEMPLATE
    for k, v in subs.items():
        text = text.replace(f"@@{k}@@", v)
    if "@@" in text:
        sys.exit("internal error: unreplaced @@token@@ in template")

    os.makedirs(cfg["work_dir"], exist_ok=True)   # the PBS job cd's here first
    out = os.path.abspath(args.output or os.path.join(cfg["work_dir"], "qsubmit", "qlaunch_cime.sh"))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        f.write(text)
    os.chmod(out, 0o755)
    slots = nodes // per
    print(f"Wrote {out}  ({len(ids)} members, {nodes} nodes = {slots} slot(s) of {per}, walltime {subs['WALLTIME']})")

    if args.submit:
        subprocess.run(["qsub", out], check=True)


if __name__ == "__main__":
    main()
