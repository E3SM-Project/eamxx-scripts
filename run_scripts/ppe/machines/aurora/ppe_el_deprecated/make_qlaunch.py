#!/usr/bin/env python3
"""Write the PBS script that runs ppe_el.py inside one big allocation.

    ./make_qlaunch.py -c ppe_config.yaml             # writes <work_dir>/qsubmit/qlaunch_el.sh
    ./make_qlaunch.py -c ppe_config.yaml --submit    # ... and runs qsub on it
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

# #PBS directive lines cannot be shell-quoted, so only allow plain tokens there.
_SAFE_PBS_TOKEN = re.compile(r"^[A-Za-z0-9_.:@+,-]+$")

TEMPLATE = """#!/bin/bash
#PBS -r n
#PBS -j oe
#PBS -N ppe_el
#PBS -l select={nodes}
#PBS -l walltime={walltime}
#PBS -l filesystems={filesystems}
#PBS -A {project}
#PBS -q {queue}

cd {work_dir} || exit 1
{env_block}
export OMP_NUM_THREADS={threads}

echo "Starting EnsembleLauncher at $(date)"
echo "python: $(command -v python3)"
python3 {ppe_el} -c {config}{members}
echo "EnsembleLauncher done at $(date)"
"""


def pbs_token(name, value):
    value = str(value)
    if not _SAFE_PBS_TOKEN.match(value):
        sys.exit(f"batch.{name} = {value!r} has characters that are not allowed in a #PBS line")
    return value


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-c", "--config", default=os.path.join(HERE, "ppe_config.yaml"))
    ap.add_argument("-o", "--output", help="default: <work_dir>/qsubmit/qlaunch_el.sh")
    ap.add_argument("--members", type=ppeconf.members_arg,
                    help="override member list passed to ppe_el.py (e.g. 0,3,5-8)")
    ap.add_argument("--nodes", type=int, help="override the node count")
    ap.add_argument("--submit", action="store_true", help="run qsub on the generated script")
    args = ap.parse_args()

    cfg = ppeconf.load(args.config)
    b, e, r = cfg["batch"], cfg["env"], cfg["resources"]

    nodes = args.nodes
    if not nodes:
        ids = args.members or cfg["member_ids"]
        nodes = b["nodes"] if (not args.members and b.get("nodes")) else r["nodes_per_member"] * len(ids)

    q = shlex.quote
    lines = [f"module load {q(m)}" for m in e.get("modules") or []]
    if e.get("env_script"):
        lines.append(f"source {q(e['env_script'])}")
    venv = e.get("venv") or ""
    if venv.startswith("$"):
        sys.exit(f"env.venv = {venv} but that variable is not set in your shell")
    if venv:
        lines.append(f"source {q(os.path.join(venv, 'bin', 'activate'))}")  # last, so the venv's python wins
    # Extra environment variables, e.g. ZE_FLAT_DEVICE_HIERARCHY=COMPOSITE (needed for tile-style
    # --gpu-bind lists such as 0.0:0.1). Exported last so they override anything sourced above.
    for k, v in (e.get("exports") or {}).items():
        if not re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", str(k)):
            sys.exit(f"env.exports: {k!r} is not a valid variable name")
        lines.append(f"export {k}={q(str(v))}")
    env_block = "\n".join(lines)

    members = ""
    if args.members:
        members = " --members " + q(",".join(str(n) for n in args.members))

    wall = int(b["wall_min"])
    text = TEMPLATE.format(
        nodes=int(nodes),
        walltime=f"{wall // 60:02d}:{wall % 60:02d}:00",
        filesystems=pbs_token("filesystems", b["filesystems"]),
        project=pbs_token("project", b["project"]),
        queue=pbs_token("queue", b["queue"]),
        work_dir=q(cfg["work_dir"]), env_block=env_block, threads=int(r["threads_per_rank"]),
        ppe_el=q(os.path.join(HERE, "ppe_el.py")), config=q(os.path.abspath(args.config)),
        members=members,
    )

    out = os.path.abspath(args.output or os.path.join(cfg["work_dir"], "qsubmit", "qlaunch_el.sh"))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        f.write(text)
    os.chmod(out, 0o755)
    print(f"Wrote {out}  ({nodes} nodes, walltime {wall // 60:02d}:{wall % 60:02d}:00)")

    if args.submit:
        subprocess.run(["qsub", out], check=True)


if __name__ == "__main__":
    main()
