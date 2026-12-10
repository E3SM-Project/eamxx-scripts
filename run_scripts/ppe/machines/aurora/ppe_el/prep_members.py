#!/usr/bin/env python3
"""Prepare each member's run/ directory WITHOUT running the model.

Cases made by create_ensembles_unified.py are created but never submitted, so their
run/ directories are not populated yet. This runs, in each member's case_scripts:

    ./preview_namelists     (writes namelists / EAMxx input files into run/)
    ./check_input_data      (verifies input files; add --download to fetch missing ones)

Run it on the login node after sourcing the same environment as the case
(.env_mach_specific.sh). Then ppe_el.py (Ensemble Launcher) can launch e3sm.exe in run/.

Output of each command is streamed to a per-member log file (default ./prep_logs/mNNN.log)
rather than held in memory; the tail of the log is shown if a member fails.

    ./prep_members.py -c ppe_config.yaml --dry-run
    ./prep_members.py -c ppe_config.yaml -j 4
    ./prep_members.py -c ppe_config.yaml --download

NOTE: preview_namelists + check_input_data is my best guess at what a case needs
before a bare executable launch. Compare the result against a run directory you
know works (or test one member in the debug queue) before the big submission.
"""
import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppeconf

TAIL_BYTES = 1600


def _tail(path, nbytes=TAIL_BYTES):
    with open(path, "rb") as f:
        f.seek(0, os.SEEK_END)
        f.seek(max(0, f.tell() - nbytes))
        return f.read().decode(errors="replace")


def prep(n, cs, download, dry, log_dir):
    if not os.path.isdir(cs):
        return n, False, f"missing case_scripts dir: {cs}"
    cmds = [["./preview_namelists"], ["./check_input_data"] + (["--download"] if download else [])]
    if dry:
        return n, True, "\n".join("would run: " + " ".join(c) for c in cmds)

    log_path = os.path.join(log_dir, f"m{n:03d}.log")
    with open(log_path, "w") as lf:
        for c in cmds:
            lf.write(f"$ {' '.join(c)}\n")
            lf.flush()
            p = subprocess.run(c, cwd=cs, stdout=lf, stderr=subprocess.STDOUT, text=True)
            lf.write(f"[rc={p.returncode}]\n")
            lf.flush()
            if p.returncode != 0:
                return n, False, f"{' '.join(c)} failed (rc={p.returncode}); log: {log_path}\n{_tail(log_path)}"
    return n, True, f"log: {log_path}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--config", default="ppe_config.yaml")
    ap.add_argument("-j", "--jobs", type=int, default=4, help="members prepared in parallel (login node: keep small)")
    ap.add_argument("--download", action="store_true", help="pass --download to check_input_data")
    ap.add_argument("--log-dir", default="prep_logs", help="per-member logs go here (default: ./prep_logs)")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    cfg = ppeconf.load(args.config)
    todo = [(n, ppeconf.case_scripts(cfg, n)) for n in cfg["member_ids"]]
    if not args.dry_run:
        os.makedirs(args.log_dir, exist_ok=True)

    failed = []
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        for n, ok, msg in ex.map(lambda t: prep(t[0], t[1], args.download, args.dry_run, args.log_dir), todo):
            print(f"m{n:03d}: {'ok' if ok else 'FAILED'}")
            if not ok or args.dry_run:
                print("   " + msg.replace("\n", "\n   "))
            if not ok:
                failed.append(n)
    if failed:
        sys.exit(f"{len(failed)} member(s) failed: {failed}")


if __name__ == "__main__":
    main()
