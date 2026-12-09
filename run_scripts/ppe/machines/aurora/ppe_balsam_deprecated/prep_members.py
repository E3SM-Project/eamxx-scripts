#!/usr/bin/env python3
"""Prepare each member's run/ directory WITHOUT running the model.

Cases made by create_ensembles_unified.py are created but never submitted, so their
run/ directories are not populated yet. This runs, in each member's case_scripts:

    ./preview_namelists     (writes namelists / EAMxx input files into run/)
    ./check_input_data      (verifies input files; add --download to fetch missing ones)

Run it on the login node after sourcing the same environment as the case
(.env_mach_specific.sh). Then ppe.py / Balsam can launch e3sm.exe in run/.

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


def prep(n, cs, download, dry):
    if not os.path.isdir(cs):
        return n, False, f"missing case_scripts dir: {cs}"
    cmds = [["./preview_namelists"], ["./check_input_data"] + (["--download"] if download else [])]
    log = []
    for c in cmds:
        if dry:
            log.append("would run: " + " ".join(c))
            continue
        p = subprocess.run(c, cwd=cs, capture_output=True, text=True)
        log.append(f"$ {' '.join(c)} (rc={p.returncode})\n{p.stdout[-800:]}{p.stderr[-800:]}")
        if p.returncode != 0:
            return n, False, "\n".join(log)
    return n, True, "\n".join(log)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--config", default="ppe_config.yaml")
    ap.add_argument("-j", "--jobs", type=int, default=4, help="members prepared in parallel (login node: keep small)")
    ap.add_argument("--download", action="store_true", help="pass --download to check_input_data")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    cfg = ppeconf.load(args.config)
    pat = cfg.get("case_scripts_pattern")
    if not pat:
        sys.exit("Set case_scripts_pattern in the config")
    todo = [(n, pat.format(id=n, **cfg.get("vars", {}))) for n in cfg["member_ids"]]

    failed = []
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        for n, ok, msg in ex.map(lambda t: prep(t[0], t[1], args.download, args.dry_run), todo):
            print(f"m{n:03d}: {'ok' if ok else 'FAILED'}")
            if not ok or args.dry_run:
                print("   " + msg.replace("\n", "\n   "))
            if not ok:
                failed.append(n)
    if failed:
        sys.exit(f"{len(failed)} member(s) failed: {failed}")


if __name__ == "__main__":
    main()
