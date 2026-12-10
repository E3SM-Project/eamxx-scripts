#!/usr/bin/env python3
"""Generate (and optionally submit) a Flux batch script that runs every PPE member.

    ./flux_ppe.py -c ppe_config.yaml                 # writes flux_ppe_batch.sh
    ./flux_ppe.py -c ppe_config.yaml --submit        # ... and runs `flux batch`

The batch job gets one allocation. Inside it, each member is a `flux submit`,
so Flux packs members onto free nodes just like the Balsam launcher did, and
`flux queue drain` keeps the batch script alive until all members finish.

NOTE: untested on a real system. Check flag spellings against your Flux version
(`flux submit --help`), in particular --tasks-per-node and the -o *-affinity options.
Explicit Aurora bind lists do not carry over; Flux binds per task instead.
"""
import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppeconf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-c", "--config", default="ppe_config.yaml")
    ap.add_argument("-o", "--output", default="flux_ppe_batch.sh")
    ap.add_argument("--submit", action="store_true")
    args = ap.parse_args()

    cfg = ppeconf.load(args.config)
    r, b, fx = cfg["resources"], cfg["batch"], cfg["flux"]
    exe = fx.get("exe") or cfg["exe"]
    root = fx.get("data_root") or cfg["data_root"]

    lines = ["#!/bin/bash",
             f"#flux: -N {b['nodes']}",
             f"#flux: -t {int(b['wall_min'])}m",
             f"#flux: --job-name=ppe.{cfg['tag']}"]
    if fx.get("queue"):
        lines.append(f"#flux: -q {fx['queue']}")
    if fx.get("bank"):
        lines.append(f"#flux: --bank={fx['bank']}")
    lines += ["", "set -ex", ""]

    for n in cfg["member_ids"]:
        wd = os.path.join(root, ppeconf.workdir(cfg, n))
        log = os.path.join(wd, "e3sm.log")
        lines += [
            f"mkdir -p {wd}",
            f"flux submit --job-name=m{n:03d} -N {r['nodes_per_member']} "
            f"--tasks-per-node={r['ranks_per_node']} "
            f"--cores-per-task={fx['cores_per_task']} "
            f"--gpus-per-task={fx['gpus_per_task']} "
            f"-o cpu-affinity=per-task -o gpu-affinity=per-task "
            f"--cwd={wd} --output={log} --error={log} --label-io {exe}",
        ]
    lines += ["", "flux queue drain", "flux jobs -a", ""]

    with open(args.output, "w") as f:
        f.write("\n".join(lines))
    os.chmod(args.output, 0o755)
    print(f"Wrote {args.output} ({len(cfg['member_ids'])} members, {b['nodes']} nodes)")

    if args.submit:
        subprocess.run(["flux", "batch", args.output], check=True)


if __name__ == "__main__":
    main()
