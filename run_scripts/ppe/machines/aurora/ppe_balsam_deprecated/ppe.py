#!/usr/bin/env python3
"""Register the PPE app and member jobs in Balsam, driven by ppe_config.yaml.

    ./ppe.py -c ppe_config.yaml --dry-run        # print what would be created
    ./ppe.py -c ppe_config.yaml                  # create app + jobs in the Balsam DB
    ./ppe.py -c ppe_config.yaml --print-submit   # print the matching `balsam queue submit`

Everything user-specific lives in the YAML. Values reach the app through Balsam job
parameters ({{ exe }}, {{ gpu_bind }}, ...) so the ApplicationDefinition class body
stays free of config references (Balsam serializes that class when you sync it).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppeconf


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--config", default="ppe_config.yaml")
    ap.add_argument("--dry-run", action="store_true", help="show jobs, create nothing")
    ap.add_argument("--print-submit", action="store_true", help="print the balsam queue submit command and exit")
    args = ap.parse_args()

    cfg = ppeconf.load(args.config)
    r, b = cfg["resources"], cfg["batch"]

    if args.print_submit:
        print(f"balsam queue submit -n {b['nodes']} -t {b['wall_min']} -q {b['queue']} "
              f"-A {b['project']} -j {b['mode']} --tag w={cfg['tag']}")
        return

    ids = cfg["member_ids"]
    print(f"{len(ids)} members x {r['nodes_per_member']} nodes = "
          f"{len(ids) * r['nodes_per_member']} nodes if all run at once "
          f"(batch will request {b['nodes']})")
    if b["nodes"] < r["nodes_per_member"]:
        sys.exit("batch.nodes is smaller than nodes_per_member; no member could ever start")

    if args.dry_run:
        for n in ids:
            print(f"  m{n:03d}: {ppeconf.workdir(cfg, n)}")
        return

    # Import here so --dry-run and --print-submit work without Balsam installed.
    from balsam.api import ApplicationDefinition, Job

    class RunMember(ApplicationDefinition):
        # `site` must be set from config; if `RunMember.sync()` ever complains about
        # a non-literal, hard-code the site name on the next line.
        site = cfg["site"]

        command_template = (
            "--label --gpu-bind {{ gpu_bind }} --mem-bind {{ mem_bind }} "
            "{{ exe }} >> e3sm.log 2>&1"
        )
        parameters = {
            "exe": {"required": True},
            "gpu_bind": {"required": True},
            "mem_bind": {"required": True},
            "member_id": {"required": False, "default": ""},
        }

    RunMember.sync()

    jobs = [
        Job(
            site_name=cfg["site"],
            app_id="RunMember",
            workdir=ppeconf.workdir(cfg, n),
            parameters={
                "member_id": str(n),
                "exe": cfg["exe"],
                "gpu_bind": r["gpu_bind"],
                "mem_bind": r["mem_bind"],
            },
            tags={"w": cfg["tag"]},
            num_nodes=r["nodes_per_member"],
            ranks_per_node=r["ranks_per_node"],
            threads_per_rank=r["threads_per_rank"],
            gpus_per_rank=r["gpus_per_rank"],
            launch_params={"cpu_bind": r["cpu_bind"]},
        )
        for n in ids
    ]
    Job.objects.bulk_create(jobs)
    print(f"Created {len(jobs)} jobs tagged w={cfg['tag']}")


if __name__ == "__main__":
    main()
