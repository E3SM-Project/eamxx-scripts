#!/usr/bin/env python3
"""Run PPE members with EnsembleLauncher. Run INSIDE a PBS allocation (see make_qlaunch.py).

    ./ppe_el.py -c ppe_config.yaml --dry-run          # list tasks, launch nothing (works anywhere)
    ./ppe_el.py -c ppe_config.yaml                    # launch (inside the allocation)
    ./ppe_el.py -c ppe_config.yaml --members 0,3,5-8  # override the member list in the YAML

Built from the EL port of ppe.py used for the ne256 runs; all EL calls are the same.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppeconf


def make_tasks(cfg, ids):
    from ensemble_launcher.ensemble import Task

    r, L = cfg["resources"], cfg["launcher"]
    tasks = {}
    for n in ids:
        tid = ppeconf.task_id(cfg, n)
        tasks[tid] = Task(
            task_id=tid,
            nnodes=r["nodes_per_member"],
            ppn=r["ranks_per_node"],
            # GPU binding is passed explicitly to mpiexec below, so EL must not
            # generate its own ZE_AFFINITY_MASK wrapper.
            ngpus_per_process=0,
            executable=cfg["exe"],
            run_dir=ppeconf.run_dir(cfg, n),
            stdout_file=L["stdout_file"],
            stderr_file=L["stdout_file"],
            tag=cfg["tag"],
        )
    return tasks


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--config", default="ppe_config.yaml")
    ap.add_argument("--members", help="override members, e.g. 0,3,5-8")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--skip-check", action="store_true", help="launch even if a run_dir is missing")
    args = ap.parse_args()

    cfg = ppeconf.load(args.config)
    ids = ppeconf.parse_members(args.members) if args.members else cfg["member_ids"]
    r = cfg["resources"]

    missing = [n for n in ids if not os.path.isdir(ppeconf.run_dir(cfg, n))]
    print(f"{len(ids)} members x {r['nodes_per_member']} node(s); "
          f"exe: {cfg['exe']} ({'found' if os.path.isfile(cfg['exe']) else 'NOT FOUND'})")
    if args.dry_run:
        for n in ids:
            flag = "" if n not in missing else "   <-- run_dir missing"
            print(f"  {ppeconf.task_id(cfg, n)}: {ppeconf.run_dir(cfg, n)}{flag}")
        return
    if missing and not args.skip_check:
        sys.exit(f"{len(missing)} run_dir(s) do not exist, e.g. {ppeconf.run_dir(cfg, missing[0])}\n"
                 "Run prep_members.py, or pass --skip-check.")
    if not os.path.isfile(cfg["exe"]):
        sys.exit(f"exe not found: {cfg['exe']}")

    from ensemble_launcher import EnsembleLauncher
    from ensemble_launcher.config import LauncherConfig, MPIConfig, PolicyConfig, SystemConfig

    L = cfg["launcher"]
    # Expose exactly ranks_per_node "slots" per node so each member owns whole nodes
    # (no node packing); the real core/GPU binding comes from the mpiexec flags.
    system_config = SystemConfig(
        name=L["system_name"],
        ncpus=r["ranks_per_node"],
        cpus=list(range(r["ranks_per_node"])),
        ngpus=0,
    )
    mpi_config = MPIConfig(
        flavor=L["mpi_flavor"],
        launcher=L["mpi_launcher"],
        cpu_bind_method="none",
        extra_launcher_flags=[
            "--label",
            "--cpu-bind", r["cpu_bind"],
            "--gpu-bind", r["gpu_bind"],
            "--mem-bind", r["mem_bind"],
        ],
    )
    os.makedirs(L["log_dir"], exist_ok=True)
    launcher_config = LauncherConfig(
        task_executor_name="async_mpi",
        child_executor_name="async_mpi",
        policy_config=PolicyConfig(nlevels=0),
        mpi_config=mpi_config,
        return_stdout=False,
        worker_logs=L["worker_logs"],
        master_logs=L["master_logs"],
        log_dir=L["log_dir"],
    )

    el = EnsembleLauncher(
        ensemble_file=make_tasks(cfg, ids),
        system_config=system_config,
        launcher_config=launcher_config,
    )
    print(el.run())


if __name__ == "__main__":
    main()
