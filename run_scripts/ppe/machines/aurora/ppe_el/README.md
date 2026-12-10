# PPE on Aurora with Ensemble Launcher (EL)

Runs E3SM ensemble members that you have ALREADY created (eamxx-scripts
`create_ensembles_unified.py`). These scripts do not create cases. EL runs inside one PBS
allocation and starts each member with `mpiexec`. There is no server, account or site
directory to set up.

All user settings are in `ppe_config.yaml`.

## 1. One time: Python environment

    export PPE_VENV=/lus/flare/projects/E3SM_Dec/2026-2027-PPE/el_env   # your choice
    export PPE_MODULES="frameworks"
    export PPE_PROXY=http://proxy.alcf.anl.gov:3128                      # if pip can't reach the internet
    ./setup_venv.sh        # venv + `pip install "ensemble_launcher[all]"` + pyyaml

Already have a venv? `source` it, then `pip install "ensemble_launcher[all]" pyyaml`, and set
`env.venv` in the YAML to its path (or export `PPE_VENV`).

In each new login shell: `source ppe_env.sh`.

## 2. Edit ppe_config.yaml

Check at least: `work_dir`, `exe`, `member_root`, `vars.case_prefix`, `members`, `tag`,
`resources` (from `./xmlquery NTASKS,NTHRDS`), `batch.project`/`queue`/`wall_min`.

    python3 ppe_el.py -c ppe_config.yaml --dry-run      # shows each run_dir; flags missing ones

## 3. Prepare member run directories (cases never submitted with case.submit)

    source <a member>/case_scripts/.env_mach_specific.sh
    python3 prep_members.py -c ppe_config.yaml --dry-run
    python3 prep_members.py -c ppe_config.yaml -j 4     # add --download if inputs are missing

Skip if `ls <member>/run` already shows namelist and input files.

## 4. Test one member first (debug queue)

    python3 make_qlaunch.py -c ppe_config.yaml --members 0 --nodes 1 -o test_el.sh
    # edit test_el.sh: -q debug and a short walltime (e.g. 00:30:00), then:
    qsub test_el.sh

Look at `<run_dir>/e3sm-el.log` and the EL logs in `<work_dir>/log/el`.

## 5. Full run

    python3 make_qlaunch.py -c ppe_config.yaml          # writes <work_dir>/qsubmit/qlaunch_el.sh
    qsub <work_dir>/qsubmit/qlaunch_el.sh               # or add --submit above

Rerun just some members (e.g. failures): `make_qlaunch.py --members 3,7,12-15`.
Node count = nodes_per_member x members unless `batch.nodes` is set.

## Notes

- `ppe_el.py` refuses to launch if a member's run_dir is missing (`--skip-check` overrides).
- The PBS script loads `env.modules`, optionally sources `env.env_script`, then activates the venv.
- `OMP_NUM_THREADS` is set from `resources.threads_per_rank` (1 for your ne32 cases).
- The EL calls are copied from a working ne256 script. I could not run EL here, so the first
  debug run is the real test.
