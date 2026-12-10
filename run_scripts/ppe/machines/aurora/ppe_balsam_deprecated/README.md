# PPE bundle on Aurora: run pre-created E3SM members through Balsam

These scripts do NOT create E3SM cases. Create the members first with the eamxx-scripts
workflow (create_ensembles_unified.py). This bundle only registers those members with
Balsam and submits one PBS job that runs them.

Everything user-specific is in `ppe_config.yaml`.

## 0. One-time: Python environment with Balsam

Pick where the venv lives (anywhere you can write; /lus/flare/... is fine) and set two
environment variables. Put them in `~/.bashrc` to make them permanent.

    export PPE_VENV=/lus/flare/projects/E3SM_Dec/2026-2027-PPE/balsam_env
    export PPE_MODULES="frameworks"        # modules to load first; "" for none

Create the venv and install Balsam and PyYAML (login node):

    ./setup_venv.sh

That is equivalent to:

    module load frameworks
    python3 -m venv $PPE_VENV
    source $PPE_VENV/bin/activate
    pip install --upgrade pip
    pip install setuptools        # fixes "No module named 'distutils'" on Python >= 3.12
    pip install --pre balsam      # --pre is required
    pip install pyyaml

In every new shell, activate it with:

    source ppe_env.sh

`launch_ppe.sh` does this for you (use `SKIP_ENV=1` to skip if you activated your own).

Already have a venv? Set `PPE_VENV` to it, activate, and `pip install --pre balsam pyyaml`.

## 1. One-time: Balsam account and site

Balsam needs an account on the ALCF-run Balsam server (ask the ALCF Help Desk; a
colleague who already uses Balsam can tell you how they got theirs). Then:

    source ppe_env.sh
    balsam login
    balsam site init -n <site-name> <site_path>      # pick Aurora when asked
    cd <site_path> && balsam site start

Check `allowed_queues` in `<site_path>/settings.yml` includes the queue in your config.

Link your member cases into the site (Balsam workdirs must be under `<site_path>/data`):

    ln -s <members root> <site_path>/data/members

## 2. Edit ppe_config.yaml

Set: `site`, `site_path`, `data_root`, `exe`, `workdir_pattern`, `case_scripts_pattern`,
`members`, `resources`, `batch`, and `job_template.env_script`. Check with:

    python3 ppe.py -c ppe_config.yaml --dry-run

## 3. Prepare member run directories (cases that were never case.submit-ed)

    source <control case>/case_scripts/.env_mach_specific.sh     # case environment
    python3 prep_members.py -c ppe_config.yaml --dry-run
    python3 prep_members.py -c ppe_config.yaml -j 4

Test ONE member in the debug queue before the big submission.

## 4. Submit

    ./launch_ppe.sh                 # DRY=1 to print only; START_SITE=1 to start the site first

Flux (LLNL): `python3 flux_ppe.py -c ppe_config.yaml` writes a `flux batch` script.

## Environment variables

| Variable | Used by | Meaning |
|---|---|---|
| `PPE_VENV` | ppe_env.sh, setup_venv.sh, optionally the YAML (`venv: ${PPE_VENV}`) | venv directory (default `$HOME/balsam_env`) |
| `PPE_MODULES` | ppe_env.sh, setup_venv.sh | modules to load first (default `frameworks`) |
| `SKIP_ENV=1` | launch_ppe.sh | don't source ppe_env.sh |
| `DRY=1`, `START_SITE=1` | launch_ppe.sh | print only / start the site first |

Any `${VAR}` written in the YAML is expanded from your shell when a script reads it.
