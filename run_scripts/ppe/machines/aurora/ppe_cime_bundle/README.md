# Run pre-created E3SM members through CIME, bundled in one PBS job

`make_bundle.py` writes a PBS script that runs each member with CIME's own
`./case.submit --no-batch`. CIME does what it always does (environment/modules, namelists,
input checks, timing and log directories, run ID and log names, archiving), so none of that is
re-implemented here. There is no Ensemble Launcher, no `prep_members.py`, no `env_script` and no
hand-built `mpiexec` line.

## How members share the allocation

The allocation is split into "slots" of `nodes_per_member` nodes. Each slot gets its own node
file, and its members run with `PBS_NODEFILE` pointing at it. CIME's `mpiexec` uses
`$PBS_NODEFILE` as its host list by default (see the ALCF docs on running multiple applications on
separate node subsets), so each member stays on its own nodes. With more members than slots,
members run in waves: slot s runs members s, s+nslots, s+2*nslots, ...

## Before the first real run: check the one assumption

Confirm that Aurora's `mpiexec` follows `PBS_NODEFILE`. In a 2-node interactive job:

    qsub -I -l select=2 -l walltime=0:10:00 -q debug -A <project> -l filesystems=home:flare
    cat $PBS_NODEFILE                                   # two nodes
    tail -1 $PBS_NODEFILE > /tmp/one_node
    PBS_NODEFILE=/tmp/one_node mpiexec -n 1 hostname    # must print only the SECOND node
    mpiexec -n 2 -ppn 1 hostname                        # default: both nodes

If the first command prints the head node instead, tell me; the alternative is to pass
`--hostfile` explicitly, which means changing the machine's mpiexec line rather than the environment.

## Steps

    source ppe_env.sh                      # only needs python3 + pyyaml, on the login node
    # edit ppe_config.yaml (work_dir, member_root, vars, members, nodes_per_member, batch)

    # one-member test first
    python3 make_bundle.py -c ppe_config.yaml --members 1 --nodes 1 -o test_cime.sh
    #   edit test_cime.sh: -q debug and a short walltime, then
    qsub test_cime.sh

    # full run
    python3 make_bundle.py -c ppe_config.yaml          # -> <work_dir>/qsubmit/qlaunch_cime.sh
    qsub <work_dir>/qsubmit/qlaunch_cime.sh            # or add --submit

Rerun some members: `make_bundle.py --members 3,7,12-15`.

## Output

- Each member's normal CIME output is in its own run directory (`e3sm.log.<LID>`, `atm.log.<LID>`, `timing/`, ...).
- Bundle logs are in `<work_dir>/bundle_logs/<PBS jobid>/`: `mNNN.out` (what `case.submit` printed),
  `status.txt` (member and exit code), `nodes.slotN` (which nodes each slot used).
- The job exits non-zero if any member failed, and lists them at the end.

## Notes

- Members that already ran or failed (for example the earlier EL tests) may have leftover files in
  `run/`. Clean those run directories before rerunning them.
- Slot assignment is static, so uneven member run times can leave nodes idle at the end.
  Not an issue when members take about the same time.
- The PBS walltime is the only limit. CIME's own walltime setting is not used with `--no-batch`.
- Simplest alternative for 1-node members: skip bundling and submit each member as its own job
  (`do_case_submit=true` in the repo workflow, with the throttle tool).
