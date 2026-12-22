# PPE from one YAML control file

Use `run_ppe.py` to generate a nested design, prepare controls and members, and optionally submit jobs on **pm-gpu (Slurm)** or **Aurora (PBS)**. Each stage is independently selectable. Scientific settings, including the compset, come from your control file; machine profiles contain only compiler, threading, PE, and scheduler defaults.

```bash
python3 -m pip install -r requirements.txt
python3 run_ppe.py --config examples/design_only.yaml --dry-run
python3 run_ppe.py --config examples/design_only.yaml
```

Python 3.9 or newer is required. The design-only example needs no E3SM checkout, inputs, allocation, or scheduler. It writes its output into `design_demo/` relative to this directory. Inspect the full configuration examples in `examples/pm-gpu.yaml` and `examples/aurora.yaml`, supply your paths and project, and select the stages and member ranges you want. The examples use environment variables for paths; you can replace them with literal paths. Relative paths are resolved against the control file. Unset variables, duplicate YAML fields, and unknown settings are errors.

```bash
python3 run_ppe.py --config /path/to/my_ppe.yaml --dry-run
python3 run_ppe.py --config /path/to/my_ppe.yaml
```

The same workflow is callable from Python:

```python
from ppe_workflow import run_ppe
result = run_ppe("/path/to/my_ppe.yaml")
# result["success"], result["members"], result["submissions"]
```

Validation errors raise exceptions before case preparation. Preparation/submission failures are returned in the result, with `success: false`; the CLI exits nonzero. `--dry-run` validates prerequisites and reports the plan without writing files or calling the scheduler. It checks actual input/build/case prerequisites, so full-workflow dry runs require valid setup paths.

## Select parameters and ensemble sizes

```yaml
design:
  enabled: true
  seed: 42
  parameters: [zm::tau, zm::alfa, shoc::coeff_kh]
  ranges:
    zm::tau: {minimum: 1800, maximum: 7200, scale: linear}
resolutions:
  ne32: {size: 1024}
  ne128: {size: 256}
  ne256: {size: 128}
```

Select any nonempty subset of registered keys; `python3 ppe_parameters.py` lists their definitions. Omitted ranges/scales use the registry. YAML can override them for selected keys, and the effective definitions are used for generation and member validation. Integer parameters keep their registered kind and require integral bounds with linear sampling. Register new parameter keys in `ppe_parameters.py` before selecting them. Unselected/excluded parameters use the common baseline settings and code defaults. Registry membership is checked locally; CIME also validates the sampled names against your checkout when preparing cases.

Sizes must be positive integers. After sorting the distinct sizes, each larger size must be an integer multiple of the preceding size: 64/128/512 is valid; 100/250/1000 is rejected. A single resolution can have any positive size; equal-size resolutions share the same samples. Member IDs refer to the same row at every resolution.

New designs are **named JSON only**, with `parameters` and `samples`. There is no fixed parameter count. To use existing named files, disable design generation and specify `design.files: {ne32: /path/to/ne32.json, ...}`. Each file must have the configured number of rows and identical parameter order, and smaller designs must match the corresponding prefix of larger ones. Unnamed old JSON files belong to the archived workflow in `legacy/master/`.

Strict LHS is checked in rank space. Integer parameters map ranks to discrete levels. `design.enforce_lambda_order: true` optionally swaps `shoc::lambda_low` and `shoc::lambda_high` when both are selected with identical ranges; this preserves nested rows but can alter their marginal stratification. It defaults to false.

## Prepare cases and choose whether to submit

The control is prepared and built separately from submission. Members reuse the executable for their resolution; the control simulation need not be submitted or finish first.

```yaml
control: {enabled: true, build: true, debug_compile: false}
members:
  enabled: true
  workers: 4
  selection:
    ne32: {start: 0, count: 32}  # zero-based IDs; omitted selection means all rows
    # ne128: {list: [0, 3, 7]}  # list OR start/count
  exclusions: []
submission:
  enabled: true
  submit: false                # prepare submission scripts without submitting
  control: true
  members: true
  mode: bundle                 # or individual
  queue: regular               # choose a suitable queue for your machine
  walltime: "06:00:00"
  bundle: {members_per_job: 16, concurrent_members: 8}
execution: {existing_cases: resume}
```

`submission.enabled: false` skips submission-script generation entirely. `enabled: true, submit: false` prepares scripts in `<work_root>/<resolution>/qsubmit/`. Setting `submit: true` submits those jobs and records their IDs, then returns immediately. **The runner never monitors jobs.** Individual jobs use CIME's `case.submit`. Bundles use `sbatch`/`qsub` and run `case.submit --no-batch` within each allocation. Bundle walltime must cover all waves, including CIME overhead; it is the allocation limit, not a per-wave limit. `submission.per_resolution` can override queue, walltime, bundle settings, and mail for each resolution.

To select an ordinary prebuilt E3SM executable directly, set `build_directory` for each resolution:

```yaml
resolutions:
  ne128:
    size: 256
    build_directory: /path/to/e3sm/build # contains an executable e3sm.exe
    # Keep your grid, inputs and resource settings here.
control:
  enabled: false                       # prepare members without creating a control
submission:
  control: false                       # exclude the control job
```

Members use this directory as CIME's `EXEROOT`. The directory can be shared across resolutions when its executable supports those resolutions. Selecting `build_directory` explicitly asserts that the executable is compatible with your source/scientific configuration; ordinary CIME builds do not need PPE metadata. The workflow checks that `e3sm.exe` exists and is executable, records its checksum, and detects replacement on resume. When a `PPE_BUILD.json` manifest is available, its checksum and machine/compiler/vertical-grid/debug settings are also checked. The supplied directory is not modified.

`build_directory` takes precedence over control building for that resolution, including when `control.build: true`. With `control.enabled: true`, a control case is still prepared using the prebuilt executable, without calling `case.build`. Paths may be absolute, relative to the YAML file, or use environment variables. Specify either `build_directory` or `control.existing_builds` for a given resolution, not both.

The existing `control.build: false` and `control.existing_builds: {ne32: /path/to/build, ...}` settings retain their stricter provenance validation. Builds created here carry `PPE_BUILD.json`, which verifies source, compiler, compset, grid, vertical grid, resources, environment, build settings, and executable content. An older external build selected through `existing_builds` requires verifiable source provenance in its sibling `case_scripts/PPE_SOURCE.json` and matching CIME metadata. Use `build_directory` when explicitly choosing an ordinary prebuilt executable instead.

Submission-only runs disable `design`, `control`, and `members`, keep the original scientific configuration, and enable `submission`. They consume prepared cases and designs from the recorded paths. A change to scientific/build configuration requires a new case root. The workflow does not automatically delete existing cases.

The example output YAMLs use expression-based diagnostics; choose files appropriate for your code checkout. For higher resolutions, `inputs.output_remap` is added to streams without an explicit remap setting. A stream with `horiz_remap_file: null` remains native. Supply all initial conditions, remapping, vertical coordinates, SPA, SST, and land inputs explicitly; profiles do not supply scientific datasets. `examples/resolutions.yaml` contains optional ne128/ne256 entries to copy into your control file.

## Logs, resume, and machine support

Cases use `<case_root>/<resolution>/<experiment>.<resolution>.control` and `.mNNN`, with `case_scripts/`, `build/`, `run/`, and `archive/` directories. Resolved configuration, effective ranges, source/build provenance, and sampled changes are saved with the cases. Logs and the last runner result are under `<work_root>`; member preparation logs are separated by resolution and member, and bundle logs include individual output and exit status. Use `workers` to bound creation concurrency on login nodes.

Member preparation reports progress after each result, for example `ne128: finished 42/256 members (41 succeeded, 1 failed); m041 prepared`. The total is the number of selected members. Successful reuse counts as success and is labeled `reused`; failed preparations count as finished attempts and are labeled `failed`. Lines are flushed immediately, including when output is redirected to a log.

`execution.existing_cases: resume` reuses matching completed preparation and retries matching incomplete cases. Without it, existing cases/designs are errors. A member failure is reported individually; other selected members still prepare, and the affected resolution's submissions are skipped. A runner lock prevents two processes from modifying the same work root concurrently. A case created outside this workflow or interrupted before its manifest was written requires explicit cleanup or a new case root.

Submission journals prevent automatic duplicate submission. A submitted case cannot be silently regrouped into a new job. If submission is interrupted after recording intent, reconcile the journal with the scheduler before removing it. To intentionally rerun a submitted case, first confirm its job has ended, reconcile its journal and `PPE_CASE.json` submission record, and prepare the desired run/continuation state. Jobs submitted manually are outside these records.

Machine environment setup is configured through `machine.environment.modules`, `venv`, and `exports`, and is applied to preparation and generated job scripts. Custom machine profiles can be selected with `machine.profile`; they use the same operational schema as `machines/pm-gpu/profile.yaml` and `machines/aurora/profile.yaml`, with a Slurm or PBS backend. PE layouts currently use `NRANKSx1`. The workflow checks CIME's node requirements against `nodes_per_member`.

For bundles, CIME's MPI executable is wrapped while preserving its existing arguments: Slurm launches receive an explicit node list and exclusive steps; Aurora launches receive an explicit hostfile. Individual launches pass through normally. Unsupported launchers can use individual mode. Both backends have automated mocked tests; real pm-gpu and Aurora control/member and concurrent GPU bundle smoke tests are still required before production use.

```bash
python3 -m pytest -q tests
```

The implementation design is recorded in [PPE_WORKFLOW_PLAN.md](PPE_WORKFLOW_PLAN.md). Original committed scripts, designs, and instructions are preserved in [legacy/master/README.md](legacy/master/README.md). The older directory-level instructions below describe the pre-consolidation scripts and are retained for reference.

---

# Multiresolution PPE Workflow

These scripts set up and launch nested multiresolution SCREAM PPEs on `pm-gpu`.

The PPE design uses appendable nested LHS JSON files:

| Resolution | Members | Nodes per member | JSON file                          |
| ---------- | ------: | ---------------: | ---------------------------------- |
| ne32       |    1024 |                1 | `append_nested_ne32_1024_lhs.json` |
| ne128      |     256 |               16 | `append_nested_ne128_256_lhs.json` |
| ne256      |     128 |               64 | `append_nested_ne256_128_lhs.json` |

The nested design satisfies:

```text
ne256 subset ⊂ ne128 subset ⊂ ne32 full ensemble
```

This allows direct comparison of identical parameter sets across resolutions.

There are three sets of scripts in this directory:

* **Unified workflow (current):** one run script, `run.unified.F2010-SCREAMv1.pm-gpu.sh`, for every resolution and for both the control and the ensemble members, used with `create_ensembles_unified.py`, `make_json_files_multires_unified.py` and the shared parameter list `ppe_parameters.py`. Any JSON file works: SHOC + P3, ZM only, or combined.
* **First ZM scripts:** `run.ZM.082019.F2010-SCREAMv1.pm-gpu.sh` with `create_ensembles.py` and `make_json_files_multires_append.py`. They vary the fixed 19 SHOC + P3 parameters only, and are kept until the unified scripts replace them.
* **Previous workflow:** separate `run.default...` and `run.forENS...` scripts per resolution, kept as the record of the earlier PPE. See [Previous workflow](#previous-workflow-per-resolution-scripts) at the end of this file.

---

# Unified workflow

`run.unified.F2010-SCREAMv1.pm-gpu.sh` (ZM + SPC, L128v4, Aug 2019 start) covers ne32, ne128 and ne256, as either the control or an ensemble member:

* **Resolution** comes from the first argument (`ne32`, `ne128` or `ne256`) or from `RES` in the environment. `create_ensembles_unified.py` passes no arguments, so set `RES` when calling it.
* **Mode:** if `MEMBER_ID` is set, which `create_ensembles_unified.py` always does, the script creates an ensemble member. Otherwise it creates the control.
* Everything that differs between resolutions (PE layout, walltime, SPC remap, output remap, land initial conditions, `ATM_NCPL`) is in `resolution_settings()` in the script.

Case locations, set by `CONTROL_ROOT_BASE` in the script:

```text
control: $SCRATCH/e3sm_scratch/pm-gpu/<res>_ppe_v4_config_new_workflow_unified/PPEensemble_<N>node.<res>pg2_<res>pg2.F2010-SCREAMv1.<CHECKOUT>
members: $SCRATCH/e3sm_scratch/pm-gpu/<res>_ppe_v4_config_new_workflow_unified_ens/<control case name>.mXXX
```

## 1. Choose the parameters and make the JSON files

Every parameter the PPE can vary is listed in `ppe_parameters.py`, with its namelist key, range, scale, kind and code default. `python ppe_parameters.py` prints the list. Which parameters an ensemble actually varies is decided by its JSON file: anything not in the file runs at its code default.

Generate a nested set of JSON files (ne256 ⊂ ne128 ⊂ ne32) for any selection of schemes and parameters:

```bash
python make_json_files_multires_unified.py --schemes zm --tag zm_v1
python make_json_files_multires_unified.py --schemes shoc,p3,zm --exclude p3::max_total_ni,shoc::c_diag_3rd_mom --tag combined_v1
```

This writes `append_nested_ne32_1024_lhs_<tag>.json`, `append_nested_ne128_256_lhs_<tag>.json`, `append_nested_ne256_128_lhs_<tag>.json` and `append_nested_lhs_metadata_<tag>.json`. Existing files are not overwritten unless you pass `--force`.

The files carry their parameter names:

```json
{"parameters": ["zm::tau", "zm::alfa", "..."], "samples": [[...], [...]]}
```

Integer parameters, such as `zm::num_cin`, are sampled as equal-probability integer levels between their minimum and maximum.

The original 19-column files (SHOC + P3, plain lists of values) still work everywhere. `--schemes shoc,p3 --tag v2 --legacy-format --force` reproduces the `_v2` files exactly.

To make a new parameter available, add one line to `ppe_parameters.py`. No other script needs to change.

## 2. Run the control

The control builds the executable that every member of that resolution reuses.

```bash
./run.unified.F2010-SCREAMv1.pm-gpu.sh ne128
```

By default the control builds and submits to `regular` with the walltime from `resolution_settings()`. Useful overrides:

```bash
Q=debug WALLTIME=00:30:00 ./run.unified.F2010-SCREAMv1.pm-gpu.sh ne32   # quick test
do_case_build=false ./run.unified.F2010-SCREAMv1.pm-gpu.sh ne32         # reuse this control's existing build
```

Don't re-run a control while its job is active: it edits and resubmits the same case.

## 3. Create member cases

Create members with `create_ensembles_unified.py`, with `--old-exe` pointing at the control's `build` directory:

```bash
RES=ne128 python create_ensembles_unified.py \
  --template ./run.unified.F2010-SCREAMv1.pm-gpu.sh \
  --json ./append_nested_ne128_256_lhs_zm_v1.json \
  --old-exe <ne128 control case>/build \
  --start 0 \
  --count 32
```

`--start` is the first member index and `--count` is the number of members. Member IDs are zero-indexed, so `--start 0 --count 32` gives `m000` through `m031`.

Members are created but not submitted. To submit each member as its own job instead of bundling, put `do_case_submit=true` in front of the command.

To hold some parameters in the file at their defaults, or to check a file first:

```bash
--exclude-scheme p3              # hold every p3:: parameter at its default
--exclude zm::mcsp_q_coeff       # hold one parameter at its default (repeatable, or comma-separated)
--dry-run                        # check the file and print each member's changes; creates nothing
```

Before creating anything, `create_ensembles_unified.py` checks the selected rows:

* every parameter name is in `ppe_parameters.py`;
* every row has the right length;
* integer parameters are whole numbers;
* values are inside the ranges in `ppe_parameters.py`. This is an error for named files unless you pass `--allow-out-of-range`, and a warning for the original 19-column files, since earlier designs used wider ranges.

It then prints which parameters vary and which are held at their defaults. Each member receives its changes as one string, `PPE_CHANGES="key=value ..."`.

Member creation stops with an error if `RES` is missing, if `--old-exe` has no `e3sm.exe`, if `--old-exe` is not a build for that resolution, or if `atmchange` rejects a PPE parameter name. Each member's log (`ensemble_logs/mXXX.log`) ends with the process list and the parameter values actually in its namelist, and each case records its changes in `case_scripts/PPE_PARAMETERS.txt`.

### Creating members in parallel

Each member takes about a minute to create. Members are independent, so run several `create_ensembles_unified.py` processes on non-overlapping ranges. For example, all 1024 ne32 members in 32 chunks:

```bash
export RES=ne32
B=<ne32 control case>/build
N=32                                # chunks running at once
STEP=$(( (1024 + N - 1) / N ))      # members per chunk
mkdir -p chunk_logs
for s in $(seq 0 $STEP 1023); do
  python create_ensembles_unified.py --template ./run.unified.F2010-SCREAMv1.pm-gpu.sh \
    --json ./append_nested_ne32_1024_lhs.json --old-exe $B \
    --start $s --count $STEP > chunk_logs/chunk_$s.log 2>&1 &
done
wait
```

On a login node, keep `N` around 8. For more, run the loop on an interactive CPU node, for example `salloc -N 1 -C cpu -q interactive -t 01:00:00 -A e3sm`. Make sure `python` is available in that shell (`module load python`).

### Checking progress

```bash
grep -l "All done" $(grep -l "MODE=ensemble" ensemble_logs/m*.log) | wc -l   # members finished
tail -qn1 chunk_logs/chunk_*.log                                              # member each chunk is on
grep -l RuntimeError chunk_logs/*.log                                         # chunks that stopped on a failure
grep -L "All done" ensemble_logs/m*.log                                       # members that did not finish
```

### Notes on member creation

* `create_ensembles_unified.py` writes `ensemble_logs/<member>.log` into the directory it is run from, named by member ID only. Use a separate working directory per resolution, or move `ensemble_logs/` before starting the next resolution, so logs are not overwritten.
* To redo a member, delete its case directory first. CIME's `create_newcase` refuses an existing case directory.
* A chunk stops at its first failed member while the other chunks keep going. Fix the problem, delete the failed member's case directory, and rerun that range.

## 4. Submit members

Submit members in bundles with a csh batch script that runs `./case.submit --no-batch` in each member's `case_scripts` directory inside one allocation. `submit_ensemble_ne32_ZM.sh` submits ne32 `m000` through `m127` on 128 nodes:

```bash
sbatch submit_ensemble_ne32_ZM.sh
```

For other resolutions or member ranges, update:

* `#SBATCH -N`: nodes per member × members in the bundle
* walltime
* `base`: the members directory (`<res>_ppe_v4_config_new_workflow_unified_ens`)
* `caseprefix`: the control case name
* the member range in the `foreach` loop

Before a large bundle, run one member on debug:

```bash
cd <members directory>/<control case name>.m000/case_scripts
./case.submit -a="-t 00:30:00 --qos=debug"
```

## Notes

* The run script has no parameter list of its own. It applies whatever `create_ensembles_unified.py` passes in `PPE_CHANGES`.
* The run script changes `physics::atm_procs_list` without `-b`, so the namelist contains `zm` and `spc` right away. Otherwise `zm::` parameters can't be checked when they're applied.
* At this code checkout `spc_remap_file` has no default for ne32 or ne128, so the script sets it explicitly for every resolution.
* All resolutions use `set_cld_frac_r_to_one=True`. The previous ne256 scripts did not set it.

---

# Previous workflow (per-resolution scripts)

The earlier PPE used one control script (`run.default...`) and one ensemble template (`run.forENS...`) per resolution:

| Resolution | Ensemble template                                     |
| ---------- | ----------------------------------------------------- |
| ne32       | `run.forENS.082019.ne32pg2.F2010-SCREAMv1.pm-gpu.sh`  |
| ne128      | `run.forENS.082019.ne128pg2.F2010-SCREAMv1.pm-gpu.sh` |
| ne256      | `run.forENS.082019.ne256pg2.F2010-SCREAMv1.pm-gpu.sh` |

## 1. Build or prepare a baseline executable

Each PPE member reuses an existing executable through the `--old-exe` argument to `create_ensembles.py`.

Build or identify a baseline case for the desired resolution, then use its `build` directory as the `--old-exe` path.

Example ne32 executable:

```bash
/pscratch/sd/b/beydoun/e3sm_scratch/pm-gpu/ne32_ppe_prod/PPEensemble_1node.ne32pg2_ne32pg2.F2010-SCREAMv1.20260515/build
```

Example ne128 executable:

```bash
/pscratch/sd/b/beydoun/e3sm_scratch/pm-gpu/ne128_ppe_prod/PPEensemble_16node.ne128pg2_ne128pg2.F2010-SCREAMv1.20260515/build
```

Example ne256 executable:

```bash
/pscratch/sd/b/beydoun/e3sm_scratch/pm-gpu/ne256_ppe_prod/PPEensemble_16node.ne256pg2_ne256pg2.F2010-SCREAMv1.20260515/build
```

Adjust these paths as needed.

---

## 2. Generate PPE member cases

The script `create_ensembles.py` reads:

* a JSON file containing the PPE parameter values
* a resolution-specific ensemble template
* an existing executable path
* an optional `--start` and `--count` range

`--start` is the first member index.
`--count` is the number of members to create.

The generated member IDs are zero-indexed:

```text
--start 0 --count 512    -> m000 through m511
--start 512 --count 512  -> m512 through m1023
```

---

## 3. ne32: create 1024 member cases

### First half

```bash
python create_ensembles.py \
  --json ./append_nested_ne32_1024_lhs.json \
  --template ./run.forENS.082019.ne32pg2.F2010-SCREAMv1.pm-gpu.sh \
  --old-exe /pscratch/sd/b/beydoun/e3sm_scratch/pm-gpu/ne32_ppe_prod/PPEensemble_1node.ne32pg2_ne32pg2.F2010-SCREAMv1.20260515/build \
  --start 0 \
  --count 512
```

### Second half

```bash
python create_ensembles.py \
  --json ./append_nested_ne32_1024_lhs.json \
  --template ./run.forENS.082019.ne32pg2.F2010-SCREAMv1.pm-gpu.sh \
  --old-exe /pscratch/sd/b/beydoun/e3sm_scratch/pm-gpu/ne32_ppe_prod/PPEensemble_1node.ne32pg2_ne32pg2.F2010-SCREAMv1.20260515/build \
  --start 512 \
  --count 512
```

---

## 4. ne128: create 256 member cases

Example 32-member batch:

```bash
python create_ensembles.py \
  --json ./append_nested_ne128_256_lhs.json \
  --template ./run.forENS.082019.ne128pg2.F2010-SCREAMv1.pm-gpu.sh \
  --old-exe /pscratch/sd/b/beydoun/e3sm_scratch/pm-gpu/ne128_ppe_prod/PPEensemble_16node.ne128pg2_ne128pg2.F2010-SCREAMv1.20260515/build \
  --start 0 \
  --count 32
```

Repeat with:

```text
--start 0    --count 32
--start 32   --count 32
--start 64   --count 32
--start 96   --count 32
--start 128  --count 32
--start 160  --count 32
--start 192  --count 32
--start 224  --count 32
```

---

## 5. ne256: create 128 member cases

Example 16-member batch:

```bash
python create_ensembles.py \
  --json ./append_nested_ne256_128_lhs.json \
  --template ./run.forENS.082019.ne256pg2.F2010-SCREAMv1.pm-gpu.sh \
  --old-exe /pscratch/sd/b/beydoun/e3sm_scratch/pm-gpu/ne256_ppe_prod/PPEensemble_16node.ne256pg2_ne256pg2.F2010-SCREAMv1.20260515/build \
  --start 0 \
  --count 16
```

Repeat as needed with:

```text
--start 0    --count 16
--start 16   --count 16
--start 32   --count 16
--start 48   --count 16
--start 64   --count 16
--start 80   --count 16
--start 96   --count 16
--start 112  --count 16
```

If using a different bundle size, adjust `--count` accordingly.

---

## 6. Submit ensemble bundles

After cases are created, use a bundle submission script such as:

```bash
sbatch submit_ensemble_bundle_256.sh
```

Before submitting, update the bundle script for the target resolution:

* `#SBATCH -N`
* walltime
* `base`
* `caseprefix`
* member index range
* email address, if desired

The number of allocated nodes should match the number of concurrent member cases submitted when each member uses one node. For multi-node cases, adjust the node count and member range accordingly.

---

## 7. Notes

* The ensemble templates expect all 19 PPE parameter environment variables to be provided by `create_ensembles.py`. `create_ensembles_unified.py` also sets them for the original 19-column files, so these templates work with it too.
* The `--old-exe` argument should point to a valid prebuilt executable directory.
* The append-nested JSON files are the preferred multiresolution sampling files.
* Resolution-specific output YAMLs and remapping choices are defined inside the corresponding `run.forENS...` template scripts.
