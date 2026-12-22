# Configurable PPE workflow design

Status: implemented in `run_ppe.py` and `ppe_workflow/`, with automated orchestration tests. Real pm-gpu and Aurora GPU smoke tests remain to validate the platform installations.

## Agreed behavior

- One Python call, `run_ppe("ppe.yaml")`, and one CLI, `python run_ppe.py --config ppe.yaml`.
- Any combination of the README's design, control, member-creation, and submission stages can be selected, subject to available prerequisites.
- Scientific configuration is explicit in the experiment configuration. Machine profiles cannot supply a compset or change physics settings.
- Ensemble sizes are configurable; defaults remain ne32=1024, ne128=256, ne256=128.
- After sorting distinct ensemble sizes, each larger size must be an integer multiple of the preceding smaller size. A single-resolution design accepts any positive size; equal-size resolutions share a sampling tier.
- Jobs can be fully prepared without submission. The workflow never monitors submitted jobs.
- Users explicitly select parameter keys. Every selected key must have a range definition. YAML can override registered ranges and scales.
- Restore the valid commented parameter definitions in the registry. The new workflow accepts named JSON only; historical scripts and designs are preserved under `legacy/`.

## Proposed control file

This example shows the structure, rather than every available setting. Paths and allocation names are supplied by the user. The ne128 and ne256 entries can be omitted for a single-resolution experiment.

```yaml
schema_version: 1

experiment:
  name: example_ppe
  compset: F2010-SCREAMv1  # required; never inherited from machine

machine:
  name: pm-gpu           # or aurora, or a custom machine profile
  project: YOUR_PROJECT
  # compiler: gnugpu     # optional override of machine default
  environment:
    modules: []
    # venv: /path/to/python/environment
    exports: {}

paths:
  code_root: /path/to/E3SM
  work_root: /path/to/work/example_ppe
  case_root: /path/to/scratch/example_ppe
  input_data_root: /path/to/inputdata

simulation:
  vertical_grid: L128v4
  start_type: initial
  start_date: "2019-08-01"
  stop: {option: nmonths, count: 13}
  restart: {option: nmonths, count: 3}
  history: {option: nmonths, count: 1}
  resubmit: 0
  short_term_archiving: false
  atmosphere:
    physics::atm_procs_list: "zm,mac_aero_mic,spc,rrtmgp"
    set_cld_frac_r_to_one: true
    physics::zm::mcsp_use_full_shear: false
  inputs:
    vertical_coordinates: /path/to/vertical_coordinates.nc
    spa_data: /path/to/spa.nc
    sst_data: /path/to/sst.nc
    sst_grid: /path/to/sst_grid.nc
    sst_year_align: 2019
    sst_year_start: 2019
    sst_year_end: 2021
  output:
    yaml_files:           # explicit files with diagnostic syntax suitable for the checkout
      - ./outputs/monthly.yaml
      - ./outputs/three_hourly.yaml
      - ./outputs/instant.yaml
  # xml_changes: {}      # advanced shared CIME overrides
  # land_namelist: {}    # shared land settings, including history
  # reference: {}        # required fields for branch/hybrid starts

resolutions:
  ne32:
    grid: ne32pg2_ne32pg2
    size: 1024
    # build_directory: /path/to/prebuilt/build # explicitly choose an existing e3sm.exe
    inputs:
      initial_conditions: /path/to/ne32_initial_conditions.nc
      spc_remap: /path/to/ne32_spc_remap.nc
      output_remap: null
      land_initial_conditions: null
    # resources: {pe_layout: 4x1, nodes_per_member: 1}
    # walltime: "06:00:00"
  ne128:
    grid: ne128pg2_ne128pg2
    size: 256
    atm_ncpl: 96
    inputs:
      initial_conditions: /path/to/ne128_initial_conditions.nc
      spc_remap: /path/to/ne128_spc_remap.nc
      output_remap: /path/to/ne128_to_ne32.nc
      land_initial_conditions: /path/to/ne128_land.nc
  ne256:
    grid: ne256pg2_ne256pg2
    size: 128
    inputs:
      initial_conditions: /path/to/ne256_initial_conditions.nc
      spc_remap: /path/to/ne256_spc_remap.nc
      output_remap: /path/to/ne256_to_ne32.nc
      land_initial_conditions: /path/to/ne256_land.nc

design:
  enabled: true
  method: nested_lhs
  seed: 42
  parameters:            # an explicit, ordered list; registration does not imply selection
    - zm::tau
    - zm::alfa
    - shoc::coeff_kh
  ranges:               # omitted definitions use the registered range and scale
    zm::tau: {minimum: 1800, maximum: 7200, scale: linear}
  # files: {ne32: ./existing/ne32.json}  # use when generation is disabled

control:
  enabled: true
  build: true
  debug_compile: false
  # existing_builds: {ne32: /path/to/compatible/build}

members:
  enabled: true
  workers: 4
  selection:
    ne32: {start: 0, count: 32}
    ne128: {start: 0, count: 16}
    ne256: {list: [0, 3, 7]}
  # exclusions: []       # keep selected design parameters at the common baseline

submission:
  enabled: true          # generate scripts and validate submission prerequisites
  submit: false          # true calls sbatch/qsub/case.submit and records job IDs
  control: true
  members: true
  mode: bundle           # or individual
  queue: regular         # user supplies a suitable queue for their machine
  walltime: "06:00:00"
  bundle:
    members_per_job: 16
    concurrent_members: 8  # two waves per full bundle
  # per_resolution: {}   # queue, walltime, bundle size, concurrency overrides
  # mail: {address: user@example.org, events: [END, FAIL]}

execution:
  existing_cases: error  # resume is explicit and checks recorded configuration
```

Defaults and overrides must have clear precedence: shared configuration, then resolution-specific overrides. Only operational settings are obtained from machine profiles. The resolved values, including profile defaults, are recorded before execution. Relative paths are resolved against the YAML file, not the process working directory; expand `~` and `${VARIABLE}` and reject unresolved variables.

## Stage dependencies and execution

1. Parse with safe YAML loading and validate types, unknown keys, required fields, parameter definitions, member selections, and resource consistency before mutations. Require Python >=3.9, NumPy, and PyYAML.
2. Generate one shared nested design for all configured sizes, then write named JSON and metadata per resolution. A member index identifies the same parameter row at every resolution. Reuse existing files only after checking parameter identities, bounds, selected rows, and cross-resolution nesting where applicable.
3. Prepare each enabled control: create case, set build-affecting XML and PE settings, run setup/build or attach a compatible executable, apply common runtime settings, and preview namelists. No preparation function submits a job.
4. Validate each member's executable compatibility, then create selected members using the same baseline settings and applying only their sampled changes. Use bounded parallelism and record individual successes/failures. Do not submit bundles containing unprepared members.
5. Generate individual or bundle submission scripts, with each resolution's selection, allocation, and case paths derived from the same resolved configuration. Submit only when `submission.submit` is true. Record scheduler job IDs and return; no polling or completion monitoring.

Design generation does not require CIME. Control preparation does not require a design. Member preparation requires a valid design and compatible executable. Submission-only runs require existing prepared cases and their metadata. An executable built by the control is sufficient for member creation; the control simulation need not finish or even be submitted.

The Python return value should summarize completed preparation stages, member failures, artifact paths, and submitted job IDs. The CLI exits nonzero on failed requested operations. Submission success means scheduler acceptance, not simulation success.

## Modules and migration

- `run_ppe.py`: thin CLI and public `run_ppe(config_path)` function.
- `ppe_workflow/config.py`: typed configuration, expansion, validation, and resolved settings.
- `ppe_workflow/design.py`: reusable sampling and design import/export, extracted from `make_json_files_multires_unified.py`.
- `ppe_workflow/cases.py`: shared control/member preparation using CIME commands with argument lists and explicit working directories.
- `ppe_workflow/members.py`: row validation and bounded case-creation workers, extracted from `create_ensembles_unified.py`.
- `ppe_workflow/submission.py`: common job selection and bundle construction.
- `ppe_workflow/machines.py`: Slurm/PBS backend operations and explicit MPI node isolation.
- `ppe_workflow/state.py`: atomic state records, experiment/resolution/member logs, and provenance.
- `machines/pm-gpu/profile.yaml` and `machines/aurora/profile.yaml`: compiler, PE/thread defaults, and operational scheduler settings. No usernames, allocation accounts, code/output paths, compsets, scientific inputs, or physics overrides.
- `examples/`: explicit common scientific configuration, output YAML templates, and machine-specific user configuration examples.

The user has exported the original PPE workflow from `master` into `legacy/master/`; the archive is present and includes the README, unified scripts, registry, designs, and older scripts. Preserve this archive without modifications. The current branch already contains user changes and must not be used as the archive source. If refreshing the archive later, record the source commit and export files without checking out `master` over the working tree or overwriting branch edits. The new workflow need not provide compatibility wrappers or accept old unnamed JSON files. The archived workflow remains separate and retains its original behavior and setup requirements. Do not carry deprecated Ensemble Launcher/Balsam implementations into the new workflow.

## Parameter handling

- Restore commented SHOC, P3, and ZM definitions that contain valid canonical keys. Keep `zm::num_cin` minimum at 1, as documented in the current registry.
- Do not mechanically uncomment the malformed `zm::ke` line: it is a historical alias for `zm::evap_efficiency_max`, not an additional independent parameter. Keep canonical names, with any import alias handled explicitly.
- Require JSON objects with explicit `parameters` and `samples` fields. Reject unnamed list-of-lists files with a message directing users to the archived workflow or to regenerate a named design. No fixed column count, legacy environment-variable mapping, or 19-column validation is needed in the new workflow.
- Validate selected keys, duplicates, finite bounds, scale, and kind. Integer bounds must be integral; logarithmic ranges must be positive. YAML may override ranges/scales for known keys; parameter kind remains part of the canonical definition.
- Use the effective range definitions consistently for generation, imported designs, member validation, and metadata. Do not reject an intentional YAML range override merely because it differs from the registry range.
- Unselected parameters receive the shared baseline configuration/code defaults. Control and members use the same fixed scientific settings.
- Verify sampled names using CIME's `atmchange` after enabling the configured atmosphere process list. Registry membership alone cannot guarantee that a particular checkout supports a parameter.
- Remove registry printing on import and replace assertions used for user configuration validation with readable errors.

## Agreed sampling constraints

The current algorithm assumes exactly three tiers, `n_mid = 2 * n_core`, and compatible divisions of the full design. Simply replacing the constants with YAML values is insufficient.

The first implementation will support one or more tiers with positive integer sizes and successive integer-multiple ratios. Sort distinct sizes and validate each adjacent pair before generating files. For example, 64/128/512 is valid; 100/250/1000 is rejected with an error identifying the incompatible pair. Generate ranks on the largest tier's grid, construct the smallest stratified subset, and fill each larger tier's unoccupied strata without changing prior rows. Generalize filenames, metadata, and validation accordingly. Equal-size resolutions reuse the same tier. Keep 128/256/1024 as defaults.

Arbitrary nondivisible nested sizes are outside the first implementation's scope. Preserve the nested-LHS guarantee rather than silently weakening it for incompatible sizes.

The existing lambda-low/lambda-high swap can alter marginal LHS properties after rank validation. Preserve this as an explicit constraint option with metadata explaining its effect. Integer sampling also has a discrete-level interpretation rather than unique continuous strata after transformation.

## Reruns, logs, and compatibility

Use stable names such as `<experiment>.<resolution>.control` and `<experiment>.<resolution>.mNNN`, independent of machine and checkout labels. Store scripts/build/run/archive under each case root, with logs under `<work_root>/<resolution>/`.

Record the resolved configuration, registry/effective ranges, design digest, actual source commit, compiler, grid, vertical grid, build options, and prepared case paths. Automatic reuse and `control.existing_builds` require matching build/source provenance. A per-resolution `build_directory` explicitly selects an ordinary prebuilt executable and overrides control building for that resolution. It asserts compatibility with the source/scientific configuration, allows sharing a compatible executable across resolutions, and requires no PPE metadata. Record its checksum in the preparation signature to detect changes on resume; check any available machine/compiler/vertical-grid/debug metadata and manifest checksum. Never modify the supplied build directory.

Resume skips verified completed stages and members. Changed preparation configuration must not silently reuse old cases. Failed/partial case recovery is explicit; never automatically delete existing case directories. Persist submission intent and accepted job IDs; ambiguous interrupted submission requires reconciliation to prevent duplicates. State records only track submissions made by this workflow and do not replace scheduler checks for jobs submitted elsewhere.

## Scheduler handling

Use CIME for individual jobs and `case.submit --no-batch` within bundles. Share bundle membership, wave scheduling, failure aggregation, and logs across machines; isolate machine-specific allocation commands.

Derive bundle nodes from concurrent members and verified nodes per member, accounting for partial final bundles. Validate PE settings using CIME metadata rather than assuming ranks always equal GPUs. Provide explicit resource overrides for unusual layouts.

The implementation wraps CIME's MPI executable while retaining its existing arguments. Aurora receives an explicit `mpiexec --hostfile`; Slurm receives explicit `srun --nodes`, `--nodelist`, and exclusive steps. This avoids relying solely on `PBS_NODEFILE` or background processes for isolation. Both launchers still require on-machine GPU smoke tests.

## Implementation sequence and validation

1. Preserve the completed archive in `legacy/master/`, then fix and restore the active parameter registry without legacy column constraints.
2. Implement configuration validation and machine profiles, with example YAML and resolved-plan output.
3. Extract and generalize sampling, with agreed size constraints.
4. Implement common CIME preparation, build reuse, bounded member creation, provenance, and resume.
5. Implement job-script generation and opt-in submission for individual/bundle modes on both schedulers.
6. Update the README around the single entry point and migration from the current commands.

Meaningful automated checks: unknown/missing parameter definitions; range overrides and integer/log validation; arbitrary parameter subsets and rejection of unnamed JSON; nested rank properties for default and alternative sizes; shared rows across resolutions; disabled-stage prerequisites; incompatible build rejection; setup-only behavior invoking no scheduler; failed member exclusion; partial bundle resources; interrupted/resumed work; scheduler argument generation and returned job IDs. Mock CIME and scheduler commands for orchestration tests.

Then run one control/member smoke test per machine, followed by concurrent bundle tests proving node isolation. Real-machine verification is needed before calling both scheduler backends production-ready.
