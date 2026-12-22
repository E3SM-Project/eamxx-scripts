import copy
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

from ppe_workflow import run_ppe
from ppe_workflow import cases, submission
from ppe_workflow.config import load
from ppe_workflow.design import generate, nested_ranks, validate_payload
from ppe_workflow.machines import install_launcher
from ppe_workflow.state import file_digest, read_json, write_json


def control_file(tmp_path, *, machine='pm-gpu', full=False):
    cfg = {
        'schema_version': 1, 'experiment': {'name': 'test', 'compset': 'USER_COMPSET'},
        'machine': {'name': machine, 'project': 'testproject'},
        'paths': {'work_root': './work', 'case_root': './cases', 'code_root': './code'},
        'resolutions': {'ne32': {'size': 4}},
        'design': {'enabled': True, 'parameters': ['zm::tau', 'zm::num_cin'],
                   'ranges': {'zm::tau': {'minimum': 9000, 'maximum': 10000}}},
        'control': {'enabled': full}, 'members': {'enabled': full, 'workers': 2},
        'submission': {'enabled': full, 'submit': False, 'queue': 'debug',
                       'bundle': {'members_per_job': 3, 'concurrent_members': 2}},
        'execution': {'existing_cases': 'resume'},
    }
    if full:
        (tmp_path / 'input.nc').touch()
        (tmp_path / 'output.yaml').write_text('fields: {}\nhoriz_remap_file: null\n')
        (tmp_path / 'code/cime/scripts').mkdir(parents=True)
        (tmp_path / 'code/cime/scripts/create_newcase').touch()
        cfg['resolutions']['ne32']['inputs'] = {'initial_conditions': './input.nc', 'spc_remap': './input.nc'}
        cfg['simulation'] = {'vertical_grid': 'L128v4', 'atmosphere': {'physics::atm_procs_list': 'zm,shoc'},
                             'output': {'yaml_files': ['./output.yaml']}}
    return cfg


def write_config(tmp_path, cfg):
    path = tmp_path / 'ppe.yaml'
    path.write_text(yaml.safe_dump(cfg))
    return path


@pytest.mark.parametrize('sizes', [[7], [2, 6, 24], [128, 256, 1024], [4, 4, 16], [1, 3, 9, 27]])
def test_nested_strata(sizes):
    ranks = nested_ranks(sizes, 5, 42)
    assert np.array_equal(ranks, nested_ranks(sizes, 5, 42))
    for size in sizes:
        strata = ranks[:size] // (max(sizes) // size)
        for col in strata.T:
            assert sorted(col) == list(range(size))


def test_incompatible_sizes():
    with pytest.raises(ValueError, match='100 and 250'):
        nested_ranks([100, 250, 1000], 3, 42)


def test_parameter_subset_ranges_and_named_json(tmp_path):
    cfg = control_file(tmp_path)
    cfg['resolutions']['ne128'] = {'size': 2}
    config = load(write_config(tmp_path, cfg))
    designs, _ = generate(config)
    assert designs['ne128']['samples'] == designs['ne32']['samples'][:2]
    assert designs['ne32']['parameters'] == ['zm::tau', 'zm::num_cin']
    for tau, num_cin in designs['ne32']['samples']:
        assert 9000 <= tau <= 10000
        assert isinstance(num_cin, int) and 1 <= num_cin <= 10
    validate_payload(designs['ne32'], config, 'ne32')
    with pytest.raises(ValueError, match='named JSON'):
        validate_payload(designs['ne32']['samples'], config, 'ne32')
    bad = copy.deepcopy(designs['ne32'])
    bad['samples'][0][0] = float('nan')
    with pytest.raises(ValueError, match='finite'):
        validate_payload(bad, config, 'ne32')


@pytest.mark.parametrize('change,match', [
    (lambda c: c['design'].update(parameters=['not::registered']), 'missing range definitions'),
    (lambda c: c['design'].update(parameters=['zm::tau', 'zm::tau']), 'duplicates'),
    (lambda c: c['design']['ranges'].update({'zm::tau': {'minimum': -1, 'scale': 'log'}}), 'positive'),
    (lambda c: c['design']['ranges'].update({'zm::num_cin': {'minimum': 1.5}}), 'integral'),
    (lambda c: c['machine'].update(compset='hidden'), 'unknown fields'),
    (lambda c: c['members'].update(selection={'ne32': {'list': [4]}}), 'outside'),
    (lambda c: c['submission'].update(queue='debug\n#SBATCH --nodes=100'), 'single-line'),
])
def test_config_errors(tmp_path, change, match):
    cfg = control_file(tmp_path)
    change(cfg)
    with pytest.raises(ValueError, match=match):
        load(write_config(tmp_path, cfg))


def test_no_science_in_machine_profiles(tmp_path):
    pm = load(write_config(tmp_path, control_file(tmp_path)))
    aurora = load(write_config(tmp_path, control_file(tmp_path, machine='aurora')))
    assert pm.data['experiment'] == aurora.data['experiment']
    assert pm.data['simulation'] == aurora.data['simulation']
    assert pm.data['resolutions']['ne32']['resources']['pe_layout'] == '4x1'
    assert aurora.data['resolutions']['ne32']['resources']['pe_layout'] == '12x1'


def test_design_only_dry_run_resume_and_changes(tmp_path):
    cfg = control_file(tmp_path)
    path = write_config(tmp_path, cfg)
    result = run_ppe(path, dry_run=True)
    assert result['success'] and not (tmp_path / 'work').exists()
    assert run_ppe(path)['success']
    before = (tmp_path / 'work/designs/ne32.json').read_bytes()
    assert run_ppe(path)['success']
    assert (tmp_path / 'work/designs/ne32.json').read_bytes() == before
    cfg['design']['seed'] = 17
    with pytest.raises(FileExistsError):
        run_ppe(write_config(tmp_path, cfg))


@pytest.fixture
def fake_cime(monkeypatch):
    calls = []
    failing = set()
    source = {'commit': 'abc', 'diff': 'clean', 'status': '', 'untracked': {}}
    monkeypatch.setattr(cases, 'source_identity', lambda config: source)

    def command(config, argv, *, cwd=None, log=None):
        argv = [str(a) for a in argv]
        cwd = Path(cwd) if cwd else None
        calls.append((argv, cwd))
        if argv[0].endswith('create_newcase'):
            scripts = Path(argv[argv.index('--script-root') + 1])
            scripts.mkdir(parents=True)
            for name in ('case.submit', 'case.setup', 'case.build', 'preview_namelists', 'xmlquery', 'xmlchange'):
                (scripts / name).touch()
            launcher = 'srun' if config.data['profile']['scheduler'] == 'slurm' else 'mpiexec'
            (scripts / 'env_mach_specific.xml').write_text(
                f'<root><mpirun><executable>{launcher}</executable><arguments><arg>-n 4</arg></arguments></mpirun></root>')
        elif argv[0] == './case.build':
            build = cwd.parent / 'build'
            build.mkdir()
            (build / 'e3sm.exe').write_text('exe')
            (build / 'e3sm.exe').chmod(0o755)
        elif argv[0] == './xmlquery':
            return str(config.data['profile']['ranks_per_node'])
        elif argv[0] == './atmchange' and cwd.parent.name in failing:
            raise RuntimeError('invalid namelist parameter')
        return ''
    monkeypatch.setattr(cases, 'command', command)
    return calls, failing, source


@pytest.mark.parametrize('machine', ['pm-gpu', 'aurora'])
def test_full_setup_resume_then_submission_only(tmp_path, fake_cime, monkeypatch, machine):
    cfg = control_file(tmp_path, full=True, machine=machine)
    path = write_config(tmp_path, cfg)
    result = run_ppe(path)
    assert result['success']
    assert len(result['members']['ne32']) == 4
    assert len(result['submissions']) == 3 # control plus two bundles
    for entry in result['submissions'].values():
        assert entry['status'] == 'prepared' and 'job_id' not in entry
        subprocess.run(['bash', '-n', entry['script']], check=True)
    first = Path(result['submissions']['ne32.bundle0']['script']).read_text()
    last = Path(result['submissions']['ne32.bundle1']['script']).read_text()
    assert 'NSLOTS=2' in first and 'NSLOTS=1' in last
    calls = fake_cime[0]
    assert sum(argv[0] == './case.build' for argv, _ in calls) == 1
    before = len(calls)
    assert run_ppe(path)['success']
    assert len(calls) == before # completed cases aren't edited
    cfg['design']['enabled'] = cfg['control']['enabled'] = cfg['members']['enabled'] = False
    cfg['submission']['submit'] = True
    scheduler_calls = []
    real_command = submission.command

    def scheduler(config, argv, **kwargs):
        if argv[0] == 'bash':
            return real_command(config, argv, **kwargs)
        scheduler_calls.append(argv)
        return 'Submitted batch job 123' if machine == 'pm-gpu' else '123.server'
    monkeypatch.setattr(submission, 'command', scheduler)
    path = write_config(tmp_path, cfg)
    submitted = run_ppe(path)
    assert submitted['success'] and len(scheduler_calls) == 3
    assert all(v['status'] == 'submitted' for v in submitted['submissions'].values())
    assert run_ppe(path)['success'] and len(scheduler_calls) == 3


def test_failed_member_blocks_bundles_and_resume(tmp_path, fake_cime, capsys):
    cfg = control_file(tmp_path, full=True)
    fake_cime[1].add('test.ne32.m001')
    path = write_config(tmp_path, cfg)
    result = run_ppe(path)
    assert not result['success']
    assert result['members']['ne32']['m001']['status'] == 'failed'
    assert result['members']['ne32']['m003']['status'] == 'complete'
    assert result['submissions'] == {}
    output = capsys.readouterr().out
    assert 'preparing 4 members (2 workers)' in output
    assert 'finished 4/4 members (3 succeeded, 1 failed)' in output
    assert 'm001 failed' in output
    fake_cime[1].clear()
    assert run_ppe(path)['success']
    output = capsys.readouterr().out
    assert 'finished 4/4 members (4 succeeded, 0 failed)' in output
    assert 'm003 reused' in output


def test_preflight_errors_do_not_create_cases(tmp_path, fake_cime):
    cfg = control_file(tmp_path, full=True)
    cfg['members']['selection'] = {'ne32': {'start': 0, 'count': 5}}
    with pytest.raises(ValueError, match='outside'):
        run_ppe(write_config(tmp_path, cfg))
    assert not (tmp_path / 'work').exists() and not fake_cime[0]


def test_changed_case_and_incompatible_build(tmp_path, fake_cime):
    cfg = control_file(tmp_path, full=True)
    assert run_ppe(write_config(tmp_path, cfg))['success']
    cfg['simulation']['stop'] = {'option': 'nmonths', 'count': 20}
    with pytest.raises(ValueError, match='configuration changed'):
        run_ppe(write_config(tmp_path, cfg))
    config = load(write_config(tmp_path, cfg))
    executable = cases.control_build(config, 'ne32')
    (executable / 'e3sm.exe').write_text('replaced')
    with pytest.raises(ValueError, match='executable changed'):
        cases.validate_executable(config, 'ne32', fake_cime[2], executable)


@pytest.mark.parametrize('machine,expected', [('pm-gpu', '--nodelist'), ('aurora', '--hostfile')])
def test_launcher_uses_explicit_node_constraint(tmp_path, machine, expected):
    config = load(write_config(tmp_path, control_file(tmp_path, machine=machine)))
    launcher = 'srun' if machine == 'pm-gpu' else 'mpiexec'
    (tmp_path / 'env_mach_specific.xml').write_text(
        f'<root><mpirun><executable>/usr/bin/{launcher}</executable></mpirun></root>')
    wrappers = install_launcher(config, tmp_path)
    assert expected in Path(wrappers[0]).read_text()
    assert install_launcher(config, tmp_path) == wrappers
    subprocess.run(['bash', '-n', wrappers[0]], check=True)


def test_ambiguous_submission_is_not_repeated(tmp_path, fake_cime, monkeypatch):
    cfg = control_file(tmp_path, full=True)
    path = write_config(tmp_path, cfg)
    assert run_ppe(path)['success']
    cfg['design']['enabled'] = cfg['control']['enabled'] = cfg['members']['enabled'] = False
    cfg['submission']['members'] = False
    cfg['submission']['submit'] = True
    calls = []
    real = submission.command
    def interrupted(config, argv, **kwargs):
        if argv[0] == 'bash':
            return real(config, argv, **kwargs)
        calls.append(argv)
        raise RuntimeError('submission interrupted')
    monkeypatch.setattr(submission, 'command', interrupted)
    path = write_config(tmp_path, cfg)
    assert not run_ppe(path)['success']
    second = run_ppe(path)
    assert not second['success'] and len(calls) == 1
    assert 'ambiguous submission' in second['submissions']['ne32.control']['error']


def test_bundle_runs_waves_and_reports_failure(tmp_path, fake_cime):
    cfg = control_file(tmp_path, full=True)
    result = run_ppe(write_config(tmp_path, cfg))
    script = result['submissions']['ne32.bundle0']['script']
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    (bin_dir / 'scontrol').write_text('#!/bin/bash\nprintf "node0\\nnode1\\n"\n')
    (bin_dir / 'scontrol').chmod(0o755)
    for i in range(3):
        member = tmp_path / f'cases/ne32/test.ne32.m{i:03d}/case_scripts/case.submit'
        member.write_text('#!/bin/bash\necho "$PPE_NODELIST"\n' + ('exit 7\n' if i == 1 else 'exit 0\n'))
        member.chmod(0o755)
    env = {**os.environ, 'PATH': str(bin_dir) + ':' + os.environ['PATH'],
           'SLURM_JOB_NODELIST': 'node[0-1]', 'SLURM_JOB_ID': 'testjob'}
    completed = subprocess.run(['bash', script], env=env, capture_output=True, text=True)
    assert completed.returncode == 1
    logs = tmp_path / 'work/ne32/bundle_logs/bundle_0/testjob'
    assert sorted((logs / 'status.txt').read_text().splitlines()) == ['m000 0', 'm001 7', 'm002 0']
    assert (logs / 'm000.out').read_text().strip() == 'node0'
    assert (logs / 'm001.out').read_text().strip() == 'node1'
    assert (logs / 'm002.out').read_text().strip() == 'node0'


def test_duplicate_yaml_and_invalid_yaml_are_readable(tmp_path):
    path = tmp_path / 'ppe.yaml'
    path.write_text('schema_version: 1\nschema_version: 1\n')
    with pytest.raises(ValueError, match='Duplicate YAML'):
        load(path)
    path.write_text('experiment: [')
    with pytest.raises(ValueError, match='Invalid YAML'):
        load(path)


def test_submission_cannot_regroup_submitted_members(tmp_path, fake_cime, monkeypatch):
    cfg = control_file(tmp_path, full=True)
    path = write_config(tmp_path, cfg)
    assert run_ppe(path)['success']
    cfg['design']['enabled'] = cfg['control']['enabled'] = cfg['members']['enabled'] = False
    cfg['submission']['control'] = False
    cfg['submission']['submit'] = True
    calls = []
    real = submission.command
    def scheduler(config, argv, **kwargs):
        if argv[0] == 'bash':
            return real(config, argv, **kwargs)
        calls.append(argv)
        return '123'
    monkeypatch.setattr(submission, 'command', scheduler)
    assert run_ppe(write_config(tmp_path, cfg))['success']
    assert len(calls) == 2
    cfg['submission']['mode'] = 'individual'
    result = run_ppe(write_config(tmp_path, cfg))
    assert not result['success'] and len(calls) == 2
    assert all('already submitted' in r['error'] for r in result['submissions'].values())


def test_cime_resources_and_baseline_are_shared(tmp_path, fake_cime):
    cfg = control_file(tmp_path, full=True)
    cfg['simulation']['atmosphere']['physics::zm::mcsp_use_full_shear'] = True
    cfg['members']['exclusions'] = ['zm::num_cin']
    assert run_ppe(write_config(tmp_path, cfg))['success']
    calls = fake_cime[0]
    baseline = [(argv, cwd) for argv, cwd in calls
                if argv == ['./atmchange', 'physics::zm::mcsp_use_full_shear=TRUE']]
    assert len(baseline) == 5 # same fixed setting for control and all four members
    for argv, cwd in calls:
        if argv[0] == './atmchange' and cwd.parent.name.endswith('m001'):
            assert not any(arg.startswith('zm::num_cin=') for arg in argv)
    assert sum(argv[0] == './case.build' for argv, _ in calls) == 1


def test_missing_control_build_for_member_only(tmp_path, fake_cime):
    cfg = control_file(tmp_path, full=True)
    cfg['control']['enabled'] = False
    cfg['submission']['enabled'] = False
    with pytest.raises(ValueError, match='e3sm.exe'):
        run_ppe(write_config(tmp_path, cfg))
    assert not (tmp_path / 'work').exists()


def test_unresolved_variables(tmp_path, monkeypatch):
    cfg = control_file(tmp_path)
    monkeypatch.delenv('PPE_NONEXISTENT_TEST_VAR', raising=False)
    cfg['paths']['work_root'] = '${PPE_NONEXISTENT_TEST_VAR}/work'
    with pytest.raises(ValueError, match='Unresolved'):
        load(write_config(tmp_path, cfg))


@pytest.mark.parametrize('use_prebuilt', [False, True])
def test_cli_with_executable_cime_stubs(tmp_path, use_prebuilt):
    """Exercise the real CLI, source inspection, subprocesses and setup-only path."""
    cfg = control_file(tmp_path, full=True)
    if use_prebuilt:
        cfg['resolutions']['ne32']['build_directory'] = str(prebuilt_directory(tmp_path))
        cfg['control']['enabled'] = False
        cfg['submission']['control'] = False
    code = tmp_path / 'code'
    stub = '''#!/usr/bin/env python3
import json, os, sys
from pathlib import Path
action = Path(sys.argv[0]).name
args = sys.argv[1:]
here = Path.cwd()
if action == 'create_newcase':
    scripts = Path(args[args.index('--script-root')+1])
    scripts.mkdir(parents=True)
    values = {'NTASKS_ATM': args[args.index('--pecount')+1].split('x')[0]}
    (scripts/'values.json').write_text(json.dumps(values))
    (scripts/'env_mach_specific.xml').write_text('<root><mpirun><executable>srun</executable></mpirun></root>')
    for name in ('case.submit','case.setup','case.build','xmlchange','xmlquery','atmchange','atmquery','preview_namelists'):
        script=scripts/name
        script.write_text(Path(sys.argv[0]).read_text())
        script.chmod(0o755)
elif action == 'xmlchange':
    values=json.loads((here/'values.json').read_text())
    key,value=args[0].split('=',1)
    values[key]=value
    (here/'values.json').write_text(json.dumps(values))
elif action == 'xmlquery':
    print(json.loads((here/'values.json').read_text())[args[0]])
elif action == 'case.build':
    build=Path(json.loads((here/'values.json').read_text())['EXEROOT'])
    build.mkdir(parents=True,exist_ok=True)
    (build/'e3sm.exe').write_text('executable')
    (build/'e3sm.exe').chmod(0o755)
elif action == 'case.submit':
    sys.exit('A setup-only test must never call case.submit')
'''
    create = code / 'cime/scripts/create_newcase'
    create.write_text(stub)
    create.chmod(0o755)
    subprocess.run(['git', 'init', '-q', str(code)], check=True)
    subprocess.run(['git', '-C', str(code), 'add', '.'], check=True)
    subprocess.run(['git', '-C', str(code), '-c', 'user.name=Test', '-c', 'user.email=test@example.org',
                    'commit', '-qm', 'CIME stub'], check=True)
    path = write_config(tmp_path, cfg)
    cli = Path(__file__).resolve().parents[1] / 'run_ppe.py'
    result = subprocess.run([sys.executable, str(cli), '--config', str(path)], text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    summary = json.loads(result.stdout[result.stdout.index('{'):])
    assert summary['success'] and len(summary['members']['ne32']) == 4
    assert all(record['status'] == 'prepared' for record in summary['submissions'].values())
    if use_prebuilt:
        assert not (tmp_path / 'cases/ne32/test.ne32.control').exists()
        values = read_json(tmp_path / 'cases/ne32/test.ne32.m000/case_scripts/values.json')
        assert values['EXEROOT'] == cfg['resolutions']['ne32']['build_directory']
        assert not (Path(values['EXEROOT']) / 'PPE_BUILD.json').exists()
    else:
        assert (tmp_path / 'cases/ne32/test.ne32.control/build/PPE_BUILD.json').is_file()
    assert (tmp_path / 'cases/ne32/test.ne32.m000/case_scripts/run_script_provenance/ppe_workflow/cases.py').is_file()


def prebuilt_directory(tmp_path):
    build = tmp_path / 'prebuilt with spaces'
    build.mkdir()
    executable = build / 'e3sm.exe'
    executable.write_text('prebuilt executable')
    executable.chmod(0o755)
    return build


@pytest.mark.parametrize('prepare_control', [False, True])
def test_explicit_build_directory_skips_building(tmp_path, fake_cime, prepare_control):
    cfg = control_file(tmp_path, full=True)
    build = prebuilt_directory(tmp_path)
    cfg['resolutions']['ne32']['build_directory'] = './prebuilt with spaces'
    cfg['control']['enabled'] = prepare_control
    cfg['submission']['control'] = prepare_control
    path = write_config(tmp_path, cfg)
    assert run_ppe(path, dry_run=True)['success']
    assert not (tmp_path / 'work').exists()
    result = run_ppe(path)
    assert result['success']
    assert len(result['members']['ne32']) == 4
    assert not any(argv[0] == './case.build' for argv, _ in fake_cime[0])
    exerooots = [argv[1] for argv, _ in fake_cime[0]
                if argv[0] == './xmlchange' and argv[1].startswith('EXEROOT=')]
    assert exerooots == [f'EXEROOT={build}'] * (5 if prepare_control else 4)
    assert not (build / 'PPE_BUILD.json').exists() # preserve the supplied build
    assert (tmp_path / 'cases/ne32/test.ne32.control').exists() == prepare_control
    before = len(fake_cime[0])
    assert run_ppe(path)['success']
    assert len(fake_cime[0]) == before
    (build / 'e3sm.exe').write_text('replaced executable')
    with pytest.raises(ValueError, match='configuration changed'):
        run_ppe(path)


@pytest.mark.parametrize('problem', ['missing', 'not_executable', 'directory'])
def test_invalid_explicit_build_rejected_before_creation(tmp_path, fake_cime, problem):
    cfg = control_file(tmp_path, full=True)
    build = tmp_path / 'prebuilt'
    build.mkdir()
    if problem == 'not_executable':
        (build / 'e3sm.exe').write_text('not executable')
        (build / 'e3sm.exe').chmod(0o644)
    elif problem == 'directory':
        (build / 'e3sm.exe').mkdir()
    cfg['resolutions']['ne32']['build_directory'] = str(build)
    with pytest.raises(ValueError, match='executable e3sm.exe'):
        run_ppe(write_config(tmp_path, cfg))
    assert not (tmp_path / 'work').exists()
    assert not (tmp_path / 'cases').exists()
    assert not fake_cime[0]


def test_explicit_build_conflicts_with_existing_builds(tmp_path):
    cfg = control_file(tmp_path)
    cfg['resolutions']['ne32']['build_directory'] = './prebuilt'
    cfg['control']['existing_builds'] = {'ne32': './another_build'}
    with pytest.raises(ValueError, match='not both'):
        load(write_config(tmp_path, cfg))


def test_explicit_build_reused_across_resolutions(tmp_path, fake_cime):
    cfg = control_file(tmp_path, full=True)
    build = prebuilt_directory(tmp_path)
    cfg['control']['enabled'] = False
    cfg['submission']['control'] = False
    cfg['resolutions']['ne32']['build_directory'] = str(build)
    cfg['resolutions']['ne128'] = {
        'size': 2, 'build_directory': str(build),
        'resources': {'pe_layout': '4x1'}, 'inputs': copy.deepcopy(cfg['resolutions']['ne32']['inputs'])}
    path = write_config(tmp_path, cfg)
    config = load(path)
    write_json(build / 'PPE_BUILD.json', {
        'signature': cases.build_signature(config, 'ne32', fake_cime[2]),
        'executable_digest': file_digest(build / 'e3sm.exe')})
    result = run_ppe(path)
    assert result['success']
    assert len(result['members']['ne32']) == 4 and len(result['members']['ne128']) == 2
    assert not any(argv[0] == './case.build' for argv, _ in fake_cime[0])
    manifest = read_json(build / 'PPE_BUILD.json')
    assert manifest['signature']['grid'] == 'ne32pg2_ne32pg2' # no manifest rewriting
    manifest['signature']['compiler'] = 'incompatible'
    write_json(build / 'PPE_BUILD.json', manifest)
    with pytest.raises(ValueError, match='prebuilt compiler'):
        run_ppe(path)


def test_automatic_existing_build_validation_remains_strict(tmp_path, fake_cime):
    cfg = control_file(tmp_path, full=True)
    build = prebuilt_directory(tmp_path)
    cfg['control']['enabled'] = False
    cfg['control']['existing_builds'] = {'ne32': str(build)}
    with pytest.raises(ValueError, match='no compatible PPE_BUILD.json'):
        run_ppe(write_config(tmp_path, cfg))
