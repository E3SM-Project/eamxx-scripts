"""Execute the selected stages, stopping after setup or scheduler acceptance."""
import fcntl
from pathlib import Path

from . import cases, design, members, submission
from .config import load
from .state import read_json, write_json


def required_files(config):
    cfg = config.data
    if cfg['control']['enabled'] or cfg['members']['enabled']:
        create = Path(cfg['paths']['code_root']) / 'cime/scripts/create_newcase'
        if not create.is_file():
            raise ValueError(f'Missing CIME create_newcase: {create}')
        for filename in cfg['simulation']['output']['yaml_files']:
            if not Path(filename).is_file():
                raise ValueError(f'Missing output YAML: {filename}')
        inputs = [v for k, v in cfg['simulation']['inputs'].items() if not k.startswith('sst_year_')]
        inputs += [v for r in cfg['resolutions'].values() for v in r['inputs'].values() if v]
        for filename in inputs:
            if not Path(filename).is_file():
                raise ValueError(f'Missing simulation input: {filename}')
        reference = cfg['simulation']['reference']
        if reference.get('directory') and not Path(reference['directory']).is_dir():
            raise ValueError('Missing reference run directory')


def case_requests(config, res, designs):
    cfg = config.data
    control_requested = cfg['control']['enabled'] or (
        cfg['submission']['enabled'] and cfg['submission']['control'])
    if control_requested:
        yield None, {}, cfg['control']['enabled']
    members_requested = cfg['members']['enabled'] or (
        cfg['submission']['enabled'] and cfg['submission']['members'])
    if members_requested:
        for member in cfg['resolutions'][res]['member_ids']:
            yield member, members.member_changes(config, designs[res], member), cfg['members']['enabled']


def preflight(config, designs, source):
    cfg = config.data
    for res in cfg['resolutions']:
        explicit = cfg['resolutions'][res].get('build_directory')
        if cfg['control']['enabled'] and (explicit or not cfg['control']['build']):
            cases.validate_executable(config, res, source, cases.control_build(config, res))
        if cfg['members']['enabled'] and (explicit or not (cfg['control']['enabled'] and cfg['control']['build'])):
            cases.validate_executable(config, res, source, cases.control_build(config, res))
        for member, changes, prepare in case_requests(config, res, designs):
            external = cases.external_build(config, res, member)
            if explicit:
                cases.validate_executable(config, res, source, external)
            signature = cases.preparation_signature(config, res, source, changes, external)
            root = cases.case_path(config, res, member)
            complete = cases.check_existing(config, root, signature, submission_only=not prepare)
            if complete:
                cases.validate_executable(config, res, source, external or root / 'build')
            if cfg['submission']['enabled'] and cfg['submission']['mode'] == 'bundle' and member is not None and complete:
                record = read_json(root / 'case_scripts/PPE_CASE.json')
                if not record.get('launchers') or not all(Path(p).is_file() for p in record['launchers']):
                    raise ValueError(f'{root}: case was prepared without bundle launcher isolation; '
                                     'prepare a new case_root with submission.mode: bundle')


def run_ppe(config_path, *, dry_run=False):
    config = load(config_path)
    cfg = config.data
    required_files(config)
    designs, metadata = ({}, {})
    if cfg['design']['enabled']:
        designs, metadata = design.generate(config)
        design.check_outputs(config, designs, metadata)
    elif cfg['members']['enabled'] or (cfg['submission']['enabled'] and cfg['submission']['members']):
        designs = design.load_designs(config)
    needs_cases = any(cfg[s]['enabled'] for s in ('control', 'members', 'submission'))
    source = cases.source_identity(config) if needs_cases else None
    if needs_cases:
        preflight(config, designs, source)
    result = {'success': True, 'dry_run': dry_run, 'designs': {}, 'controls': {}, 'members': {}, 'submissions': {}}
    if dry_run:
        result['configuration'] = config.resolved()
        result['designs'] = {res: {'rows': len(payload['samples']), 'parameters': payload['parameters']}
                             for res, payload in designs.items()}
        result['planned_submissions'] = {res: [{'key': p['key'], 'script': str(p['path']),
                                               'members': p['members']} for p in submission.plans(config, res)]
                                         for res in cfg['resolutions']} if cfg['submission']['enabled'] else {}
        return result
    work = Path(cfg['paths']['work_root'])
    work.mkdir(parents=True, exist_ok=True)
    # One runner per work root; member parallelism is managed inside this lock.
    with (work / '.ppe.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError(f'Another PPE runner is using {work}') from error
        # Recheck under the lock to close races with a preceding run.
        if needs_cases:
            preflight(config, designs, source)
        if cfg['design']['enabled']:
            design.check_outputs(config, designs, metadata)
        write_json(work / 'resolved_config.json', config.resolved())
        if cfg['design']['enabled']:
            print('Generating nested designs', flush=True)
            result['designs'] = design.save_designs(config, designs, metadata)
        for res in cfg['resolutions']:
            ready = True
            if cfg['control']['enabled']:
                print(f'{res}: preparing control', flush=True)
                try:
                    result['controls'][res] = cases.prepare(config, res, source)
                except Exception as error:
                    result['controls'][res] = {'status': 'failed', 'error': str(error)}
                    result['success'] = ready = False
            if cfg['members']['enabled'] and ready:
                count = len(cfg['resolutions'][res]['member_ids'])
                print(f'{res}: preparing {count} members ({cfg["members"]["workers"]} workers)', flush=True)
                result['members'][res] = members.prepare_members(config, res, source, designs[res])
                if any(r['status'] == 'failed' for r in result['members'][res].values()):
                    result['success'] = ready = False
            if cfg['submission']['enabled'] and ready:
                print(f'{res}: preparing submission scripts (submit={cfg["submission"]["submit"]})', flush=True)
                for plan in submission.plans(config, res):
                    try:
                        result['submissions'][plan['key']] = submission.execute(config, plan)
                    except Exception as error:
                        result['submissions'][plan['key']] = {'status': 'failed', 'error': str(error)}
                        result['success'] = False
            write_json(work / 'last_run.json', result)
    return result
