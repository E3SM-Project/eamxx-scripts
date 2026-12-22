"""Common CIME control/member preparation and executable compatibility."""
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import yaml

from .commands import command, scalar
from .state import digest, file_digest, read_json, write_json
from .machines import install_launcher


def source_identity(config):
    root = config.data['paths']['code_root']
    def git(*args):
        result = subprocess.run(['git', '-C', root, *args], text=True, capture_output=True)
        if result.returncode:
            raise ValueError(f'Cannot inspect E3SM source checkout {root}: {result.stderr.strip()}')
        return result.stdout.strip()
    identity = {'commit': git('rev-parse', 'HEAD'), 'diff': digest(git('diff', 'HEAD', '--')),
                'status': git('status', '--porcelain', '--untracked-files=normal')}
    # Include untracked source content rather than trusting the commit alone.
    identity['untracked'] = {name: file_digest(Path(root) / name)
                             for name in git('ls-files', '--others', '--exclude-standard').splitlines()
                             if (Path(root) / name).is_file()}
    return identity


def build_signature(config, res, source):
    cfg = config.data
    r = cfg['resolutions'][res]
    return {'source': source, 'code_root': cfg['paths']['code_root'],
            'machine': cfg['machine']['name'], 'compiler': cfg['machine']['compiler'],
            'compset': cfg['experiment']['compset'], 'grid': r['grid'],
            'vertical_grid': cfg['simulation'].get('vertical_grid'),
            'resources': r['resources'], 'ranks_per_node': cfg['profile']['ranks_per_node'],
            'debug': cfg['control']['debug_compile'], 'xml_changes': cfg['simulation']['xml_changes'],
            'environment': cfg['machine']['environment']}


def case_path(config, res, member=None):
    name = f"{config.data['experiment']['name']}.{res}." + ('control' if member is None else f'm{member:03d}')
    return Path(config.data['paths']['case_root']) / res / name


def control_build(config, res):
    explicit = config.data['resolutions'][res].get('build_directory')
    if explicit:
        return Path(explicit)
    return Path(config.data['control']['existing_builds'].get(res, str(case_path(config, res) / 'build')))


def external_build(config, res, member=None):
    """An explicit directory takes precedence over building a control."""
    if config.data['resolutions'][res].get('build_directory') or member is not None or not config.data['control']['build']:
        return control_build(config, res)
    return None


def executable_digest(config, filename):
    filename = Path(filename)
    stat = filename.stat()
    key = (str(filename), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
    if key not in config.executable_digests:
        config.executable_digests[key] = file_digest(filename)
    return config.executable_digests[key]


def output_payloads(config, res):
    payloads = []
    remap = config.data['resolutions'][res]['inputs'].get('output_remap')
    for filename in config.data['simulation']['output']['yaml_files']:
        try:
            payload = yaml.safe_load(Path(filename).read_text())
        except yaml.YAMLError as error:
            raise ValueError(f'Invalid output YAML {filename}: {error}') from error
        if not isinstance(payload, dict):
            raise ValueError(f'Output YAML must be a mapping: {filename}')
        if remap:
            # A stream can explicitly set horiz_remap_file: null to stay native.
            if 'horiz_remap_file' not in payload:
                payload['horiz_remap_file'] = remap
        if payload.get('horiz_remap_file') is None:
            payload.pop('horiz_remap_file', None)
        elif payload.get('horiz_remap_file'):
            path = Path(payload['horiz_remap_file'])
            if not path.is_absolute():
                path = (Path(filename).parent / path).resolve()
                payload['horiz_remap_file'] = str(path)
            if not path.is_file():
                raise ValueError(f'Missing output stream remap: {path}')
        payloads.append(payload)
    return payloads


def preparation_signature(config, res, source, changes, executable):
    cfg = config.data
    signature = {'build': build_signature(config, res, source), 'simulation': cfg['simulation'],
            'resolution': {k: v for k, v in cfg['resolutions'][res].items() if k != 'member_ids'},
            'output_payloads': output_payloads(config, res), 'changes': changes,
            'executable': str(executable) if executable else None,
            'environment': cfg['machine']['environment'], 'project': cfg['machine']['project'],
            'input_data_root': cfg['paths'].get('input_data_root')}
    if cfg['resolutions'][res].get('build_directory'):
        signature['prebuilt_executable_digest'] = executable_digest(config, Path(executable) / 'e3sm.exe')
    return signature


def validate_executable(config, res, source, executable):
    executable = Path(executable)
    if not (executable / 'e3sm.exe').is_file() or not os.access(executable / 'e3sm.exe', os.X_OK):
        raise ValueError(f'{executable} must contain an executable e3sm.exe')
    manifest = executable / 'PPE_BUILD.json'
    expected = build_signature(config, res, source)
    explicit = config.data['resolutions'][res].get('build_directory')
    if explicit and executable.resolve() == Path(explicit):
        # Explicit selection asserts compatibility, so ordinary CIME builds need
        # no PPE provenance. Check any available platform metadata and checksum,
        # while allowing reuse across runtime grids and PE layouts.
        if manifest.exists():
            data = read_json(manifest)
            actual = data.get('signature', {})
            for key in ('machine', 'compiler', 'vertical_grid', 'debug'):
                if key in actual and actual[key] != expected[key]:
                    raise ValueError(f'{executable}: prebuilt {key}={actual[key]!r}, expected {expected[key]!r}')
            if data.get('executable_digest') and data['executable_digest'] != executable_digest(config, executable / 'e3sm.exe'):
                raise ValueError(f'{executable}: executable changed since build provenance was recorded')
        executable_digest(config, executable / 'e3sm.exe')
        return
    exe_stat = (executable / 'e3sm.exe').stat()
    manifest_stat = manifest.stat() if manifest.exists() else None
    cache_key = (str(executable), digest(expected), exe_stat.st_size, exe_stat.st_mtime_ns,
                 (manifest_stat.st_size, manifest_stat.st_mtime_ns) if manifest_stat else None)
    if config.validated_builds.get(cache_key):
        return
    if manifest.exists():
        data = read_json(manifest)
        if data.get('signature') != expected:
            raise ValueError(f'{executable}: incompatible build manifest for {res}')
        if data.get('executable_digest') != file_digest(executable / 'e3sm.exe'):
            raise ValueError(f'{executable}: executable changed since build provenance was recorded')
        config.validated_builds[cache_key] = True
        return
    # An external CIME build can be imported only with verifiable source provenance.
    scripts = executable.parent / 'case_scripts'
    provenance = scripts / 'PPE_SOURCE.json'
    if not provenance.is_file() or read_json(provenance) != source:
        raise ValueError(f'{executable}: no compatible PPE_BUILD.json or verifiable '
                         'case_scripts/PPE_SOURCE.json; build a control with this workflow')
    checks = {'SRCROOT': expected['code_root'], 'MACH': expected['machine'], 'COMPSET': expected['compset'],
              'COMPILER': expected['compiler'], 'GRID': expected['grid'],
              'EAMXX_VGRID': expected['vertical_grid'], 'DEBUG': scalar(expected['debug'])}
    for key, value in checks.items():
        actual = command(config, ['./xmlquery', key, '--value'], cwd=scripts)
        if actual != str(value):
            raise ValueError(f'{executable}: {key}={actual!r}, expected {value!r}')
    # Without a manifest arbitrary build-affecting XML cannot be verified reliably.
    if expected['xml_changes']:
        raise ValueError('External builds with xml_changes require a PPE_BUILD.json manifest')
    for key, value in {'NTASKS_ATM': int(expected['resources']['pe_layout'].split('x')[0]),
                       **{'NTHRDS_' + key: val for key, val in expected['resources']['threads'].items()}}.items():
        if command(config, ['./xmlquery', key, '--value'], cwd=scripts) != str(value):
            raise ValueError(f'{executable}: incompatible {key}')
    config.validated_builds[cache_key] = True


def check_existing(config, root, signature, *, submission_only=False):
    manifest = root / 'case_scripts' / 'PPE_CASE.json'
    if not root.exists():
        if submission_only:
            raise ValueError(f'Missing prepared case: {root}')
        return False
    if not manifest.is_file():
        raise ValueError(f'{root}: existing case has no workflow manifest; choose a new case_root')
    record = read_json(manifest)
    if record.get('signature') != signature:
        raise ValueError(f'{root}: preparation configuration changed; choose a new case_root')
    if not submission_only and config.data['execution']['existing_cases'] != 'resume':
        raise FileExistsError(f'{root}: set execution.existing_cases: resume to reuse this case')
    if record.get('status') == 'complete':
        scripts = root / 'case_scripts'
        if not (scripts / 'case.submit').is_file():
            raise ValueError(f'{root}: completed case is missing case.submit')
        return True
    if submission_only:
        raise ValueError(f'{root}: case preparation is incomplete')
    if record.get('submission'):
        raise ValueError(f'{root}: cannot change a previously submitted case')
    return False


def prepare(config, res, source, *, member=None, changes=None):
    cfg = config.data
    changes = changes or {}
    root = case_path(config, res, member)
    scripts = root / 'case_scripts'
    r = cfg['resolutions'][res]
    sim = cfg['simulation']
    external = external_build(config, res, member)
    signature = preparation_signature(config, res, source, changes, external)
    if check_existing(config, root, signature):
        validate_executable(config, res, source, external or root / 'build')
        return {'case': str(root), 'status': 'complete', 'reused': True}
    if external:
        validate_executable(config, res, source, external)
    log = Path(cfg['paths']['work_root']) / res / 'preparation_logs' / f'{root.name}.log'
    log.parent.mkdir(parents=True, exist_ok=True)
    def run(*args):
        return command(config, args, cwd=scripts, log=log)
    def xml(key, value):
        run('./xmlchange', f'{key}={scalar(value)}')
    if not scripts.exists():
        argv = [Path(cfg['paths']['code_root']) / 'cime/scripts/create_newcase',
                '--case', root.name, '--output-root', root, '--script-root', scripts,
                '--compset', cfg['experiment']['compset'], '--res', r['grid'],
                '--machine', cfg['machine']['name'], '--compiler', cfg['machine']['compiler'],
                '--project', cfg['machine']['project'], '--pecount', r['resources']['pe_layout'],
                '--walltime', r['walltime'], '--handle-preexisting-dirs', 'u']
        root.parent.mkdir(parents=True, exist_ok=True)
        command(config, argv, cwd=root.parent, log=log)
    manifest = scripts / 'PPE_CASE.json'
    write_json(manifest, {'status': 'preparing', 'signature': signature})
    write_json(scripts / 'PPE_SOURCE.json', source)
    xml('EXEROOT', external or root / 'build')
    xml('RUNDIR', root / 'run')
    if 'input_data_root' in cfg['paths']:
        xml('DIN_LOC_ROOT', cfg['paths']['input_data_root'])
    xml('DOUT_S', sim['short_term_archiving'])
    xml('DOUT_S_ROOT', root / 'archive')
    xml('EAMXX_VGRID', sim['vertical_grid'])
    xml('DEBUG', cfg['control']['debug_compile'])
    xml('MAX_MPITASKS_PER_NODE', cfg['profile']['ranks_per_node'])
    xml('NTHRDS', 1)
    for component, threads in r['resources']['threads'].items():
        xml('NTHRDS_' + component, threads)
    xml('PIO_NETCDF_FORMAT', '64bit_data')
    for key, value in sim['xml_changes'].items():
        xml(key, value)
    run('./case.setup', '--reset')
    actual_ranks = int(run('./xmlquery', 'NTASKS_ATM', '--value'))
    per_node = int(run('./xmlquery', 'MAX_MPITASKS_PER_NODE', '--value'))
    actual_nodes = math.ceil(actual_ranks / per_node)
    if actual_nodes != r['resources']['nodes_per_member']:
        raise ValueError(f'{res}: CIME layout requires {actual_nodes} nodes, but '
                         f"nodes_per_member={r['resources']['nodes_per_member']}")
    if external:
        xml('BUILD_COMPLETE', True)
    else:
        run('./case.build')
        build = root / 'build'
        if not os.access(build / 'e3sm.exe', os.X_OK):
            raise ValueError(f'{build}: case.build did not produce executable e3sm.exe')
        write_json(build / 'PPE_BUILD.json', {'signature': build_signature(config, res, source),
                   'executable_digest': file_digest(build / 'e3sm.exe')})
    if sim.get('start_date'):
        xml('RUN_STARTDATE', sim['start_date'])
    start_type = sim['start_type']
    xml('RUN_TYPE', 'startup' if start_type in ('initial', 'continue') else start_type)
    xml('CONTINUE_RUN', start_type == 'continue')
    if start_type in ('branch', 'hybrid'):
        ref = sim['reference']
        for key, value in {'GET_REFCASE': ref['get_refcase'], 'RUN_REFDIR': ref['directory'],
                           'RUN_REFCASE': ref['case'], 'RUN_REFDATE': ref['date']}.items():
            xml(key, value)
    for field, prefix in (('stop', 'STOP'), ('restart', 'REST'), ('history', 'HIST')):
        xml(prefix + '_OPTION', sim[field]['option'])
        xml(prefix + '_N', sim[field]['count'])
    xml('RESUBMIT', sim['resubmit'])
    xml('BUDGETS', True)
    if 'atm_ncpl' in r:
        xml('ATM_NCPL', r['atm_ncpl'])
    atmosphere = sim['atmosphere']
    run('./atmchange', 'physics::atm_procs_list=' + scalar(atmosphere['physics::atm_procs_list']))
    for key, value in atmosphere.items():
        if key != 'physics::atm_procs_list':
            run('./atmchange', f'{key}={scalar(value)}')
    atm_inputs = {'initial_conditions::filename': r['inputs']['initial_conditions'],
                  'spc_remap_file': r['inputs']['spc_remap']}
    for key, namelist in (('vertical_coordinates', 'vertical_coordinate_filename'), ('spa_data', 'spa_data_file')):
        if key in sim['inputs']:
            atm_inputs[namelist] = sim['inputs'][key]
    for key, value in atm_inputs.items():
        run('./atmchange', f'{key}={value}')
    for key, xmlkey in (('sst_data', 'SSTICE_DATA_FILENAME'), ('sst_grid', 'SSTICE_GRID_FILENAME'),
                        ('sst_year_align', 'SSTICE_YEAR_ALIGN'), ('sst_year_start', 'SSTICE_YEAR_START'),
                        ('sst_year_end', 'SSTICE_YEAR_END')):
        if key in sim['inputs']:
            xml(xmlkey, sim['inputs'][key])
    land = dict(sim['land_namelist'])
    if r['inputs'].get('land_initial_conditions'):
        land['finidat'] = r['inputs']['land_initial_conditions']
    if land:
        def fortran(value):
            if isinstance(value, list):
                return ','.join(fortran(v) for v in value)
            if isinstance(value, bool):
                return '.true.' if value else '.false.'
            if isinstance(value, str):
                return "'" + value.replace("'", "''") + "'"
            return str(value)
        (scripts / 'user_nl_elm').write_text(''.join(f' {key}={fortran(val)}\n' for key, val in land.items()))
    outputs = []
    for index, payload in enumerate(output_payloads(config, res)):
        filename = f'ppe_output_{index}.yaml'
        (scripts / filename).write_text(yaml.safe_dump(payload, sort_keys=False))
        outputs.append('./' + filename)
    run('./atmchange', 'output_yaml_files=' + ','.join(outputs))
    if changes:
        run('./atmchange', *(f'{key}={scalar(val)}' for key, val in changes.items()))
    (scripts / 'PPE_PARAMETERS.txt').write_text(''.join(f'{key}={scalar(val)}\n' for key, val in changes.items()))
    run('./preview_namelists')
    run('./atmquery', 'physics::atm_procs_list', *changes)
    launchers = install_launcher(config, scripts) if cfg['submission']['mode'] == 'bundle' else []
    write_json(scripts / 'PPE_CONFIG.json', config.resolved())
    provenance = scripts / 'run_script_provenance'
    provenance.mkdir(exist_ok=True)
    for filename in ('run_ppe.py', 'ppe_parameters.py'):
        shutil.copyfile(Path(__file__).resolve().parents[1] / filename, provenance / filename)
    shutil.copytree(Path(__file__).resolve().parent, provenance / 'ppe_workflow',
                    dirs_exist_ok=True, ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
    write_json(manifest, {'status': 'complete', 'signature': signature, 'nodes': actual_nodes,
                         'log': str(log), 'executable': str(external or root / 'build'), 'launchers': launchers})
    return {'case': str(root), 'status': 'complete', 'reused': False}
