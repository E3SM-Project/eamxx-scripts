"""Load and validate a control file without changing cases or submitting jobs."""
import copy
import math
import os
import re
from dataclasses import dataclass, field, replace, asdict
from pathlib import Path

import yaml
import ppe_parameters as registry

DEFAULT_SIZES = {'ne32': 1024, 'ne128': 256, 'ne256': 128}
TOKEN = re.compile(r'^[A-Za-z0-9_.:@+,-]+$')
NAME = re.compile(r'^[A-Za-z][A-Za-z0-9_.-]*$')


class UniqueLoader(yaml.SafeLoader):
    """Reject duplicate YAML fields instead of silently taking the last value."""


def unique_mapping(loader, node, deep=False):
    loader.flatten_mapping(node)
    result = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if not isinstance(key, str):
            raise ValueError('YAML mapping keys must be strings')
        if key in result:
            raise ValueError(f'Duplicate YAML key: {key}')
        result[key] = loader.construct_object(value_node, deep=deep)
    return result


UniqueLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, unique_mapping)


def mapping(value, label, allowed=None):
    if not isinstance(value, dict):
        raise ValueError(f'{label} must be a mapping')
    if allowed is not None:
        extra = set(value) - set(allowed.split())
        if extra:
            raise ValueError(f'{label}: unknown fields {sorted(extra, key=str)}')
    return value


def integer(value, label, minimum=1):
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f'{label} must be an integer >= {minimum}')
    return value


def boolean(value, label):
    if not isinstance(value, bool):
        raise ValueError(f'{label} must be true or false')
    return value


def text(value, label):
    if not isinstance(value, str) or not value or '\n' in value or '\r' in value:
        raise ValueError(f'{label} must be a nonempty single-line string')
    return value


def token(value, label):
    value = text(value, label)
    if not TOKEN.fullmatch(value):
        raise ValueError(f'{label} contains invalid scheduler characters')
    return value


def walltime(value):
    value = text(value, 'walltime')
    if not re.fullmatch(r'\d+:\d{2}:\d{2}', value):
        raise ValueError('walltime must be HH:MM:SS')
    hours, minutes, seconds = map(int, value.split(':'))
    if minutes >= 60 or seconds >= 60 or hours + minutes + seconds == 0:
        raise ValueError('walltime must be positive with minutes and seconds below 60')
    return value


def expand(value):
    if isinstance(value, str):
        result = os.path.expanduser(os.path.expandvars(value))
        if re.search(r'\$(?:\{[^}]+\}|[A-Za-z_][A-Za-z0-9_]*)', result):
            raise ValueError(f'Unresolved environment variable in {value!r}')
        return result
    if isinstance(value, list):
        return [expand(x) for x in value]
    if isinstance(value, dict):
        return {k: expand(v) for k, v in value.items()}
    return value


def path(value, base):
    result = Path(text(value, 'path'))
    return str((base / result).resolve() if not result.is_absolute() else result.resolve())


def sizes_valid(sizes):
    tiers = sorted(set(sizes))
    for n in tiers:
        integer(n, 'ensemble size')
    for smaller, larger in zip(tiers, tiers[1:]):
        if larger % smaller:
            raise ValueError(f'Nested sizes {smaller} and {larger} are incompatible: '
                             'each larger size must be an integer multiple of the preceding size')
    return tiers


def selected_ids(selection, size, label):
    mapping(selection, label, 'start count list')
    if 'list' in selection:
        if 'start' in selection or 'count' in selection:
            raise ValueError(f'{label}: use list OR start/count')
        ids = selection['list']
        if not isinstance(ids, list) or not ids:
            raise ValueError(f'{label}.list must be a nonempty list')
        ids = [integer(i, label, 0) for i in ids]
    else:
        start = integer(selection.get('start', 0), label + '.start', 0)
        count = integer(selection.get('count', size - start), label + '.count')
        ids = list(range(start, start + count))
    if len(set(ids)) != len(ids) or any(i >= size for i in ids):
        raise ValueError(f'{label}: duplicate IDs or IDs outside 0..{size - 1}')
    return ids


def parameter_definitions(design):
    keys = design.get('parameters', [])
    if not isinstance(keys, list) or any(not isinstance(k, str) for k in keys):
        raise ValueError('design.parameters must be a list of parameter keys')
    if len(set(keys)) != len(keys):
        raise ValueError('design.parameters contains duplicates')
    unknown = set(keys) - set(registry.BY_KEY)
    if unknown:
        raise ValueError(f'Parameters missing range definitions in ppe_parameters.py: {sorted(unknown)}')
    overrides = mapping(design.get('ranges', {}), 'design.ranges')
    if set(overrides) - set(keys):
        raise ValueError('design.ranges may only override selected parameters')
    result = []
    for key in keys:
        definition = registry.BY_KEY[key]
        fields = mapping(overrides.get(key, {}), f'design.ranges.{key}', 'minimum maximum scale')
        definition = replace(definition, **fields)
        for field in ('minimum', 'maximum'):
            value = getattr(definition, field)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError(f'{key}.{field} must be a finite number')
        if definition.minimum >= definition.maximum:
            raise ValueError(f'{key}: minimum must be less than maximum')
        if definition.scale not in ('linear', 'log'):
            raise ValueError(f'{key}: scale must be linear or log')
        if definition.scale == 'log' and definition.minimum <= 0:
            raise ValueError(f'{key}: log scale requires a positive minimum')
        if definition.kind == 'int' and (definition.scale != 'linear' or
                not float(definition.minimum).is_integer() or not float(definition.maximum).is_integer()):
            raise ValueError(f'{key}: integer parameters require integral bounds and linear scale')
        result.append(definition)
    return result


def environment(value, base):
    value = mapping(value, 'machine.environment', 'modules venv exports')
    modules = value.setdefault('modules', [])
    if not isinstance(modules, list):
        raise ValueError('environment.modules must be a list')
    for module in modules:
        text(module, 'module')
    exports = mapping(value.setdefault('exports', {}), 'environment.exports')
    for key, val in exports.items():
        if not isinstance(key, str) or not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]*', key):
            raise ValueError(f'Invalid environment variable name {key!r}')
        if not isinstance(val, (str, int, float, bool)):
            raise ValueError(f'Invalid environment value for {key}')
    if value.get('venv'):
        value['venv'] = path(value['venv'], base)
    return value


def batch_options(value, label):
    mapping(value, label, 'queue walltime bundle mail')
    if 'queue' in value:
        token(value['queue'], label + '.queue')
    if 'walltime' in value:
        walltime(value['walltime'])
    bundle = mapping(value.get('bundle', {}), label + '.bundle', 'members_per_job concurrent_members')
    for key, val in bundle.items():
        integer(val, label + '.bundle.' + key)
    mail = mapping(value.get('mail', {}), label + '.mail', 'address events')
    if mail:
        token(mail.get('address'), 'mail.address')
        events = mail.get('events', ['END', 'FAIL'])
        if not isinstance(events, list) or not events or set(events) - {'BEGIN', 'END', 'FAIL'}:
            raise ValueError('mail.events must select BEGIN, END, FAIL')


@dataclass
class Config:
    data: dict
    parameters: list
    base: Path
    validated_builds: dict = field(default_factory=dict, repr=False)
    executable_digests: dict = field(default_factory=dict, repr=False)

    def resolved(self):
        return {**self.data, 'effective_parameters': [asdict(p) for p in self.parameters]}


def load(config_path):
    source = Path(config_path).resolve()
    try:
        cfg = expand(yaml.load(source.read_text(), Loader=UniqueLoader))
    except yaml.YAMLError as error:
        raise ValueError(f'Invalid YAML in {source}: {error}') from error
    base = source.parent
    mapping(cfg, 'control file', 'schema_version experiment machine paths simulation resolutions '
            'design control members submission execution')
    if type(cfg.get('schema_version')) is not int or cfg['schema_version'] != 1:
        raise ValueError('schema_version must be 1')
    experiment = mapping(cfg.get('experiment'), 'experiment', 'name compset')
    if not NAME.fullmatch(text(experiment.get('name'), 'experiment.name')):
        raise ValueError('experiment.name must start with a letter and use letters, digits, dots, _ or -')
    text(experiment.get('compset'), 'experiment.compset')
    machine = mapping(cfg.get('machine'), 'machine', 'name project compiler profile environment')
    token(machine.get('name'), 'machine.name')
    if machine.get('project'):
        token(machine['project'], 'machine.project')
    profile_path = path(machine['profile'], base) if machine.get('profile') else str(
        Path(__file__).resolve().parents[1] / 'machines' / machine['name'] / 'profile.yaml')
    profile = yaml.safe_load(Path(profile_path).read_text())
    mapping(profile, 'machine profile', 'machine scheduler compiler ranks_per_node threads batch resolutions')
    if profile.get('machine') != machine['name']:
        raise ValueError('Profile machine does not match machine.name')
    if profile.get('scheduler') not in ('slurm', 'pbs'):
        raise ValueError('Profile scheduler must be slurm or pbs')
    token(profile.get('compiler'), 'compiler')
    integer(profile.get('ranks_per_node'), 'ranks_per_node')
    threads = mapping(profile.get('threads', {}), 'profile.threads', 'ATM LND ICE OCN ROF CPL GLC WAV')
    for component, nthreads in threads.items():
        integer(nthreads, 'threads.' + component)
    batch = mapping(profile.get('batch', {}), 'profile.batch', 'constraint gpus_per_node filesystems')
    for key in ('constraint', 'filesystems'):
        if key in batch:
            token(batch[key], 'profile.batch.' + key)
    if 'gpus_per_node' in batch:
        integer(batch['gpus_per_node'], 'gpus_per_node')
    machine['compiler'] = token(machine.get('compiler', profile['compiler']), 'machine.compiler')
    machine['environment'] = environment(machine.get('environment', {}), base)
    cfg['profile'] = profile
    paths = mapping(cfg.get('paths'), 'paths', 'code_root work_root case_root input_data_root')
    if 'work_root' not in paths:
        raise ValueError('paths.work_root is required')
    for key, val in paths.items():
        paths[key] = path(val, base)
    for section, allowed in {
        'design': 'enabled method seed parameters ranges files enforce_lambda_order',
        'control': 'enabled build debug_compile existing_builds',
        'members': 'enabled workers selection exclusions',
        'submission': 'enabled submit control members mode queue walltime bundle per_resolution mail',
        'execution': 'existing_cases',
    }.items():
        cfg[section] = mapping(cfg.get(section, {}), section, allowed)
    for section in ('design', 'control', 'members', 'submission'):
        boolean(cfg[section].setdefault('enabled', False), section + '.enabled')
    if not any(cfg[s]['enabled'] for s in ('design', 'control', 'members', 'submission')):
        raise ValueError('Enable at least one workflow stage')
    design = cfg['design']
    if design.setdefault('method', 'nested_lhs') != 'nested_lhs':
        raise ValueError('Only nested_lhs is supported')
    integer(design.setdefault('seed', 42), 'design.seed', 0)
    boolean(design.setdefault('enforce_lambda_order', False), 'design.enforce_lambda_order')
    parameters = parameter_definitions(design)
    if (design['enabled'] or cfg['members']['enabled']) and not parameters:
        raise ValueError('design.parameters must select at least one registered parameter')
    for section, field in (('design', 'files'), ('control', 'existing_builds')):
        entries = mapping(cfg[section].setdefault(field, {}), section + '.' + field)
        for key, val in entries.items():
            entries[key] = path(val, base)
    control = cfg['control']
    boolean(control.setdefault('build', True), 'control.build')
    boolean(control.setdefault('debug_compile', False), 'control.debug_compile')
    members = cfg['members']
    integer(members.setdefault('workers', 4), 'members.workers')
    exclusions = members.setdefault('exclusions', [])
    if not isinstance(exclusions, list) or any(k not in design.get('parameters', []) for k in exclusions):
        raise ValueError('members.exclusions must select keys from design.parameters')
    if members['enabled'] and set(exclusions) == set(design['parameters']):
        raise ValueError('members.exclusions excludes every selected parameter')
    selections = mapping(members.setdefault('selection', {}), 'members.selection')
    submission = cfg['submission']
    for field, default in (('submit', False), ('control', True), ('members', True)):
        boolean(submission.setdefault(field, default), 'submission.' + field)
    if submission.setdefault('mode', 'bundle') not in ('bundle', 'individual'):
        raise ValueError('submission.mode must be bundle or individual')
    if submission['enabled'] and not (submission['control'] or submission['members']):
        raise ValueError('Enable submission.control and/or submission.members')
    batch_options({k: v for k, v in submission.items() if k in ('queue', 'walltime', 'bundle', 'mail')},
                  'submission')
    overrides = mapping(submission.setdefault('per_resolution', {}), 'submission.per_resolution')
    for key, val in overrides.items():
        batch_options(val, 'submission.per_resolution.' + key)
    if cfg['execution'].setdefault('existing_cases', 'error') not in ('error', 'resume'):
        raise ValueError('execution.existing_cases must be error or resume')
    resolutions = mapping(cfg.get('resolutions'), 'resolutions')
    if not resolutions:
        raise ValueError('Select at least one resolution')
    profile_res = mapping(profile.get('resolutions', {}), 'profile.resolutions')
    for res, settings in resolutions.items():
        if not isinstance(res, str) or not NAME.fullmatch(res):
            raise ValueError('Resolution names must be safe case-name components')
        mapping(settings, 'resolutions.' + res, 'grid size inputs resources walltime atm_ncpl build_directory')
        if 'build_directory' in settings:
            settings['build_directory'] = path(settings['build_directory'], base)
            if res in control['existing_builds']:
                raise ValueError(f'{res}: use build_directory OR control.existing_builds, not both')
        integer(settings.setdefault('size', DEFAULT_SIZES.get(res)), res + '.size')
        settings['grid'] = text(settings.get('grid', f'{res}pg2_{res}pg2'), res + '.grid')
        defaults = mapping(profile_res.get(res, {}), 'profile.resolutions.' + res, 'pe_layout walltime')
        resources = mapping(settings.setdefault('resources', {}), res + '.resources',
                            'pe_layout nodes_per_member threads')
        layout = resources.setdefault('pe_layout', defaults.get('pe_layout'))
        if not isinstance(layout, str) or not re.fullmatch(r'[1-9]\d*x1', layout):
            raise ValueError(f'{res}: supply resources.pe_layout as NRANKSx1')
        ranks = int(layout.split('x')[0])
        nodes = resources.setdefault('nodes_per_member', math.ceil(ranks / profile['ranks_per_node']))
        integer(nodes, res + '.nodes_per_member')
        if ranks > nodes * profile['ranks_per_node']:
            raise ValueError(f'{res}: nodes_per_member cannot hold the PE layout')
        user_threads = mapping(resources.get('threads', {}), res + '.threads', 'ATM LND ICE OCN ROF CPL GLC WAV')
        for component, nthreads in user_threads.items():
            integer(nthreads, component + ' threads')
        resources['threads'] = {**threads, **user_threads}
        settings['walltime'] = walltime(settings.get('walltime', defaults.get('walltime', '06:00:00')))
        if 'atm_ncpl' in settings:
            integer(settings['atm_ncpl'], res + '.atm_ncpl')
        inputs = mapping(settings.setdefault('inputs', {}), res + '.inputs',
                         'initial_conditions spc_remap output_remap land_initial_conditions')
        for key, val in inputs.items():
            if val is not None:
                inputs[key] = path(val, base)
        settings['member_ids'] = selected_ids(selections.get(res, {}), settings['size'], res + '.selection')
    sizes_valid([r['size'] for r in resolutions.values()])
    for entries in (design['files'], control['existing_builds'], selections, overrides):
        if set(entries) - set(resolutions):
            raise ValueError('A per-resolution entry names a resolution not configured in resolutions')
    simulation = mapping(cfg.setdefault('simulation', {}), 'simulation',
                         'vertical_grid start_type start_date stop restart history resubmit '
                         'short_term_archiving atmosphere inputs output xml_changes land_namelist reference')
    simulation.setdefault('start_type', 'initial')
    if simulation['start_type'] not in ('initial', 'continue', 'branch', 'hybrid'):
        raise ValueError('simulation.start_type must be initial, continue, branch or hybrid')
    if 'start_date' in simulation:
        if not isinstance(simulation['start_date'], str) or not re.fullmatch(r'\d{4}-\d{2}-\d{2}', simulation['start_date']):
            raise ValueError('simulation.start_date must be a quoted YYYY-MM-DD string')
    for field, default in (('stop', 13), ('restart', 3), ('history', 1)):
        period = mapping(simulation.setdefault(field, {'option': 'nmonths', 'count': default}),
                         'simulation.' + field, 'option count')
        token(period.get('option'), field + '.option')
        integer(period.get('count'), field + '.count')
    integer(simulation.setdefault('resubmit', 0), 'simulation.resubmit', 0)
    boolean(simulation.setdefault('short_term_archiving', False), 'short_term_archiving')
    for field in ('atmosphere', 'xml_changes', 'land_namelist'):
        values = mapping(simulation.setdefault(field, {}), 'simulation.' + field)
        for key, val in values.items():
            if not isinstance(key, str) or not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_:]*', key):
                raise ValueError(f'Invalid {field} key {key!r}')
            if not isinstance(val, (str, int, float, bool, list)):
                raise ValueError(f'Invalid {field} value for {key}')
    protected = {'EXEROOT', 'RUNDIR', 'BUILD_COMPLETE', 'COMPILER', 'MACH', 'CASE', 'DEBUG', 'EAMXX_VGRID',
                 'NTASKS', 'MAX_TASKS_PER_NODE', 'MAX_MPITASKS_PER_NODE'}
    if protected.intersection(simulation['xml_changes']) or any(
            k.startswith(('NTASKS_', 'NTHRDS_', 'ROOTPE_')) for k in simulation['xml_changes']):
        raise ValueError('Set build/resource fields through their dedicated configuration sections')
    inputs = mapping(simulation.setdefault('inputs', {}), 'simulation.inputs',
                     'vertical_coordinates spa_data sst_data sst_grid sst_year_align sst_year_start sst_year_end')
    for key, val in inputs.items():
        if key.startswith('sst_year_'):
            integer(val, key, 0)
        else:
            inputs[key] = path(val, base)
    output = mapping(simulation.setdefault('output', {}), 'simulation.output', 'yaml_files')
    files = output.setdefault('yaml_files', [])
    if not isinstance(files, list):
        raise ValueError('simulation.output.yaml_files must be a list')
    output['yaml_files'] = [path(f, base) for f in files]
    reference = mapping(simulation.setdefault('reference', {}), 'simulation.reference',
                        'get_refcase directory case date')
    if simulation['start_type'] in ('branch', 'hybrid'):
        for key in ('directory', 'case', 'date'):
            text(reference.get(key), 'reference.' + key)
        reference['directory'] = path(reference['directory'], base)
        boolean(reference.setdefault('get_refcase', False), 'reference.get_refcase')
    needs_cases = control['enabled'] or members['enabled'] or submission['enabled']
    if needs_cases:
        for key in ('code_root', 'case_root'):
            if key not in paths:
                raise ValueError(f'paths.{key} is required for case stages')
        if not machine.get('project'):
            raise ValueError('machine.project is required for case stages')
    if control['enabled'] or members['enabled']:
        text(simulation.get('vertical_grid'), 'simulation.vertical_grid')
        text(simulation['atmosphere'].get('physics::atm_procs_list'), 'physics::atm_procs_list')
        if not output['yaml_files']:
            raise ValueError('Case preparation requires explicit simulation.output.yaml_files')
        for res, settings in resolutions.items():
            for key in ('initial_conditions', 'spc_remap'):
                if not settings['inputs'].get(key):
                    raise ValueError(f'{res}.inputs.{key} is required for case preparation')
    return Config(copy.deepcopy(cfg), parameters, base)
