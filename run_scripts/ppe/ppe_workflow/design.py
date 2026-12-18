"""Strict nested rank sampling and named JSON validation."""
import math
from pathlib import Path

import numpy as np

from .config import sizes_valid
from .state import digest, read_json, write_json


def nested_ranks(sizes, dimensions, seed):
    tiers = sizes_valid(sizes)
    full = tiers[-1]
    rng = np.random.default_rng(seed)
    ranks = np.empty((full, dimensions), dtype=np.int64)
    for column in range(dimensions):
        used = set()
        previous = 0
        for size in tiers:
            width = full // size
            occupied = {rank // width for rank in used}
            missing = [block for block in range(size) if block not in occupied]
            rng.shuffle(missing)
            for row, block in enumerate(missing, previous):
                rank = int(rng.integers(block * width, (block + 1) * width))
                ranks[row, column] = rank
                used.add(rank)
            previous = size
    for size in tiers:
        for column in range(dimensions):
            if len(np.unique(ranks[:size, column] // (full // size))) != size:
                raise RuntimeError(f'Nested rank validation failed at size {size}')
    return ranks


def generate(config):
    cfg = config.data
    sizes = [r['size'] for r in cfg['resolutions'].values()]
    ranks = nested_ranks(sizes, len(config.parameters), cfg['design']['seed'])
    rng = np.random.default_rng(cfg['design']['seed'] + 12345)
    unit = (ranks + rng.random(ranks.shape)) / len(ranks)
    rows = []
    keys = [p.key for p in config.parameters]
    swap = cfg['design']['enforce_lambda_order'] and all(
        key in keys for key in ('shoc::lambda_low', 'shoc::lambda_high'))
    if swap:
        low, high = keys.index('shoc::lambda_low'), keys.index('shoc::lambda_high')
        if config.parameters[low].minimum != config.parameters[high].minimum or \
                config.parameters[low].maximum != config.parameters[high].maximum:
            raise ValueError('Lambda ordering by swapping requires identical lambda ranges')
    for row in unit:
        values = []
        for u, parameter in zip(row, config.parameters):
            lo, hi = parameter.minimum, parameter.maximum
            if parameter.kind == 'int':
                value = int(lo) + min(int(u * (int(hi) - int(lo) + 1)), int(hi) - int(lo))
            elif parameter.scale == 'log':
                value = 10 ** (math.log10(lo) + float(u) * (math.log10(hi) - math.log10(lo)))
            else:
                value = lo + float(u) * (hi - lo)
            values.append(value)
        if swap and values[low] > values[high]:
            values[low], values[high] = values[high], values[low]
        rows.append(values)
    designs = {res: {'parameters': keys, 'samples': rows[:settings['size']]}
               for res, settings in cfg['resolutions'].items()}
    metadata = {
        'method': 'nested_lhs', 'seed': cfg['design']['seed'],
        'sizes': {res: r['size'] for res, r in cfg['resolutions'].items()},
        'parameters': config.resolved()['effective_parameters'],
        'rank_lhs_validated': True, 'lambda_order_swapping': bool(swap),
        'note': 'Lambda swapping may change marginal stratification. Integer values use discrete levels.',
        'digests': {res: digest(design) for res, design in designs.items()},
    }
    return designs, metadata


def validate_payload(payload, config, res):
    if not isinstance(payload, dict) or set(payload) != {'parameters', 'samples'}:
        raise ValueError('Design must be a named JSON object with parameters and samples. '
                         'Use legacy/master for unnamed files, or regenerate the design.')
    keys = [p.key for p in config.parameters]
    if payload['parameters'] != keys:
        raise ValueError(f'{res}: design parameter names/order must match design.parameters')
    rows = payload['samples']
    size = config.data['resolutions'][res]['size']
    if not isinstance(rows, list) or len(rows) != size:
        raise ValueError(f'{res}: expected exactly {size} design rows')
    for index, row in enumerate(rows):
        if not isinstance(row, list) or len(row) != len(keys):
            raise ValueError(f'{res} row {index}: expected {len(keys)} values')
        for p, value in zip(config.parameters, row):
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError(f'{res} row {index} {p.key}: expected a finite number')
            if not p.minimum <= value <= p.maximum:
                raise ValueError(f'{res} row {index} {p.key}: outside [{p.minimum}, {p.maximum}]')
            if p.kind == 'int' and not float(value).is_integer():
                raise ValueError(f'{res} row {index} {p.key}: expected an integer')
    return payload


def load_designs(config):
    cfg = config.data
    designs = {}
    for res in cfg['resolutions']:
        source = cfg['design']['files'].get(res, str(Path(cfg['paths']['work_root']) / 'designs' / f'{res}.json'))
        designs[res] = validate_payload(read_json(source), config, res)
    ordered = sorted(designs, key=lambda res: len(designs[res]['samples']))
    for small, large in zip(ordered, ordered[1:]):
        if designs[small]['samples'] != designs[large]['samples'][:len(designs[small]['samples'])]:
            raise ValueError(f'Imported designs {small}/{large} do not share nested rows')
    return designs


def check_outputs(config, designs, metadata):
    root = Path(config.data['paths']['work_root']) / 'designs'
    # Check the whole output set before writing any file.
    for res, payload in designs.items():
        target = root / f'{res}.json'
        if target.exists():
            if config.data['execution']['existing_cases'] != 'resume' or read_json(target) != payload:
                raise FileExistsError(f'{target}: existing design differs or resume is disabled')
    target = root / 'metadata.json'
    if target.exists() and (config.data['execution']['existing_cases'] != 'resume' or read_json(target) != metadata):
        raise FileExistsError(f'{target}: existing metadata differs or resume is disabled')


def save_designs(config, designs, metadata):
    check_outputs(config, designs, metadata)
    root = Path(config.data['paths']['work_root']) / 'designs'
    for res, payload in designs.items():
        write_json(root / f'{res}.json', payload)
    write_json(root / 'metadata.json', metadata)
    return {res: str(root / f'{res}.json') for res in designs}
