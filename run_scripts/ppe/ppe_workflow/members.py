"""Bounded parallel creation with a result for every requested member."""
from concurrent.futures import ThreadPoolExecutor, as_completed

from .cases import prepare


def member_changes(config, design, member):
    return {key: value for key, value in zip(design['parameters'], design['samples'][member])
            if key not in config.data['members']['exclusions']}


def prepare_members(config, res, source, design):
    ids = config.data['resolutions'][res]['member_ids']
    results = {}
    with ThreadPoolExecutor(max_workers=config.data['members']['workers']) as pool:
        futures = {pool.submit(prepare, config, res, source, member=member,
                               changes=member_changes(config, design, member)): member for member in ids}
        for future in as_completed(futures):
            member = futures[future]
            try:
                results[f'm{member:03d}'] = future.result()
            except Exception as error:
                results[f'm{member:03d}'] = {'status': 'failed', 'error': str(error)}
    return dict(sorted(results.items()))
