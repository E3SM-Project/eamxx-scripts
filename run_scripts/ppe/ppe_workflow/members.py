"""Bounded parallel creation with a result for every requested member."""
from concurrent.futures import ThreadPoolExecutor, as_completed

from .cases import prepare


def member_changes(config, design, member):
    return {key: value for key, value in zip(design['parameters'], design['samples'][member])
            if key not in config.data['members']['exclusions']}


def prepare_members(config, res, source, design):
    ids = config.data['resolutions'][res]['member_ids']
    results = {}
    failed = 0
    with ThreadPoolExecutor(max_workers=config.data['members']['workers']) as pool:
        futures = {pool.submit(prepare, config, res, source, member=member,
                               changes=member_changes(config, design, member)): member for member in ids}
        for future in as_completed(futures):
            member = futures[future]
            try:
                results[f'm{member:03d}'] = future.result()
            except Exception as error:
                results[f'm{member:03d}'] = {'status': 'failed', 'error': str(error)}
            result = results[f'm{member:03d}']
            failed += result['status'] == 'failed'
            finished = len(results)
            status = 'failed' if result['status'] == 'failed' else ('reused' if result.get('reused') else 'prepared')
            print(f'{res}: finished {finished}/{len(ids)} members '
                  f'({finished - failed} succeeded, {failed} failed); m{member:03d} {status}', flush=True)
    return dict(sorted(results.items()))
