"""Generate allocation scripts and optionally submit them once."""
import re
import shlex
from pathlib import Path

from .cases import case_path
from .commands import command, environment_lines
from .machines import directives
from .state import digest, read_json, write_json


def options_for(config, res):
    submission = config.data['submission']
    result = {key: submission[key] for key in ('queue', 'walltime', 'bundle', 'mail') if key in submission}
    override = submission['per_resolution'].get(res, {})
    for key, val in override.items():
        result[key] = {**result.get(key, {}), **val} if isinstance(val, dict) else val
    result.setdefault('walltime', config.data['resolutions'][res]['walltime'])
    result.setdefault('bundle', {})
    return result


def individual_args(config, res):
    options = options_for(config, res)
    if config.data['profile']['scheduler'] == 'slurm':
        args = ['-t', options['walltime']]
        if options.get('queue'):
            args += ['--qos=' + options['queue']]
        if options.get('mail'):
            args += ['--mail-user=' + options['mail']['address'], '--mail-type=' + ','.join(
                options['mail'].get('events', ['END', 'FAIL']))]
    else:
        args = ['-l', 'walltime=' + options['walltime']]
        if options.get('queue'):
            args += ['-q', options['queue']]
        if options.get('mail'):
            args += ['-M', options['mail']['address'], '-m', ''.join(
                {'BEGIN': 'b', 'END': 'e', 'FAIL': 'a'}[event]
                for event in options['mail'].get('events', ['END', 'FAIL']))]
    return ['./case.submit', '-a=' + shlex.join(args)]


def bundle_text(config, res, ids, index):
    cfg = config.data
    r = cfg['resolutions'][res]
    options = options_for(config, res)
    per = r['resources']['nodes_per_member']
    concurrent = min(len(ids), options['bundle'].get('concurrent_members', len(ids)))
    nodes = per * concurrent
    name = f'ppe_{res}_{index}'
    work = Path(cfg['paths']['work_root']) / res
    q = shlex.quote
    lines = ['#!/bin/bash', *directives(config, name, nodes, options), 'set -eu',
             'cd ' + q(str(work)), *environment_lines(cfg['machine']['environment']),
             f'NODES_PER_MEMBER={per}', f'NSLOTS={concurrent}',
             'TASK_IDS=(' + ' '.join(f'm{i:03d}' for i in ids) + ')',
             'CASE_DIRS=(', *('  ' + q(str(case_path(config, res, i) / 'case_scripts')) for i in ids), ')',
             'LOG_ROOT=' + q(str(work / 'bundle_logs' / f'bundle_{index}')),
             'LOG_DIR="$LOG_ROOT/${SLURM_JOB_ID:-${PBS_JOBID:-manual}}"',
             'mkdir -p "$LOG_DIR"']
    if cfg['profile']['scheduler'] == 'slurm':
        lines += ['mapfile -t ALL_NODES < <(scontrol show hostnames "$SLURM_JOB_NODELIST")']
    else:
        lines += ['mapfile -t ALL_NODES < <(awk \'!seen[$0]++\' "$PBS_NODEFILE")']
    lines += ['if (( ${#ALL_NODES[@]} < NSLOTS * NODES_PER_MEMBER )); then',
              '  echo "Insufficient nodes for requested slots" >&2; exit 1', 'fi',
              'for (( s=0; s<NSLOTS; s++ )); do',
              '  printf "%s\\n" "${ALL_NODES[@]:s*NODES_PER_MEMBER:NODES_PER_MEMBER}" > "$LOG_DIR/nodes.$s"',
              'done', 'run_slot() {', '  local s=$1 i rc',
              '  export PPE_HOSTFILE="$LOG_DIR/nodes.$s"',
              '  export PPE_NODELIST=$(paste -sd, "$PPE_HOSTFILE")',
              '  export PPE_NODES=$NODES_PER_MEMBER',
              '  export PBS_NODEFILE="$PPE_HOSTFILE"',
              '  : > "$LOG_DIR/status.$s"',
              '  for (( i=s; i<${#TASK_IDS[@]}; i+=NSLOTS )); do',
              '    if ( cd "${CASE_DIRS[i]}" && ./case.submit --no-batch ) > "$LOG_DIR/${TASK_IDS[i]}.out" 2>&1; then',
              '      rc=0', '    else', '      rc=$?', '    fi',
              '    printf "%s %s\\n" "${TASK_IDS[i]}" "$rc" >> "$LOG_DIR/status.$s"',
              '  done', '}', 'PIDS=()', 'for (( s=0; s<NSLOTS; s++ )); do',
              '  run_slot "$s" &', '  PIDS+=("$!")', 'done', 'FAILED=0',
              'for pid in "${PIDS[@]}"; do', '  wait "$pid" || FAILED=1', 'done',
              'cat "$LOG_DIR"/status.* > "$LOG_DIR/status.txt"',
              'NDONE=$(wc -l < "$LOG_DIR/status.txt")',
              'NFAIL=$(awk \'$2 != 0 {n++} END {print n+0}\' "$LOG_DIR/status.txt")',
              'echo "$NDONE of ${#TASK_IDS[@]} members finished; $NFAIL failed. Logs: $LOG_DIR"',
              '(( FAILED == 0 && NDONE == ${#TASK_IDS[@]} && NFAIL == 0 ))']
    return '\n'.join(lines) + '\n'


def parse_job_id(config, output):
    if config.data['profile']['scheduler'] == 'slurm':
        match = re.search(r'(?:Submitted batch job\s+|^)(\d+)(?:;[^\s]+)?(?:\s|$)', output)
    else:
        match = re.search(r'(?:^|\n)(\d+(?:\.[A-Za-z0-9_.-]+)?)(?:\s|$)', output)
        if not match:
            match = re.search(r'Submitted (?:job|batch job)\s+(\d+(?:\.[A-Za-z0-9_.-]+)?)', output)
    if not match:
        raise ValueError(f'Scheduler accepted command but job ID could not be parsed: {output}')
    return match.group(1)


def plans(config, res):
    cfg = config.data
    root = Path(cfg['paths']['work_root']) / res / 'qsubmit'
    result = []
    if cfg['submission']['control']:
        scripts = case_path(config, res) / 'case_scripts'
        args = individual_args(config, res)
        script = '\n'.join(['#!/bin/bash', *environment_lines(cfg['machine']['environment']),
                            'cd ' + shlex.quote(str(scripts)), 'exec ' + shlex.join(args)]) + '\n'
        result.append({'key': f'{res}.control', 'resolution': res, 'path': root / 'submit_control.sh',
                       'text': script, 'cwd': scripts, 'command': args, 'members': [None]})
    if cfg['submission']['members']:
        ids = cfg['resolutions'][res]['member_ids']
        if cfg['submission']['mode'] == 'individual':
            for i in ids:
                scripts = case_path(config, res, i) / 'case_scripts'
                args = individual_args(config, res)
                script = '\n'.join(['#!/bin/bash', *environment_lines(cfg['machine']['environment']),
                                    'cd ' + shlex.quote(str(scripts)), 'exec ' + shlex.join(args)]) + '\n'
                result.append({'key': f'{res}.m{i:03d}', 'resolution': res, 'path': root / f'submit_m{i:03d}.sh',
                               'text': script, 'cwd': scripts, 'command': args, 'members': [i]})
        else:
            options = options_for(config, res)
            count = options['bundle'].get('members_per_job', len(ids))
            for index, start in enumerate(range(0, len(ids), count)):
                group = ids[start:start + count]
                path = root / f'bundle_{index}.sh'
                scheduler = 'sbatch' if cfg['profile']['scheduler'] == 'slurm' else 'qsub'
                argv = [scheduler, '--parsable', str(path)] if scheduler == 'sbatch' else [scheduler, str(path)]
                result.append({'key': f'{res}.bundle{index}', 'resolution': res, 'path': path,
                               'text': bundle_text(config, res, group, index),
                               'cwd': root, 'command': argv, 'members': group})
    return result


def execute(config, plan):
    path = plan['path']
    journal = path.with_suffix('.submission.json')
    signature = digest({'text': plan['text'], 'command': plan['command']})
    old = read_json(journal) if journal.exists() else None
    if old and old.get('signature') != signature:
        raise ValueError(f'{journal}: previous submission configuration differs; reconcile before resubmitting')
    manifests = [case_path(config, plan['resolution'], member) / 'case_scripts' / 'PPE_CASE.json'
                 for member in plan['members']]
    for manifest in manifests:
        prior = read_json(manifest).get('submission')
        if prior and prior['journal'] != str(journal):
            raise ValueError(f'{manifest}: case already submitted through {prior["journal"]}; '
                             'reconcile before changing job grouping')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(plan['text'])
    path.chmod(0o755)
    # Validate syntax even in setup-only mode.
    command(config, ['bash', '-n', str(path)])
    result = {'script': str(path), 'status': 'prepared'}
    if not config.data['submission']['submit']:
        return result
    if old:
        if old['status'] == 'submitted':
            record_submission(manifests, old['job_id'], journal)
            return {**result, 'status': 'submitted', 'job_id': old['job_id'], 'reused': True}
        raise ValueError(f'{journal}: interrupted/ambiguous submission; reconcile with the scheduler '
                         'before removing this journal')
    # Record intent before the external mutation. A crash must not cause automatic duplicate submission.
    write_json(journal, {'status': 'submitting', 'signature': signature, 'command': plan['command']})
    output = command(config, plan['command'], cwd=plan['cwd'])
    job_id = parse_job_id(config, output)
    write_json(journal, {'status': 'submitted', 'signature': signature,
                        'command': plan['command'], 'output': output, 'job_id': job_id})
    record_submission(manifests, job_id, journal)
    return {**result, 'status': 'submitted', 'job_id': job_id}


def record_submission(manifests, job_id, journal):
    for manifest in manifests:
        record = read_json(manifest)
        record['submission'] = {'job_id': job_id, 'journal': str(journal)}
        write_json(manifest, record)
