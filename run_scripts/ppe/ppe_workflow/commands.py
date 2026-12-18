"""Run CIME with the configured environment, using quoted argument lists."""
import os
import shlex
import subprocess
from pathlib import Path


def scalar(value):
    if isinstance(value, bool):
        return 'TRUE' if value else 'FALSE'
    if isinstance(value, list):
        return ','.join(scalar(v) for v in value)
    return str(value)


def environment_lines(environment):
    lines = ['set -e']
    for module in environment['modules']:
        lines.append('module load ' + shlex.quote(module))
    if environment.get('venv'):
        lines.append('source ' + shlex.quote(str(Path(environment['venv']) / 'bin' / 'activate')))
    for key, val in environment['exports'].items():
        lines.append(f'export {key}={shlex.quote(scalar(val))}')
    return lines


def command(config, argv, *, cwd=None, log=None):
    argv = [str(arg) for arg in argv]
    environment = config.data['machine']['environment']
    if environment['modules'] or environment.get('venv'):
        script = '\n'.join(environment_lines(environment)) + '\nexec "$@"'
        argv = ['bash', '-lc', script, 'ppe-command', *argv]
    env = os.environ.copy()
    env.update({key: scalar(val) for key, val in environment['exports'].items()})
    result = subprocess.run(argv, cwd=cwd, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    if log:
        with Path(log).open('a') as stream:
            stream.write('$ ' + shlex.join(argv) + '\n' + result.stdout)
    if result.returncode:
        raise RuntimeError(f'Command failed ({result.returncode}): {shlex.join(argv)}\n'
                           + (f'See {log}' if log else result.stdout))
    return result.stdout.strip()
