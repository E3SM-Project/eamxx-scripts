"""Scheduler directives and explicit CIME MPI launcher isolation."""
import shlex
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path


def install_launcher(config, scripts):
    """Wrap CIME's selected executable; preserve its existing MPI arguments.

    The wrapper is transparent for individual jobs. Bundles set PPE_HOSTFILE and
    PPE_NODELIST, causing an explicit launcher host constraint. Modifying CIME's
    own executable field also handles machines that use an absolute launcher path.
    """
    xml = Path(scripts) / 'env_mach_specific.xml'
    if not xml.is_file():
        raise ValueError(f'{xml}: missing CIME machine environment')
    tree = ET.parse(xml)
    expected = 'srun' if config.data['profile']['scheduler'] == 'slurm' else 'mpiexec'
    elements = tree.findall('.//mpirun/executable')
    if not elements:
        raise ValueError(f'{xml}: no mpirun executable to isolate')
    wrapped = []
    for index, element in enumerate(elements):
        original = (element.text or '').strip()
        wrapper = Path(scripts) / f'ppe_mpi_{index}.sh'
        if original == str(wrapper):
            if not wrapper.is_file():
                raise ValueError(f'Missing launcher wrapper: {wrapper}')
            wrapped.append(str(wrapper))
            continue
        if Path(original).name != expected:
            raise ValueError(f'{xml}: expected {expected}, found {original!r}. '
                             'Use submission.mode: individual for an unsupported MPI launcher.')
        if not original or any(c in original for c in '\n\r$` '):
            raise ValueError(f'Unsupported MPI executable: {original!r}')
        lines = ['#!/bin/bash', 'set -eu', f'launcher={shlex.quote(original)}',
                 'if [[ -n "${PPE_HOSTFILE:-}" ]]; then']
        if expected == 'srun':
            lines += ['  exec "$launcher" --exclusive --nodes="$PPE_NODES" '
                      '--nodelist="$PPE_NODELIST" "$@"']
        else:
            lines += ['  exec "$launcher" --hostfile "$PPE_HOSTFILE" "$@"']
        lines += ['fi', 'exec "$launcher" "$@"']
        wrapper.write_text('\n'.join(lines) + '\n')
        wrapper.chmod(0o755)
        element.text = str(wrapper)
        wrapped.append(str(wrapper))
    tree.write(xml, encoding='unicode', xml_declaration=True)
    # Only the launcher executable was changed; keep CIME's locked environment
    # copy consistent with this intentional wrapper installation.
    locked = Path(scripts) / 'LockedFiles' / xml.name
    if locked.exists():
        shutil.copyfile(xml, locked)
    return wrapped


def directives(config, name, nodes, options):
    cfg = config.data
    profile = cfg['profile']
    batch = profile.get('batch', {})
    wall = options['walltime']
    project = cfg['machine']['project']
    if profile['scheduler'] == 'slurm':
        lines = [f'#SBATCH --job-name={name}', f'#SBATCH --account={project}',
                 f'#SBATCH --nodes={nodes}', f'#SBATCH --time={wall}',
                 '#SBATCH --output=ppe.%j.out', '#SBATCH --error=ppe.%j.err']
        if options.get('queue'):
            lines.append(f"#SBATCH --qos={options['queue']}")
        if batch.get('constraint'):
            lines.append(f"#SBATCH --constraint={batch['constraint']}")
        if batch.get('gpus_per_node'):
            lines += [f"#SBATCH --gpus-per-node={batch['gpus_per_node']}", '#SBATCH --gpu-bind=none']
        if options.get('mail'):
            mail = options['mail']
            lines += [f"#SBATCH --mail-user={mail['address']}",
                      '#SBATCH --mail-type=' + ','.join(mail.get('events', ['END', 'FAIL']))]
    else:
        lines = [f'#PBS -N {name}', f'#PBS -A {project}', '#PBS -j oe',
                 f'#PBS -l select={nodes}', f'#PBS -l walltime={wall}']
        if options.get('queue'):
            lines.append(f"#PBS -q {options['queue']}")
        if batch.get('filesystems'):
            lines.append(f"#PBS -l filesystems={batch['filesystems']}")
        if options.get('mail'):
            mail = options['mail']
            events = ''.join({'BEGIN': 'b', 'END': 'e', 'FAIL': 'a'}[e]
                             for e in mail.get('events', ['END', 'FAIL']))
            lines += [f"#PBS -M {mail['address']}", f'#PBS -m {events}']
    return lines
