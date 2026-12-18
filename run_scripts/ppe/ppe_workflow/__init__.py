"""Configure, prepare, and optionally submit an EAMxx PPE."""


def run_ppe(config_path, *, dry_run=False):
    """Return a preparation/submission summary; never monitor submitted jobs."""
    from .runner import run_ppe as run
    return run(config_path, dry_run=dry_run)
