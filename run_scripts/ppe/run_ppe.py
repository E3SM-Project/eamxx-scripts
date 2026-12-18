#!/usr/bin/env python3
"""Prepare and optionally submit a PPE from one YAML control file."""
import argparse
import json
import sys

from ppe_workflow import run_ppe


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-c', '--config', required=True, help='YAML control file')
    parser.add_argument('--dry-run', action='store_true', help='Validate and show the plan without writing or submitting')
    args = parser.parse_args()
    try:
        result = run_ppe(args.config, dry_run=args.dry_run)
    except (ValueError, OSError, RuntimeError) as error:
        parser.exit(1, f'PPE error: {error}\n')
    print(json.dumps(result, indent=2))
    return 0 if result['success'] else 1


if __name__ == '__main__':
    sys.exit(main())
