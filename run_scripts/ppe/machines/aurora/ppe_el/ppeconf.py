"""Shared config loader for the PPE Ensemble Launcher scripts."""
import argparse
import os
import sys

try:
    import yaml
except ImportError:
    sys.exit("PyYAML is required: pip install pyyaml")


def _expand(obj):
    if isinstance(obj, str):
        return os.path.expandvars(os.path.expanduser(obj))
    if isinstance(obj, list):
        return [_expand(x) for x in obj]
    if isinstance(obj, dict):
        return {k: _expand(v) for k, v in obj.items()}
    return obj


def load(path):
    with open(path) as f:
        cfg = _expand(yaml.safe_load(f))
    cfg["member_ids"] = member_ids(cfg)
    if not cfg["batch"].get("nodes"):
        cfg["batch"]["nodes"] = cfg["resources"]["nodes_per_member"] * len(cfg["member_ids"])
    if not cfg["launcher"].get("log_dir"):
        cfg["launcher"]["log_dir"] = os.path.join(cfg["work_dir"], "log", "el")
    return cfg


def member_ids(cfg):
    m = cfg["members"]
    if m.get("list"):
        return [int(x) for x in m["list"]]
    return list(range(int(m["start"]), int(m["start"]) + int(m["count"])))


def _fmt(cfg, pattern, n):
    ctx = dict(cfg.get("vars", {}))
    ctx["member_root"] = cfg.get("member_root", "")
    return pattern.format(id=n, **ctx)


def run_dir(cfg, n):
    return _fmt(cfg, cfg["run_dir_pattern"], n)


def case_scripts(cfg, n):
    return _fmt(cfg, cfg["case_scripts_pattern"], n)


def task_id(cfg, n):
    return _fmt(cfg, cfg["task_id_pattern"], n)


def parse_members(text):
    """'0,3,5-8' -> [0, 3, 5, 6, 7, 8].

    Raises ValueError with a readable message on malformed input (e.g. '1-3-5',
    '5-2', 'abc', or an empty list).
    """
    out = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        try:
            if "-" in part:
                a, b = part.split("-", 1)
                lo, hi = int(a), int(b)
            else:
                lo = hi = int(part)
        except ValueError:
            raise ValueError(
                f"bad member spec {part!r} in {text!r}; expected integers or ranges like 0,3,5-8"
            ) from None
        if lo > hi:
            raise ValueError(f"bad range {part!r} in {text!r}: start is greater than end")
        out.extend(range(lo, hi + 1))
    if not out:
        raise ValueError(f"no members found in {text!r}")
    return out


def members_arg(text):
    """argparse `type=` wrapper: turns bad input into a normal usage error, not a traceback."""
    try:
        return parse_members(text)
    except ValueError as e:
        raise argparse.ArgumentTypeError(str(e)) from None
