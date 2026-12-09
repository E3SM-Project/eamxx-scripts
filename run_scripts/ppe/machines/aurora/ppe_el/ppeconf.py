"""Shared config loader for the PPE Ensemble Launcher scripts."""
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
    """'0,3,5-8' -> [0, 3, 5, 6, 7, 8]"""
    out = []
    for part in text.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            out += list(range(int(a), int(b) + 1))
        elif part:
            out.append(int(part))
    return out
