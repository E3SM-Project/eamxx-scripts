"""Shared config loader for the PPE bundling scripts."""
import os
import sys

try:
    import yaml
except ImportError:
    sys.exit("PyYAML is required: pip install --user pyyaml")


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
    n = cfg["batch"].get("nodes")
    if not n:
        cfg["batch"]["nodes"] = cfg["resources"]["nodes_per_member"] * len(cfg["member_ids"])
    return cfg


def member_ids(cfg):
    m = cfg["members"]
    if m.get("list"):
        return [int(x) for x in m["list"]]
    return list(range(int(m["start"]), int(m["start"]) + int(m["count"])))


def workdir(cfg, member_id):
    """Member working directory, relative to data_root."""
    return cfg["workdir_pattern"].format(id=member_id, **cfg.get("vars", {}))
