#!/usr/bin/env python3
"""Render job-template.sh.in -> <site_path>/job-template.sh using ppe_config.yaml.

Balsam's own {{ }} placeholders are left untouched; only @@TOKENS@@ are replaced.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppeconf


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("-c", "--config", default="ppe_config.yaml")
    ap.add_argument("-i", "--input", default=os.path.join(here, "job-template.sh.in"))
    ap.add_argument("-o", "--output", help="default: <site_path>/job-template.sh")
    args = ap.parse_args()

    cfg = ppeconf.load(args.config)
    jt, b = cfg["job_template"], cfg["batch"]
    out = args.output or os.path.join(cfg["site_path"], "job-template.sh")

    proxy = b.get("proxy") or ""
    proxy_block = "\n".join(f"export {v}={proxy}" for v in
                            ("HTTP_PROXY", "HTTPS_PROXY", "http_proxy", "https_proxy")) + "\n" if proxy else ""

    venv = jt.get("venv") or ""
    if venv.startswith("$"):   # unexpanded ${VAR}: the variable isn't set in your shell
        sys.exit(f"job_template.venv = {venv} but that variable is not set")
    venv_block = f"source {venv}/bin/activate\n" if venv else ""

    subs = {
        "@@VENV_BLOCK@@": venv_block,
        "@@FILESYSTEMS@@": b["filesystems"],
        "@@PROXY_BLOCK@@": proxy_block,
        "@@ENV_SCRIPT@@": jt["env_script"],
        "@@ENV_LOG@@": jt["env_log"],
    }
    text = open(args.input).read()
    for k, v in subs.items():
        text = text.replace(k, v)
    if "@@" in text:
        sys.exit("Unreplaced @@token@@ left in template")
    with open(out, "w") as f:
        f.write(text)
    os.chmod(out, 0o755)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
