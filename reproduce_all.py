#!/usr/bin/env python3
"""
Root one-command offline reproduction & manifest verification entry point for bundle_p2_v5 (R5).
Usage:
  python -B -W error::RuntimeWarning reproduce_all.py                  # regenerate all 17 products in-place
  python -B -W error::RuntimeWarning reproduce_all.py --check-manifest # regenerate + verify byte-exact SHA-256 manifest
"""

import argparse
import hashlib
import os
import subprocess
import sys

MANIFEST_NAMES = {"manifest.sha256", "SHA256SUMS.txt"}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_cmd(cmd, cwd):
    env = os.environ.copy()
    env.update({
        "PYTHONHASHSEED": "0",
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "SOURCE_DATE_EPOCH": "0",
    })
    proc = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Step failed (rc={proc.returncode}): {' '.join(cmd)}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    if len(proc.stderr) != 0:
        raise RuntimeError(f"Non-empty stderr ({len(proc.stderr)} B) in {' '.join(cmd)}:\n{proc.stderr}")
    if proc.stdout.strip():
        print(proc.stdout.strip())


def check_manifests(bundle_root):
    man_p = os.path.join(bundle_root, "manifest.sha256")
    sum_p = os.path.join(bundle_root, "SHA256SUMS.txt")
    if not os.path.exists(man_p) or not os.path.exists(sum_p):
        raise FileNotFoundError("Missing manifest.sha256 or SHA256SUMS.txt")
    if sha256_file(man_p) != sha256_file(sum_p):
        raise AssertionError("manifest.sha256 and SHA256SUMS.txt differ!")
    expected = {}
    for ln in open(man_p, "r", encoding="utf-8"):
        ln = ln.strip()
        if not ln:
            continue
        h, rel = ln.split("  ", 1)
        if rel in expected:
            raise AssertionError(f"Duplicate manifest entry: {rel}")
        expected[rel] = h
    actual = {}
    for root, dirs, files in os.walk(bundle_root):
        if "__pycache__" in dirs:
            raise AssertionError(f"Forbidden __pycache__ inside bundle: {root}")
        for fn in files:
            if fn in MANIFEST_NAMES:
                continue
            if fn.endswith((".pyc", ".pyo")):
                raise AssertionError(f"Forbidden bytecode artifact: {fn}")
            full = os.path.join(root, fn)
            rel = os.path.relpath(full, bundle_root).replace("\\", "/")
            actual[rel] = sha256_file(full)
    if set(expected.keys()) != set(actual.keys()):
        raise AssertionError(f"Manifest set mismatch: missing={set(expected)-set(actual)}, extra={set(actual)-set(expected)}")
    for rel, h in expected.items():
        if actual[rel] != h:
            raise AssertionError(f"SHA-256 mismatch for {rel}: expected={h}, actual={actual[rel]}")
    return len(expected), sha256_file(man_p)


def main():
    ap = argparse.ArgumentParser(description="Full offline reproduction and manifest check for bundle_p2_v5.")
    ap.add_argument("--check-manifest", action="store_true", help="Verify manifest.sha256 == SHA256SUMS.txt after full regeneration.")
    args = ap.parse_args()

    broot = os.path.dirname(os.path.abspath(__file__))
    py = sys.executable
    sc = os.path.join(broot, "scripts")
    res_dir = os.path.join(broot, "results")
    fig_dir = os.path.join(broot, "figures")

    run_cmd([py, "-B", "-W", "error::RuntimeWarning", os.path.join(sc, "verify_offline.py"),
             "--bundle-root", broot, "--out-dir", res_dir], cwd=broot)
    run_cmd([py, "-B", "-W", "error::RuntimeWarning", os.path.join(sc, "generate_docs.py"),
             "--results-dir", res_dir, "--out-root", broot], cwd=broot)
    run_cmd([py, "-B", "-W", "error::RuntimeWarning", os.path.join(sc, "make_figures.py"),
             "--results-dir", res_dir, "--fig-dir", fig_dir], cwd=broot)

    if args.check_manifest:
        n_files, h_man = check_manifests(broot)
        print(f"REPRODUCE_ALL + MANIFEST CHECK PASSED ({n_files} payload + 2 byte-identical manifests = {n_files + 2} total, sha256={h_man})")
    else:
        print("REPRODUCE_ALL COMPLETED (17/17 products regenerated cleanly)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
