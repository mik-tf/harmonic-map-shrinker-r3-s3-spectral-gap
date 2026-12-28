#!/usr/bin/env python3
"""
Standalone zero-dependency replay wrapper for the strict-C99 interval certifier
(`code/cert_shrinker_s3.c`) of PWP #68 (First Excited Corotational Harmonic-Map
Shrinker R^3 -> S^3, spectral gap lambda_2 > 0.4).

Zero bare `assert` statements; no /tmp usage.
"""
import argparse
import os
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_C = os.path.join(SCRIPT_DIR, "cert_shrinker_s3.c")
CFLAGS = [
    "-std=c99",
    "-pedantic-errors",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-fno-fast-math",
    "-ffp-contract=off",
    "-frounding-math",
    "-mno-fma",
    "-mno-80387",
    "-fno-builtin",
    "-O2",
]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Replay PWP #68 zero-libm C99 certifier.")
    ap.add_argument("--mode", choices=["cert", "sabotage"], required=True)
    args = ap.parse_args(argv)

    bin_path = os.path.join(SCRIPT_DIR, "cert_O2_replay")
    cmd = ["gcc"] + CFLAGS + ["-o", bin_path, SRC_C]
    comp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if comp.returncode != 0:
        sys.stderr.write(comp.stderr)
        raise SystemExit(f"gcc compilation failed (rc={comp.returncode})")

    run_cmd = [bin_path] + (["--sabotage"] if args.mode == "sabotage" else [])
    res = subprocess.run(run_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    sys.stdout.write(res.stdout)
    if res.stderr:
        sys.stderr.write(res.stderr)
    if res.returncode != 0:
        raise SystemExit(f"certifier failed (rc={res.returncode})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
