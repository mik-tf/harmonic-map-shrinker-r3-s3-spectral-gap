#!/usr/bin/env python3
"""
Deterministic exact dyadic/hex-to-outward-decimal converter for PWP #68.

Converts IEEE-754 binary64 hexadecimal (%a) interval endpoints to strictly
outward-rounded decimal representations (floor for lower, ceil for upper)
using exact rational arithmetic (fractions.Fraction + decimal.Decimal).
Zero bare `assert` statements; zero floating-point rounding.
"""
import argparse
from decimal import Decimal
from fractions import Fraction
import math
import os
import re
import sys

HEX_LINE_RE = re.compile(
    r"^\s+(.*?)\s+=\s+\[([^\],]+),\s*([^\]]+)\]\s+\(\[([^\],]+),\s*([^\]]+)\],\s*rad=([^\)]+)\)"
)


def hex_to_fraction(hex_str):
    return Fraction(float.fromhex(hex_str.strip()))


def _pow10_frac(e):
    if e >= 0:
        return Fraction(10 ** e, 1)
    return Fraction(1, 10 ** (-e))


def format_outward_scalar(q, mode, sig=17):
    """Return a decimal string with <= sig significant digits that satisfies:
    - Fraction(Decimal(s)) <= q  if mode == 'floor'
    - Fraction(Decimal(s)) >= q  if mode == 'ceil'
    """
    if mode not in ("floor", "ceil"):
        raise ValueError(f"Unsupported rounding mode: {mode}")
    if q == 0:
        return "0"

    neg = q < 0
    aq = -q if neg else q
    mag_mode = ("ceil" if mode == "floor" else "floor") if neg else mode

    # Exact decimal exponent exp10 such that 10**exp10 <= aq < 10**(exp10 + 1)
    exp10 = int(math.floor(math.log10(float(aq))))
    while aq < _pow10_frac(exp10):
        exp10 -= 1
    while aq >= _pow10_frac(exp10 + 1):
        exp10 += 1

    shift = sig - 1 - exp10
    scaled = aq * _pow10_frac(shift)
    num, den = scaled.numerator, scaled.denominator
    n = num // den
    if mag_mode == "ceil" and (num % den) != 0:
        n += 1

    limit = 10 ** sig
    if n >= limit:
        n //= 10
        exp10 += 1

    digs = str(n).zfill(sig).rstrip("0")
    if not digs:
        digs = "0"

    if -4 <= exp10 < sig:
        if exp10 < 0:
            body = "0." + ("0" * (-exp10 - 1)) + digs
        else:
            if len(digs) <= exp10 + 1:
                body = digs + ("0" * (exp10 + 1 - len(digs)))
            else:
                body = digs[: exp10 + 1] + "." + digs[exp10 + 1 :]
    else:
        if len(digs) == 1:
            body = f"{digs}e{exp10:+03d}"
        else:
            body = f"{digs[0]}.{digs[1:]}e{exp10:+03d}"

    out = ("-" + body) if neg else body

    # Post-condition check using exact Decimal -> Fraction
    q_dec = Fraction(Decimal(out))
    if mode == "floor" and not (q_dec <= q):
        raise RuntimeError(f"Outward floor violation: {out} > {q}")
    if mode == "ceil" and not (q_dec >= q):
        raise RuntimeError(f"Outward ceil violation: {out} < {q}")
    return out


def format_outward_interval(hex_lo, hex_hi, sig=17):
    q_lo = hex_to_fraction(hex_lo)
    q_hi = hex_to_fraction(hex_hi)
    if q_lo > q_hi:
        raise RuntimeError(f"Inverted hex interval [{hex_lo}, {hex_hi}]")
    return (
        format_outward_scalar(q_lo, "floor", sig=sig),
        format_outward_scalar(q_hi, "ceil", sig=sig),
    )


def parse_cert_file(path):
    rows = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            m = HEX_LINE_RE.match(line)
            if m:
                rows.append(
                    {
                        "name": m.group(1).strip(),
                        "dec_lo": m.group(2).strip(),
                        "dec_hi": m.group(3).strip(),
                        "hex_lo": m.group(4).strip(),
                        "hex_hi": m.group(5).strip(),
                        "rad": m.group(6).strip(),
                    }
                )
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description="Format certified hex intervals as outward decimals.")
    ap.add_argument("cert_file", nargs="?", default="results/cert_O2.txt")
    ap.add_argument("--sig", type=int, default=17)
    args = ap.parse_args(argv)

    if not os.path.exists(args.cert_file):
        raise SystemExit(f"Missing cert file: {args.cert_file}")

    rows = parse_cert_file(args.cert_file)
    for row in rows:
        lo_out, hi_out = format_outward_interval(row["hex_lo"], row["hex_hi"], sig=args.sig)
        print(f"{row['name']:<24} [{lo_out}, {hi_out}]  (hex=[{row['hex_lo']}, {row['hex_hi']}])")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
