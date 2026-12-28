#!/usr/bin/env python3
"""
Automated outward-decimal containment verification for PWP #68.

Asserts using exact rational arithmetic (fractions.Fraction + decimal.Decimal)
that EVERY decimal interval printed in:
  - results/cert_O0.txt, results/cert_O2.txt, results/cert_ub.txt
  - paper.md (Abstract, Theorem 1, initial Krawczyk boxes, Table 1, plus all 19 Table 2 hex rows vs cert_O2.txt)
  - THEOREM.md
  - README.md and release/README.md
  - reviews/boundary_scan.md
strictly contains its exact IEEE-754 binary64 hex interval (0 inward endpoints),
with exact per-file label counts, full exponent notation support, and hard
failure on any unparsed interval row.

Zero bare `assert` statements; zero temp files.
"""
import argparse
from collections import Counter
from decimal import Decimal, InvalidOperation
from fractions import Fraction
import os
import re
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.dirname(SCRIPT_DIR)
sys.path.insert(0, SCRIPT_DIR)

from format_outward_decimals import HEX_LINE_RE, hex_to_fraction

NUM_RE = r"[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?"
INIT_A_HEX = ("0x1.d46c4e1ded2fcp+4", "0x1.d46c5036cc23ep+4")
INIT_C_HEX = ("0x1.62e2fcd849a15p+0", "0x1.62e31e6638e2dp+0")

EXPECTED_CERT_LABELS = Counter(
    [
        "a_1",
        "c_inf",
        "f_1(6.0)",
        "f_1'(6.0)",
        "Lip_inf_bound",
        "Lip_y2_bound",
        "f(6)-(c+s2c/36)",
        "fp(6)+2*s2c/216",
        "y_eq1 (f=pi/2)",
        "y_stat (f'=0)",
        "y_eq2 (f=pi/2)",
        "lam_target (2/5)",
        "y_1 (1st u zero)",
        "y_2 (2nd u zero)",
        "u(6.0)",
        "u'(6.0)",
        "w(6.0)=u'(6)/u(6)",
        "b(6.0)=5/3",
        "w(6.0)-b(6.0)",
        "Riccati_contact_lb",
    ]
)


def check_containment(label, dec_lo, dec_hi, hex_lo, hex_hi, errors):
    try:
        q_dec_lo = Fraction(Decimal(dec_lo.strip()))
        q_dec_hi = Fraction(Decimal(dec_hi.strip()))
    except (InvalidOperation, ValueError) as exc:
        errors.append(f"UNPARSEABLE DECIMAL in {label}: [{dec_lo!r}, {dec_hi!r}] ({exc})")
        return
    q_hex_lo = hex_to_fraction(hex_lo)
    q_hex_hi = hex_to_fraction(hex_hi)
    if q_dec_lo > q_hex_lo:
        errors.append(
            f"INWARD LOWER ENDPOINT in {label}: dec_lo={dec_lo} > hex_lo={hex_lo} ({float(q_hex_lo):.19g})"
        )
    if q_dec_hi < q_hex_hi:
        errors.append(
            f"INWARD UPPER ENDPOINT in {label}: dec_hi={dec_hi} < hex_hi={hex_hi} ({float(q_hex_hi):.19g})"
        )


def _parse_cert_text(text):
    rows = []
    for line in text.splitlines():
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


def check_cert_outputs(errors, cert_overrides=None):
    ref_rows = None
    checked = 0
    for fn in ("cert_O0.txt", "cert_O2.txt", "cert_ub.txt"):
        if cert_overrides is not None and fn in cert_overrides:
            text = cert_overrides[fn]
        else:
            p = os.path.join(PKG_DIR, "results", fn)
            if not os.path.exists(p):
                errors.append(f"Missing certificate file: {p}")
                continue
            text = open(p, "r", encoding="utf-8").read()
        rows = _parse_cert_text(text)
        if len(rows) != 20:
            errors.append(f"Expected exactly 20 interval rows in results/{fn}, got {len(rows)}")
        label_counts = Counter(r["name"] for r in rows)
        if label_counts != EXPECTED_CERT_LABELS:
            missing = sorted(set(EXPECTED_CERT_LABELS) - set(label_counts))
            extra = sorted(set(label_counts) - set(EXPECTED_CERT_LABELS))
            dups = sorted(k for k, v in label_counts.items() if v != 1)
            errors.append(
                f"Certificate label mismatch in results/{fn}: "
                f"missing={missing}, extra={extra}, non_unit_counts={dups}"
            )
            continue
        for r in rows:
            check_containment(
                f"results/{fn}:{r['name']}",
                r["dec_lo"],
                r["dec_hi"],
                r["hex_lo"],
                r["hex_hi"],
                errors,
            )
            checked += 1
        if fn == "cert_O2.txt":
            ref_rows = {r["name"]: r for r in rows}
    return ref_rows, checked


def check_paper_md(hex_map, errors):
    p = os.path.join(PKG_DIR, "paper.md")
    text = open(p, "r", encoding="utf-8").read()
    lines = text.splitlines()
    checked = 0

    # 1. Verify ALL 19 Table 2 hex bounds match results/cert_O2.txt exactly
    t2_map = {
        "$a_1$": "a_1",
        "$c_\\infty$": "c_inf",
        "$f_1(6)$": "f_1(6.0)",
        "$f_1'(6)$": "f_1'(6.0)",
        "$\\delta f(6)$": "f(6)-(c+s2c/36)",
        "$\\delta f'(6)$": "fp(6)+2*s2c/216",
        "$y_{\\mathrm{eq},1}$": "y_eq1 (f=pi/2)",
        "$y_{\\mathrm{stat}}$": "y_stat (f'=0)",
        "$y_{\\mathrm{eq},2}$": "y_eq2 (f=pi/2)",
        "$\\lambda_{\\mathrm{target}} = 2/5$": "lam_target (2/5)",
        "$y_1$": "y_1 (1st u zero)",
        "$y_2$": "y_2 (2nd u zero)",
        "$u(6)$": "u(6.0)",
        "$u'(6)$": "u'(6.0)",
        "$w(6)$": "w(6.0)=u'(6)/u(6)",
        "$w(6) - 5/3$": "w(6.0)-b(6.0)",
        "Certified $\\mathrm{Lip}_\\infty$ upper bound": "Lip_inf_bound",
        "Certified $\\mathrm{Lip}_{y^2}$ upper bound": "Lip_y2_bound",
        "Contact lower bound on $w' - b'$ ($22/45$)": "Riccati_contact_lb",
    }
    hex_row_re = re.compile(r"^\|\s*([^|]+?)\s*\|\s*`([^`]+)`\s*\|\s*`([^`]+)`\s*\|\s*$")
    found_t2 = set()
    in_t2 = False
    for idx, line in enumerate(lines, 1):
        if line.startswith("| Quantity | Exact hex lower bound |"):
            in_t2 = True
            continue
        if in_t2:
            if not line.strip().startswith("|"):
                in_t2 = False
                continue
            if line.strip().startswith("|:"):
                continue
            m = hex_row_re.match(line)
            if not m:
                errors.append(f"paper.md:{idx} unparseable Table 2 hex row: {line!r}")
                continue
            col0, hlo, hhi = m.group(1).strip(), m.group(2).strip(), m.group(3).strip()
            if col0 not in t2_map:
                errors.append(f"paper.md:{idx} unexpected Table 2 label {col0!r}")
                continue
            key = t2_map[col0]
            if key in found_t2:
                errors.append(f"paper.md:{idx} duplicate Table 2 row for {key}")
                continue
            found_t2.add(key)
            ref = hex_map[key]
            if hlo != ref["hex_lo"] or hhi != ref["hex_hi"]:
                errors.append(
                    f"paper.md:{idx} Table 2 hex mismatch for {key}: "
                    f"got [{hlo}, {hhi}], expected [{ref['hex_lo']}, {ref['hex_hi']}]"
                )
    for key in t2_map.values():
        if key not in found_t2:
            errors.append(f"paper.md Table 2 missing hex row for {key}")
    if len(found_t2) != 19:
        errors.append(f"paper.md Table 2 expected 19 hex rows, got {len(found_t2)}")

    # 2. Check all decimal intervals in Abstract, Theorem 1, initial boxes, and Table 1
    tex_to_key = {
        "a_1": "a_1",
        "c_\\infty": "c_inf",
        "f_1(6)": "f_1(6.0)",
        "f_1'(6)": "f_1'(6.0)",
        "\\delta f(6)": "f(6)-(c+s2c/36)",
        "\\delta f'(6)": "fp(6)+2*s2c/216",
        "y_{\\mathrm{eq},1}": "y_eq1 (f=pi/2)",
        "y_{\\mathrm{stat}}": "y_stat (f'=0)",
        "y_{\\mathrm{eq},2}": "y_eq2 (f=pi/2)",
        "y_1": "y_1 (1st u zero)",
        "y_2": "y_2 (2nd u zero)",
        "u(6)": "u(6.0)",
        "u'(6)": "u'(6.0)",
        "w(6)": "w(6.0)=u'(6)/u(6)",
        "w(6) - 5/3": "w(6.0)-b(6.0)",
    }

    # Initial Krawczyk box outward decimal hulls (Proposition 2 and Proposition 4)
    init_a_re = re.compile(
        rf"outward-rounded initial Krawczyk interval\s+\$?\[({NUM_RE}),\s*(?:\\,\s*)?({NUM_RE})\]\$?"
    )
    init_a_matches = list(init_a_re.finditer(text))
    if len(init_a_matches) != 1:
        errors.append(f"paper.md expected 1 Proposition 2 initial a_1 hull, found {len(init_a_matches)}")
    for m in init_a_matches:
        check_containment("paper.md:init_box:prop2:a_1", m.group(1), m.group(2), INIT_A_HEX[0], INIT_A_HEX[1], errors)
        checked += 1

    init_box_re = re.compile(
        rf"outward decimal hulls\s+\$?\[({NUM_RE}),\s*(?:\\,\s*)?({NUM_RE})\]\s*\\times\s*\[({NUM_RE}),\s*(?:\\,\s*)?({NUM_RE})\]\$?"
    )
    init_box_matches = list(init_box_re.finditer(text))
    if len(init_box_matches) != 1:
        errors.append(f"paper.md expected 1 Proposition 4 initial (a_1, c_inf) hull pair, found {len(init_box_matches)}")
    for m in init_box_matches:
        check_containment("paper.md:init_box:prop4:a_1", m.group(1), m.group(2), INIT_A_HEX[0], INIT_A_HEX[1], errors)
        check_containment("paper.md:init_box:prop4:c_inf", m.group(3), m.group(4), INIT_C_HEX[0], INIT_C_HEX[1], errors)
        checked += 2

    # Abstract & inline intervals: sym \in [...]
    inline_pat = re.compile(
        rf"(a_1|c_\\infty|w\(6\)\s*-\s*5/3)\s*\\in\s*\[({NUM_RE}),\s*(?:\\,\s*)?({NUM_RE})\]"
    )
    inline_counts = Counter()
    for m in inline_pat.finditer(text):
        lbl = re.sub(r"\s+", " ", m.group(1)).strip()
        key = tex_to_key[lbl]
        ref = hex_map[key]
        check_containment(f"paper.md:inline:{key}", m.group(2), m.group(3), ref["hex_lo"], ref["hex_hi"], errors)
        inline_counts[key] += 1
        checked += 1
    expected_inline = Counter({"a_1": 1, "c_inf": 2, "w(6.0)-b(6.0)": 1})
    if inline_counts != expected_inline:
        errors.append(f"paper.md inline interval counts {dict(inline_counts)} != expected {dict(expected_inline)}")

    # Guard against unparsed sym \in [...] in prose/math
    for m in re.finditer(r"(a_1|c_\\infty|w\(6\)\s*-\s*5/3)\s*\\in\s*\[([^\]]+)\]", text):
        if not re.fullmatch(rf"({NUM_RE}),\s*(?:\\,\s*)?({NUM_RE})", m.group(2).strip()):
            errors.append(f"paper.md unparseable inline interval: {m.group(0)!r}")

    # Theorem 1 aligned blocks: sym &\in [lo,\, hi]
    thm1_pat = re.compile(
        rf"([A-Za-z0-9_\\{{}}',() /-]+?)\s*(?::=[^\n&]+)?&\\in\s*\[({NUM_RE}),\s*(?:\\,\s*)?({NUM_RE})\]"
    )
    thm1_counts = Counter()
    for m in thm1_pat.finditer(text):
        lbl = m.group(1).strip()
        if lbl in tex_to_key:
            key = tex_to_key[lbl]
            ref = hex_map[key]
            check_containment(f"paper.md:thm1:{key}", m.group(2), m.group(3), ref["hex_lo"], ref["hex_hi"], errors)
            thm1_counts[key] += 1
            checked += 1
        else:
            errors.append(f"paper.md:thm1 unrecognized label {lbl!r}")
    for m in re.finditer(r"([A-Za-z0-9_\\{}',() /-]+?)\s*(?::=[^\n&]+)?&\\in\s*\[([^\]]+)\]", text):
        if not re.fullmatch(rf"({NUM_RE}),\s*(?:\\,\s*)?({NUM_RE})", m.group(2).strip()):
            errors.append(f"paper.md unparseable thm1 interval: {m.group(0)!r}")
    expected_thm1 = Counter(
        {
            "a_1": 1,
            "c_inf": 1,
            "f_1(6.0)": 1,
            "f_1'(6.0)": 1,
            "y_eq1 (f=pi/2)": 1,
            "y_stat (f'=0)": 1,
            "y_eq2 (f=pi/2)": 1,
            "y_1 (1st u zero)": 1,
            "y_2 (2nd u zero)": 1,
            "u(6.0)": 1,
            "w(6.0)=u'(6)/u(6)": 1,
        }
    )
    if thm1_counts != expected_thm1:
        errors.append(f"paper.md thm1 interval counts {dict(thm1_counts)} != expected {dict(expected_thm1)}")

    # Table 1 rows: | $sym$ | $[lo,\, hi]$ | ... |
    t1_re = re.compile(
        rf"^\|\s*\$([^$]+)\$\s*\|\s*\$\[({NUM_RE}),\s*(?:\\,\s*)?({NUM_RE})\]\$\s*\|"
    )
    t1_counts = Counter()
    in_t1 = False
    for idx, line in enumerate(lines, 1):
        if line.startswith("| Quantity | Certified decimal interval"):
            in_t1 = True
            continue
        if in_t1:
            if not line.strip().startswith("|"):
                in_t1 = False
                continue
            if line.strip().startswith("|:"):
                continue
            m = t1_re.match(line)
            if not m:
                errors.append(f"paper.md:{idx} unparseable Table 1 decimal row: {line!r}")
                continue
            lbl = m.group(1).strip()
            if lbl not in tex_to_key:
                errors.append(f"paper.md:{idx} unknown Table 1 symbol {lbl!r}")
                continue
            key = tex_to_key[lbl]
            ref = hex_map[key]
            check_containment(f"paper.md:{idx}:Table1:{key}", m.group(2), m.group(3), ref["hex_lo"], ref["hex_hi"], errors)
            t1_counts[key] += 1
            checked += 1
    if sum(t1_counts.values()) != 15 or len(t1_counts) != 15:
        errors.append(f"paper.md Table 1 expected 15 distinct rows, checked {dict(t1_counts)}")

    return checked


EXPECTED_TEXT_COUNTS = {
    "THEOREM.md": Counter(
        {
            "a_1": 1,
            "c_inf": 1,
            "f_1(6.0)": 1,
            "f_1'(6.0)": 1,
            "y_eq1 (f=pi/2)": 1,
            "y_stat (f'=0)": 1,
            "y_eq2 (f=pi/2)": 1,
            "y_1 (1st u zero)": 1,
            "y_2 (2nd u zero)": 1,
            "u(6.0)": 1,
            "w(6.0)=u'(6)/u(6)": 1,
            "w(6.0)-b(6.0)": 1,
        }
    ),
    "README.md": Counter({"a_1": 1, "c_inf": 1, "w(6.0)-b(6.0)": 1}),
    "release/README.md": Counter({"a_1": 1, "c_inf": 1, "w(6.0)-b(6.0)": 1}),
    "reviews/boundary_scan.md": Counter({"w(6.0)-b(6.0)": 1}),
}


def check_text_intervals(rel_path, hex_map, errors, text_override=None):
    if text_override is None:
        p = os.path.join(PKG_DIR, rel_path)
        if not os.path.exists(p):
            errors.append(f"Missing file: {p}")
            return 0
        text = open(p, "r", encoding="utf-8").read()
    else:
        text = text_override
    lines = text.splitlines()
    found_counts = Counter()

    name_map = {
        "a_1": "a_1",
        "c_inf": "c_inf",
        "f_1(6)": "f_1(6.0)",
        "f_1'(6)": "f_1'(6.0)",
        "y_eq1": "y_eq1 (f=pi/2)",
        "y_stat": "y_stat (f'=0)",
        "y_eq2": "y_eq2 (f=pi/2)",
        "y_1": "y_1 (1st u zero)",
        "y_2": "y_2 (2nd u zero)",
        "u(6)": "u(6.0)",
        "u'(6)": "u'(6.0)",
        "w(6)": "w(6.0)=u'(6)/u(6)",
        "w(6) - 5/3": "w(6.0)-b(6.0)",
        "w(6) - b(6)": "w(6.0)-b(6.0)",
    }

    lbl_alt = r"a_1|c_inf|f_1\(6\)|f_1'\(6\)|y_eq1|y_stat|y_eq2|y_1|y_2|u\(6\)|u'\(6\)|w\(6\)\s*-\s*5/3|w\(6\)"
    pat = re.compile(
        rf"({lbl_alt})(?:\s*=\s*[^i\n]+?)?\s+in\s+\[({NUM_RE}),\s*({NUM_RE})\]"
    )
    raw_pat = re.compile(
        rf"({lbl_alt})(?:\s*=\s*[^i\n]+?)?\s+in\s+\[([^\]]+)\]"
    )

    for idx, line in enumerate(lines, 1):
        parsed_spans = []
        for m in pat.finditer(line):
            parsed_spans.append(m.span())
            lbl = re.sub(r"\s+", " ", m.group(1)).strip()
            key = "w(6.0)-b(6.0)" if lbl == "w(6) - 5/3" else name_map[lbl]
            ref = hex_map[key]
            check_containment(f"{rel_path}:{idx}:{key}", m.group(2), m.group(3), ref["hex_lo"], ref["hex_hi"], errors)
            found_counts[key] += 1

        for rm in raw_pat.finditer(line):
            if not any(rm.start() == s[0] and rm.end() == s[1] for s in parsed_spans):
                # Allow pure hex intervals like `2/5 in [0x..., 0x...]` (already excluded by lbl_alt),
                # fail hard on any unparsed interval attached to a tracked label.
                errors.append(f"{rel_path}:{idx} unparseable decimal interval: {rm.group(0)!r}")

    expected = EXPECTED_TEXT_COUNTS.get(rel_path)
    if expected is not None and found_counts != expected:
        errors.append(
            f"{rel_path} label count mismatch: got {dict(found_counts)}, expected {dict(expected)}"
        )
    return sum(found_counts.values())


def run_self_test(hex_map):
    """In-memory adversarial self-test (no temp files):
    1. Mutating README.md a_1 lower endpoint to inward scientific notation 2.927644268558162e1 MUST fail.
    2. Mutating README.md a_1 interval to an unparseable token MUST fail.
    3. Replacing the b(6.0)=5/3 row with a second copy of the a_1 row across all 3 certificates MUST fail.
    """
    readme_text = open(os.path.join(PKG_DIR, "README.md"), "r", encoding="utf-8").read()
    old_lo = "29.276442685536935"
    if old_lo not in readme_text:
        sys.stderr.write("SELF-TEST SETUP ERROR: expected a_1 lower endpoint missing from README.md\n")
        return 1

    mutated_sci = readme_text.replace(old_lo, "2.927644268558162e1", 1)
    sci_errors = []
    check_text_intervals("README.md", hex_map, sci_errors, text_override=mutated_sci)
    if not any("INWARD LOWER ENDPOINT" in e and ":a_1" in e for e in sci_errors):
        sys.stderr.write(f"SELF-TEST FAILED: scientific-notation inward mutation was not caught! errors={sci_errors}\n")
        return 1

    mutated_bad = readme_text.replace(old_lo, "29.27644_BAD", 1)
    bad_errors = []
    check_text_intervals("README.md", hex_map, bad_errors, text_override=mutated_bad)
    if not any("unparseable decimal interval" in e for e in bad_errors):
        sys.stderr.write(f"SELF-TEST FAILED: unparseable interval mutation was not caught! errors={bad_errors}\n")
        return 1

    mutated_certs = {}
    for fn in ("cert_O0.txt", "cert_O2.txt", "cert_ub.txt"):
        txt = open(os.path.join(PKG_DIR, "results", fn), "r", encoding="utf-8").read()
        lines = txt.splitlines(keepends=True)
        a1_lines = [ln for ln in lines if ln.lstrip().startswith("a_1 ")]
        b6_indices = [i for i, ln in enumerate(lines) if ln.lstrip().startswith("b(6.0)=5/3 ")]
        if len(a1_lines) != 1 or len(b6_indices) != 1:
            sys.stderr.write(f"SELF-TEST SETUP ERROR: unexpected a_1/b(6.0)=5/3 rows in {fn}\n")
            return 1
        lines[b6_indices[0]] = a1_lines[0]
        mutated_certs[fn] = "".join(lines)

    dup_errors = []
    dup_ref, _ = check_cert_outputs(dup_errors, cert_overrides=mutated_certs)
    if dup_ref is not None or len(dup_errors) != 3 or not all(
        "Certificate label mismatch" in e and "b(6.0)=5/3" in e for e in dup_errors
    ):
        sys.stderr.write(
            f"SELF-TEST FAILED: duplicate a_1 replacing b(6.0)=5/3 was not caught across all 3 certs! errors={dup_errors}\n"
        )
        return 1

    print(
        "OUTWARD DECIMAL SELF-TEST PASS (3/3 regression tests): caught inward scientific mutation "
        f"(2.927644268558162e1 -> {sci_errors[0]}), unparseable interval, and duplicate-a_1/missing-b(6.0)=5/3 across 3 certs"
    )
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="Verify outward-decimal containment and exact per-file counts.")
    ap.add_argument("--self-test", action="store_true", help="Run in-memory adversarial mutation tests.")
    args = ap.parse_args(argv)

    errors = []
    hex_map, c_count = check_cert_outputs(errors)
    if hex_map is None:
        for e in errors:
            sys.stderr.write(f"ERROR: {e}\n")
        return 1

    p_count = check_paper_md(hex_map, errors)
    t_count = check_text_intervals("THEOREM.md", hex_map, errors)
    r_count = check_text_intervals("README.md", hex_map, errors)
    rr_count = check_text_intervals("release/README.md", hex_map, errors)
    bs_count = check_text_intervals("reviews/boundary_scan.md", hex_map, errors)

    if errors:
        for e in errors:
            sys.stderr.write(f"ERROR: {e}\n")
        sys.stderr.write(f"OUTWARD DECIMAL CHECK FAILED ({len(errors)} inward/mismatch error(s))\n")
        return 1

    total = c_count + p_count + t_count + r_count + rr_count + bs_count
    print(
        f"OUTWARD DECIMAL CONTAINMENT PASS: {total} decimal intervals verified "
        f"(results={c_count}, paper.md={p_count}, THEOREM.md={t_count}, "
        f"README={r_count}, release/README={rr_count}, boundary_scan={bs_count}; "
        f"Table 2=19 hex rows; 0 inward endpoints)"
    )

    if args.self_test:
        return run_self_test(hex_map)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
