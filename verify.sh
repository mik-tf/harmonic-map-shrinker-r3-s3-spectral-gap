#!/usr/bin/env bash
set -euo pipefail

PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PKG_DIR"

export PATH="$HOME/.elan/bin:$PATH"

CC="${CC:-gcc}"
PYTHON="${PYTHON:-python3}"
CFLAGS_BASE="-std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin"

echo "=== [1/6] Build zero-libm C99 certifiers (-O0, -O2, UBSan+ASan) ==="
$CC $CFLAGS_BASE -O0 -o code/cert_O0 code/cert_shrinker_s3.c
$CC $CFLAGS_BASE -O2 -o code/cert_O2 code/cert_shrinker_s3.c
$CC $CFLAGS_BASE -O1 -fsanitize=undefined,address -fno-sanitize-recover=all -o code/cert_ub code/cert_shrinker_s3.c

echo "=== [2/6] Binary disassembly & libm audit ==="
{
  for b in code/cert_O0 code/cert_O2 code/cert_ub; do
    mnem=$(objdump -d "$b" | awk -F '\t' 'NF >= 3 { split($3, a, /[[:space:]]+/); print a[1] }')
    ldout=$(ldd "$b")
    fma=$(printf '%s\n' "$mnem" | grep -cE '^v?(fmadd|fmsub|fnmadd|fnmsub|fmaddsub|fmsubadd)' || true)
    hws=$(printf '%s\n' "$mnem" | grep -cE '^v?sqrt(sd|ss|pd|ps)' || true)
    x87=$(printf '%s\n' "$mnem" | grep -cE '^f(ld|st|add|sub|mul|div|sqrt|sin|cos|yl2x|2xm1|ptan|patan)' || true)
    libm=$(printf '%s\n' "$ldout" | grep -c 'libm' || true)
    echo "$b: FMA=$fma hwsqrt=$hws x87=$x87 libm=$libm"
    test "$fma" -eq 0
    test "$hws" -eq 0
    test "$x87" -eq 0
    if [ "$b" != "code/cert_ub" ]; then
      test "$libm" -eq 0
    fi
  done
} | tee results/binary_audit.txt

echo "=== [3/6] Run C99 certifier & sabotage suite + 3-way parity ==="
./code/cert_O0 > results/cert_O0.txt
./code/cert_O2 > results/cert_O2.txt
./code/cert_ub > results/cert_ub.txt
diff -u results/cert_O0.txt results/cert_O2.txt
diff -u results/cert_O2.txt results/cert_ub.txt

./code/cert_O0 --sabotage > results/sabotage_O0.txt
./code/cert_O2 --sabotage > results/sabotage_O2.txt
./code/cert_ub --sabotage > results/sabotage_ub.txt
diff -u results/sabotage_O0.txt results/sabotage_O2.txt
diff -u results/sabotage_O2.txt results/sabotage_ub.txt

grep -q "PWP68 RIGOROUS ZERO-LIBM CERTIFICATE: PASS" results/cert_O2.txt
grep -q "SABOTAGE SUMMARY: 6/6 PAIRED TESTS PASSED" results/sabotage_O2.txt
grep -q "ALL PWP68 SABOTAGE CHECKS PASSED" results/sabotage_O2.txt

{
  echo "FMA=0 hwsqrt=0 x87=0 libm=0 (cert_O0, cert_O2)"
  echo "PARITY_OK: -O0 == -O2 == UBSan+ASan byte-identical (--cert), SHA-256 $(sha256sum results/cert_O2.txt | awk '{print $1}')"
  echo "PARITY_OK: -O0 == -O2 == UBSan+ASan byte-identical (--sabotage, 6/6 paired tests), SHA-256 $(sha256sum results/sabotage_O2.txt | awk '{print $1}')"
} | tee results/parity_summary.txt

echo "=== [4/6] Independent 40-digit mpmath & outward-decimal cross-checks ==="
$PYTHON code/check_mpmath.py | tee results/mpmath_verification.txt
$PYTHON code/check_outward_decimals.py --self-test | tee results/outward_decimals.txt

echo "=== [5/6] Lean 4.36.0 build, leanchecker, and axioms audit ==="
$PYTHON - << 'EOF'
import glob, re, sys
bad = []
for p in sorted(glob.glob("lean/HarmonicShrinkerGap/*.lean") + ["lean/HarmonicShrinkerGap.lean", "lean/AxiomsCheck.lean"]):
    txt = open(p, encoding="utf-8").read()
    txt = re.sub(r"/-.*?-/", " ", txt, flags=re.S)
    txt = re.sub(r"--[^\n]*", " ", txt)
    for kw in ("sorry", "native_decide", "axiom"):
        if re.search(rf"\b{kw}\b", txt):
            bad.append((p, kw))
if bad:
    sys.stderr.write(f"ERROR: Forbidden Lean construct found: {bad}\n")
    sys.exit(1)
print("Lean source scan: 0 sorry, 0 native_decide, 0 axiom declarations")
EOF
(
  cd lean
  lake build
  lake env leanchecker HarmonicShrinkerGap
  lake env lean AxiomsCheck.lean > ../results/lean_axioms.txt
)
if grep -q "sorryAx" results/lean_axioms.txt; then
  echo "ERROR: sorryAx detected in AxiomsCheck output!"
  exit 1
fi
$PYTHON - << 'EOF'
import json, os, re, sys
parsed = {}
for ln in open("results/lean_axioms.txt", encoding="utf-8"):
    s = ln.strip()
    if not s:
        continue
    m1 = re.match(r"^'([^']+)' does not depend on any axioms$", s)
    m2 = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", s)
    if m1:
        parsed[m1.group(1)] = []
    elif m2:
        parsed[m2.group(1)] = [x.strip() for x in m2.group(2).split(",") if x.strip()]
    else:
        sys.stderr.write(f"ERROR: unparsed lean_axioms.txt line: {s!r}\n")
        sys.exit(1)
if len(parsed) != 46:
    sys.stderr.write(f"ERROR: expected 46 declarations in results/lean_axioms.txt, got {len(parsed)}\n")
    sys.exit(1)
ax0 = sum(1 for v in parsed.values() if v == [])
axp = sum(1 for v in parsed.values() if v == ["propext"])
if ax0 != 36 or axp != 10:
    sys.stderr.write(f"ERROR: expected 36 axiom-free + 10 propext-only, got {ax0} + {axp}\n")
    sys.exit(1)
if os.path.exists("paper.json"):
    pj = json.load(open("paper.json", encoding="utf-8"))
    pj_ax = pj["lean_run"]["axioms"]
    pj_th = pj["lean_run"]["comparator"]["theorems"]
    if pj_ax != parsed:
        diffs = [(k, parsed.get(k), pj_ax.get(k)) for k in sorted(set(parsed) | set(pj_ax)) if parsed.get(k) != pj_ax.get(k)]
        sys.stderr.write(f"ERROR: paper.json lean_run.axioms mismatch vs results/lean_axioms.txt: {diffs}\n")
        sys.exit(1)
    if sorted(pj_th) != sorted(parsed) or len(pj_th) != 46:
        sys.stderr.write("ERROR: paper.json lean_run.comparator.theorems mismatch vs results/lean_axioms.txt\n")
        sys.exit(1)
print(f"Lean axioms exact match: {len(parsed)} declarations ({ax0} axiom-free, {axp} propext-only)")
EOF
{
  echo "Lean toolchain: $(cat lean/lean-toolchain)"
  echo "lake build: PASS"
  echo "leanchecker HarmonicShrinkerGap: EXIT 0"
  echo "AxiomsCheck.lean: $(grep -c 'does not depend on any axioms\|depends on axioms:' results/lean_axioms.txt) declarations checked, 0 sorryAx, 0 custom axioms"
} | tee results/lean_verification.txt

echo "=== [6/6] Update and verify results/SHA256SUMS ==="
(
  cd results
  rm -f SHA256SUMS
  sha256sum cert_O0.txt cert_O2.txt cert_ub.txt sabotage_O0.txt sabotage_O2.txt sabotage_ub.txt \
            binary_audit.txt parity_summary.txt mpmath_verification.txt outward_decimals.txt \
            lean_axioms.txt lean_verification.txt \
            > SHA256SUMS
  sha256sum -c SHA256SUMS
)

echo "ALL PWP68 PHASE 1 CHECKS PASSED (EXIT 0)"
