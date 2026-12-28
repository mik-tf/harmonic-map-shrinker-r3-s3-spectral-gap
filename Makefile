# Reproducible build and verification Makefile for PWP #68
# (First Excited Corotational Harmonic-Map Shrinker R^3 -> S^3, lambda_2 > 0.4)

CC      := gcc
PYTHON  := python3
CFLAGS_BASE := -std=c99 -pedantic-errors -Wall -Wextra -Werror \
               -fno-fast-math -ffp-contract=off -frounding-math \
               -mno-fma -mno-80387 -fno-builtin

BIN_O0  := code/cert_O0
BIN_O2  := code/cert_O2
BIN_UB  := code/cert_ub

.PHONY: all build audit cert sabotage parity verify-mpmath verify-decimals verify-lean figures check-sums verify clean

all: build audit cert sabotage parity

build: $(BIN_O0) $(BIN_O2) $(BIN_UB)

$(BIN_O0): code/cert_shrinker_s3.c code/pwp68_interval.h
	$(CC) $(CFLAGS_BASE) -O0 -o $@ code/cert_shrinker_s3.c

$(BIN_O2): code/cert_shrinker_s3.c code/pwp68_interval.h
	$(CC) $(CFLAGS_BASE) -O2 -o $@ code/cert_shrinker_s3.c

$(BIN_UB): code/cert_shrinker_s3.c code/pwp68_interval.h
	$(CC) $(CFLAGS_BASE) -O1 -fsanitize=undefined,address -fno-sanitize-recover=all -o $@ code/cert_shrinker_s3.c

audit: build
	@set -e; \
	for b in $(BIN_O0) $(BIN_O2) $(BIN_UB); do \
	  mnem=$$(objdump -d "$$b" | awk -F '\t' 'NF >= 3 { split($$3, a, /[[:space:]]+/); print a[1] }'); \
	  ldout=$$(ldd "$$b"); \
	  fma=$$(printf '%s\n' "$$mnem" | grep -cE '^v?(fmadd|fmsub|fnmadd|fnmsub|fmaddsub|fmsubadd)' || true); \
	  hws=$$(printf '%s\n' "$$mnem" | grep -cE '^v?sqrt(sd|ss|pd|ps)' || true); \
	  x87=$$(printf '%s\n' "$$mnem" | grep -cE '^f(ld|st|add|sub|mul|div|sqrt|sin|cos|yl2x|2xm1|ptan|patan)' || true); \
	  libm=$$(printf '%s\n' "$$ldout" | grep -c 'libm' || true); \
	  echo "$$b: FMA=$$fma hwsqrt=$$hws x87=$$x87 libm=$$libm"; \
	  test "$$fma" -eq 0; \
	  test "$$hws" -eq 0; \
	  test "$$x87" -eq 0; \
	  if [ "$$b" != "$(BIN_UB)" ]; then test "$$libm" -eq 0; fi; \
	done

cert: $(BIN_O2)
	./$(BIN_O2)

sabotage: $(BIN_O2)
	./$(BIN_O2) --sabotage

parity: build
	@set -e; \
	./$(BIN_O0) > results/cert_O0.txt; \
	./$(BIN_O2) > results/cert_O2.txt; \
	./$(BIN_UB) > results/cert_ub.txt; \
	diff -u results/cert_O0.txt results/cert_O2.txt; \
	diff -u results/cert_O2.txt results/cert_ub.txt; \
	./$(BIN_O0) --sabotage > results/sabotage_O0.txt; \
	./$(BIN_O2) --sabotage > results/sabotage_O2.txt; \
	./$(BIN_UB) --sabotage > results/sabotage_ub.txt; \
	diff -u results/sabotage_O0.txt results/sabotage_O2.txt; \
	diff -u results/sabotage_O2.txt results/sabotage_ub.txt; \
	sha256sum results/cert_O2.txt results/sabotage_O2.txt; \
	echo "PARITY -O0 == -O2 == UBSan+ASan (cert & sabotage): BYTE-IDENTICAL PASS"

verify-mpmath:
	$(PYTHON) code/check_mpmath.py

verify-decimals:
	$(PYTHON) code/check_outward_decimals.py

verify-lean:
	@set -e; \
	cd lean && lake build && \
	lake env leanchecker HarmonicShrinkerGap && \
	lake env lean AxiomsCheck.lean

figures:
	$(PYTHON) figures/make_figures.py

check-sums:
	cd results && sha256sum -c SHA256SUMS

verify:
	./verify.sh

clean:
	rm -f $(BIN_O0) $(BIN_O2) $(BIN_UB)
