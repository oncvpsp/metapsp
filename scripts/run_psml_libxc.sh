#!/bin/sh
# Test of PSML output for libxc functionals (iexc < 0).
#
# Runs the Si inputs with psfile=psml in tests/run/psml_libxc/, extracts the
# PSML document from each output, validates it with xmllint, prints the
# <exchange-correlation> block, and checks that:
#   - every libxc functional got a name and type (not "unknown")
#   - libxc r2SCAN01 (iexc=-642645) reproduces the internal r2SCAN01 (iexc=5)
#     PSML data (pseudo-energy and all radial functions) to within TOL.
#
# Usage: sh scripts/run_psml_libxc.sh   (from any directory)

# Relative tolerance. With the same smoothing near the nucleus applied to both
# (vout_m), libxc and internal r2SCAN01 PSML data agree to ~1e-6 relative.
TOL=1.0e-5
TESTDIR=$(cd "$(dirname "$0")/../tests" && pwd)
EXE=$TESTDIR/../src/oncvpspm.x
RUNDIR=$TESTDIR/run/psml_libxc
CASES="14_Si_psml 14_Si_libxc_psml 14_Si_libxc_pbe_psml 14_Si_libxc_teter_psml"

# NB: do not call any directory "sr": on case-insensitive file systems it
# matches the "SR" flag file and switches on the scalar-relativistic mode.
mkdir -p "$RUNDIR" || exit 1
cd "$RUNDIR" || exit 1
rm -f SR

nfail=0
fail() { echo "FAIL: $*"; nfail=$((nfail+1)); }

for c in $CASES; do
  cp "$TESTDIR/data/$c.dat" .
  "$EXE" < $c.dat > ${c}_m.out 2>&1
  # PSML document: from the <?xml line to </psml>
  awk '/^<\?xml/{p=1} p{print} /<\/psml>/{p=0}' ${c}_m.out > $c.psml
  echo "=================== $c"
  if [ ! -s $c.psml ]; then fail "$c: no PSML in output"; tail -5 ${c}_m.out; continue; fi
  xmllint --noout $c.psml 2>&1 || fail "$c: PSML is not well-formed XML"
  awk '/<exchange-correlation/{p=1} p{print} /<\/exchange-correlation>/{p=0}' $c.psml
  grep -q '<libxc-info' $c.psml || fail "$c: no libxc-info element"
  grep '<functional' $c.psml | grep -q 'unknown' && fail "$c: functional name/type unknown"
done

echo "=================== libxc r2SCAN01 (-642645) vs internal r2SCAN01 (5)"
python3 -I - 14_Si_libxc_psml.psml 14_Si_psml.psml $TOL <<'EOF' || nfail=$((nfail+1))
import sys, re
a_file, b_file, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
def parse(path):
    txt = open(path).read()
    en = float(re.search(r'pseudo-energy="([^"]+)"', txt).group(1))
    blocks = [[float(x) for x in d.split()] for d in re.findall(r'<data[^>]*>(.*?)</data>', txt, re.S)]
    return en, blocks
(ea, A), (eb, B) = parse(a_file), parse(b_file)
bad = 0
print(f"pseudo-energy  libxc={ea:.10f}  internal={eb:.10f}  diff={ea-eb:.2e}")
if abs(ea - eb) > tol * max(1.0, abs(eb)): bad += 1
if len(A) != len(B):
    print(f"number of data blocks differs: {len(A)} vs {len(B)}"); sys.exit(1)
worst = 0.0
for i, (a, b) in enumerate(zip(A, B)):
    if len(a) != len(b):
        print(f"block {i}: length differs {len(a)} vs {len(b)}"); bad += 1; continue
    scale = max(max(abs(x) for x in b), 1e-30)
    worst = max(worst, max(abs(x - y) for x, y in zip(a, b)) / scale)
print(f"{len(A)} data blocks, max relative difference {worst:.2e} (tol {tol:.0e})")
if worst > tol: bad += 1
print("OK" if bad == 0 else "MISMATCH")
sys.exit(1 if bad else 0)
EOF

echo "==================="
if [ $nfail -eq 0 ]; then echo "ALL PSML LIBXC TESTS PASSED"; else echo "$nfail FAILURE(S)"; fi
exit $nfail
