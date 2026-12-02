#!/bin/sh
# Tests of the libxc functional selection (iexc = -(id1*1000+id2) or -id) and
# of how libxc meta-GGAs reach the output files, on the Si reference input
# (non-relativistic):
#   order   : -645642 and -642645 (r2SCAN01 exchange+correlation in either
#             order) give the same all-electron and pseudoatom energies and
#             the same PSML data (to 1e-6: only the order of the x+c sum
#             differs, rounding then propagates through the SCF), and both
#             PSML files list 645 as exchange and 642 as correlation
#   single  : one id: -645 (r2SCAN01 exchange only) and -242 (TPSSLYP1W, a
#             combined meta-GGA exchange-correlation functional) run, and the
#             PSML lists one functional of the right type
#   writers : psp8 pspxc is the libxc code (-642645 for internal iexc=5) and
#             UPF names r2SCAN01 "R2SCAN01" for 5, -645642 and -642645
#   rejected: functionals the interface cannot treat stop with an ERROR:
#             Laplacian-dependent (r2SCAN-L), hybrid (TPSSh), VV10 (B97M-V),
#             two exchange functionals, and UPF output of a meta-GGA that has
#             no UPF name (r2SCAN)
#
# Usage: sh scripts/run_libxc_xc_tests.sh   (from any directory)
# NPROC sets the number of parallel runs (default 4).
# Outputs are left in tests/run/libxc_xc/<case>.

TESTDIR=$(cd "$(dirname "$0")/../tests" && pwd)
EXE=$TESTDIR/../src/oncvpspm.x
ROOT=$TESTDIR/run/libxc_xc
NPROC=${NPROC:-4}

# case name, iexc, psfile
CASES='
order_xc      -645642 psml
order_cx      -642645 psml
single_x      -645    psml
single_xc     -242    psml
upf_internal  5       upf
upf_xc        -645642 upf
upf_cx        -642645 upf
psp8_internal 5       psp8
psp8_cx       -642645 psp8
psp8_xc       -645642 psp8
rej_lapl      -718719 none
rej_hybrid    -457    none
rej_vv10      -254    none
rej_xx        -645497 none
rej_upf       -497498 upf
'

# one run: called back through xargs as  sh run_libxc_xc_tests.sh __run NAME IEXC PSFILE
if [ "$1" = __run ]; then
  dir=$ROOT/$2
  mkdir -p "$dir" || exit 1
  awk -v f=$3 -v p=$4 '/^ *#/{print; next} {n++} n==1{$5=f; $6=p; NF=6} {print}' \
    "$TESTDIR/data/14_Si.dat" > "$dir/in.dat"
  (cd "$dir" && "$EXE" < in.dat > out 2> err)
  echo $? > "$dir/status"
  # PSML document: from the <?xml line to </psml>
  awk '/^<\?xml/{p=1} p{print} /<\/psml>/{p=0}' "$dir/out" > "$dir/psml"
  exit 0
fi

[ -x "$EXE" ] || { echo "no executable $EXE"; exit 1; }
mkdir -p "$ROOT" || exit 1
echo "$CASES" | awk 'NF==3' | xargs -n 3 -P "$NPROC" sh "$0" __run

nfail=0
pass() { printf "ok    %-14s %s\n" "$1" "$2"; }
fail() { printf "FAIL  %-14s %s\n" "$1" "$2"; nfail=$((nfail+1)); }
out() { echo "$ROOT/$1/out"; }
etot() { awk '/all-electron total energy/{print $NF; exit}' "$(out $1)" | tr D E; }
epseudo() { awk '/Pseudoatom total energy/{print $NF}' "$(out $1)"; }
# completed: exit 0, no ERROR, pseudopotential built
completed() {
  [ "$(cat "$ROOT/$1/status")" = 0 ] && ! grep -q ERROR "$(out $1)" \
    && grep -q 'Pseudoatom total energy' "$(out $1)"
}
# functionals listed in the PSML libxc-info, as "id:type" sorted (elements
# may be wrapped over several lines)
psml_funcs() {
  python3 -I -c '
import re, sys
txt = open(sys.argv[1]).read()
f = sorted(re.search(r"id=\"(\d+)\"", e).group(1) + ":" + re.search(r"type=\"([^\"]*)\"", e).group(1)
           for e in re.findall(r"<functional\s[^>]*>", txt, re.S))
print(" ".join(f) + " ")' "$ROOT/$1/psml" | tr -d '\n'
}

# ---- order
for c in order_xc order_cx; do completed $c || fail $c "did not complete"; done
a=$(etot order_xc); b=$(etot order_cx)
awk -v a="$a" -v b="$b" 'BEGIN{d=a-b; if(d<0)d=-d; s=(b<0?-b:b); exit !(a!="" && d<=1e-9*s)}' \
  && pass order "Etot $a = $b" || fail order "Etot $a vs $b"
a=$(epseudo order_xc); b=$(epseudo order_cx)
[ -n "$a" ] && [ "$a" = "$b" ] && pass order "Epseudo $a = $b" || fail order "Epseudo $a vs $b"
python3 -I - "$ROOT/order_xc/psml" "$ROOT/order_cx/psml" <<'EOF' \
  && pass order "PSML data agree" || fail order "PSML data differ"
import sys, re
def blocks(path):
    txt = open(path).read()
    return [[float(x) for x in d.split()] for d in re.findall(r'<data[^>]*>(.*?)</data>', txt, re.S)]
A, B = blocks(sys.argv[1]), blocks(sys.argv[2])
ok = len(A) == len(B) > 0 and all(len(a) == len(b) for a, b in zip(A, B))
worst = max((abs(x - y) / max(max(abs(v) for v in b), 1e-30)
             for a, b in zip(A, B) for x, y in zip(a, b)), default=1.0) if ok else 1.0
print(f"      {len(A)} PSML data blocks, max relative difference {worst:.1e}")
sys.exit(0 if ok and worst <= 1e-6 else 1)
EOF
for c in order_xc order_cx; do
  f=$(psml_funcs $c)
  [ "$f" = "642:correlation 645:exchange " ] && pass $c "PSML functionals: $f" \
    || fail $c "PSML functionals: '$f'"
done

# ---- single functional ids
completed single_x && [ "$(psml_funcs single_x)" = "645:exchange " ] \
  && pass single_x "exchange only, PSML: $(psml_funcs single_x)" \
  || fail single_x "PSML: '$(psml_funcs single_x)'"
completed single_xc && [ "$(psml_funcs single_xc)" = "242:exchange-correlation " ] \
  && pass single_xc "combined XC, PSML: $(psml_funcs single_xc)" \
  || fail single_xc "PSML: '$(psml_funcs single_xc)'"

# ---- writers
for c in upf_internal upf_xc upf_cx; do
  completed $c && grep -q 'functional="R2SCAN01"' "$(out $c)" \
    && pass $c 'UPF functional="R2SCAN01"' || fail $c "UPF functional name"
done
for p in "psp8_internal -642645" "psp8_cx -642645" "psp8_xc -645642"; do
  set -- $p
  x=$(awk '/pspcod,pspxc/{print $2; exit}' "$(out $1)")
  completed $1 && [ "$x" = "$2" ] && pass $1 "psp8 pspxc=$x" || fail $1 "psp8 pspxc=$x, expected $2"
done

# ---- rejected functionals: clean ERROR message
for p in "rej_lapl:depends on the Laplacian" "rej_hybrid:no hybrids" \
         "rej_vv10:needs VV10" "rej_xx:not one exchange and one correlation" \
         "rej_upf:unsupported for UPF output"; do
  c=${p%%:*}; m=${p#*:}
  grep "^ERROR" "$(out $c)" | grep -q "$m" \
    && pass $c "$(grep -m1 '^ERROR' "$(out $c)" | cut -c1-90)" \
    || fail $c "expected an ERROR containing '$m'"
done

echo "==================="
if [ $nfail -eq 0 ]; then echo "ALL LIBXC XC SELECTION TESTS PASSED"; else echo "$nfail FAILURE(S)"; fi
exit $nfail
