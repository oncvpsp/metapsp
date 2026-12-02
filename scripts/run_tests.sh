#!/bin/sh
# Run the reference test suite (tests/data/*.dat with a reference output in
# tests/refs and tests/refs_sr) in non-relativistic and scalar-relativistic
# mode, and check for each run that:
#   - the executable exits normally and prints no ERROR
#   - the output is complete (same last line as the reference)
#   - the all-electron total energy agrees with the reference to TOL
#   - three quantities of the pseudopotential construction agree with the
#     reference: the pseudoatom total energy (relative TOL), the highest
#     valence eigenvalue of the reference configuration (TOL_EV, Ha) and the
#     highest bound-state energy from the basis diagonalization with the final
#     pseudopotential in the ghost test (TOL_EB, Ha)
#
# Usage: sh scripts/run_tests.sh   (from any directory; needs src/oncvpspm.x)
# NPROC sets the number of runs done in parallel (default 4).
# Outputs are left in tests/run/nonrel and tests/run/scalarrel.

TOL=1.0e-7
TOL_EV=1.0e-6     # eigenvalues printed with 7 significant digits
TOL_EB=2.0e-6     # ghost-test energies printed with 6 decimals

# prints: pseudoatom total energy, highest valence eigenvalue (last row of the
# "n l MGGA eval <|KE,VLOC,VKB|> delta" table) and E Basis Diag. of the
# highest bound state in the bound-ghost test
diag() {
  awk '/Pseudoatom total energy/ { ep=$NF }
       /<\|KE,VLOC,VKB\|>/ { t=1; next }
       t==1 && NF==0 && seen { t=0 }
       t==1 && NF>=5 { ev=$3; seen=1 }
       /E NL Schr. Eq/ { g=1; next }
       g==1 && /Testing for highly-localized/ { g=0 }
       g==1 && NF==5 { eb=$4 }
       END { print (ep==""?"-":ep), (ev==""?"-":ev), (eb==""?"-":eb) }' "$1" | tr D E
}

# close A B TOL rel|abs: succeeds if A and B are both present and agree
close() {
  awk -v a="$1" -v b="$2" -v t="$3" -v m="$4" \
    'BEGIN{ if (a=="-" || b=="-") exit 1
            d=a-b; if(d<0)d=-d; s=1; if(m=="rel"){s=(b<0?-b:b)}
            exit !(d<=t*s) }'
}

TESTDIR=$(cd "$(dirname "$0")/../tests" && pwd)
EXE=$TESTDIR/../src/oncvpspm.x
NPROC=${NPROC:-4}

# one run, called back through xargs as  sh run_tests.sh __run MODE NAME;
# the result is written to <rundir>/<name>_m.result
if [ "$1" = __run ]; then
  mode=$2; name=$3
  rundir=$TESTDIR/run/$mode
  refdir=$TESTDIR/refs; [ $mode = scalarrel ] && refdir=$TESTDIR/refs_sr
  ref=$refdir/${name}_m.out
  out=$rundir/${name}_m.out
  cp "$TESTDIR/data/$name.dat" "$rundir/"
  # stderr kept apart: gfortran may print notes there at STOP (e.g. about
  # IEEE_DENORMAL on x86) that are not part of the output being checked
  (cd "$rundir" && "$EXE" < $name.dat > ${name}_m.out 2> ${name}_m.err)
  status=$?

  msg=""
  [ $status -ne 0 ] && msg="$msg exit-status=$status"
  grep -q ERROR "$out" && msg="$msg ERROR-in-output"
  last_out=$(awk 'NF{l=$0} END{print l}' "$out")
  last_ref=$(awk 'NF{l=$0} END{print l}' "$ref")
  [ "$last_out" != "$last_ref" ] && msg="$msg incomplete-output"
  e_out=$(awk '/all-electron total energy/{print $NF; exit}' "$out" | tr D E)
  e_ref=$(awk '/all-electron total energy/{print $NF; exit}' "$ref" | tr D E)
  close "${e_out:--}" "${e_ref:--}" $TOL rel \
    || msg="$msg Etot($e_out vs ref $e_ref)"
  set -- $(diag "$out"); ep_out=$1; ev_out=$2; eb_out=$3
  set -- $(diag "$ref"); ep_ref=$1; ev_ref=$2; eb_ref=$3
  close $ep_out $ep_ref $TOL rel    || msg="$msg Epseudo($ep_out vs ref $ep_ref)"
  close $ev_out $ev_ref $TOL_EV abs || msg="$msg eval($ev_out vs ref $ev_ref)"
  close $eb_out $eb_ref $TOL_EB abs || msg="$msg Ebasis($eb_out vs ref $eb_ref)"

  {
    if [ -z "$msg" ]; then
      printf "ok    %-9s %-12s Etot=%s Epseudo=%s eval=%s Ebasis=%s\n" \
        $mode $name "$e_out" $ep_out $ev_out $eb_out
    else
      printf "FAIL  %-9s %-12s%s\n" $mode $name "$msg"
      grep ERROR "$out" | head -3
      head -20 "$rundir/${name}_m.err"
    fi
  } > "$rundir/${name}_m.result"
  exit 0
fi

[ -x "$EXE" ] || { echo "no executable $EXE"; exit 1; }
for mode in nonrel scalarrel; do
  # NB: do not name a directory "sr": on case-insensitive file systems it
  # matches the "SR" flag file that switches on the scalar-relativistic mode.
  rundir=$TESTDIR/run/$mode
  mkdir -p "$rundir" || exit 1
  rm -f "$rundir"/*_m.result "$rundir/SR"
  [ $mode = scalarrel ] && echo SR > "$rundir/SR"
done

for mode in nonrel scalarrel; do
  refdir=$TESTDIR/refs; [ $mode = scalarrel ] && refdir=$TESTDIR/refs_sr
  for ref in "$refdir"/*_m.out; do
    [ -f "$ref" ] && echo "$mode $(basename "$ref" _m.out)"
  done
done | xargs -n 2 -P "$NPROC" sh "$0" __run

nfail=0
for mode in nonrel scalarrel; do
  rundir=$TESTDIR/run/$mode
  refdir=$TESTDIR/refs; [ $mode = scalarrel ] && refdir=$TESTDIR/refs_sr
  for ref in "$refdir"/*_m.out; do
    [ -f "$ref" ] || continue
    res=$rundir/$(basename "$ref" _m.out)_m.result
    if [ -f "$res" ]; then cat "$res"; else echo "FAIL  $mode $(basename "$ref" _m.out) no-result"; fi
    grep -q '^ok' "$res" 2>/dev/null || nfail=$((nfail+1))
  done
  rm -f "$rundir/SR"
done

echo "==================="
if [ $nfail -eq 0 ]; then echo "ALL REFERENCE TESTS PASSED"; else echo "$nfail FAILURE(S)"; fi
exit $nfail
