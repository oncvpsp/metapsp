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
#   - the well states (unbound projector reference states) have the same
#     principal quantum numbers n as in the reference and their half-point
#     radii agree to TOL_WR (bohr, printed with 4 decimals)
#
# Usage: sh scripts/run_tests.sh   (from any directory; needs src/oncvpspm.x)
# NPROC sets the number of runs done in parallel (default 4).
# Outputs are left in tests/run/nonrel and tests/run/scalarrel.
#
# sh scripts/run_tests.sh cnf  runs instead the inputs with test
# configurations (transferability tests) that have a reference output in
# tests/refs_cnf and tests/refs_sr_cnf; outputs go to tests/run_cnf. In
# addition to the checks above, each test configuration must give output
# (no "WARNING no output for configuration"), and its all-electron and
# pseudoatom total energies (AE_tst, PS_tst) must agree with the reference
# to TOL_CNF (relative).
#
# The programs run with -o <name>_m, so the pseudopotential files are written to
# <name>_m.psp8, <name>_m.upf, <name>_m.psml.  Where the reference directory has
# <name>_m.psp8 or <name>_m.upf, every number of the new file must agree with it
# to TOL_PSP (absolute or relative; the generation dates are skipped), the
# values at r = 0 to TOL_PSP0 (they are extrapolated to the origin, which
# amplifies the rounding differences between platforms); where it
# has <name>_m.psml, a complete PSML file must be written (not compared: it holds
# a date and a random uuid).

TOL=1.0e-7
TOL_EV=1.0e-6     # eigenvalues printed with 7 significant digits
TOL_EB=2.0e-6     # ghost-test energies printed with 6 decimals
TOL_CNF=1.0e-7    # test-configuration total energies (9 significant digits)
TOL_PSP=1.0e-6    # psp8/UPF files, every value: abs or rel
TOL_PSP0=1.0e-4   # psp8/UPF files, values at r = 0 (extrapolated): abs or rel
TOL_WR=2.0e-4     # well-state half-point radii (4 decimals)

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

# pspnum FILE: all numbers of a psp8 / UPF file, one per line, each followed
# by a flag: 1 for a value at r = 0 (psp8: the data rows "1  0.0 ..."; UPF:
# the first number of a radial data block), else 0.  Words, XML tags and the
# generation dates (psp8 pspd, UPF date=) are skipped
pspnum() {
  awk '/zatom,zion,pspd/{print $1, 0; print $2, 0; next}
       /^ *date=/{next}
       /<PP_/ && /type="real"/ && !/<PP_R / && !/<PP_RAB/ {first=1; next}
       $1=="1" && $2 ~ /^0\.0+E\+00$/ {print $1, 0; print $2, 0
         for(i=3;i<=NF;i++){x=$i; gsub(/[Dd]/,"E",x); print x, 1}; next}
       {gsub(/[<>="]/," "); for(i=1;i<=NF;i++) if($i ~ /^[-+]?[0-9]*\.?[0-9]+([EeDd][-+]?[0-9]+)?$/){x=$i; gsub(/[Dd]/,"E",x); print x, (first?1:0); first=0}}' "$1"
}
# pspcmp NEW REF TOL TOL0: number of values that differ by more than TOL
# (TOL0 for the values at r = 0) both absolutely and relatively, or "count"
# if the numbers of values differ
pspcmp() {
  pspnum "$1" > "$1.num"; pspnum "$2" > "$1.refnum"
  if [ $(wc -l < "$1.num") -ne $(wc -l < "$1.refnum") ]; then echo count
  else
    paste "$1.num" "$1.refnum" | awk -v t=$3 -v t0=$4 '{d=$1-$3; if(d<0)d=-d; a=$3; if(a<0)a=-a;
      tt=($4==1?t0:t); if(d>tt && d>tt*a) n++} END{print n+0}'
  fi
  rm -f "$1.num" "$1.refnum"
}

# close A B TOL rel|abs: succeeds if A and B are both present and agree
close() {
  awk -v a="$1" -v b="$2" -v t="$3" -v m="$4" \
    'BEGIN{ if (a=="-" || b=="-") exit 1
            d=a-b; if(d<0)d=-d; s=1; if(m=="rel"){s=(b<0?-b:b)}
            exit !(d<=t*s) }'
}

# wellst FILE: n and half-point radius of each well state, in output order
wellst() {
  awk '/Wellstate for/ { n=$NF; w=1; next }
       w && /half-point radius =/ { printf " %s %s", n, $NF; w=0 }' "$1"
}

# cnfe FILE: prints the AE_tst and PS_tst energies of all test configurations
cnfe() {
  awk '/AE_ref=/ && !tb { printf " %s", $4 } /PS_ref=/ { printf " %s", $4 }
       /tau-based kinetic/ { tb=1; next } tb && /AE_ref=/ { tb=0 }
       /PSP excitation error/ { tb=0 }' "$1" | tr D E
}

TESTDIR=$(cd "$(dirname "$0")/../tests" && pwd)
EXE=$TESTDIR/../src/oncvpspm.x
NPROC=${NPROC:-4}

# test suite: default, or "cnf" for the inputs with test configurations
SUITE=default
if [ "$1" = cnf ]; then SUITE=cnf; shift; fi
if [ "$1" = __run ] && [ "$4" = cnf ]; then SUITE=cnf; fi
RUNTOP=$TESTDIR/run; REFNR=refs; REFSR=refs_sr
if [ $SUITE = cnf ]; then RUNTOP=$TESTDIR/run_cnf; REFNR=refs_cnf; REFSR=refs_sr_cnf; fi

# one run, called back through xargs as  sh run_tests.sh __run MODE NAME;
# the result is written to <rundir>/<name>_m.result
if [ "$1" = __run ]; then
  mode=$2; name=$3
  rundir=$RUNTOP/$mode
  refdir=$TESTDIR/$REFNR; [ $mode = scalarrel ] && refdir=$TESTDIR/$REFSR
  ref=$refdir/${name}_m.out
  out=$rundir/${name}_m.out
  cp "$TESTDIR/data/$name.dat" "$rundir/"
  # stderr kept apart: gfortran may print notes there at STOP (e.g. about
  # IEEE_DENORMAL on x86) that are not part of the output being checked
  rm -f "$rundir/${name}_m.psp8" "$rundir/${name}_m.upf" "$rundir/${name}_m.psml"
  (cd "$rundir" && "$EXE" -o ${name}_m < $name.dat > ${name}_m.out 2> ${name}_m.err)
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
  # pseudopotential files
  for ext in psp8 upf; do
    [ -f "$refdir/${name}_m.$ext" ] || continue
    if [ -f "$rundir/${name}_m.$ext" ]; then
      n=$(pspcmp "$rundir/${name}_m.$ext" "$refdir/${name}_m.$ext" $TOL_PSP $TOL_PSP0)
      [ "$n" != 0 ] && msg="$msg $ext-file($n values beyond $TOL_PSP / $TOL_PSP0 at r=0)"
    else
      msg="$msg no-$ext-file"
    fi
  done
  if [ -f "$refdir/${name}_m.psml" ]; then
    grep -q '</psml>' "$rundir/${name}_m.psml" 2>/dev/null || msg="$msg no-complete-psml-file"
  fi
  w_out=$(wellst "$out"); w_ref=$(wellst "$ref")
  set -- $w_out; nw_out=$#
  set -- $w_ref; nw_ref=$#
  if [ $nw_out -ne $nw_ref ]; then
    msg="$msg wellstates($((nw_out/2)) vs ref $((nw_ref/2)))"
  else
    set -- $w_out; i=0
    for r in $w_ref; do
      i=$((i+1)); eval "o=\${$i}"
      if [ $((i%2)) -eq 1 ]; then
        [ "$o" = "$r" ] || msg="$msg well-n[$(((i+1)/2))]($o vs ref $r)"
      else
        close $o $r $TOL_WR abs || msg="$msg well-r[$((i/2))]($o vs ref $r)"
      fi
    done
  fi

  if [ $SUITE = cnf ]; then
    grep -q "WARNING no output for configuration" "$out" \
      && msg="$msg test-configuration-failed"
    c_out=$(cnfe "$out"); c_ref=$(cnfe "$ref")
    set -- $c_ref; n_ref=$#
    set -- $c_out; n_out=$#
    if [ $n_out -ne $n_ref ] || [ $n_ref -eq 0 ]; then
      msg="$msg cnf-count($n_out vs ref $n_ref)"
    else
      i=0
      for r in $c_ref; do
        i=$((i+1)); eval "o=\${$i}"
        close $o $r $TOL_CNF rel || msg="$msg cnfE[$i]($o vs ref $r)"
      done
    fi
    ncnf_ok=$((n_ref/2))
  fi

  {
    if [ -z "$msg" ]; then
      printf "ok    %-9s %-12s Etot=%s Epseudo=%s eval=%s Ebasis=%s\n" \
        $mode $name "$e_out" $ep_out $ev_out $eb_out
      [ $SUITE = cnf ] && printf "      %d test configurations (incl. reference) agree\n" $ncnf_ok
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
  rundir=$RUNTOP/$mode
  mkdir -p "$rundir" || exit 1
  rm -f "$rundir"/*_m.result "$rundir/SR"
  [ $mode = scalarrel ] && echo SR > "$rundir/SR"
done

for mode in nonrel scalarrel; do
  refdir=$TESTDIR/$REFNR; [ $mode = scalarrel ] && refdir=$TESTDIR/$REFSR
  for ref in "$refdir"/*_m.out; do
    [ -f "$ref" ] && echo "$mode $(basename "$ref" _m.out) $SUITE"
  done
done | xargs -n 3 -P "$NPROC" sh "$0" __run

nfail=0
for mode in nonrel scalarrel; do
  rundir=$RUNTOP/$mode
  refdir=$TESTDIR/$REFNR; [ $mode = scalarrel ] && refdir=$TESTDIR/$REFSR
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
