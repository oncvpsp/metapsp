#!/bin/sh
# Run the reference inputs (tests/data) with a set of libxc functionals, in
# non-relativistic and scalar-relativistic mode, and check for each run that
#   - the executable exits normally (with -ffpe-trap builds: no invalid,
#     overflow or division by zero) and prints no ERROR
#   - the all-electron SCF and the pseudopotential construction complete
#   - for libxc r2SCAN01 (-645642): the all-electron total energy agrees with
#     the reference outputs of the internal r2SCAN01 (iexc=5) to TOL
#
# Usage: sh scripts/run_libxc_matrix.sh [quick|full]    (default: quick)
#   quick: 4 atoms (C, Si, Cu, Bi) x LDA, PBE, TPSS, r2SCAN01, r2SCAN, both modes
#   full : all 12 reference atoms x LDA, PBE, TPSS, revTPSS, r2SCAN01, r2SCAN,
#          r++SCAN, both modes, and rSCAN non-relativistic
#   both levels also run Bi with SCAN (non-relativistic only), which converges
#   for this input although its projectors are very wiggly
# NPROC sets the number of parallel runs (default 4).
# Outputs are left in tests/run/libxc_matrix/<mode>/<atom>_<iexc>.

TOL=1.0e-7
TESTDIR=$(cd "$(dirname "$0")/../tests" && pwd)
EXE=$TESTDIR/../src/oncvpspm.x
ROOT=$TESTDIR/run/libxc_matrix
NPROC=${NPROC:-4}

# one run: called back through xargs as  sh run_libxc_matrix.sh __run MODE IEXC ATOM
if [ "$1" = __run ]; then
  mode=$2; iexc=$3; atom=$4
  dir=$ROOT/$mode/${atom}_$iexc
  mkdir -p "$dir" || exit 1
  # NB: the scalar-relativistic switch is a file named SR in the run directory
  # (do not name a directory "sr": case-insensitive file systems)
  [ $mode = scalarrel ] && echo SR > "$dir/SR"
  # set iexc and psfile=none on the first non-comment line (the atom line)
  awk -v f=$iexc '/^ *#/{print; next} {n++} n==1{$5=f; $6="none"; NF=6} {print}' \
    "$TESTDIR/data/$atom.dat" > "$dir/in.dat"
  (cd "$dir" && "$EXE" < in.dat > out 2> err)
  status=$?

  msg=""
  [ $status -ne 0 ] && msg="$msg exit-status=$status"
  grep -q ERROR "$dir/out" && msg="$msg ERROR-in-output"
  grep -q "Pseudoatom total energy" "$dir/out" || msg="$msg incomplete-output"
  e_out=$(awk '/all-electron total energy/{print $NF; exit}' "$dir/out" | tr D E)
  if [ $iexc = -645642 ]; then
    refdir=$TESTDIR/refs; [ $mode = scalarrel ] && refdir=$TESTDIR/refs_sr
    e_ref=$(awk '/all-electron total energy/{print $NF; exit}' "$refdir/${atom}_m.out" | tr D E)
    awk -v a="$e_out" -v b="$e_ref" -v t=$TOL \
        'BEGIN{d=a-b; if(d<0)d=-d; s=(b<0?-b:b); exit !(a!="" && d<=t*s)}' \
      || msg="$msg Etot($e_out vs internal r2SCAN01 $e_ref)"
  fi
  if [ -z "$msg" ]; then
    printf "ok    %-9s %-11s %-8s Etot=%s\n" $mode $atom $iexc "$e_out"
  else
    printf "FAIL  %-9s %-11s %-8s%s\n" $mode $atom $iexc "$msg"
  fi
  exit 0
fi

level=${1:-quick}
# libxc iexc = -(id1*1000+id2):
LDA=-1012          # LDA_X + LDA_C_PW
PBE=-101130        # GGA_X_PBE + GGA_C_PBE
TPSS=-202231       # MGGA_X_TPSS + MGGA_C_TPSS
REVTPSS=-212241    # MGGA_X_REVTPSS + MGGA_C_REVTPSS
R2SCAN01=-645642   # MGGA_X_R2SCAN01 + MGGA_C_R2SCAN01 (= internal iexc=5)
R2SCAN=-497498     # MGGA_X_R2SCAN + MGGA_C_R2SCAN
RPPSCAN=-648649    # MGGA_X_RPPSCAN + MGGA_C_RPPSCAN (r++SCAN)
RSCAN=-493494      # MGGA_X_RSCAN + MGGA_C_RSCAN
SCAN=-263267       # MGGA_X_SCAN + MGGA_C_SCAN

case $level in
  quick)
    atoms="06_C_ae 14_Si 29_Cu 83_Bi_d1"
    funcs="$LDA $PBE $TPSS $R2SCAN01 $R2SCAN"
    extra="nonrel $SCAN 83_Bi_d1" ;;
  full)
    atoms=$(cd "$TESTDIR/refs" && ls *_m.out | sed 's/_m\.out$//')
    funcs="$LDA $PBE $TPSS $REVTPSS $R2SCAN01 $R2SCAN $RPPSCAN"
    extra="nonrel $SCAN 83_Bi_d1"
    for a in $atoms; do extra="$extra nonrel $RSCAN $a"; done ;;
  *) echo "usage: sh $0 [quick|full]"; exit 2 ;;
esac

[ -x "$EXE" ] || { echo "no executable $EXE"; exit 1; }
mkdir -p "$ROOT" || exit 1
log=$ROOT/results.txt
{
  for mode in nonrel scalarrel; do for f in $funcs; do for a in $atoms; do
    echo "$mode $f $a"
  done; done; done
  echo $extra | xargs -n 3 echo
} | xargs -n 3 -P "$NPROC" sh "$0" __run > "$log"

sort -b -k2,2 -k3,3 -k4,4 "$log"
nrun=$(grep -c . "$log")
nfail=$(grep -c '^FAIL' "$log")
echo "==================="
if [ $nfail -eq 0 ]; then echo "ALL $nrun LIBXC MATRIX RUNS PASSED"; else echo "$nfail of $nrun LIBXC MATRIX RUN(S) FAILED"; fi
exit $nfail
