#!/bin/bash
# Synthetic shapes with N points (default 12800), seeds 1 to NUAGES (clouds of shapes/export_shapes.py;
# gentle ellipsoid: gener-points -dist r, seeds 40000 + i), reference version of the radial filter.
#   [N=204800] bash mb_fN.sh dist    distances per point (radial, M&B exact), survivors, shares, eliminations
#   [N=204800] bash mb_fN.sh temps   CPU times of the radial filter, of peled (hybrid) and of M&B exact,
#                                    on an idle machine
# N = 12800: 16 clouds, 24 series; N >= 204800: 8 clouds, 20 series (without the lines, the sphere of
#   'ring' and the antipodal caps).
# Series = <folder>/<shape> under $PTS (default pts/f<N> beside the binaries), clouds <series>_<N>_s<i>.pts,
#   i = 0 .. NUAGES-1: vol (3D volumes), surf (surfaces, W = 0), prisme (prisms, Z_height = 'circ').
# N >= 1638400: 8 clouds, 18 series (without the cone skin, measured by mb_formes.sh, and the Reuleaux
#   spindle); M&B exact only on the series where it is linear (EXACT_SAUF: the 7 others).
# M&B exact: 5 runs, a single one from EXACT_UN points on (too long); none on EXACT_SAUF.
#   EXACT_SAUF= (empty): M&B exact on every series, even at 1 638 400.
# METHODES: measured methods, among pipeline peled exact (default: the three), e.g.
#   N=1638400 SERIES="prisme/triangle" EXACT_SAUF= METHODES="exact" bash mb_fN.sh temps
# Settings of the radial filter: the defaults (every PIPELINE_* variable removed; the dist pass checks
#   the pipeline_blocks line of each cloud). Resume: a measurement already done is not redone.
# Outputs in the current folder: mb_f<N>_dist.tsv, mb_f<N>_temps.tsv, mb_f<N>_log.txt (column names and
#   labels in French, read by analysis/).
# One instance at a time, and nothing else heavy meanwhile (common lock mb_sphere_dist.lock).
MODE=${1:-}
unset PIPELINE_ORDER PIPELINE_ORDER_B PIPELINE_PHI PIPELINE_K PIPELINE_K_MX \
      PIPELINE_COMPACT_F PIPELINE_COMPACT_HOLES PIPELINE_COPY
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)   # folder of the script (= folder of the binaries), on any machine
BIN=${BIN:-$HERE}
N=${N:-12800}
EXACT_UN=${EXACT_UN:-204800}   # practical value, tunable: from this size on, M&B exact with 1 run
if [ $N -ge 1638400 ]; then
  NUAGES=${NUAGES:-8}
  SERIES=${SERIES:-"vol/Gaussian vol/square vol/tetrahedron vol/octahedron vol/cone vol/disk \
surf/cube_peau surf/faces surf/octaedre_peau surf/ellipsoide surf/sphere_tetra \
prisme/disk prisme/triangle prisme/hexagon prisme/ring prisme/triangle_creux prisme/hexagone_creux prisme/reuleaux"}
  # M&B exact quadratic on these series: too long at this size (about 20 min per cloud or more)
  EXACT_SAUF=${EXACT_SAUF-"vol/tetrahedron vol/cone surf/faces surf/sphere_tetra prisme/triangle prisme/triangle_creux prisme/reuleaux"}
fi
if [ $N -ge 204800 ]; then
  NUAGES=${NUAGES:-8}
  SERIES=${SERIES:-"vol/Gaussian vol/square vol/tetrahedron vol/octahedron vol/cone vol/disk \
surf/cube_peau surf/faces surf/octaedre_peau surf/cone_creux surf/reuleaux_rev surf/ellipsoide surf/sphere_tetra \
prisme/disk prisme/triangle prisme/hexagon prisme/ring prisme/triangle_creux prisme/hexagone_creux prisme/reuleaux"}
fi
NUAGES=${NUAGES:-16}
EXACT_SAUF=${EXACT_SAUF:-}   # series without M&B exact (names separated by spaces)
SERIES=${SERIES:-"vol/Gaussian vol/square vol/tetrahedron vol/octahedron vol/cone vol/disk \
surf/cube_peau surf/faces surf/octaedre_peau surf/cone_creux surf/ring surf/reuleaux_rev surf/ellipsoide \
surf/sphere_tetra surf/sphere_paires surf/cercle surf/cercle_apex \
prisme/disk prisme/triangle prisme/hexagon prisme/ring prisme/triangle_creux prisme/hexagone_creux prisme/reuleaux"}
KTEMPS=5           # timed runs per cloud and per method
# Measured methods: subset of "pipeline peled exact"; default: the three.
METHODES=${METHODES:-"pipeline peled exact"}
for m in $METHODES; do
  case $m in pipeline|peled|exact) ;; *) echo "unknown method: $m (expected pipeline, peled, exact): stop." >&2; exit 2;; esac
done
veut() { case " $METHODES " in *" $1 "*) return 0;; esac; return 1; }   # $1 method: requested?
vp=0; veut pipeline && vp=1; vl=0; veut peled && vl=1; ve=0; veut exact && ve=1   # 1 if the method is requested
[ $((vp + vl + ve)) -gt 0 ] || { echo "METHODES empty: stop." >&2; exit 2; }
EVAL=$BIN/test-diameter-eval      # times: no counters
STATS=$BIN/test-diameter-stats    # D/N of M&B exact: -D_STATS_
PSTATS=$BIN/test-diameter-pstats  # D/N and counters of the radial filter: -D_PIPELINE_STATS_
D=${PTS:-$BIN/pts/f$N}
DIST=mb_f${N}_dist.tsv
TEMPS=mb_f${N}_temps.tsv
LOG=mb_f${N}_log.txt
DEFAUTS="order_b=1024 k_mx=R256 compact_f=8 compact_holes=0.25 copy=0.2"

case $MODE in dist|temps) ;; *) echo "usage: [N=...] [SERIES=...] [PTS=...] [METHODES=...] bash mb_fN.sh dist|temps" >&2; exit 2;; esac

exec 9> mb_sphere_dist.lock
flock -n 9 || { echo "another measurement is running (lock mb_sphere_dist.lock): stop." >&2; exit 1; }

verifie() {   # $1 binary: stop if missing or older than the reference version
  [ -x "$1" ] || { echo "$1 missing or not executable: stop." >&2; exit 1; }
  grep -q "PIPELINE_COPY must be" "$1" && grep -q "PIPELINE_K_MX (or PIPELINE_K)" "$1" \
    || { echo "$1 older than the reference version (PIPELINE_COPY or PIPELINE_K_MX missing): stop." >&2; exit 1; }
}
if [ $MODE = dist ]; then
  verifie $STATS; verifie $PSTATS
  grep -q "average complexity" $STATS || { echo "$STATS is not compiled with -D_STATS_: stop." >&2; exit 1; }
  grep -q "pipeline_stats N=" $PSTATS || { echo "$PSTATS is not compiled with -D_PIPELINE_STATS_: stop." >&2; exit 1; }
else
  verifie $EVAL
  grep -q "pipeline_stats N=" $EVAL && { echo "$EVAL compiled with -D_PIPELINE_STATS_ (times biased): stop." >&2; exit 1; }
fi

fichier() { echo "$D/$1_${N}_s$2.pts"; }   # $1 series  $2 cloud number
avec_exact() { case " $EXACT_SAUF " in *" $1 "*) return 1;; esac; return 0; }   # $1 series: M&B exact measured?
opt_meth() { case $1 in exact) echo "-meth exact";; peled) echo "-meth peled -upd max-exact";; pipeline) echo "-meth pipeline";; esac; }

declare -A FAIT
charge() {  # $1 output file, $2 number of key columns
  [ -f "$1" ] || return
  while IFS=$'\t' read -r -a c; do
    [ "${c[0]}" = serie ] && continue
    FAIT["$(IFS=$'\t'; echo "${c[*]:0:$2}")"]=1
  done < "$1"
}

m=0
for s in $SERIES; do for ((i = 0; i < NUAGES; i++)); do
  p=$(fichier $s $i); [ -f "$p" ] || { echo "MISSING: $p" | tee -a $LOG; m=$((m+1)); }
done; done
[ $m -eq 0 ] || { echo "$m files missing: stop." >&2; exit 1; }

dist_pipeline() {   # $1 series  $2 cloud: one pipeline line in $DIST
  local key out blk st sq
  key="$1"$'\t'"$2"$'\t'pipeline
  [ -n "${FAIT[$key]:-}" ] && return
  out=$($PSTATS -mode eval -meth pipeline -pts $(fichier $1 $2) -trials 1 2>&1)
  blk=$(echo "$out" | grep "^pipeline_blocks " | head -1)
  st=$(echo "$out" | grep "^pipeline_stats " | head -1)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$blk" ] || [ -z "$st" ] || [ -z "$sq" ]; then
    echo "FAILED: dist $1 $2 pipeline" | tee -a $LOG; return
  fi
  case "$blk " in *" $DEFAUTS "*) ;; *) echo "SETTINGS: $1 $2 : $blk" | tee -a $LOG; return;; esac
  # D/N = (md_dist + mx_dist) / N; shares: MiniDisk, filter (first one + compactions), search of C
  # (lazy_tested), search of D (the rest); survivors of the first filter ("-" if MiniDisk suffices);
  # eliminated, as a fraction of N: first filter, compactions, on the fly, C one by one, local neighbourhood
  echo -e "$key\t$(awk -v s="$st" -v sq="$sq" '
    function f(k,  a){ if (match(s, " " k "=[^ ]*")) { a = substr(s, RSTART + length(k) + 2, RLENGTH - length(k) - 2); return a + 0 } return 0 }
    BEGIN {
      n = f("N"); md = f("md_dist"); mx = f("mx_dist"); f0 = f("d_filter0"); rc = f("d_recalls"); c = f("lazy_tested")
      er = f("elim_radial"); err = f("elim_radial_recalls")
      surv = f("mx_run") ? sprintf("%.6f", (n - (er - err)) / n) : "-"
      printf "%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%d\t%s\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%d\t%d\t%s",
        (md + mx) / n, md / n, (f0 + rc) / n, c / n, (mx - f0 - rc - c) / n, mx / n, f("mx_run"), surv,
        (er - err) / n, err / n, f("lazy_elim") / n, f("elim_c") / n, f("elim_local") / n,
        f("copied"), f("compactions"), sq
    }')" >> $DIST
}

dist_exact() {   # $1 series  $2 cloud: one exact line in $DIST (D/N only)
  local key c
  key="$1"$'\t'"$2"$'\t'exact
  [ -n "${FAIT[$key]:-}" ] && return
  c=$($STATS -mode time -meth exact -pts $(fichier $1 $2) -trials 1 2>>$LOG | grep -o "average complexity = [^ ]*" | head -1 | cut -d' ' -f4)
  if [ -z "$c" ]; then echo "FAILED: dist $1 $2 exact" | tee -a $LOG; return; fi
  echo -e "$key\t$c\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-" >> $DIST
}

temps_un() {   # $1 series  $2 cloud  $3 method  $4 k: one line in $TEMPS
  local key out t sq
  key="$1"$'\t'"$2"$'\t'"$3"$'\t'"$4"
  [ -n "${FAIT[$key]:-}" ] && return
  out=$($EVAL -mode eval $(opt_meth $3) -pts $(fichier $1 $2) -trials 1 2>>$LOG)
  t=$(echo "$out" | grep -o "computation time (1) = [^ ]*" | head -1 | cut -d' ' -f5)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$t" ] || [ -z "$sq" ]; then echo "FAILED: temps $1 $2 $3 $4" | tee -a $LOG; return; fi
  echo -e "$key\t$t\t$sq" >> $TEMPS
}

ns=$(echo $SERIES | wc -w)
nx=0; [ $ve = 1 ] && for s in $SERIES; do avec_exact $s && nx=$((nx + 1)); done   # series with M&B exact
case $MODE in
dist)
  [ -f $DIST ] || echo -e "serie\tnuage\tmethode\tdn\tmd\tfiltre\tC\tD\tmx\tmx_run\tsurvivants_filtre0\tel_filtre0\tel_compact\tel_vol\tel_C\tel_local\tcopied\tcompactions\tsquared" > $DIST
  charge $DIST 3
  for s in $SERIES; do
    for ((i = 0; i < NUAGES; i++)); do
      veut pipeline && dist_pipeline $s $i
      veut exact && avec_exact $s && dist_exact $s $i
    done
    echo "$(date +%H:%M) dist $s: done"
  done
  echo "Lines: $(($(wc -l < $DIST) - 1)) (expected $(((ns * vp + nx) * NUAGES)))"
  ;;
temps)
  [ -f $TEMPS ] || echo -e "serie\tnuage\tmethode\tk\tsecondes\tsquared" > $TEMPS
  charge $TEMPS 4
  for s in $SERIES; do
    for ((i = 0; i < NUAGES; i++)); do
      for ((k = 1; k <= KTEMPS; k++)); do   # interleaved
        veut pipeline && temps_un $s $i pipeline $k
        veut peled && temps_un $s $i peled $k
        veut exact && avec_exact $s && { [ $N -lt $EXACT_UN ] || [ $k -eq 1 ]; } && temps_un $s $i exact $k
      done
    done
    echo "$(date +%H:%M) temps $s: done"
  done
  kx=$KTEMPS; [ $N -ge $EXACT_UN ] && kx=1
  echo "Lines: $(($(wc -l < $TEMPS) - 1)) (expected $((NUAGES * (ns * (vp + vl) * KTEMPS + nx * kx))))"
  echo "Clouds with several squared diameters, all methods (expected 0):"
  awk -F'\t' 'NR>1{c=$1" "$2; if(!((c SUBSEP $6) in seen)){seen[c SUBSEP $6]=1; n[c]++}} END{z=0; for(c in n) if(n[c]>1){z++; print "  " c}; print "  " z}' $TEMPS
  ;;
esac
echo "Failures in $LOG, all runs together (expected 0): $(if [ -f $LOG ]; then grep -c "FAILED\|MISSING\|SETTINGS" $LOG; else echo 0; fi)"
