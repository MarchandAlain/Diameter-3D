#!/bin/bash
# Cone skin (W = 0, with its base) elongated along its axis (0, 0, 1), N = 51200, 8 clouds per elongation e,
# reference version of the radial filter.
#   bash mb_cone_e.sh [dist]   split of the distances between the phases of the radial filter and points
#                              eliminated by each mechanism; squared diameter checked against M&B exact.
#                              Without argument: dist.
#   bash mb_cone_e.sh temps    CPU times of the radial filter, of peled (-upd max-exact) and of M&B exact,
#                              KTEMPS interleaved runs per cloud (idle machine).
# Clouds: cone_creux_w0_e<e>_51200_s<rep>.pts in $PTS, e.g. for each e:
#   python export_shapes.py cone_creux 51200 --repeat 8 --width 0 --elongation <e> --axis 0 0 1 \
#     --seeds <the seeds of the clouds> --pattern "$PTS/cone_creux_w0_e{e}_{N}_s{rep}.pts"
# dist output (mb_cone_e.tsv), one line per cloud; distances per point (D/N), as shares:
#   md = MiniDisk; filtre = first radial filter (d_filter0) + radial tests of the compactions (d_recalls);
#   C = search of C (lazy_tested: one distance per live point read); D = search of D (the rest of MaxDist).
#   dn_sur_n = D/N / N (0.5 for brute force).
# Eliminated points, as a fraction of N: first filter, compactions, on the fly (lazy test), C one by one,
#   local neighbourhood, never eliminated (the rest: never C candidates, final pair included).
# dist check: squared diameter of the radial filter = squared diameter of M&B exact on each cloud.
# temps output (mb_cone_e_temps.tsv): e nuage methode k secondes squared; check: a single squared per
#   cloud, all methods and runs together.
# Resume: a measurement already in the output file is not redone. Common lock mb_sphere_dist.lock.
MODE=${1:-dist}
unset PIPELINE_ORDER PIPELINE_ORDER_B PIPELINE_PHI PIPELINE_K PIPELINE_K_MX \
      PIPELINE_COMPACT_F PIPELINE_COMPACT_HOLES PIPELINE_COPY
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)   # folder of the script (= folder of the binaries), on any machine
BIN=${BIN:-$HERE}
D=${PTS:-$HOME/pts_cone_e}
ELIST=${ELIST:-"0.1 0.3 0.5 0.8 0.85 0.9 1 1.25 2 3 5 10"}   # written as {e:g}
N=51200
NUAGES=8
KTEMPS=5          # timed runs per cloud and per method
METHODES="pipeline peled exact"
PSTATS=$BIN/test-diameter-pstats  # -D_PIPELINE_STATS_
EVAL=$BIN/test-diameter-eval      # squared of M&B exact (dist); times (no counters)
OUT=mb_cone_e.tsv
TEMPS=mb_cone_e_temps.tsv
LOG=mb_cone_e_log.txt
DEFAUTS="order_b=1024 k_mx=R256 compact_f=8 compact_holes=0.25 copy=0.2"

case $MODE in dist|temps) ;; *) echo "usage: bash mb_cone_e.sh [dist|temps]" >&2; exit 2;; esac

exec 9> mb_sphere_dist.lock
flock -n 9 || { echo "another measurement is running (lock mb_sphere_dist.lock): stop." >&2; exit 1; }
if [ $MODE = dist ]; then BINS="$PSTATS $EVAL"; else BINS=$EVAL; fi
for x in $BINS; do
  [ -x "$x" ] || { echo "$x missing or not executable: stop." >&2; exit 1; }
  grep -q "PIPELINE_COPY must be" "$x" && grep -q "PIPELINE_K_MX (or PIPELINE_K)" "$x" \
    || { echo "$x older than the reference version: stop." >&2; exit 1; }
done
if [ $MODE = dist ]; then
  grep -q "pipeline_stats N=" $PSTATS || { echo "$PSTATS is not compiled with -D_PIPELINE_STATS_: stop." >&2; exit 1; }
else
  grep -q "pipeline_stats N=" $EVAL && { echo "$EVAL compiled with -D_PIPELINE_STATS_ (times biased): stop." >&2; exit 1; }
fi

fichier() { echo "$D/cone_creux_w0_e$1_${N}_s$2.pts"; }   # $1 e  $2 cloud number
champ() { echo "$1" | grep -o " $2=[^ ]*" | head -1 | cut -d= -f2; }   # $1 line  $2 name: value
opt_meth() { case $1 in exact) echo "-meth exact";; peled) echo "-meth peled -upd max-exact";; pipeline) echo "-meth pipeline";; esac; }

m=0
for e in $ELIST; do for ((i = 0; i < NUAGES; i++)); do
  p=$(fichier $e $i); [ -f "$p" ] || { echo "MISSING: $p" | tee -a $LOG; m=$((m+1)); }
done; done
[ $m -eq 0 ] || { echo "$m files missing: stop." >&2; exit 1; }

declare -A FAIT

temps_un() {   # $1 e  $2 cloud  $3 method  $4 k: one line in $TEMPS
  local key out t sq
  key="$1"$'\t'"$2"$'\t'"$3"$'\t'"$4"
  [ -n "${FAIT[$key]:-}" ] && return
  out=$($EVAL -mode eval $(opt_meth $3) -pts $(fichier $1 $2) -trials 1 2>>$LOG)
  t=$(echo "$out" | grep -o "computation time (1) = [^ ]*" | head -1 | cut -d' ' -f5)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$t" ] || [ -z "$sq" ]; then echo "FAILED: temps e=$1 cloud $2 $3 $4" | tee -a $LOG; return; fi
  echo -e "$key\t$t\t$sq" >> $TEMPS
}

if [ $MODE = temps ]; then
  if [ -f $TEMPS ]; then
    while IFS=$'\t' read -r e i meth k rest; do [ "$e" = e ] || FAIT["$e"$'\t'"$i"$'\t'"$meth"$'\t'"$k"]=1; done < $TEMPS
  else
    echo -e "e\tnuage\tmethode\tk\tsecondes\tsquared" > $TEMPS
  fi
  for e in $ELIST; do
    for ((i = 0; i < NUAGES; i++)); do
      for ((k = 1; k <= KTEMPS; k++)); do for meth in $METHODES; do temps_un $e $i $meth $k; done; done   # interleaved
    done
    echo "$(date +%H:%M) temps e=$e: done"
  done
  echo "Lines: $(($(wc -l < $TEMPS) - 1)) (expected $(( $(echo $ELIST | wc -w) * NUAGES * KTEMPS * 3 )))"
  echo "Clouds with several squared diameters, all methods (expected 0):"
  awk -F'\t' 'NR>1{c=$1" "$2; if(!((c SUBSEP $6) in seen)){seen[c SUBSEP $6]=1; n[c]++}} END{z=0; for(c in n) if(n[c]>1){z++; print "  e=" c}; print "  " z}' $TEMPS
  echo "Failures in $LOG, all runs together (expected 0): $(if [ -f $LOG ]; then grep -c "FAILED\|MISSING\|SETTINGS\|SQUARED" $LOG; else echo 0; fi)"
  exit 0
fi

if [ -f $OUT ]; then
  while IFS=$'\t' read -r e i rest; do [ "$e" = e ] || FAIT["$e $i"]=1; done < $OUT
else
  echo -e "e\tnuage\tN\tdn\tdn_sur_n\tmd\tfiltre\tC\tD\tpart_md\tpart_filtre\tpart_C\tpart_D\tmx_run\tel_filtre0\tel_compact\tel_vol\tel_C\tel_local\tjamais\tcompactions\tsquared" > $OUT
fi

for e in $ELIST; do
  for ((i = 0; i < NUAGES; i++)); do
    [ -n "${FAIT[$e $i]:-}" ] && continue
    p=$(fichier $e $i)
    out=$($PSTATS -mode eval -meth pipeline -pts $p -trials 1 2>&1)
    blk=$(echo "$out" | grep "^pipeline_blocks " | head -1)
    st=$(echo "$out" | grep "^pipeline_stats " | head -1)
    sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
    sqx=$($EVAL -mode eval -meth exact -pts $p -trials 1 2>>$LOG | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
    if [ -z "$blk" ] || [ -z "$st" ] || [ -z "$sq" ] || [ -z "$sqx" ]; then
      echo "FAILED: e=$e cloud $i" | tee -a $LOG; continue
    fi
    case "$blk " in *" $DEFAUTS "*) ;; *) echo "SETTINGS: e=$e cloud $i : $blk" | tee -a $LOG; continue;; esac
    [ "$sq" = "$sqx" ] || { echo "SQUARED: e=$e cloud $i pipeline $sq exact $sqx" | tee -a $LOG; continue; }
    echo -e "$e\t$i\t$(awk -v s="$st" -v cp="$(champ "$st" compactions)" -v sq="$sq" '
      function f(k,  a){ if (match(s, " " k "=[^ ]*")) { a = substr(s, RSTART + length(k) + 2, RLENGTH - length(k) - 2); return a + 0 } return 0 }
      BEGIN {
        n = f("N"); md = f("md_dist"); mx = f("mx_dist"); f0 = f("d_filter0"); rc = f("d_recalls"); c = f("lazy_tested")
        dd = mx - f0 - rc - c; tot = md + mx
        er = f("elim_radial"); err = f("elim_radial_recalls"); lv = f("lazy_elim"); ec = f("elim_c"); el = f("elim_local")
        ja = n - er - lv - ec - el
        printf "%d\t%.6f\t%.6e\t%.6f\t%.6f\t%.6f\t%.6f\t%.4f\t%.4f\t%.4f\t%.4f\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%d\t%s",
          n, tot / n, tot / n / n, md / n, (f0 + rc) / n, c / n, dd / n,
          md / tot, (f0 + rc) / tot, c / tot, dd / tot, f("mx_run"),
          (er - err) / n, err / n, lv / n, ec / n, el / n, ja / n, cp, sq
      }')" >> $OUT
  done
  echo "$(date +%H:%M) e=$e: done"
done
echo "Lines: $(($(wc -l < $OUT) - 1)) (expected $(( $(echo $ELIST | wc -w) * NUAGES )))"
echo "Distance shares and eliminated fractions whose sum differs from 1 (expected 0):"
awk -F'\t' 'NR>1{a=$10+$11+$12+$13; b=$15+$16+$17+$18+$19+$20; if(a<0.999||a>1.001||b<0.999||b>1.001||$9<0||$20<0){n++; print "  e=" $1 " cloud " $2}} END{print "  " n+0}' $OUT
echo "Failures in $LOG (expected 0): $(if [ -f $LOG ]; then grep -c "FAILED\|MISSING\|SETTINGS\|SQUARED" $LOG; else echo 0; fi)"
