#!/bin/bash
# Hard synthetic shapes, reference version of the radial filter: cone skin (with its base), Reuleaux
# spindle, perfect sphere; sizes of the paper.
#   bash mb_formes.sh dist    distances per point (radial, M&B exact) and survivors of the first filter
#   bash mb_formes.sh temps   CPU times of the radial filter, of peled and of M&B exact (idle machine)
# Series (shape:N:clouds), clouds <shape>_<N>_s<i>.pts, i = 0 .. clouds-1, in $PTS (~/pts_formes):
#   cone skin 12 800, 51 200, 204 800, 1 638 400; Reuleaux spindle 12 800, 51 200;
#   sphere 12 800, 51 200, 204 800 (gener-points, sphere_x0 = unstretched sphere).
# M&B exact: up to EXACT_MAX points (distances and times); times with 1 run from EXACT_UN points on
#   (instead of KTEMPS), too long otherwise.
# Settings of the radial filter: the defaults (every PIPELINE_* variable removed; the dist pass checks
#   the pipeline_blocks line of each cloud). Clouds in random order by construction.
# METHODES: measured methods, among pipeline peled exact (default: the three), e.g.
#   SERIES="sphere_x0:1638400:8" PTS=/mnt/d/diam3d/pts_formes METHODES="peled" bash mb_formes.sh temps
# Resume: a measurement already in the output file is not redone; running again finishes the work.
# Outputs in the current folder: mb_formes_dist.tsv, mb_formes_temps.tsv, mb_formes_log.txt.
# One instance at a time, and nothing else heavy meanwhile (common lock mb_sphere_dist.lock).
MODE=${1:-}
unset PIPELINE_ORDER PIPELINE_ORDER_B PIPELINE_PHI PIPELINE_K PIPELINE_K_MX \
      PIPELINE_COMPACT_F PIPELINE_COMPACT_HOLES PIPELINE_COPY
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)   # folder of the script (= folder of the binaries), on any machine
BIN=${BIN:-$HERE}
D=${PTS:-$HOME/pts_formes}
# order: by increasing size, to get complete results early at small sizes
SERIES=${SERIES:-"cone_creux_w0:12800:16 reuleaux_rev_w0:12800:8 sphere_x0:12800:16 \
cone_creux_w0:51200:8 reuleaux_rev_w0:51200:5 sphere_x0:51200:16 \
cone_creux_w0:204800:16 sphere_x0:204800:8 cone_creux_w0:1638400:16"}
KTEMPS=5           # timed runs per cloud and per method
# Measured methods: subset of "pipeline peled exact"; default: the three.
METHODES=${METHODES:-"pipeline peled exact"}
for m in $METHODES; do
  case $m in pipeline|peled|exact) ;; *) echo "unknown method: $m (expected pipeline, peled, exact): stop." >&2; exit 2;; esac
done
veut() { case " $METHODES " in *" $1 "*) return 0;; esac; return 1; }   # $1 method: requested?
vp=0; veut pipeline && vp=1; vl=0; veut peled && vl=1; ve=0; veut exact && ve=1   # 1 if the method is requested
[ $((vp + vl + ve)) -gt 0 ] || { echo "METHODES empty: stop." >&2; exit 2; }
EXACT_MAX=204800   # practical value, tunable: M&B exact beyond would be too long (about 40 min per cloud at 1.6 M)
EXACT_UN=204800    # practical value, tunable: from this size on, a single run of M&B exact
EVAL=$BIN/test-diameter-eval      # times: no counters
STATS=$BIN/test-diameter-stats    # D/N: -D_STATS_ (M&B counter)
PSTATS=$BIN/test-diameter-pstats  # survivors: -D_PIPELINE_STATS_
DIST=mb_formes_dist.tsv
TEMPS=mb_formes_temps.tsv
LOG=mb_formes_log.txt
# default settings expected on the pipeline_blocks line (reference version)
DEFAUTS="order_b=1024 k_mx=R256 compact_f=8 compact_holes=0.25 copy=0.2"

case $MODE in dist|temps) ;; *) echo "usage: [SERIES=...] [PTS=...] [METHODES=...] bash mb_formes.sh dist|temps" >&2; exit 2;; esac

exec 9> mb_sphere_dist.lock
flock -n 9 || { echo "another measurement is running (lock mb_sphere_dist.lock): stop." >&2; exit 1; }

# safeguards: binaries with the survivor copy and PIPELINE_K_MX. The "first candidate" rule leaves no
# string in the binary: only recompiling the reference version guarantees it.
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

fichier() { echo "$D/$1_$2_s$3.pts"; }   # $1 shape  $2 N  $3 cloud number
opt_meth() { case $1 in exact) echo "-meth exact";; peled) echo "-meth peled -upd max-exact";; pipeline) echo "-meth pipeline";; esac; }
champ() { echo "$1" | grep -o " $2=[^ ]*" | head -1 | cut -d= -f2; }   # $1 line  $2 name: value
nuages() {   # list "shape N i" of every cloud of the series, in order
  local s f n c i
  for s in $SERIES; do IFS=: read -r f n c <<< "$s"
    for ((i = 0; i < c; i++)); do echo "$f $n $i"; done
  done
}

# measurements already done (resume)
declare -A FAIT
charge() {  # $1 output file, $2 number of key columns
  [ -f "$1" ] || return
  while IFS=$'\t' read -r -a c; do
    [ "${c[0]}" = forme ] && continue
    FAIT["$(IFS=$'\t'; echo "${c[*]:0:$2}")"]=1
  done < "$1"
}

presence() {   # checks that every cloud exists, before starting
  local f n i p k=0
  while read -r f n i; do
    p=$(fichier $f $n $i); [ -f "$p" ] || { echo "MISSING: $p" | tee -a $LOG; k=$((k+1)); }
  done < <(nuages)
  [ $k -eq 0 ] || { echo "$k files missing: stop." >&2; exit 1; }
}

dist_pipeline() {   # $1 shape  $2 N  $3 cloud: one pipeline line in $DIST
  local key p c out blk st n mx md mxd e0 er surv sq
  key="$1"$'\t'"$2"$'\t'"$3"$'\t'pipeline
  [ -n "${FAIT[$key]:-}" ] && return
  p=$(fichier $1 $2 $3)
  c=$($STATS -mode time -meth pipeline -pts $p -trials 1 2>>$LOG | grep -o "average complexity = [^ ]*" | head -1 | cut -d' ' -f4)
  out=$($PSTATS -mode eval -meth pipeline -pts $p -trials 1 2>&1)
  blk=$(echo "$out" | grep "^pipeline_blocks " | head -1)
  st=$(echo "$out" | grep "^pipeline_stats " | head -1)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$c" ] || [ -z "$blk" ] || [ -z "$st" ] || [ -z "$sq" ]; then   # not written: a new run will try again
    echo "FAILED: dist $1 $2 $3 pipeline" | tee -a $LOG; return
  fi
  case "$blk " in *" $DEFAUTS "*) ;; *)
    echo "SETTINGS: $1 $2 $3 : $blk (expected ... $DEFAUTS)" | tee -a $LOG; return;; esac
  n=$(champ "$st" N); mx=$(champ "$st" mx_run)
  md=$(champ "$st" md_dist); mxd=$(champ "$st" mx_dist)
  e0=$(champ "$st" elim_radial); er=$(champ "$st" elim_radial_recalls)
  # survivors of the first filter = N - eliminated by that filter (elim_radial - elim_radial_recalls);
  # "-" if MiniDisk suffices (MaxDist does not run)
  if [ "$mx" = 1 ]; then surv=$(awk -v n=$n -v a=$e0 -v b=$er 'BEGIN{printf "%.6f", (n-(a-b))/n}')
  else surv=-; fi
  echo -e "$key\t$c\t$(awk -v n=$n -v a=$md 'BEGIN{printf "%.6f", a/n}')\t$(awk -v n=$n -v a=$mxd 'BEGIN{printf "%.6f", a/n}')\t$mx\t$surv\t$(champ "$st" copied)\t$(champ "$st" compactions)\t$sq" >> $DIST
}

dist_exact() {   # $1 shape  $2 N  $3 cloud: one exact line in $DIST (D/N only)
  local key c
  key="$1"$'\t'"$2"$'\t'"$3"$'\t'exact
  [ -n "${FAIT[$key]:-}" ] && return
  c=$($STATS -mode time -meth exact -pts $(fichier $1 $2 $3) -trials 1 2>>$LOG | grep -o "average complexity = [^ ]*" | head -1 | cut -d' ' -f4)
  if [ -z "$c" ]; then echo "FAILED: dist $1 $2 $3 exact" | tee -a $LOG; return; fi
  echo -e "$key\t$c\t-\t-\t-\t-\t-\t-\t-" >> $DIST
}

temps_un() {   # $1 shape  $2 N  $3 cloud  $4 method  $5 k: one line in $TEMPS
  local key out t sq
  key="$1"$'\t'"$2"$'\t'"$3"$'\t'"$4"$'\t'"$5"
  [ -n "${FAIT[$key]:-}" ] && return
  out=$($EVAL -mode eval $(opt_meth $4) -pts $(fichier $1 $2 $3) -trials 1 2>>$LOG)
  t=$(echo "$out" | grep -o "computation time (1) = [^ ]*" | head -1 | cut -d' ' -f5)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$t" ] || [ -z "$sq" ]; then   # not written: a new run will try again
    echo "FAILED: temps $1 $2 $3 $4 $5" | tee -a $LOG; return
  fi
  echo -e "$key\t$t\t$sq" >> $TEMPS
}

# expected lines, computed on the series
att_dist=0; att_temps=0
while read -r f n i; do
  att_dist=$((att_dist + vp)); att_temps=$((att_temps + (vp + vl) * KTEMPS))
  if [ $n -le $EXACT_MAX ] && [ $ve = 1 ]; then
    att_dist=$((att_dist + 1))
    if [ $n -ge $EXACT_UN ]; then att_temps=$((att_temps + 1)); else att_temps=$((att_temps + KTEMPS)); fi
  fi
done < <(nuages)

presence
prec=""
case $MODE in
dist)
  [ -f $DIST ] || echo -e "forme\tN\tnuage\tmethode\tdist_par_point\tmd_par_point\tmx_par_point\tmx_run\tsurvivants_filtre0\tcopied\tcompactions\tsquared" > $DIST
  charge $DIST 4
  while read -r f n i; do
    [ "$f $n" != "$prec" ] && [ -n "$prec" ] && echo "$(date +%H:%M) dist $prec: done"
    prec="$f $n"
    veut pipeline && dist_pipeline $f $n $i
    [ $n -le $EXACT_MAX ] && veut exact && dist_exact $f $n $i
  done < <(nuages)
  echo "$(date +%H:%M) dist $prec: done"
  echo "Lines: $(($(wc -l < $DIST) - 1)) (expected $att_dist)"
  # check: D/N of the M&B counter = (md_dist + mx_dist) / N of pipeline_stats (same distances counted)
  echo "Radial: D/N different from MiniDisk + MaxDist (relative difference > 1e-4, expected 0):"
  awk -F'\t' 'NR>1 && $4=="pipeline"{s=$6+$7; if(s>0 && ($5-s>1e-4*s || s-$5>1e-4*s)){n++; print "  " $1 " " $2 " " $3 " : " $5 " / " s}} END{print "  " n+0}' $DIST
  ;;
temps)
  [ -f $TEMPS ] || echo -e "forme\tN\tnuage\tmethode\tk\tsecondes\tsquared" > $TEMPS
  charge $TEMPS 5
  while read -r f n i; do
    [ "$f $n" != "$prec" ] && [ -n "$prec" ] && echo "$(date +%H:%M) temps $prec: done"
    prec="$f $n"
    for ((k = 1; k <= KTEMPS; k++)); do   # interleaved by run
      veut pipeline && temps_un $f $n $i pipeline $k
      veut peled && temps_un $f $n $i peled $k
      if [ $n -le $EXACT_MAX ] && veut exact && { [ $n -lt $EXACT_UN ] || [ $k -eq 1 ]; }; then temps_un $f $n $i exact $k; fi
    done
  done < <(nuages)
  echo "$(date +%H:%M) temps $prec: done"
  echo "Lines: $(($(wc -l < $TEMPS) - 1)) (expected $att_temps)"
  echo "Clouds with several squared diameters, all methods (expected 0):"
  awk -F'\t' 'NR>1{k=$1" "$2" "$3; if(!((k SUBSEP $7) in seen)){seen[k SUBSEP $7]=1; n[k]++}} END{c=0; for(k in n) if(n[k]>1){c++; print "  " k}; print "  " c}' $TEMPS
  ;;
esac
echo "Failures in $LOG, all runs together (expected 0): $(if [ -f $LOG ]; then grep -c "FAILED\|MISSING\|SETTINGS" $LOG; else echo 0; fi)"
