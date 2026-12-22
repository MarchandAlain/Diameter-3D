#!/bin/bash
# Sphere of M&B (gener-points -dist s) stretched along x (x * (1 + d)), reference version of the radial filter.
# 8 values of d (decades), N = 12800 and 51200 (16 clouds, 5 runs), 204800 (8 clouds, 3 runs);
# three methods interleaved.
#   bash mb_sphere_ref.sh dist    distances per point (radial, M&B exact), survivors of the first filter
#   bash mb_sphere_ref.sh temps   CPU times of the three methods (idle machine)
# Clouds: gener-points spheres (seeds 30000 + N/100 + rep) stretched by shapes/etire_x.py, in $PTS
#   (~/pts_sphere); they are neither drawn nor stretched here.
# Resume: a measurement already in the output file is not redone; running again finishes the work.
# Outputs in the current folder: mb_sphere_ref_dist.tsv, mb_sphere_ref_temps.tsv, mb_sphere_ref_log.txt.
# One instance at a time, and nothing else heavy meanwhile (common lock mb_sphere_dist.lock).
# Other campaigns: DLIST and TAILLES can be overridden; then run from another folder (whose name starts
#   neither with res_ nor with hyb_, see analysis/inventaire.py) so as not to mix the outputs.
#   Flattened sphere (d < 0, x * (1 + d), clouds sphere_x-<|d|>_<N>_s<i>.pts written by etire_spheres.py):
#     mkdir -p aplatie && cd aplatie
#     DLIST="-0.0001 -0.001 -0.01 -0.1 -0.2 -0.3 -0.4 -0.5" TAILLES="12800:8:5" bash ../mb_sphere_ref.sh dist
#   MOTIF and SERIE can be overridden: clouds sphere_<MOTIF><value>_<N>_s<i>.pts, series
#   "sphere <SERIE>=<value>" in the TSV (default x and d: stretched sphere). Noisy sphere (bruite_pts.py):
#     mkdir -p bruit && cd bruit
#     PTS=/mnt/d/diam3d/pts_sphere MOTIF=w SERIE=w DLIST="1e-08 1e-07 1e-06 1e-05 0.0001 0.001 0.01" \
#       TAILLES="12800:8:5" bash ../mb_sphere_ref.sh dist
MODE=${1:-}
unset PIPELINE_ORDER PIPELINE_ORDER_B PIPELINE_PHI PIPELINE_K PIPELINE_K_MX \
      PIPELINE_COMPACT_F PIPELINE_COMPACT_HOLES PIPELINE_COPY
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)   # folder of the script (= folder of the binaries), on any machine
BIN=${BIN:-$HERE}
D=${PTS:-$HOME/pts_sphere}
DLIST="${DLIST:-0 1e-08 1e-07 1e-06 1e-05 0.0001 0.001 0.01}"   # d = e - 1
TAILLES="${TAILLES:-12800:16:5 51200:16:5 204800:8:3}"            # N : clouds : runs
MOTIF="${MOTIF:-x}"     # prefix of the parameter in the cloud names (x: stretched, w: noisy)
SERIE="${SERIE:-d}"     # name of the parameter in the series of the TSV (sphere d=..., sphere w=...)
METHODES="exact peled_max-exact pipeline"             # labels and order of the methods
EVAL=$BIN/test-diameter-eval      # times: no counters
STATS=$BIN/test-diameter-stats    # D/N of M&B exact: -D_STATS_ (M&B counter)
PSTATS=$BIN/test-diameter-pstats  # D/N and survivors of the radial filter: -D_PIPELINE_STATS_
DIST=mb_sphere_ref_dist.tsv
TEMPS=mb_sphere_ref_temps.tsv
LOG=mb_sphere_ref_log.txt
# default settings expected on the pipeline_blocks line (reference version)
DEFAUTS="order_b=1024 k_mx=R256 compact_f=8 compact_holes=0.25 copy=0.2"

case $MODE in dist|temps) ;; *) echo "usage: [DLIST=\"...\"] [TAILLES=\"N:clouds:runs ...\"] [MOTIF=x SERIE=d] bash mb_sphere_ref.sh dist|temps" >&2; exit 2;; esac
[[ "$MOTIF" =~ ^[a-z]+$ && "$SERIE" =~ ^[a-z]+$ ]] || { echo "MOTIF and SERIE: lower-case letters only: stop." >&2; exit 2; }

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

fichier() { echo "$D/sphere_$MOTIF$1_$2_s$3.pts"; }   # $1 value (d or W)  $2 N  $3 cloud number
opt_meth() { case $1 in exact) echo "-meth exact";; peled_max-exact) echo "-meth peled -upd max-exact";; pipeline) echo "-meth pipeline";; esac; }
champ() { echo "$1" | grep -o " $2=[^ ]*" | head -1 | cut -d= -f2; }   # $1 line  $2 name: value
nuages() {   # list "d N i k" of every cloud, by N, then d, then cloud
  local t n c k d i
  for t in $TAILLES; do IFS=: read -r n c k <<< "$t"
    for d in $DLIST; do for ((i = 0; i < c; i++)); do echo "$d $n $i $k"; done; done
  done
}

# measurements already done (resume)
declare -A FAIT
charge() {  # $1 output file, $2 first key column (0 = the first one), $3 number of columns
  [ -f "$1" ] || return
  while IFS=$'\t' read -r -a c; do
    case "${c[0]}" in table|forme) continue;; esac
    FAIT["$(IFS=$'\t'; echo "${c[*]:$2:$3}")"]=1
  done < "$1"
}

presence() {   # checks that every cloud exists, before starting
  local d n i k p m=0
  while read -r d n i k; do
    p=$(fichier $d $n $i); [ -f "$p" ] || { echo "MISSING: $p" | tee -a $LOG; m=$((m+1)); }
  done < <(nuages)
  [ $m -eq 0 ] || { echo "$m files missing: stop." >&2; exit 1; }
}

dist_pipeline() {   # $1 d  $2 N  $3 cloud: one pipeline line in $DIST (D/N = (md_dist + mx_dist) / N)
  local key out blk st n mx md mxd e0 er surv sq
  key="sphere $SERIE=$1"$'\t'"$2"$'\t'"$3"$'\t'pipeline
  [ -n "${FAIT[$key]:-}" ] && return
  out=$($PSTATS -mode eval -meth pipeline -pts $(fichier $1 $2 $3) -trials 1 2>&1)
  blk=$(echo "$out" | grep "^pipeline_blocks " | head -1)
  st=$(echo "$out" | grep "^pipeline_stats " | head -1)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$blk" ] || [ -z "$st" ] || [ -z "$sq" ]; then   # not written: a new run will try again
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
  echo -e "$key\t$(awk -v n=$n -v a=$md -v b=$mxd 'BEGIN{printf "%.6f\t%.6f\t%.6f", (a+b)/n, a/n, b/n}')\t$mx\t$surv\t$(champ "$st" copied)\t$(champ "$st" compactions)\t$sq" >> $DIST
}

dist_exact() {   # $1 d  $2 N  $3 cloud: one exact line in $DIST (D/N only)
  local key c
  key="sphere $SERIE=$1"$'\t'"$2"$'\t'"$3"$'\t'exact
  [ -n "${FAIT[$key]:-}" ] && return
  c=$($STATS -mode time -meth exact -pts $(fichier $1 $2 $3) -trials 1 2>>$LOG | grep -o "average complexity = [^ ]*" | head -1 | cut -d' ' -f4)
  if [ -z "$c" ]; then echo "FAILED: dist $1 $2 $3 exact" | tee -a $LOG; return; fi
  echo -e "$key\t$c\t-\t-\t-\t-\t-\t-\t-" >> $DIST
}

temps_un() {   # $1 d  $2 N  $3 cloud  $4 method  $5 k: one line in $TEMPS
  local key out t sq
  key="sphere $SERIE=$1"$'\t'"$2"$'\t'"$3"$'\t'"$4"$'\t'"$5"
  [ -n "${FAIT[$key]:-}" ] && return
  out=$($EVAL -mode eval $(opt_meth $4) -pts $(fichier $1 $2 $3) -trials 1 2>>$LOG)
  t=$(echo "$out" | grep -o "computation time (1) = [^ ]*" | head -1 | cut -d' ' -f5)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$t" ] || [ -z "$sq" ]; then   # not written: a new run will try again
    echo "FAILED: temps $1 $2 $3 $4 $5" | tee -a $LOG; return
  fi
  echo -e "7\t$key\t$t\t$sq" >> $TEMPS
}

# expected lines, computed on the sizes
att_dist=0; att_temps=0
while read -r d n i k; do att_dist=$((att_dist + 2)); att_temps=$((att_temps + 3 * k)); done < <(nuages)

presence
prec=""
case $MODE in
dist)
  [ -f $DIST ] || echo -e "forme\tN\trep\tmethode\tdist_par_point\tmd_par_point\tmx_par_point\tmx_run\tsurvivants_filtre0\tcopied\tcompactions\tsquared" > $DIST
  charge $DIST 0 4
  while read -r d n i k; do
    [ "$n d=$d" != "$prec" ] && [ -n "$prec" ] && echo "$(date +%H:%M) dist N=$prec: done"
    prec="$n d=$d"
    dist_pipeline $d $n $i
    dist_exact $d $n $i
  done < <(nuages)
  echo "$(date +%H:%M) dist N=$prec: done"
  echo "Lines: $(($(wc -l < $DIST) - 1)) (expected $att_dist)"
  ;;
temps)
  [ -f $TEMPS ] || echo -e "table\tforme\tN\trep\tmethode\tk\tsecondes\tsquared" > $TEMPS
  charge $TEMPS 1 5
  while read -r d n i k; do
    [ "$n d=$d" != "$prec" ] && [ -n "$prec" ] && echo "$(date +%H:%M) temps N=$prec: done"
    prec="$n d=$d"
    for ((j = 1; j <= k; j++)); do for m in $METHODES; do temps_un $d $n $i $m $j; done; done   # interleaved
  done < <(nuages)
  echo "$(date +%H:%M) temps N=$prec: done"
  echo "Lines: $(($(wc -l < $TEMPS) - 1)) (expected $att_temps)"
  echo "Clouds with several squared diameters, all methods (expected 0):"
  awk -F'\t' 'NR>1{c=$2" "$3" "$4; if(!((c SUBSEP $8) in seen)){seen[c SUBSEP $8]=1; n[c]++}} END{z=0; for(c in n) if(n[c]>1){z++; print "  " c}; print "  " z}' $TEMPS
  ;;
esac
echo "Failures in $LOG, all runs together (expected 0): $(if [ -f $LOG ]; then grep -c "FAILED\|MISSING\|SETTINGS" $LOG; else echo 0; fi)"
