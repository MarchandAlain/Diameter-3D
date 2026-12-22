#!/bin/bash
# Real models, reference version of the radial filter: two variants per model.
#   bash mb_reels_ref.sh dist    distances per point of the radial filter and survivors of the first filter
#   bash mb_reels_ref.sh temps   CPU times of the radial filter and of peled, 5 runs; M&B exact too on the
#                                6 small models (interleaved); idle machine
# Variants (same algorithm, only the input file changes):
#   ref: original model (<model>_s0.pts, file order; tools/ply2pts.py)
#   mel: fully shuffled copy (<model>_blk1_s1.pts, from tools/mb_reels_blocs.py)
# Settings: the defaults of pipeline-diam.c (phi order by chunks of 1024, R256, copy 0.2...).
#   Every PIPELINE_* variable is removed from the environment; the dist pass checks on the
#   pipeline_blocks line of each cloud that the defaults are applied.
# M&B exact: distances not measured here; times on the 6 small models only (the 3 large ones take hours:
#   a single run, measured separately).
# Resume: a measurement already in the output file is not redone; running again finishes the work.
# Clouds in $PTS (default ~); outputs in the current folder: mb_reels_ref_dist.tsv, mb_reels_ref_temps.tsv.
# One instance at a time, and nothing else heavy meanwhile (common lock mb_sphere_dist.lock).
MODE=${1:-}
unset PIPELINE_ORDER PIPELINE_ORDER_B PIPELINE_PHI PIPELINE_K PIPELINE_K_MX \
      PIPELINE_COMPACT_F PIPELINE_COMPACT_HOLES PIPELINE_COPY
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)   # folder of the script (= folder of the binaries), on any machine
BIN=${BIN:-$HERE}
D=${PTS:-$HOME}
PETITS="bunny_35947_s0 armadillo_172974_s0 hand_327323_s0 dragon_437645_s0 buddha_543652_s0 blade_882954_s0"
MODELES="bunny_35947_s0 armadillo_172974_s0 hand_327323_s0 dragon_437645_s0 buddha_543652_s0 blade_882954_s0 xyzrgb_dragon_3609600_s0 xyzrgb_statuette_4999996_s0 lucy_s0"
VARIANTES="ref mel"
KTEMPS=5          # timed runs per cloud and per method
EVAL=$BIN/test-diameter-eval      # times: no counters
STATS=$BIN/test-diameter-stats    # D/N: -D_STATS_ (M&B counter)
PSTATS=$BIN/test-diameter-pstats  # survivors: -D_PIPELINE_STATS_
DIST=mb_reels_ref_dist.tsv
TEMPS=mb_reels_ref_temps.tsv
LOG=mb_reels_ref_log.txt
# default settings expected on the pipeline_blocks line (reference version)
DEFAUTS="order_b=1024 k_mx=R256 compact_f=8 compact_holes=0.25 copy=0.2"

case $MODE in dist|temps) ;; *) echo "usage: bash mb_reels_ref.sh dist|temps" >&2; exit 2;; esac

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

fichier() {   # $1 model (..._s0)  $2 variant: path of the cloud
  local base=${1%_s0}
  case $2 in
    ref) echo "$D/$1.pts" ;;
    mel) if [[ $base =~ ^(.*)_([0-9]+)$ ]]; then echo "$D/${BASH_REMATCH[1]}_blk1_${BASH_REMATCH[2]}_s1.pts"
         else echo "$D/${base}_blk1_s1.pts"; fi ;;
  esac
}
opt_meth() { case $1 in exact) echo "-meth exact";; peled) echo "-meth peled -upd max-exact";; pipeline) echo "-meth pipeline";; esac; }
champ() { echo "$1" | grep -o " $2=[^ ]*" | head -1 | cut -d= -f2; }   # $1 line  $2 name: value

# measurements already done (resume)
declare -A FAIT
charge() {  # $1 output file, $2 number of key columns
  [ -f "$1" ] || return
  while IFS=$'\t' read -r -a c; do
    [ "${c[0]}" = modele ] && continue
    FAIT["$(IFS=$'\t'; echo "${c[*]:0:$2}")"]=1
  done < "$1"
}

presence() {   # checks that every cloud exists, before starting
  local m v f n=0
  for m in $MODELES; do for v in $VARIANTES; do
    f=$(fichier $m $v); [ -f "$f" ] || { echo "MISSING: $f" | tee -a $LOG; n=$((n+1)); }
  done; done
  [ $n -eq 0 ] || { echo "$n files missing: stop (run tools/mb_reels_blocs.py first)." >&2; exit 1; }
}

dist_un() {   # $1 model  $2 variant: one line in $DIST
  local key f c out blk st n mx md mxd e0 er surv sq
  key="$1"$'\t'"$2"
  [ -n "${FAIT[$key]:-}" ] && return
  f=$(fichier $1 $2)
  c=$($STATS -mode time -meth pipeline -pts $f -trials 1 2>>$LOG | grep -o "average complexity = [^ ]*" | head -1 | cut -d' ' -f4)
  out=$($PSTATS -mode eval -meth pipeline -pts $f -trials 1 2>&1)
  blk=$(echo "$out" | grep "^pipeline_blocks " | head -1)
  st=$(echo "$out" | grep "^pipeline_stats " | head -1)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$c" ] || [ -z "$blk" ] || [ -z "$st" ] || [ -z "$sq" ]; then   # not written: a new run will try again
    echo "FAILED: dist $1 $2" | tee -a $LOG; return
  fi
  case "$blk " in *" $DEFAUTS "*) ;; *)
    echo "SETTINGS: $1 $2 : $blk (expected ... $DEFAUTS)" | tee -a $LOG; return;; esac
  n=$(champ "$st" N); mx=$(champ "$st" mx_run)
  md=$(champ "$st" md_dist); mxd=$(champ "$st" mx_dist)
  e0=$(champ "$st" elim_radial); er=$(champ "$st" elim_radial_recalls)
  # survivors of the first filter = N - eliminated by that filter (elim_radial - elim_radial_recalls);
  # "-" if MiniDisk suffices (MaxDist does not run)
  if [ "$mx" = 1 ]; then surv=$(awk -v n=$n -v a=$e0 -v b=$er 'BEGIN{printf "%.6f", (n-(a-b))/n}')
  else surv=-; fi
  echo -e "$key\t$c\t$(awk -v n=$n -v a=$md 'BEGIN{printf "%.6f", a/n}')\t$(awk -v n=$n -v a=$mxd 'BEGIN{printf "%.6f", a/n}')\t$mx\t$surv\t$(champ "$st" copied)\t$(champ "$st" compactions)\t$sq" >> $DIST
}

temps_un() {   # $1 model  $2 variant  $3 method  $4 k: one line in $TEMPS
  local key out t sq
  key="$1"$'\t'"$2"$'\t'"$3"$'\t'"$4"
  [ -n "${FAIT[$key]:-}" ] && return
  out=$($EVAL -mode eval $(opt_meth $3) -pts $(fichier $1 $2) -trials 1 2>>$LOG)
  t=$(echo "$out" | grep -o "computation time (1) = [^ ]*" | head -1 | cut -d' ' -f5)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$t" ] || [ -z "$sq" ]; then   # not written: a new run will try again
    echo "FAILED: temps $1 $2 $3 $4" | tee -a $LOG; return
  fi
  echo -e "$key\t$t\t$sq" >> $TEMPS
}

presence
case $MODE in
dist)
  [ -f $DIST ] || echo -e "modele\tvariante\tdist_par_point\tmd_par_point\tmx_par_point\tmx_run\tsurvivants_filtre0\tcopied\tcompactions\tsquared" > $DIST
  charge $DIST 2
  for m in $MODELES; do for v in $VARIANTES; do dist_un $m $v; done; echo "$(date +%H:%M) dist $m: done"; done
  echo "Lines: $(($(wc -l < $DIST) - 1)) (expected 18 = 9 models x 2 variants)"
  # check: D/N of the M&B counter = (md_dist + mx_dist) / N of pipeline_stats (same distances counted)
  echo "D/N different from MiniDisk + MaxDist (relative difference > 1e-4, expected 0):"
  awk -F'\t' 'NR>1{s=$4+$5; if(s>0 && ($3-s>1e-4*s || s-$3>1e-4*s)){n++; print "  " $1 " " $2 " : " $3 " / " s}} END{print "  " n+0}' $DIST
  F=$DIST; COL=10
  ;;
temps)
  [ -f $TEMPS ] || echo -e "modele\tvariante\tmethode\tk\tsecondes\tsquared" > $TEMPS
  charge $TEMPS 4
  for m in $MODELES; do
    meths="pipeline peled"; case " $PETITS " in *" $m "*) meths="pipeline peled exact";; esac
    for k in $(seq 1 $KTEMPS); do for v in $VARIANTES; do for me in $meths; do   # interleaved
      temps_un $m $v $me $k
    done; done; done
    echo "$(date +%H:%M) temps $m: done"
  done
  echo "Lines: $(($(wc -l < $TEMPS) - 1)) (expected 240 = (9 models x 2 methods + 6 small x exact) x 2 variants x $KTEMPS)"
  F=$TEMPS; COL=6
  ;;
esac

echo "Models with several squared diameters (expected 0):"
awk -F'\t' -v c=$COL 'NR>1 && !(($1 SUBSEP $c) in seen){seen[$1 SUBSEP $c]=1; n[$1]++} END{k=0; for(m in n) if(n[m]>1){k++; print "  " m}; print "  " k}' $F
echo "Failures in $LOG, all runs together (expected 0): $(if [ -f $LOG ]; then grep -c "FAILED\|MISSING\|SETTINGS" $LOG; else echo 0; fi)"
