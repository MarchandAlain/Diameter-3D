#!/bin/bash
# Variations of the bishop ('fou' of shapes.py): file order, rotation, noise, elongation; one PTS folder
# per variant. Reference version of the radial filter.
#   [N=204800] [PTS=...] bash mb_var.sh dist    distances per point (radial, M&B exact)
#   [N=204800] [PTS=...] bash mb_var.sh temps   CPU times (radial, peled, M&B exact), idle machine
# ORDRES (default "mel"): suffixes of the files; orders of ordonne_pts.py (mel, bh, hb, tour) or
#   rotations of tourne_pts.py (mel-r<name>).
# REGLAGES (default "def"): settings of the radial filter among def, file, fileN, e.g. REGLAGES="def file fileN".
# METHODES: measured methods, among pipeline peled exact (default: the three; pipeline = each setting of
#   REGLAGES), e.g. N=1638400 PTS=/mnt/d/diam3d/fou METHODES="pipeline peled" bash mb_var.sh temps
# Settings (environment variables set for each call, every other one removed):
#   def    default settings (phi order by chunks of 1024, R256 blocks)
#   file   PIPELINE_ORDER=file (file order)
#   fileN  PIPELINE_ORDER=file PIPELINE_K=N PIPELINE_K_MX=N (file order, a single block)
# The effective settings read on the pipeline_blocks line are copied into the dist file.
# N = 12800: 16 clouds; N >= 204800: 8 clouds. M&B exact: 5 runs, a single one from EXACT_UN on.
# Clouds: $PTS/fou_<N>_s<i>_<order>.pts (default: pts/fou beside the binaries).
# Rotations (tourne_pts.py): order mel-r<name> (rotated copy of mel, e.g.
#   ORDRES="mel mel-rz45 mel-rx45 mel-rdiag mel-rand"). Its doubles differ from mel: the squared diameter
#   is checked by (N, cloud, rotation), the unrotated orders forming a single rotation.
# Resume: a measurement already done is not redone. Outputs in the current folder:
#   mb_var_<N>_dist.tsv, mb_var_<N>_temps.tsv, mb_var_<N>_log.txt.
# One instance at a time, and nothing else heavy meanwhile (common lock mb_sphere_dist.lock).
MODE=${1:-}
unset PIPELINE_ORDER PIPELINE_ORDER_B PIPELINE_PHI PIPELINE_K PIPELINE_K_MX \
      PIPELINE_COMPACT_F PIPELINE_COMPACT_HOLES PIPELINE_COPY
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)   # folder of the script (= folder of the binaries), on any machine
BIN=${BIN:-$HERE}
N=${N:-12800}
EXACT_UN=${EXACT_UN:-204800}   # practical value, tunable: from this size on, M&B exact with 1 run
if [ $N -ge 204800 ]; then NUAGES=${NUAGES:-8}; else NUAGES=${NUAGES:-16}; fi
ORDRES=${ORDRES:-"mel"}
REGLAGES=${REGLAGES:-"def"}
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
D=${PTS:-$BIN/pts/fou}
DIST=mb_var_${N}_dist.tsv
TEMPS=mb_var_${N}_temps.tsv
LOG=mb_var_${N}_log.txt

case $MODE in dist|temps) ;; *) echo "usage: [N=...] [PTS=...] [ORDRES=...] [REGLAGES=...] [METHODES=...] bash mb_var.sh dist|temps" >&2; exit 2;; esac
[ -n "$REGLAGES" ] || { echo "REGLAGES empty: stop." >&2; exit 2; }
for r in $REGLAGES; do
  case $r in def|file|fileN) ;; *) echo "unknown setting: $r (expected def, file, fileN): stop." >&2; exit 2;; esac
done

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

fichier() { echo "$D/fou_${N}_s$1_$2.pts"; }   # $1 cloud number  $2 order
reglage() {   # $1 setting: environment variables to set (for env)
  case $1 in
    def) echo "";;
    file) echo "PIPELINE_ORDER=file";;
    fileN) echo "PIPELINE_ORDER=file PIPELINE_K=$N PIPELINE_K_MX=$N";;
  esac
}
opt_meth() { case $1 in exact) echo "-meth exact";; peled) echo "-meth peled -upd max-exact";; *) echo "-meth pipeline";; esac; }
champ() { echo "$1" | grep -o " $2=[^ ]*" | head -1 | cut -d= -f2; }   # $1 line  $2 name: value

declare -A FAIT
charge() {  # $1 output file, $2 number of key columns
  [ -f "$1" ] || return
  while IFS=$'\t' read -r -a c; do
    [ "${c[0]}" = N ] && continue
    FAIT["$(IFS=$'\t'; echo "${c[*]:0:$2}")"]=1
  done < "$1"
}

m=0
for ((i = 0; i < NUAGES; i++)); do for o in $ORDRES; do
  p=$(fichier $i $o); [ -f "$p" ] || { echo "MISSING: $p" | tee -a $LOG; m=$((m+1)); }
done; done
[ $m -eq 0 ] || { echo "$m files missing: stop." >&2; exit 1; }

dist_pipeline() {   # $1 cloud  $2 order  $3 setting: one pipeline line in $DIST
  local key out blk st sq
  key="$N"$'\t'"$1"$'\t'"$2"$'\t'"pipeline_$3"
  [ -n "${FAIT[$key]:-}" ] && return
  out=$(env $(reglage $3) $PSTATS -mode eval -meth pipeline -pts $(fichier $1 $2) -trials 1 2>&1)
  blk=$(echo "$out" | grep "^pipeline_blocks " | head -1)
  st=$(echo "$out" | grep "^pipeline_stats " | head -1)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$blk" ] || [ -z "$st" ] || [ -z "$sq" ]; then
    echo "FAILED: dist $1 $2 pipeline_$3" | tee -a $LOG; return
  fi
  # same columns as mb_fN.sh, plus the effective settings (k, k_mx, order_s: 0 = file order)
  echo -e "$key\t$(awk -v s="$st" -v sq="$sq" '
    function f(k,  a){ if (match(s, " " k "=[^ ]*")) { a = substr(s, RSTART + length(k) + 2, RLENGTH - length(k) - 2); return a + 0 } return 0 }
    BEGIN {
      n = f("N"); md = f("md_dist"); mx = f("mx_dist"); f0 = f("d_filter0"); rc = f("d_recalls"); c = f("lazy_tested")
      er = f("elim_radial"); err = f("elim_radial_recalls")
      surv = f("mx_run") ? sprintf("%.6f", (n - (er - err)) / n) : "-"
      printf "%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%d\t%s\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%d\t%d",
        (md + mx) / n, md / n, (f0 + rc) / n, c / n, (mx - f0 - rc - c) / n, mx / n, f("mx_run"), surv,
        (er - err) / n, err / n, f("lazy_elim") / n, f("elim_c") / n, f("elim_local") / n,
        f("copied"), f("compactions")
    }')\t$(champ "$blk" k)\t$(champ "$blk" k_mx)\t$(champ "$blk" order_s)\t$sq" >> $DIST
}

dist_exact() {   # $1 cloud  $2 order: one exact line in $DIST (D/N only, as mb_fN.sh; squared checked in the times)
  local key c
  key="$N"$'\t'"$1"$'\t'"$2"$'\t'exact
  [ -n "${FAIT[$key]:-}" ] && return
  c=$($STATS -mode time -meth exact -pts $(fichier $1 $2) -trials 1 2>>$LOG | grep -o "average complexity = [^ ]*" | head -1 | cut -d' ' -f4)
  if [ -z "$c" ]; then echo "FAILED: dist $1 $2 exact" | tee -a $LOG; return; fi
  echo -e "$key\t$c\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-" >> $DIST
}

temps_un() {   # $1 cloud  $2 order  $3 method (pipeline_<setting>, peled, exact)  $4 k: one line in $TEMPS
  local key out t sq env_r=""
  key="$N"$'\t'"$1"$'\t'"$2"$'\t'"$3"$'\t'"$4"
  [ -n "${FAIT[$key]:-}" ] && return
  case $3 in pipeline_*) env_r=$(reglage ${3#pipeline_});; esac
  out=$(env $env_r $EVAL -mode eval $(opt_meth $3) -pts $(fichier $1 $2) -trials 1 2>>$LOG)
  t=$(echo "$out" | grep -o "computation time (1) = [^ ]*" | head -1 | cut -d' ' -f5)
  sq=$(echo "$out" | grep -o "squared = [^)]*" | head -1 | cut -d' ' -f3)
  if [ -z "$t" ] || [ -z "$sq" ]; then echo "FAILED: temps $1 $2 $3 $4" | tee -a $LOG; return; fi
  echo -e "$key\t$t\t$sq" >> $TEMPS
}

controle() {   # $1 file, $2 column of the squared: groups (N cloud rotation) with several squared
  # rotation = part of the order after '-' (mel-rx45 -> rx45), '-' for mel, bh, hb, tour (same doubles)
  echo "Groups (N cloud rotation) with several squared diameters, all methods together (expected 0):"
  awk -F'\t' -v c=$2 'NR>1 && $c!="-"{i=index($3,"-r"); rot=i?substr($3,i+1):"-"; k=$1" "$2" "rot; if(!((k SUBSEP $c) in seen)){seen[k SUBSEP $c]=1; n[k]++}} END{z=0; for(k in n) if(n[k]>1){z++; print "  " k}; print "  " z}' $1
}

no=$(echo $ORDRES | wc -w)
nr=$(echo $REGLAGES | wc -w)
case $MODE in
dist)
  [ -f $DIST ] || echo -e "N\tnuage\tordre\tmethode\tdn\tmd\tfiltre\tC\tD\tmx\tmx_run\tsurvivants_filtre0\tel_filtre0\tel_compact\tel_vol\tel_C\tel_local\tcopied\tcompactions\tk\tk_mx\torder_s\tsquared" > $DIST
  charge $DIST 4
  for ((i = 0; i < NUAGES; i++)); do
    for o in $ORDRES; do
      veut pipeline && for r in $REGLAGES; do dist_pipeline $i $o $r; done
      veut exact && dist_exact $i $o
    done
    echo "$(date +%H:%M) dist nuage $i: done"
  done
  echo "Lines: $(($(wc -l < $DIST) - 1)) (expected $((NUAGES * no * (nr * vp + ve))))"
  controle $DIST 23
  ;;
temps)
  [ -f $TEMPS ] || echo -e "N\tnuage\tordre\tmethode\tk\tsecondes\tsquared" > $TEMPS
  charge $TEMPS 5
  for ((i = 0; i < NUAGES; i++)); do
    for o in $ORDRES; do
      for ((k = 1; k <= KTEMPS; k++)); do   # interleaved
        veut pipeline && for r in $REGLAGES; do temps_un $i $o pipeline_$r $k; done
        veut peled && temps_un $i $o peled $k
        veut exact && { [ $N -lt $EXACT_UN ] || [ $k -eq 1 ]; } && temps_un $i $o exact $k
      done
    done
    echo "$(date +%H:%M) temps nuage $i: done"
  done
  kx=$KTEMPS; [ $N -ge $EXACT_UN ] && kx=1
  echo "Lines: $(($(wc -l < $TEMPS) - 1)) (expected $((NUAGES * no * ((nr * vp + vl) * KTEMPS + ve * kx))))"
  controle $TEMPS 7
  ;;
esac
echo "Failures in $LOG, all runs together (expected 0): $(if [ -f $LOG ]; then grep -c "FAILED\|MISSING" $LOG; else echo 0; fi)"
