#!/bin/zsh
# Re-runs every script that fits phyloglm WITH predictors, with multi-start
# fitting (fit_helpers.R, AUXO_MULTISTART unset = on), at both thresholds.
# Single-start fits are kept in results/default_start/.
# Order: S06 before 03 (03 draws Figure 3 error bars from S06); S04 last (reads 03).
cd "$(dirname "$0")"
R=${RSCRIPT:-Rscript}
mkdir -p ../logs
run() { # script threshold [extra env]
  local s=$1 t=$2; shift 2
  echo "$(date +%H:%M) start $s c$t $*"
  env AUXO_THRESHOLD=$t "$@" $R $s.R > ../logs/ms_${s}_c${t}${1:+_${1#*=}}.log 2>&1 \
    && echo "$(date +%H:%M) done  $s c$t $*" || echo "$(date +%H:%M) FAIL  $s c$t $*"
}
laneA() {
  for t in 85 95; do run S06_r2_jackknife $t; done
  for t in 85 95; do run S03_fine_env_sensitivity $t S03_COHORT=mags_tree; done
  for t in 85 95; do run S03_fine_env_sensitivity $t; done
  for t in 85 95; do run 03_environment_models $t; done
}
laneB() {
  for t in 85 95; do run 04_cog_models $t; done
  for t in 85 95; do run S09_cog_beyond_genome_size $t; done
}
laneA > ../logs/ms_laneA.log 2>&1 &
laneB > ../logs/ms_laneB.log 2>&1 &
wait
for t in 85 95; do run S04_loco_env_auc $t; done >> ../logs/ms_laneA.log 2>&1
echo "$(date +%H:%M) ALL DONE" >> ../logs/ms_laneA.log
