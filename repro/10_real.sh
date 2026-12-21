#!/bin/bash
# Real screens: two-step methods, joint model (B = 200 main analysis, B = 2000 for the false
# discovery rate analysis), mock groups, split halves, component ablation on mock groups, and
# the target-UMI test. Outputs in results/real. Each output is written under a temporary name
# and renamed when complete, so an interrupted run resumes where it stopped.
set -uo pipefail
B=${DOSECURVE:-tools/dosecurve/target/release/dosecurve}; R=results/real; T=${THREADS:-8}
mkdir -p $R
# run <output> <command with OUT where the output prefix goes>: skip if done, write .tmp then rename
run() {
  local o=$1; shift; [ -f $R/$o.tsv ] && return 0
  "${@/#OUT/$R/.tmp_$o}" > $R/$o.log 2>&1 && mv $R/.tmp_$o.tsv $R/$o.tsv
}
song() { local o=$1 c=$2; shift 2; [ -f $R/${o}_song.genes.tsv ] && return 0
  $B ps $c $R/.tmp_${o}_song --axis lin --bins rank "$@" > $R/${o}_song.log 2>&1 &&
  mv $R/.tmp_${o}_song.bins.tsv $R/${o}_song.bins.tsv && mv $R/.tmp_${o}_song.genes.tsv $R/${o}_song.genes.tsv; }
joint() { local o=$1 b=$2 s=$3 c=$4; shift 4; run $o env DOSE_BOOT=$b DOSE_SEED=$s $B joint $c OUT --threads $T "$@"; }
# screen name, cache, minimum cells per perturbation
LINES="k562:cache/k562ess:100 rpe1:cache/rpe1:50 jurkat:cache/jurkat:50 hepg2:cache/hepg2:50 jost:cache/jost:100 k562gw:cache/gwps:"
for x in $LINES; do
  IFS=: read n c m <<< "$x"; mc=${m:+--min-cells $m}
  song $n $c $mc
  run ${n}_mix $B mixscale $c OUT $mc
  joint ${n}_joint 200 0 $c $mc
  [ $n = jost ] || [ $n = k562gw ] || { joint ${n}_joint_b2000_seed0 2000 0 $c $mc; joint ${n}_joint_b2000_seed1 2000 1 $c $mc; }
  [ -f $R/${n}_target_mix.tsv ] || python3 -I tools/target_mix.py $c $R/${n}_target_mix.tsv all > $R/${n}_target_mix.log 2>&1
done
# per-cell scores and target counts of the attenuated-guide screen (guide-level analysis)
mkdir -p $R/jost_cells
[ -f $R/jost_cells/d_ALDOA.tsv ] || DOSE_BOOT=0 DOSE_DUMP=$R/jost_cells/d $B joint cache/jost $R/.tmp_jostdump --min-cells 100 > /dev/null 2>&1; rm -f $R/.tmp_jostdump*
# per-cell scores and target counts of K562 perturbations (Figure 3c) and target-UMI fits of the example genes
mkdir -p $R/k562_cells
[ -f $R/k562_cells/d_PSMC4.tsv ] || DOSE_BOOT=0 DOSE_DUMP=$R/k562_cells/d $B joint cache/k562ess $R/.tmp_k562dump --min-cells 100 > /dev/null 2>&1; rm -f $R/.tmp_k562dump*
[ -f $R/k562_target_mix_examples.tsv ] || python3 -I tools/target_mix.py cache/k562ess $R/k562_target_mix_examples.tsv PSMC4,POLR2B,RPS19 > /dev/null 2>&1
# bootstrap stability in K562: second seed at B = 200, and both seeds at B = 20
joint k562_joint_seed1 200 1 cache/k562ess --min-cells 100
joint k562_joint_b20_seed0 20 0 cache/k562ess --min-cells 100
joint k562_joint_b20_seed1 20 1 cache/k562ess --min-cells 100
# 1,000 mock groups of held-out control cells, and random halves of each perturbation
for x in k562:cache/k562ess:100 rpe1:cache/rpe1:50; do
  IFS=: read n c m <<< "$x"
  for p in "mock --null 1000" "half0 --half 0" "half1 --half 1"; do
    set -- $p; t=$1; shift
    song ${n}_$t $c --min-cells $m "$@"
    run ${n}_${t}_mix $B mixscale $c OUT --min-cells $m "$@"
    joint ${n}_${t}_joint 200 0 $c --min-cells $m "$@"
  done
done
# component ablation on K562 mock groups (phenotype test only, no bootstrap)
for v in "nocf DOSE_NOCF=1" "noash DOSE_NOASH=1" "notau DOSE_TAU=0"; do
  set -- $v; run k562_mock_$1 env DOSE_BOOT=0 $2 $B joint cache/k562ess OUT --null 1000 --min-cells 100 --threads $T
done
echo REAL_OK
