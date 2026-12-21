#!/bin/bash
# Identifiability maps: one classifier per cell line, trained on the simulations of that line,
# applied to the real perturbations. The genome-wide K562 screen uses the K562 map.
set -euo pipefail
R=results/real; M=results/maps; S=results/sim; mkdir -p $M results/empty
map() {  # map <name> <joint/song/mix prefix> <SIMMED> <SIMEFF>
  SIMMED=$3 SIMEFF=$4 FPR_OUT=$M/$1_fpr.tsv CLF_OUT=$M/$1_clf.pkl PRED=$M/$1_testpred.tsv \
    python3 -I tools/realmap2.py $R/$2_joint.tsv $R/$2_song.genes.tsv $R/$2_mix.tsv $M/$1_regime.tsv > $M/$1_map.log 2>&1
}
map k562 k562 $S/k562_med $S/k562_eff
for n in rpe1 jurkat hepg2; do map $n $n results/empty $S/$n; done
[ -f $R/k562gw_joint.tsv ] && map k562gw k562gw $S/k562_med $S/k562_eff
echo MAPS_OK
