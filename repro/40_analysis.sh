#!/bin/bash
# Tables of the article, from results/real, results/sim and results/maps.
set -euo pipefail
T=results/tables; M=results/maps; R=results/real; mkdir -p $T
py() { python3 -I "$@"; }
py tools/lines4.py > $T/lines4.txt
py tools/rev_boot.py $M/k562_regime.tsv > $T/bootstrap_stability.txt
py tools/rev_fdr.py > $T/fdr.txt
py tools/rev_tertile.py $M/k562_testpred.tsv $M/k562_regime.tsv > $T/k562_tertile.txt
: > $T/complex_covariates.txt
for n in k562 jurkat rpe1 hepg2; do py tools/rev_confound.py $M/${n}_regime.tsv $R/${n}_joint.tsv $n >> $T/complex_covariates.txt; done
py tools/rev_summary.py results/sim/ablation $T/ablation_summary.tsv $M/k562_clf.pkl
py tools/rev_summary.py results/sim/shapes $T/shapes_summary.tsv $M/k562_clf.pkl
py tools/rev_matched.py results/sim/ablation $M/k562_clf.pkl > $T/matched_regime.txt
py tools/rev_matched.py results/sim/ablation > $T/matched_all.txt
py tools/rev_confusion.py results/sim/ablation $M/k562_clf.pkl $M/k562_regime.tsv $T/k562 > $T/confusion.txt
py tools/rev_power.py results/sim/ablation $M/k562_clf.pkl $T/k562_power.tsv > /dev/null
py tools/rev_gene_props.py $M $T/gene_props > $T/gene_props.txt
py tools/rev_mix_compare.py > $T/mixscale_reference.txt
py tools/rev_grid_false.py $M/k562_testpred.tsv $M/k562_regime.tsv > $T/k562_grid_false.txt
for n in k562 rpe1; do py tools/bench_metrics.py $n > /dev/null; done
py tools/jost_guides.py > $T/jost_guides.txt
[ -f $M/k562gw_regime.tsv ] && py tools/replicate_k562.py > $T/k562_replication.txt
py tools/crossline.py $M/k562_regime.tsv $M/rpe1_regime.tsv $R/k562_target_mix.tsv $R/rpe1_target_mix.tsv $T/crossline > $T/crossline.txt
py tools/rev_range.py > $T/range.txt
echo ANALYSIS_OK
