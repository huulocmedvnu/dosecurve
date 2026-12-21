#!/bin/bash
# Download the public screens, check them against published checksums, and build the count caches.
# Run from the repository root. Needs about 30 GB of free disk during caching.
set -euo pipefail
B=${DOSECURVE:-tools/dosecurve/target/release/dosecurve}
Z=https://zenodo.org/api/records/13350497/files
G=https://ftp.ncbi.nlm.nih.gov/geo/series
mkdir -p ext/scperturb ext/nadig2025 ext/jost2020 cache
get() { [ -f "$2" ] && [ "$(md5sum "$2" | cut -c1-32)" = "$3" ] && return; curl -sfL -C - --retry 10 -o "$2" "$1"
        [ "$(md5sum "$2" | cut -c1-32)" = "$3" ] || { echo "checksum mismatch: $2"; exit 1; }; }
# Replogle et al. 2022 through scPerturb (checksums published by Zenodo)
get $Z/ReplogleWeissman2022_K562_essential.h5ad/content ext/scperturb/k562ess.h5ad d8cba17576d1a8afc0f7d71b79cad0f7
get $Z/ReplogleWeissman2022_rpe1.h5ad/content           ext/scperturb/rpe1.h5ad    cc7f1ec50aeb3a3e1b4a6cfa713d80fa
get $Z/ReplogleWeissman2022_K562_gwps.h5ad/content      ext/scperturb/k562gw.h5ad  13db594f8f1d2ccb88fec44a13e414dc
for c in k562ess rpe1; do [ -f cache/$c/members.bin ] || $B cache ext/scperturb/$c.h5ad cache/$c; done
[ -f cache/gwps/members.bin ] || $B cache ext/scperturb/k562gw.h5ad cache/gwps
# RPE1 is analysed as one batch, as in the original analysis
rm -f cache/rpe1/batch.bin
# Nadig et al. 2025 (GEO GSE264667): older AnnData layout, add a perturbation column and gene symbols
for c in jurkat hepg2; do
  H=ext/nadig2025/GSE264667_${c}_raw_singlecell_01.h5ad
  [ -f cache/$c/members.bin ] && continue
  curl -sfL -C - --retry 10 -o $H $G/GSE264nnn/GSE264667/suppl/$(basename $H)
  python3 -I tools/h5ad_addcol.py $H
  $B cache $H cache/$c --col perturbation --control control
  python3 -I tools/genes_from_var.py $H cache/$c
done
# Jost et al. 2020 (GEO GSE132080): attenuated guide series
for f in GSE132080_10X_barcodes.tsv.gz GSE132080_10X_genes.tsv.gz GSE132080_10X_matrix.mtx.gz \
         GSE132080_cell_identities.csv.gz GSE132080_sgRNA_barcode_sequences_and_phenotypes.csv.gz; do
  [ -f ext/jost2020/$f ] || curl -sfL --retry 10 -o ext/jost2020/$f $G/GSE132nnn/GSE132080/suppl/$f
done
md5sum -c repro/jost_md5.txt
[ -f cache/jost/members.bin ] || { python3 -I tools/jost_prep.py ext/jost2020 ext/jost2020/jost.h5ad
  $B cache ext/jost2020/jost.h5ad cache/jost --col perturbation --control control; }
# gene annotations: protein half-lives (Mathieson et al. 2018, supplementary file MOESM5) and
# probabilities of haploinsufficiency (Collins et al. 2022, Zenodo 6347673)
mkdir -p ext/halflife ext/collins2022
get "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-018-03106-1/MediaObjects/41467_2018_3106_MOESM5_ESM.xlsx" ext/halflife/m5.xlsx 37413ab00d000be6c4740254885ece1b
get "https://zenodo.org/api/records/6347673/files/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz/content" ext/collins2022/Collins_rCNV_2022.dosage_sensitivity_scores.tsv.gz 4ac5fa98fac40180e7848fdec7d4179b
# the caches must match those of the study
md5sum -c repro/cache_md5.txt
echo DATA_OK
