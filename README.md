# dosecurve

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23936123.svg)](https://doi.org/10.5281/zenodo.23936123)

Cross-fitted joint modelling of knockdown and transcriptional response in single-cell CRISPRi perturbation screens.

`dosecurve` labels each perturbed gene as **buffered** (the transcriptional response appears only after expression of the gene has been strongly reduced) or **sensitive** (partial knockdown already produces most of the response), and reports whether the data of that perturbation allow such a label to be estimated reliably. It also contains reimplementations of two two-step methods (Song perturbation score and a Mixscale-style procedure) for side-by-side comparison.

This repository accompanies the article *Calibrated dose-response labels for single-cell CRISPRi perturbations by cross-fitted joint modelling* (Tran and Nguyen). It contains the program, the analysis scripts and the intermediate results (`results/`) from which every number, table and figure of the article can be recomputed.

## Method in brief

1. **Cross-fitting.** Cells of a perturbation are split into two folds. Gene weights estimated with adaptive shrinkage on one fold score the cells of the other, and the null distribution of scores is taken from control cells that were never used to estimate gene parameters.
2. **Joint dose model.** For each cell, the target transcript count (negative binomial) and the cross-fitted score (normal, with a term for cell-to-cell variation in response strength) are linked through a latent response `h = k^gamma`, where `k` is the knockdown. The model is fitted by EM with SQUAREM acceleration on a profile over `gamma`.
3. **Calibration.** A parametric bootstrap under `gamma = 1` with sequential stopping (up to 200 replicates) gives a p value. Perturbations with a transcriptional effect are labelled buffered (`gamma > 1`), sensitive (`gamma < 1`) or indeterminate.
4. **Identifiable regime.** Count-level simulations built from the control cells of each screen train a classifier that predicts, from seven features of a perturbation, whether its label is reliable.

## Installation

Requirements: Rust (tested with 1.99), the HDF5 C library (for example `brew install hdf5` or `apt install libhdf5-dev`), and Python 3.12 with the packages in `requirements.txt`. Supplementary Figure S1 also needs `rsvg-convert` (librsvg).

```bash
cd tools/dosecurve
cargo build --release
cd ../..
pip install -r requirements.txt
```

The binary is `tools/dosecurve/target/release/dosecurve`. Shell scripts use this path unless the environment variable `DOSECURVE` points elsewhere.

## Usage

```bash
B=tools/dosecurve/target/release/dosecurve

# 1. convert an h5ad file with raw counts into a compact cache
$B cache screen.h5ad cache/screen --col perturbation --control control

# 2. two-step methods
$B ps cache/screen out/screen_song --axis lin --bins rank --min-cells 100
$B mixscale cache/screen out/screen_mix --min-cells 100

# 3. joint model (bootstrap with up to 200 replicates, as in the article)
DOSE_BOOT=200 $B joint cache/screen out/screen_joint --min-cells 100
```

The joint model writes one row per perturbation with, among others, the phenotype statistic (`T`, `p`, `pheno`), the estimated curvature (`gamma` with profile interval), the bootstrap p value (`p_linear`), the response heterogeneity (`tau2`), the counts-only dose spread (`dose_mid`) and the label (`class`). Add `--null 1000` to append 1,000 groups of held-out control cells, and `--half 0` or `--half 1` to analyse random halves of each perturbation.

Environment variables:

| Variable | Meaning |
|---|---|
| `DOSE_BOOT` | maximum bootstrap replicates (default 50; 200 in the article, 2,000 for the false discovery rate analysis) |
| `DOSE_SEED` | bootstrap seed |
| `DOSE_TOL`, `DOSE_ITERS` | EM convergence |
| `DOSE_DUMP=prefix` | write per-cell scores and target counts |
| `DOSE_NOCF=1`, `DOSE_NOASH=1`, `DOSE_TAU=0` | component ablation: no cross-fitting, no adaptive shrinkage, no response heterogeneity |
| `DOSE_GN`, `DOSE_GMAX` | number and upper end of the `gamma` profile grid |
| `DOSE_DEG` | degrees of freedom of the alternative response shapes |

## Data

| Screen | Source |
|---|---|
| K562 essential, K562 genome-wide, RPE1 essential (Replogle et al. 2022) | scPerturb, Zenodo https://doi.org/10.5281/zenodo.13350497 |
| Jurkat and HepG2 essential (Nadig et al. 2025) | GEO GSE264667 |
| Attenuated guide series in K562 (Jost et al. 2020) | GEO GSE132080 |
| Protein half-lives in human primary cells (Mathieson et al. 2018) | Nat. Commun. 9, 689, supplementary file MOESM5 |
| Probability of haploinsufficiency (Collins et al. 2022) | Zenodo https://doi.org/10.5281/zenodo.6347673 |

`repro/00_data.sh` downloads all screens and gene annotations, checks them against published checksums (`repro/cache_md5.txt`, `repro/jost_md5.txt`) and builds the caches. RPE1 is analysed as one batch.

## Reproducing the article

Run from the repository root:

```bash
make data       # 00  download and cache the screens (about 30 GB of free disk during caching)
make real       # 10  real screens: methods, joint model (B = 200 and B = 2,000), mock groups, halves, target-UMI test
make sim        # 20  simulations: identifiability grids, component ablation, alternative shapes
make maps       # 30  identifiability maps per cell line
make analysis   # 40  tables in results/tables
make bench      # 50  wall clock and peak memory (Figure 1c, macOS /usr/bin/time)
make figures    # 60  Figures 1 to 5 and Supplementary Figure S1 in results/figures
```

`results/` holds the outputs of every step as used in the article, so steps can be rerun individually and compared. Each step skips outputs that already exist; delete a file to recompute it.

| Folder | Content |
|---|---|
| `results/real` | per-perturbation output of each method on each screen, mock groups, halves, ablation, B = 2,000 runs, per-cell data of Figure 3c |
| `results/sim` | simulated settings with truth and the output of each method |
| `results/maps` | identifiability classifiers, regime assignment of each real perturbation, held-out simulation predictions |
| `results/tables` | summary tables (calibration, false discovery rate, confusion matrices, power, complexes, gene properties, comparison with the Mixscale package, replication, out-of-range analysis) |
| `results/bench` | timing logs |
| `results/reference` | comparison with the original R implementations of the Song score (scMAGeCK and drc) and of Mixscale (R package 0.3.0) on selected K562 genes |
| `results/figures` | figures |

The comparisons with the original R code (`tools/song_extract.py`, `tools/song_ref.R`, `tools/rev_mix_export.py`, `tools/rev_mix_ref.R`) need R with Seurat, drc, hdf5r and Mixscale, and are not part of the `make` steps.

The article's runs used an Apple M3 Pro laptop (11 CPU cores, 18 GB memory) for real screens and timings, and a Linux server for simulations. With 1,000 mock groups and up to 200 bootstrap replicates, the joint model analysed the K562 essential screen in about 10 min and the RPE1 screen in about 6 min, with a peak memory footprint below 1 GB (macOS /usr/bin/time -l).

## License

MIT, see `LICENSE`.

## Citation

Tran THL, Nguyen TV. Calibrated dose-response labels for single-cell CRISPRi perturbations by cross-fitted joint modelling.

Software: Tran THL. dosecurve v1.1.0. Zenodo. https://doi.org/10.5281/zenodo.23936123
