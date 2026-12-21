#!/bin/bash
# Count-level simulations: identifiability grids for each cell line, component ablation and
# parameter settings on the settings of Figure 2, and alternative dose-response shapes.
# JOBS settings run in parallel, each joint-model fit with SIM_THREADS threads.
set -uo pipefail
J=${JOBS:-4}
for f in grids ablation shapes; do
  xargs -P $J -L 1 bash repro/sim_one.sh < repro/configs/$f.txt
done
echo SIM_OK
