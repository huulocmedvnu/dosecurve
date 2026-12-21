#!/bin/zsh
# Wall clock and peak memory of each method on the K562 and RPE1 essential screens with 1,000 mock
# groups (Figure 1c). Run on the machine named in the Methods; /usr/bin/time -l is the macOS form.
set -u
B=${DOSECURVE:-tools/dosecurve/target/release/dosecurve}; O=results/bench; mkdir -p $O
for x in k562:cache/k562ess:100 rpe1:cache/rpe1:50; do
  n=${x%%:*}; r=${x#*:}; c=${r%%:*}; m=${r##*:}
  /usr/bin/time -l $B ps $c $O/${n}_song --axis lin --bins rank --null 1000 --min-cells $m 2> $O/${n}_song.log
  /usr/bin/time -l $B mixscale $c $O/${n}_mix --null 1000 --min-cells $m 2> $O/${n}_mix.log
  /usr/bin/time -l env DOSE_BOOT=200 DOSE_SEED=0 $B joint $c $O/${n}_joint --null 1000 --min-cells $m 2> $O/${n}_joint.log
done
echo BENCH_DONE
