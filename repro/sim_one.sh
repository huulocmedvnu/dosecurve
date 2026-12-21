#!/bin/bash
# One simulated setting: build semi-synthetic perturbations from held-out control cells, run
# the two-step methods (optional) and one or more joint-model variants on the same cells.
# sim_one.sh <cache> <min_cells> <outdir> <tag> "<simcache args>" <two_step 1|0> <variant> "<env>" ...
# Outputs: <outdir>/<tag>_{truth,song.genes,song.bins,mix,<variant>}.tsv, each marked <file>.done
# when complete (150 rows, intact last line); a setting is skipped when all markers exist.
B=${DOSECURVE:-tools/dosecurve/target/release/dosecurve}
src=$1; MC=$2; O=$3; t=$4; sa=$5; two=$6; shift 6; args=("$@"); NG=150
mkdir -p $O
done_() { [ -f "$1.done" ]; }
fin() { [ -f "$1" ] && [ "$(tail -c1 "$1" | od -An -c | tr -d ' ')" = '\n' ] && [ $(($(wc -l < "$1") - 1)) -eq $NG ] && mv "$1" "$2" && touch "$2.done"; }
need=0
for ((i=0; i<${#args[@]}; i+=2)); do done_ $O/${t}_${args[i]}.tsv || need=1; done
[ $two = 1 ] && { done_ $O/${t}_mix.tsv && done_ $O/${t}_song.genes.tsv || need=1; }
[ $need = 0 ] && exit 0
S=sim/${O##*/}_$t; rm -rf $S
python3 -I tools/simcache.py $src $S $sa --minsrc $MC --groups $NG > /dev/null || exit 1
cp $S/truth.tsv $O/${t}_truth.tsv
if [ $two = 1 ]; then
  done_ $O/${t}_song.genes.tsv || { $B ps $S $O/.tmp_${t}_song --axis lin --bins rank --min-cells $MC > /dev/null 2>&1 &&
    mv $O/.tmp_${t}_song.bins.tsv $O/${t}_song.bins.tsv && fin $O/.tmp_${t}_song.genes.tsv $O/${t}_song.genes.tsv; }
  done_ $O/${t}_mix.tsv || { $B mixscale $S $O/.tmp_${t}_mix --min-cells $MC > /dev/null 2>&1 && fin $O/.tmp_${t}_mix.tsv $O/${t}_mix.tsv; }
fi
for ((i=0; i<${#args[@]}; i+=2)); do
  v=${args[i]}; e=${args[i+1]}
  done_ $O/${t}_$v.tsv && continue
  env DOSE_BOOT=${DOSE_BOOT:-200} $e $B joint $S $O/.tmp_${t}_$v --min-cells $MC --threads ${SIM_THREADS:-4} > /dev/null 2>&1
  fin $O/.tmp_${t}_$v.tsv $O/${t}_$v.tsv
done
rm -rf $S
