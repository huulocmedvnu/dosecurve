# Reproduce the analyses of the article from the repository root. See README.md.
.PHONY: build data real sim maps analysis bench figures all
build:
	cd tools/dosecurve && cargo build --release
data: build
	bash repro/00_data.sh
real: build
	bash repro/10_real.sh
sim: build
	bash repro/20_sim.sh
maps:
	bash repro/30_maps.sh
analysis:
	bash repro/40_analysis.sh
bench: build
	zsh repro/50_bench.sh
figures:
	bash repro/60_figures.sh
all: data real sim maps analysis bench figures
