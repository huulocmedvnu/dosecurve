#!/bin/bash
# Figures 1 to 5 and Supplementary Figure S1 from results/ (needs the outputs of steps 10 to 50).
set -euo pipefail
python3 -I tools/figures.py
python3 -I tools/flowchart.py
