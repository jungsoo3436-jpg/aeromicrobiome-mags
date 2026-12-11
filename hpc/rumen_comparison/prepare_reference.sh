#!/bin/bash
# Download and prepare the RUG2 rumen genome reference (Stewart et al. 2019;
# Edinburgh DataShare doi:10.7488/ds/2470). Run from the rumen_ref directory.
set -euo pipefail
wget -c -O rug2.tar.gz https://datashare.ed.ac.uk/bitstreams/7114bb7c-cfa7-4354-97ca-d55100577fcc/download
tar -xzf rug2.tar.gz ./mags                      # 4,941 RUG*.fa.gz genomes (+1 tig file, not used)
for f in mags/RUG*.fa.gz; do g=$(basename "$f" .fa.gz); zcat "$f" | sed "s/^>/>${g}|/"; done > rug2_4941.prefixed.concat.fa
# minimap2 index (run on a compute node; ~56 GB peak memory)
module load StdEnv/2023 minimap2/2.28
minimap2 -x sr -I 20G -t 16 -d rug2_4941.sr.mmi rug2_4941.prefixed.concat.fa
