#!/bin/bash
# Compare the 532 dereplicated MAGs with the 4,941 rumen genomes.
# skani 0.4.0 installed with: mamba create -n skani_env -c conda-forge -c bioconda skani
# (the Fir skani/0.2.2 module stopped with "Illegal instruction")
set -euo pipefail
ls ~/scratch/Jungsoo_working/GSC_metagenomics/MAG_assembly/08_coverm/site_coassembly_drep/genomes_prefixed/*.fa > mags.list
ls $PWD/mags/RUG*.fa.gz > rug.list
srun --account=def-jfowler --cpus-per-task=16 --mem=32G --time=0:30:00 \
  ~/miniconda3/envs/skani_env/bin/skani dist --ql mags.list --rl rug.list -t 16 -o results/skani_mags_vs_rug.tsv
# best rumen match per MAG with ANI >= 95% (MAG, rumen genome, ANI, % of MAG aligned)
awk -F'\t' 'NR>1 && $3>=95 { q=$2; sub(/.*\//,"",q); sub(/\.fa$/,"",q); r=$1; sub(/.*\//,"",r); sub(/\.fa\.gz$/,"",r);
  if ($3>b[q]) { b[q]=$3; ref[q]=r; af[q]=$5 } } END { for (q in b) printf "%s\t%s\t%.2f\t%.1f\n", q, ref[q], b[q], af[q] }' \
  results/skani_mags_vs_rug.tsv | sort > results/mags_rumen_best95.tsv
