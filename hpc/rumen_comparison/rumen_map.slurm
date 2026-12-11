#!/bin/bash
#SBATCH --account=def-jfowler
#SBATCH --job-name=rumen_map
#SBATCH --array=0-3
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --output=rumen_map_%A_%a.out
#SBATCH --error=rumen_map_%A_%a.err

# Maps Dairy Farm reads to the 4,941 cattle rumen MAGs (RUG2, Stewart et al. 2019)
# and reports rumen-derived reads and breadth of coverage per rumen genome.
set -euo pipefail
module load StdEnv/2023 minimap2/2.28 samtools/1.18

SAMPLES=(A_DF1 S_DF1 S_DF2 AC_DF2)
s=${SAMPLES[$SLURM_ARRAY_TASK_ID]}
REF="$HOME/scratch/Jungsoo_working/GSC_metagenomics/rumen_ref"
R="$HOME/scratch/Jungsoo_working/GSC_metagenomics/read_based/02_kneaddata/$s/${s}_R1_kneaddata.repeats.removed"

cd "$REF"
mkdir -p results
echo "Sample: $s"
ls -lh "$R.1.fastq.gz" "$R.2.fastq.gz"

# map all reads as single reads; keep primary alignments with >=95% identity over >=90% of the read
zcat "$R.1.fastq.gz" "$R.2.fastq.gz" \
  | minimap2 -t 12 -a -x sr rug2_4941.sr.mmi - \
  | awk -v sample="$s" -v summary="results/$s.summary.tsv" -f filter_pass_id95.awk \
  | samtools sort -@ 4 -m 2G -T "$SLURM_TMPDIR/$s" -o "results/$s.id95.bam" -

# breadth of coverage per rumen genome (contigs summed per genome)
samtools coverage "results/$s.id95.bam" \
  | awk -v s="$s" 'NR > 1 { split($1, a, "|"); len[a[1]] += $3; n[a[1]] += $4; cov[a[1]] += $5 }
      END { for (k in len) if (n[k] > 0) printf "%s\t%s\t%d\t%d\t%d\t%.5f\n", s, k, len[k], n[k], cov[k], cov[k] / len[k] }' \
  > "results/$s.genome_breadth.tsv"

cat "results/$s.summary.tsv"
echo "Genomes with breadth >= 10%: $(awk '$6 >= 0.10' results/$s.genome_breadth.tsv | wc -l)"
echo "Genomes with breadth >= 50%: $(awk '$6 >= 0.50' results/$s.genome_breadth.tsv | wc -l)"
echo "Done: $s"
