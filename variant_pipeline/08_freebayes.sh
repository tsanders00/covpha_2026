#!/bin/bash
#SBATCH --job-name=freebayes
#SBATCH --output=logs/freebayes_%A_%a.out
#SBATCH --error=logs/freebayes_%A_%a.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --nice=10000

source $HOME/.bashrc
source ./00_config.sh
conda activate "$ENV_MAIN"
set -euo pipefail

read_sample "$SLURM_ARRAY_TASK_ID"
REF=$(ref_fasta "$SPECIES")
BAM=$BASE/$SPECIES/alignments/${SAMPLE}.sorted.bam
OUT=$BASE/$SPECIES/freebayes_out
mkdir -p "$OUT"

freebayes -f "$REF" -p 1 -g 1000 -b "$BAM" -v "$OUT/${SAMPLE}.vcf"

grep -vc '^#' "$OUT/${SAMPLE}.vcf" | xargs echo "raw variant records:"
