#!/bin/bash
#SBATCH --job-name=spades_Sm
#SBATCH --output=logs/spades_%j.out
#SBATCH --error=logs/spades_%j.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH --time=23:59:59
#SBATCH --nice=10000
# De novo assembly of the S. marcescens of K.pneumoniae

source $HOME/.bashrc
source ./00_config.sh
conda activate "$ENV_MAIN"
set -euo pipefail

SAMPLE=Sm12_parent
IN=$BASE/S_m/fastp_out/$SAMPLE
OUT=$BASE/S_m/ref_genome/spades_out

if [[ -s "$OUT/contigs.fasta" ]]; then
  echo "contigs.fasta exists - skipping"; exit 0
fi
rm -rf "$OUT"   # SPAdes refuses to restart cleanly into a half-finished dir

spades.py --isolate \
  -1 "$IN/${SAMPLE}_R1.fastq.gz" -2 "$IN/${SAMPLE}_R2.fastq.gz" \
  -o "$OUT" -t "$SLURM_CPUS_PER_TASK" -m 60

# Quick sanity numbers for the methods/supplement
grep -c '>' "$OUT/contigs.fasta" | xargs echo "n_contigs:"
grep -v '>' "$OUT/contigs.fasta" | tr -d '\n' | wc -c | xargs echo "total_bp:"
