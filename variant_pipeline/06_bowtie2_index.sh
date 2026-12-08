#!/bin/bash
#SBATCH --job-name=bt2_index
#SBATCH --output=logs/bt2_index_%j.out
#SBATCH --error=logs/bt2_index_%j.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --nice=10000
# Build Bowtie2 + samtools faidx indices ONCE per reference.
# Separate job so the alignment array doesn't race to build the same index 30x.

source $HOME/.bashrc
source ./00_config.sh
conda activate "$ENV_MAIN"
set -euo pipefail

for SP in P_a S_m K_p; do
  REF=$(ref_fasta "$SP")
  [[ -s "$REF" ]] || { echo "skip $SP: $REF missing"; continue; }
  bowtie2-build --threads "$SLURM_CPUS_PER_TASK" "$REF" "${REF%.fasta}"
  samtools faidx "$REF"     # FreeBayes needs .fai
done
