#!/bin/bash
#SBATCH --job-name=bakta
#SBATCH --output=logs/bakta_%A_%a.out
#SBATCH --error=logs/bakta_%A_%a.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=0-2
#SBATCH --nice=10000
# Annotate the three final references -> .gbff used by snp_analysis.py
# Contig names are kept (--keep-contig-headers) so GBFF, BAM and VCF all use the same IDs.

source $HOME/.bashrc
source ./00_config.sh
conda activate "$ENV_BAKTA"
set -euo pipefail

SPP=(P_a S_m K_p); PREFIX=(Pa S_marcescens KP12)   # prefixes = names snp_analysis.py expects
SP=${SPP[$SLURM_ARRAY_TASK_ID]}; P=${PREFIX[$SLURM_ARRAY_TASK_ID]}
REF=$(ref_fasta "$SP")

bakta --db "$BAKTA_DB" --output "$BASE/$SP/bakta_out" --prefix "$P" \
      --keep-contig-headers --threads "$SLURM_CPUS_PER_TASK" --force \
      "$REF"

cp "$BASE/$SP/bakta_out/$P.gbff" "$BASE/$SP/$P.gbff"
