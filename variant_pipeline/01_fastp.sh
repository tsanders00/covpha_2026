#!/bin/bash
#SBATCH --job-name=fastp
#SBATCH --output=logs/fastp_%A_%a.out
#SBATCH --error=logs/fastp_%A_%a.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --nice=10000
# Submit:  sbatch --array=1-$(grep -vc -e '^#' -e '^$' samples.tsv) 01_fastp.sh
# One array task = one library (parent + colonies, all species).

source $HOME/.bashrc
source ./00_config.sh   # submit from this folder
conda activate "$ENV_MAIN"
set -euo pipefail

read_sample "$SLURM_ARRAY_TASK_ID"

# Exactly one R1 and one R2 must match the library ID
R1=( "$RAW_DIR"/${LIB}*_R1*.fastq.gz ); R2=( "$RAW_DIR"/${LIB}*_R2*.fastq.gz )
[[ ${#R1[@]} -eq 1 && -f ${R1[0]} && ${#R2[@]} -eq 1 && -f ${R2[0]} ]] \
  || { echo "ERROR: need exactly one R1/R2 for $LIB, got: ${R1[*]} | ${R2[*]}"; exit 1; }

OUT=$BASE/$SPECIES/fastp_out/$SAMPLE
mkdir -p "$OUT"

# Same trimming parameters as your other fastp runs. Changes:
#  - output .fastq.gz (otherwise -z is ignored and output is uncompressed)
#  - -w = allocated CPUs (fastp caps at 16; -w 32 on 6 CPUs oversubscribes)
fastp -i "${R1[0]}" -I "${R2[0]}" \
      -o "$OUT/${SAMPLE}_R1.fastq.gz" -O "$OUT/${SAMPLE}_R2.fastq.gz" \
      -h "$OUT/${SAMPLE}_fastp.html" -j "$OUT/${SAMPLE}_fastp.json" \
      -z 4 -n 10 -l 60 -5 -3 -W 8 -M 20 -c -g -x \
      -w "$SLURM_CPUS_PER_TASK"

echo "[$(date)] fastp done: $SAMPLE ($LIB)"
