#!/bin/bash
#SBATCH --job-name=bt2_align
#SBATCH --output=logs/align_%A_%a.out
#SBATCH --error=logs/align_%A_%a.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --nice=10000
# Submit:  sbatch --array=1-N 07_align_bowtie2_samtools.sh   (N = rows in samples.tsv)
# Align trimmed reads to their species reference, convert to BAM, sort, index.
# The parent library is aligned too -> baseline control for FreeBayes.

source $HOME/.bashrc
source ./00_config.sh
conda activate "$ENV_MAIN"
set -euo pipefail

read_sample "$SLURM_ARRAY_TASK_ID"
REF=$(ref_fasta "$SPECIES")
IN=$BASE/$SPECIES/fastp_out/$SAMPLE
OUT=$BASE/$SPECIES/alignments
mkdir -p "$OUT"
T=$SLURM_CPUS_PER_TASK

# bowtie2 defaults (end-to-end, --sensitive) as before; read group so FreeBayes labels the sample
bowtie2 -p "$T" -x "${REF%.fasta}" \
        -1 "$IN/${SAMPLE}_R1.fastq.gz" -2 "$IN/${SAMPLE}_R2.fastq.gz" \
        --rg-id "$SAMPLE" --rg "SM:$SAMPLE" --rg "PL:ILLUMINA" \
        2> "$OUT/${SAMPLE}.bowtie2.log" \
  | samtools view -@ 2 -b - \
  | samtools sort -@ "$T" -m 1G -T "${TMPDIR:-/tmp}/${SAMPLE}" -o "$OUT/${SAMPLE}.sorted.bam" -

samtools index "$OUT/${SAMPLE}.sorted.bam"

# QC for the supplement: mapping rate + mean depth
samtools flagstat "$OUT/${SAMPLE}.sorted.bam" > "$OUT/${SAMPLE}.flagstat.txt"
samtools coverage "$OUT/${SAMPLE}.sorted.bam" > "$OUT/${SAMPLE}.coverage.txt"
tail -1 "$OUT/${SAMPLE}.bowtie2.log"
