#!/bin/bash
# Shared settings + helpers. Sourced by every step; edit paths HERE only.

BASE=/lustre/scratch/users/torben.sanders/var_calling_covpha   # layout: $BASE/{S_m,K_p,P_a}/{fastp_out,ref_genome,alignments,freebayes_out}
RAW_DIR=/lustre/scratch/users/torben.sanders/var_calling_covpha/raw_reads
SAMPLES=$BASE/samples.tsv

# conda envs (spades/freebayes were in var_calling originally)
ENV_MAIN=var_calling      # fastp, spades, blast, bowtie2, samtools, freebayes
ENV_RAGOUT=ragout         
ENV_BAKTA=bakta           

BAKTA_DB=/lustre/scratch/users/torben.sanders/bakta_db/db      
BLAST_DB=/lustre/scratch/users/torben.sanders/blastdb/nt       

# Guide references chosen from BLAST (step 03) -> used by Ragout (step 04)
SM_GUIDE=$BASE/S_m/ref_genome/CP142092_S_sarumanii.fasta
KP_GUIDE=$BASE/K_p/ref_genome/KP_strain_AR_0146_complete.fasta   # CP021685.1

# 1 = append Ragout's unplaced contigs (plasmids, unplaced chromosomal pieces) to the final reference.
# 0 = scaffolds only (what you did before; reads from plasmids then mis-map onto the chromosome).
INCLUDE_UNPLACED=1

# Final reference used for Bakta, Bowtie2 and FreeBayes
ref_fasta() {
  case "$1" in
    P_a) echo "$BASE/P_a/ref_genome/50071.fasta" ;;                      # CP012001.1, DSM 50071
    S_m) echo "$BASE/S_m/ref_genome/ragout_out/SM_reference.fasta" ;;
    K_p) echo "$BASE/K_p/ref_genome/ragout_out/KP12_reference.fasta" ;;
    *)   echo "unknown species: $1" >&2; return 1 ;;
  esac
}

# Load line N (1-based, comments/blank lines skipped) of the sample sheet into SPECIES SAMPLE LIB ROLE
read_sample() {
  local line
  line=$(grep -v -e '^#' -e '^[[:space:]]*$' "$SAMPLES" | sed -n "${1}p")
  [[ -n "$line" ]] || { echo "No sample at index $1" >&2; return 1; }
  read -r SPECIES SAMPLE LIB ROLE <<< "$line"
}

n_samples() { grep -v -e '^#' -e '^[[:space:]]*$' "$SAMPLES" | wc -l; }
