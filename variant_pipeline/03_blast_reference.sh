#!/bin/bash
#SBATCH --job-name=blast_ref
#SBATCH --output=logs/blast_%j.out
#SBATCH --error=logs/blast_%j.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 16
#SBATCH --mem=60G
#SBATCH --time=12:00:00
#SBATCH --nice=10000
# Identify the closest complete genome to guide Ragout scaffolding.
# blastn all contigs vs local DB, then rank subjects by summed bitscore over all contigs
# (single best hit per contig would favour whichever genome has one long match).

source $HOME/.bashrc
source ./00_config.sh
conda activate "$ENV_MAIN"
set -euo pipefail

declare -A CONTIGS=(
  [S_m]=$BASE/S_m/ref_genome/spades_out/contigs.fasta
  [K_p]=$KP_CONTIGS
)

for SP in S_m K_p; do
  Q=${CONTIGS[$SP]}
  [[ -s "$Q" ]] || { echo "skip $SP: no contigs at $Q"; continue; }
  OUT=$BASE/$SP/ref_genome/blast_out
  mkdir -p "$OUT"

  # contigs >= 1 kb only: short repeat contigs hit everything and add noise
  awk 'BEGIN{RS=">";ORS=""} NR>1{s=substr($0,index($0,"\n")+1); gsub(/\n/,"",s); if(length(s)>=1000) print ">"$0}' "$Q" > "$OUT/query_1kb.fasta"

  blastn -query "$OUT/query_1kb.fasta" -db "$BLAST_DB" \
         -task megablast -evalue 1e-50 -max_target_seqs 20 -max_hsps 5 \
         -num_threads "$SLURM_CPUS_PER_TASK" \
         -outfmt "6 qseqid sseqid pident length qlen evalue bitscore stitle" \
         > "$OUT/contigs_vs_db.tsv"

  # Rank subjects: summed bitscore, n contigs hit, mean identity
  awk -F'\t' '{bs[$2]+=$7; id[$2]+=$3; n[$2]++; t[$2]=$8; if(!(($2 SUBSEP $1) in seen)){seen[$2,$1]=1; c[$2]++}}
              END{for(s in bs) printf "%s\t%.0f\t%d\t%.2f\t%s\n", s, bs[s], c[s], id[s]/n[s], t[s]}' \
      "$OUT/contigs_vs_db.tsv" | sort -t$'\t' -k2,2nr \
    | (echo -e "subject\tsum_bitscore\tn_contigs_hit\tmean_pident\ttitle"; cat) > "$OUT/top_references.tsv"

  echo "== $SP top 5"; head -6 "$OUT/top_references.tsv"
done
