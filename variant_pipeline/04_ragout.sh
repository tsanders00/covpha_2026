#!/bin/bash
#SBATCH --job-name=ragout
#SBATCH --output=logs/ragout_%j.out
#SBATCH --error=logs/ragout_%j.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --nice=10000
# Reference-guided scaffolding with Ragout (one guide genome each, chosen in step 03).

source $HOME/.bashrc
source ./00_config.sh
conda activate "$ENV_RAGOUT"
set -euo pipefail

run_ragout() {   # $1 species dir, $2 target name, $3 contigs, $4 guide fasta
  local SP=$1 T=$2 C=$3 G=$4
  local OUT=$BASE/$SP/ref_genome/ragout_out
  [[ -s "$C" && -s "$G" ]] || { echo "skip $SP: missing $C or $G"; return 0; }
  mkdir -p "$OUT"

  # Ragout recipe: .references / .target, then <name>.fasta per genome
  cat > "$OUT/$T.rcp" <<RCP
.references = guide
.target = $T
guide.fasta = $G
$T.fasta = $C
RCP

  ragout "$OUT/$T.rcp" --outdir "$OUT" --synteny sibelia -t "$SLURM_CPUS_PER_TASK" --overwrite

  # Final reference = scaffolds (+ unplaced contigs if INCLUDE_UNPLACED=1)
  if [[ "$INCLUDE_UNPLACED" == 1 && -s "$OUT/${T}_unplaced.fasta" ]]; then
    cat "$OUT/${T}_scaffolds.fasta" "$OUT/${T}_unplaced.fasta" > "$OUT/${T}_reference.fasta"
  else
    cp "$OUT/${T}_scaffolds.fasta" "$OUT/${T}_reference.fasta"
  fi

  echo "== $SP: $(grep -c '>' "$OUT/${T}_reference.fasta") sequences, \
$(grep -v '>' "$OUT/${T}_reference.fasta" | tr -d '\n' | wc -c) bp, \
$(grep -v '>' "$OUT/${T}_reference.fasta" | tr -cd 'Nn' | wc -c) N (gap) bp"
}

run_ragout S_m SM   "$BASE/S_m/ref_genome/spades_out/contigs.fasta" "$SM_GUIDE"
run_ragout K_p KP12 "$KP_CONTIGS"                                    "$KP_GUIDE"
