#!/bin/bash
#SBATCH --mail-user=torben.sanders@helmholtz-munich.de
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name=pharokka_eskape
#SBATCH --output=pharokka.out
#SBATCH --error=pharokka.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G  # Adjust memory as needed
#SBATCH --time=23:59:59  # Adjust time limit as needed
#SBATCH --nice=100

source $HOME/.bashrc

# Load necessary modules
conda activate pharokka

pharokka_db=/lustre/scratch/users/torben.sanders/pharokka_db
OUT=/lustre/scratch/users/torben.sanders/covpha/pharokka_out
VIRUSES=/lustre/scratch/users/torben.sanders/covpha/phages/all.fna
mkdir -p "$OUT"

pharokka.py -i $VIRUSES -o $OUT -d $pharokka_db -t 16 -f
