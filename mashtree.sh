#!/bin/bash
#SBATCH --mail-user=torben.sanders@helmholtz-munich.de
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --job-name=mashtree_prophage
#SBATCH --output=mashtree.out
#SBATCH --error=mashtree.err
#SBATCH -p cpu_p
#SBATCH --qos cpu_normal
#SBATCH -c 32
#SBATCH --mem=150G  # Adjust memory as needed
#SBATCH --time=2-23:59:59  # Adjust time limit as needed
#SBATCH --nice=10000

source $HOME/.bashrc

# Load necessary modules
conda activate phage_assembly

input=/lustre/scratch/users/torben.sanders/covpha/phylo/split_fastas
output=/lustre/scratch/users/torben.sanders/covpha/phylo/mashtree
mkdir -p $output

mashtree --mindepth 0 --numcpus 32 --outmatrix $output/dist_mtx.tsv $input/*.fasta > $output/tree.dnd