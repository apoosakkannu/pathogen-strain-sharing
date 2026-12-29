#!/bin/bash
#SBATCH --job-name=gtinfer
#SBATCH --account=project_2023029
#SBATCH --partition=interactive
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=an_logs/gtinfer_%j.log
cd /scratch/project_2023029/pathogen-sharing
module purge
module load bio-apps/v202603 py-gtdbtk/2.7.2
gtdbtk infer --msa_file gt_tree/align/align/gtdbtk.bac120.user_msa.fasta.gz \
  --out_dir gt_tree/infer --cpus 16 --prefix pathogen
ls -l gt_tree/infer
