#!/bin/bash
#SBATCH --job-name=gt54
#SBATCH --account=project_2023029
#SBATCH --partition=small
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/gt54_%j.log
set -euo pipefail
cd /scratch/project_2023029/pathogen-sharing
module purge; module load bio-apps/v202603 py-gtdbtk/2.7.2
export GTDBTK_DATA_PATH=/dataset/project_2020345/gtdbtk/release232
rm -rf gt54; mkdir -p gt54/in
while read f; do cp "$f" gt54/in/; done < vf2/genomes.txt
echo "$(ls gt54/in | wc -l) genomes"
gtdbtk classify_wf --genome_dir gt54/in -x fa --out_dir gt54/out --cpus 16 --pplacer_cpus 1 > gt54/gtdbtk.log 2>&1
cut -f1,2 gt54/out/gtdbtk.bac120.summary.tsv | sed 's/d__Bacteria;//'
echo GT54_DONE
