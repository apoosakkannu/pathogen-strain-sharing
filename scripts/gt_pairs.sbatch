#!/bin/bash
#SBATCH --job-name=gtP
#SBATCH --account=project_2023029
#SBATCH --partition=small
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/gtP_%j.log
set -euo pipefail
export OUT=targets_final_${TAG:?}; export VD=vf3_$TAG; export GD=gt_$TAG
cd /scratch/project_2023029/pathogen-sharing
module purge; module load bio-apps/v202603 py-gtdbtk/2.7.2
export GTDBTK_DATA_PATH=/dataset/project_2020345/gtdbtk/release232
rm -rf $GD; mkdir -p $GD/in
python3 vf3_pairs.py list | while read f; do cp "$f" $GD/in/; done 
echo "$(ls $GD/in | wc -l) genomes"
gtdbtk classify_wf --genome_dir $GD/in -x fa --out_dir $GD/out --cpus 16 --pplacer_cpus 1 > $GD/gtdbtk.log 2>&1
cut -f1,2 $GD/out/gtdbtk.bac120.summary.tsv | sed 's/d__Bacteria;//'
echo GT54_DONE
