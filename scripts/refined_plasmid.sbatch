#!/bin/bash
#SBATCH --job-name=rpls
#SBATCH --account=project_2023029
#SBATCH --partition=small
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/rpls_%j.log
P=/scratch/project_2023029/pathogen-sharing
O=$P/refined_plasmid
source /scratch/project_2023029/birds-bat-amr-metagenomics/scripts/csc/common.sh
cd "$TOP"; source scripts/csc/env_setup.sh
cd $P || exit 1
rm -rf $O; mkdir -p $O
python3 -I refined_plasmid.py extract refined_genes $O
genomad end-to-end --cleanup --threads 16 --splits 4 $O/contigs.fa $O/out /scratch/project_2023029/csc_db/genomad_db_v1.9/genomad_db
python3 -I refined_plasmid.py summarise refined_genes $O/out
cp $O/out/plasmid_by_gene.tsv $O/out/plasmid_contigs.tsv $O/ 2>/dev/null
echo PLASMID_DONE
