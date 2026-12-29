#!/bin/bash
#SBATCH --job-name=allv
#SBATCH --account=project_2023029
#SBATCH --partition=interactive
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/allv_%j.log
# All-against-all skani comparison of every refined genome (90/5 level), not only target species.
module purge; module load bio-apps/v202603 py-gtdbtk/2.7.2
cd /scratch/project_2023029/pathogen-sharing || exit 1
mkdir -p allvall
tail -n +2 supp_tables/S02_genomes.tsv | cut -f10 | tr -d '\r' > allvall/paths_all.txt
: > allvall/genomes.txt
while read -r p; do [ -s "$p" ] && echo "$p" >> allvall/genomes.txt; done < allvall/paths_all.txt
echo "listed $(wc -l < allvall/paths_all.txt) found $(wc -l < allvall/genomes.txt)"
skani triangle -l allvall/genomes.txt -E -s 90 --min-af 50 -t 16 -o allvall/skani_all.tsv > allvall/skani_all.log 2>&1
echo "skani exit $? lines $(wc -l < allvall/skani_all.tsv)"
python3 -I allvall_compare.py
echo ALLV_DONE
