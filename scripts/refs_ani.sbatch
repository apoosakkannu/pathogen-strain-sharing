#!/bin/bash
#SBATCH --job-name=rani
#SBATCH --account=project_2023029
#SBATCH --partition=small
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/rani_%j.log
# Search our target genomes against the RefSeq complete genomes. Needs refs/genomes, refs/ref_list.tsv,
# refs/biosample_meta.tsv, refs/get_list.tsv, refined_targets.tsv, refs_ani.py
P=/scratch/project_2023029/pathogen-sharing
module purge; module load bio-apps/v202603 py-gtdbtk/2.7.2
cd $P || exit 1
want=$(wc -l < refs/get_list.tsv); have=$(ls refs/genomes/*.fna.gz 2>/dev/null | wc -l)
echo "genomes wanted $want, present $have"
if [ "$have" -lt "$want" ] && [ -z "$FORCE" ]; then echo "STOP: download not complete (set FORCE=1 to run anyway)"; exit 1; fi
ls refs/genomes/*.fna.gz > refs/ref_files.txt
if [ ! -d refs/skani_db ]; then
  echo "$(date +%T) sketching"; skani sketch -l refs/ref_files.txt -o refs/skani_db -t 16 || { echo SKETCH_FAIL; exit 1; }
fi
python3 -I refs_ani.py prep || exit 1
echo "$(date +%T) searching"
skani search -d refs/skani_db --ql refs/query_list.txt -o refs/ani_search.tsv -t 16 -s 90 --min-af 50 -n 500 || { echo SEARCH_FAIL; exit 1; }
wc -l refs/ani_search.tsv
python3 -I refs_ani.py summarise
echo REFS_ANI_DONE
