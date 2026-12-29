#!/bin/bash
#SBATCH --job-name=rcmp
#SBATCH --account=project_2023029
#SBATCH --partition=small
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/rcmp_%j.log
P=/scratch/project_2023029/pathogen-sharing
OUT=${OUT:-$P/refined_compare}
module purge; module load bio-apps/v202603 py-gtdbtk/2.7.2
cd $P || exit 1
for lvl in std:90:5 strict:95:2; do
  n=${lvl%%:*}; r=${lvl#*:}; C=${r%%:*}; X=${r#*:}
  L=$OUT/$n; rm -rf $L; mkdir -p $L/g
  awk -F'\t' -v c=$C -v d=$X 'NR>1 && $4>=c && $5<d {print $1"__"$3".fa\t"$9"\t"$10}' refined_targets.tsv | \
  while IFS=$'\t' read -r f sp pth; do
    s=$(echo "$sp" | tr -cd 'A-Za-z'); ln -sf "$pth" $L/g/$f; echo "$L/g/$f" >> $L/genomes_$s.txt
  done
  for gl in $L/genomes_*.txt; do
    s=$(basename $gl .txt); s=${s#genomes_}
    [ $(wc -l < $gl) -ge 2 ] || continue
    skani triangle -l $gl -E -s 90 --min-af 50 -t 16 -o $L/skani_$s.tsv > $L/skani_$s.log 2>&1
  done
  echo "== level $n (completeness>=$C, contamination<$X)"
  python3 -I refined_compare.py $L | tee $L/summary.tsv
done
