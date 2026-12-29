#!/bin/bash
#SBATCH --job-name=rgen
#SBATCH --account=project_2023029
#SBATCH --partition=small
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/rgen_%j.log
P=/scratch/project_2023029/pathogen-sharing
OUT=${OUT:-$P/refined_genes}
DBD=/scratch/project_2023029/csc_db/abricate
module purge; module load bio-apps/v202603 blast-plus/2.17.0
cd $P || exit 1
rm -rf $OUT; mkdir -p $OUT/g
awk -F'\t' 'NR>1 && $4>=90 && $5<5 {print $1"__"$3".fa\t"$9"\t"$10}' refined_targets.tsv | \
while IFS=$'\t' read -r f sp pth; do ln -sf "$pth" $OUT/g/$f; printf '%s\t%s\t%s\n' "${f%.fa}" "$sp" "$OUT/g/$f" >> $OUT/genomes.tsv; done
echo "$(wc -l < $OUT/genomes.tsv) genomes"
for db in ncbi vfdb ecoli_vf; do
  mkdir -p $OUT/blast/$db
  ls $OUT/g/*.fa | xargs -P 8 -I{} bash -c 'blastn -query {} -db '$DBD'/'$db'/sequences -perc_identity 90 -evalue 1e-10 -num_threads 2 -outfmt "6 qseqid qstart qend sseqid pident length slen bitscore qseq" > '$OUT'/blast/'$db'/$(basename {}).tsv'
  echo "$db done"
done
python3 -I refined_genes.py $OUT | tee $OUT/summary.txt
