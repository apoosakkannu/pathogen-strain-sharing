#!/bin/bash
#SBATCH --job-name=rfa
#SBATCH --account=project_2023029
#SBATCH --partition=small
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/rfa_%A_%a.log
set -euo pipefail
P=/scratch/project_2023029/pathogen-sharing
source /scratch/project_2023029/birds-bat-amr-metagenomics/scripts/csc/common.sh
cd "$TOP"; source scripts/csc/env_setup.sh
: "${CHK:?CHK not set}"
R=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $P/refine_all_runs.txt); [ -n "$R" ] || { echo no run; exit 1; }
A=$P/an/$R; W=$P/refine_all/$R; T=8
rm -rf $W; mkdir -p $W/maxbin2 $W/concoct/bins $W/cc; export TMPDIR=$W/tmp; mkdir -p $TMPDIR
echo "$(date +%T) start $R"
seqkit seq -m 1500 $A/asm/$R.contigs.fa > $W/contigs.fa
awk 'NR>1 && $3>0 {print $1"\t"$3}' $A/depth.txt > $W/abund.txt
echo "$(date +%T) maxbin2"
run_MaxBin.pl -contig $W/contigs.fa -abund $W/abund.txt -out $W/maxbin2/bin -thread $T -min_contig_length 1500 > $W/maxbin2.log 2>&1 || true
echo "$(date +%T) concoct"
cd $W/cc
cut_up_fasta.py $W/contigs.fa -c 10000 -o 0 --merge_last -b c.bed > c.fa
awk 'NR==FNR{if(FNR>1)d[$1]=$3;next}{print $4"\t"d[$1]}' $A/depth.txt c.bed > cov.body
printf 'contig\tcov_mean_sample_1\n' > cov.tsv; cat cov.body >> cov.tsv
concoct --composition_file c.fa --coverage_file cov.tsv -b run/ -t $T -l 1500 -s 1 > concoct.log 2>&1
merge_cutup_clustering.py run/clustering_gt1500.csv > merged.csv
extract_fasta_bins.py $W/contigs.fa merged.csv --output_path $W/concoct/bins
echo "$(date +%T) refinement"
bash $TOP/workflow/scripts/binning_refinement.sh $A/bins $W/maxbin2 $W/concoct $W/mw $W/refined $W/refined.stats $CHK 50 10 $T > $W/refine.log 2>&1 || echo "refinement error, see $W/refine.log"
echo "$(date +%T) checkm2"
if ls $W/refined/*.fa > /dev/null 2>&1; then checkm2 predict -i $W/refined -x fa -o $W/cm2 -t $T --database_path $CHECKM2DB > $W/cm2.log 2>&1; fi
m=$(awk -F'\t' 'NR>1 && $2>=90 && $3<5' $P/qual/$R.quality_report.tsv | wc -l)
r=$( [ -s $W/cm2/quality_report.tsv ] && awk -F'\t' 'NR>1 && $2>=90 && $3<5' $W/cm2/quality_report.tsv | wc -l || echo 0)
printf '%s\t%s\t%s\n' $R $m $r >> $P/refine_all/summary.tsv
echo "$R  metabat2_HQ=$m  refined_HQ=$r"
rm -rf $W/tmp $W/cc $W/mw $W/maxbin2 $W/concoct $W/contigs.fa
echo DONE
