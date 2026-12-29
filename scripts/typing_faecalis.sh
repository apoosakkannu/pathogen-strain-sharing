#!/bin/bash
# Sequence type (PubMLST, 7 genes) for the two E. faecalis genomes that matched at 99.96% ANI.
# DOWNLOADS: PubMLST profile table + 7 allele files (E. faecalis). Run only after approval.
P=/scratch/project_2023029/pathogen-sharing
cd $P || exit 1
mkdir -p typing/ef/mlst typing/ef/g
for r in SRR24155042:4 SRR36290913:2; do
  run=${r%%:*}; bin=${r##*:}
  src=$(ls $P/refine_*/$run/refined/bin.$bin.fa 2>/dev/null | head -n 1)
  [ -s "$src" ] && cp "$src" typing/ef/g/$run.fa || echo "MISSING $run"
done
ls typing/ef/g
B=https://rest.pubmlst.org/db/pubmlst_efaecalis_seqdef
L="gdh gyd pstS gki aroE xpt yqiL"
for l in $L; do
  [ -s typing/ef/mlst/$l.fa ] || timeout 120 curl -s -o typing/ef/mlst/$l.fa "$B/loci/$l/alleles_fasta"
done
[ -s typing/ef/mlst/profiles.csv ] || timeout 120 curl -s -o typing/ef/mlst/profiles.csv "$B/schemes/1/profiles_csv"
ls -l typing/ef/mlst | awk '{print $5, $9}'
head -c 200 typing/ef/mlst/gdh.fa; echo
module purge; module load bio-apps/v202603 blast-plus/2.17.0
for l in $L; do
  for g in typing/ef/g/*.fa; do
    n=$(basename $g .fa)
    blastn -query typing/ef/mlst/$l.fa -subject $g -perc_identity 90 -outfmt "6 qseqid pident length qlen" -max_hsps 1 2>/dev/null | awk -v n=$n -v l=$l 'BEGIN{OFS="\t"} {print n,l,$0}'
  done
done > typing/ef/hits.tsv
module purge
python3 -I mlst_call.py typing/ef/hits.tsv typing/ef/mlst/profiles.csv gdh,gyd,pstS,gki,aroE,xpt,yqiL | tee typing/ef/mlst_result.tsv
