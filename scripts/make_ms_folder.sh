#!/bin/bash
# Makes/refreshes /scratch/project_2023029/pathogen-sharing/manuscript. Copies only; nothing is moved or deleted.
cd /scratch/project_2023029/pathogen-sharing || exit 1
M=manuscript
mkdir -p $M/text $M/figures $M/tables $M/data $M/scripts $M/references
cp -u supp_tables/*.tsv supp_tables/*.xlsx $M/tables/ 2>/dev/null
for f in refined_taxa.tsv refined_targets.tsv management_category_summary.tsv study_management_category.tsv \
         ena_count/scale_list_us.tsv refine_all_runs.txt \
         refined_compare/std/summary.tsv refined_genes/shared_alleles.tsv \
         refined_genes/context_summary.tsv refined_genes/context_baseline.tsv \
         refs/ref_list.tsv refs/biosample_meta.tsv refs/best_hit.tsv refs/ref_summary.tsv refs/ref_links.tsv; do
  [ -f "$f" ] && cp -u "$f" $M/data/
done
for f in refined_taxa.py refined_compare.py refined_compare.sbatch refined_genes.py refined_genes.sbatch \
         refined_context.py refined_plasmid.py refined_plasmid.sbatch management_category_compare.py \
         refs_select.py refs_biosample.py refs_get_genomes.sh refs_ani.py refs_ani.sbatch \
         build_tables.py make_ms_folder.sh refine_all.sbatch refine_pk.sbatch; do
  [ -f "$f" ] && cp -u "$f" $M/scripts/
done
for i in 1 2 3 4 5 6; do mkdir -p $M/figures/fig$i; done
cat > $M/README.txt <<'EOT'
text/        manuscript text (export the draft here as .docx)
figures/     fig1 ... fig6, one folder each (data + image)
tables/      Additional file 1: tables S1-S14 (made by scripts/build_tables.py)
data/        copies of the result files the numbers in the text come from
scripts/     copies of the scripts used
references/  reference list
Refresh: bash make_ms_folder.sh (run in the study folder after the final analysis).
EOT
echo "manuscript folder ready:"; for d in text figures tables data scripts references; do printf "%-11s %s files\n" $d $(find $M/$d -type f | wc -l); done
