#!/bin/bash
#SBATCH --job-name=gttree
#SBATCH --account=project_2023029
#SBATCH --partition=interactive
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=/scratch/project_2023029/pathogen-sharing/an_logs/gttree_%j.log
# Marker-gene tree of all refined genomes: GTDB-Tk identify -> align (our genomes only) -> infer (FastTree).
module purge; module load bio-apps/v202603 py-gtdbtk/2.7.2
export GTDBTK_DATA_PATH=/dataset/project_2020345/gtdbtk/release232
cd /scratch/project_2023029/pathogen-sharing || exit 1
mkdir -p gt_tree
python3 -I - <<'PY'
import csv
runs = {r["run"].strip() for r in csv.DictReader(open("supp_tables/S01_runs.tsv"), delimiter="\t")}
n = 0
with open("gt_tree/batchfile.tsv", "w") as o:
    for r in csv.DictReader(open("supp_tables/S02_genomes.tsv"), delimiter="\t"):
        if r["run"].strip() in runs:
            o.write("%s\t%s__%s\n" % (r["path"].strip(), r["run"].strip(), r["bin"].strip())); n += 1
print("genomes in batchfile:", n)
PY
[ -s gt_tree/identify/gtdbtk.json ] || gtdbtk identify --batchfile gt_tree/batchfile.tsv --out_dir gt_tree/identify --cpus 16
[ -s gt_tree/align/gtdbtk.bac120.user_msa.fasta.gz ] || gtdbtk align --identify_dir gt_tree/identify --out_dir gt_tree/align --skip_gtdb_refs --cpus 16
gtdbtk infer --msa_file gt_tree/align/gtdbtk.bac120.user_msa.fasta.gz --out_dir gt_tree/infer --cpus 16 --prefix pathogen
ls -la gt_tree/infer
