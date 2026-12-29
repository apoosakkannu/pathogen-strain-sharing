# Strain sharing of human pathogens across human, domestic animal and wild or zoo animal gut metagenomes

Code, result tables and figures for a study of whether near-identical genomes of gut pathogens
(average nucleotide identity, ANI, of 99.9% or more; aligned fraction of 50% or more) occur in more than one
host group. The analysis uses 533 public US gut metagenome runs from 47 studies. Author: Anbu Poosakkannu
(University of Helsinki, Department of Microbiology; Resistomap Oy).

Status: manuscript in preparation. Archive: https://doi.org/10.5281/zenodo.25770027

## Contents
- `scripts/`  analysis, table, figure and tree scripts (see the list below)
- `tables/`   result tables, Supplementary Tables S1 to S14
- `figures/`  Figures 1 to 7 and Figure S1, as PNG and PDF
- `data/`     small input lists and the ANI tables behind the trees
- `data/ani/` pairwise ANI (at 90% or more) as `ani_pairs_<species>.tsv.gz` for each target species and `ani_pairs_all.tsv.gz` for all 6,437 refined genomes; genome lists are `genomes_*.txt` and `genomes_all.tsv` (genome id, species). Genome ids are `RUN__bin.N`.
- `data/LARGE_FILES_NOT_INCLUDED.txt`  files over 5 MB that were left out; they go in the archive record

## Main steps
1. Select runs: Illumina paired reads, at least 2 million read pairs, host assigned to human, domestic animal or wild or zoo.
2. Assemble each run (MEGAHIT), map reads (Bowtie2), bin (MetaBAT2, MaxBin2, CONCOCT), refine (metaWRAP), check quality (CheckM2). Genomes are kept at 90% completeness and 5% contamination.
3. Label bins (Kraken2); keep bins where one target species covers at least 50% of the bin.
4. Compare genomes with skani (ANI of 99.9%, 99.5% and 99.0%; aligned fraction at least 50%), for the target species and for all refined genomes, and search public genomes.
5. Find shared gene variants with the same genomic context (10 kb window) and check plasmid contigs (geNomad).
6. Build tables (`build_tables.py`) and figures (`run_figures.sh`).

## Figures
| File | Content |
| --- | --- |
| `Fig1` | Runs and studies by host group and management category; genomes per target species |
| `Fig2` | Tree of all 6,437 refined genomes (ANI distance within species) |
| `Fig2_gtdb_tree` (folder `figures_gt`) | Supplementary Fig. S2: marker-gene tree of 6,426 bacterial genomes (GTDB-Tk and FastTree; the 11 archaeal genomes are not in it). Needs `gt_tree/infer/pathogen.unrooted.tree`, made with `scripts/gt_tree.sbatch` and `scripts/gt_infer.sbatch` |
| `Fig3` | Near-identical genome pairs within and between host groups |
| `Fig4` | The closest pairs between host groups, with pathotype marker genes |
| `Fig5` | Matches to public complete genomes |
| `Fig6` | Resistance genes per genome; shared gene variants |
| `Fig7` | Plasmid location of resistance genes |
| `FigS1_target_species_trees` | Trees of the target species, and of *E. coli* alone |

## Reproduce the tables and figures
Tables: `python3 -I scripts/build_tables.py` (run in the study folder on Roihu).
Figures need Python with matplotlib, scipy, numpy and pandas (and biopython for the marker-gene tree). On Roihu:

    python3 -m venv ../figenv
    ../figenv/bin/pip install matplotlib scipy numpy pandas biopython
    bash scripts/run_figures.sh

The figure scripts read only `tables/` and `data/ani/`, so they run from a fresh clone.
Trees: `export_ani.py` and `export_all.py` pack the skani output into `data/ani/`.
The marker-gene tree is made by `gt_tree.sbatch` (GTDB-Tk identify, align, infer) and drawn by `make_tree_gt.py`.

Tool versions are given in the Methods of the manuscript.
Computing: CSC Roihu, project 2023029.

## Licence
Code: MIT (see `LICENSE`). Public metagenomes and genomes keep the terms of their archives.
