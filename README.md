# Strain sharing of human pathogens across human, domestic animal and wild or zoo animal gut metagenomes

Code and result tables for a study of whether near-identical genomes of gut pathogens
(average nucleotide identity of 99.9% or more, aligned fraction of 50% or more) occur in more than one
host group. The analysis uses 533 public US gut metagenome runs. Author: Anbu Poosakkannu
(University of Helsinki, Department of Microbiology; Resistomap Oy).

Status: manuscript in preparation. Citation and archive DOI: to be added.

## Contents
- `scripts/`  pipeline and analysis scripts (read, assemble, bin, refine, classify, compare, tables)
- `tables/`   result tables (Tables S1 to S14 of the manuscript)
- `data/`     small input lists, such as run accessions with host group and setting
- `data/LARGE_FILES_NOT_INCLUDED.txt`  files over 5 MB that were left out; they go in the archive record

## Main steps
1. Select runs: Illumina paired reads, at least 2 million read pairs, host assigned to human, domestic animal or wild or zoo.
2. Assemble each run (MEGAHIT), map reads (Bowtie2), bin (MetaBAT2, MaxBin2, CONCOCT), refine (metaWRAP), check quality (CheckM2).
3. Label bins (Kraken2); keep bins where one target species covers at least 50% of the bin.
4. Compare genomes with skani (ANI of 99.9%, 99.5% and 99.0%; aligned fraction at least 50%) and search public genomes.
5. Find shared gene variants with the same surroundings (10 kb window) and check plasmid contigs (geNomad).

Tool versions are given in the Methods of the manuscript.
Computing: CSC Roihu, project 2023029.

## Licence
Code: MIT (see `LICENSE`). Public metagenomes and genomes keep the terms of their archives.
