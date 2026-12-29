#!/bin/bash
# Download the RefSeq complete genomes listed in refs/ref_list.tsv into refs/genomes/ (skips files already there).
# Usage: bash refs_get_genomes.sh [parallel=4]      Dry run: DRY=1 bash refs_get_genomes.sh
P=${1:-4}; mkdir -p refs/genomes
awk -F'\t' 'NR>1{p=$6; sub(/\/+$/,"",p); n=split(p,a,"/"); print $1"\t"p"/"a[n]"_genomic.fna.gz"}' refs/ref_list.tsv > refs/get_list.tsv
if [ -n "$DRY" ]; then wc -l refs/get_list.tsv; head -n 2 refs/get_list.tsv; exit 0; fi
cut -f1,2 refs/get_list.tsv | while IFS=$'\t' read acc url; do [ -s refs/genomes/$acc.fna.gz ] || printf '%s\t%s\n' "$acc" "$url"; done > refs/todo.tsv
echo "to download: $(wc -l < refs/todo.tsv)"
cat refs/todo.tsv | xargs -P "$P" -L 1 bash -c 'wget -q --tries=3 --timeout=60 -O refs/genomes/$0.fna.gz.part "$1" && mv refs/genomes/$0.fna.gz.part refs/genomes/$0.fna.gz || rm -f refs/genomes/$0.fna.gz.part'
echo "done: $(ls refs/genomes/*.fna.gz 2>/dev/null | wc -l) files"
