#!/usr/bin/env python3
"""Run in /scratch/project_2023029/pathogen-sharing. READ-ONLY on your data.
Packs the skani results of the 90/5 genome set into small files for the tree figure.
Writes  tree_input/ani_pairs_<species>.tsv.gz  and  tree_input/genomes_<species>.txt"""
import glob, gzip, os, sys
os.makedirs("tree_input", exist_ok=True)
files = sorted(glob.glob("refined_compare/std/skani_*.tsv"))
if not files: sys.exit("no refined_compare/std/skani_*.tsv found")
def gid(p):
    q = p.rstrip("/").split("/"); return q[-3] + "__" + q[-1].replace(".fa", "")
for f in files:
    sp = os.path.basename(f)[6:-4]
    gl = "refined_compare/std/genomes_%s.txt" % sp
    if os.path.exists(gl):
        with open(gl) as a, open("tree_input/genomes_%s.txt" % sp, "w") as b:
            for l in a:
                if l.strip(): b.write(gid(l.strip()) + "\n")
    n = 0
    with open(f) as a, gzip.open("tree_input/ani_pairs_%s.tsv.gz" % sp, "wt") as b:
        h = a.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
        b.write("genome1\tgenome2\tANI\tAF_max\n")
        for l in a:
            x = l.rstrip("\n").split("\t")
            if len(x) < 5: continue
            af = max(float(x[ix["Align_fraction_ref"]]), float(x[ix["Align_fraction_query"]]))
            b.write("%s\t%s\t%s\t%.2f\n" % (gid(x[ix["Ref_file"]]), gid(x[ix["Query_file"]]), x[ix["ANI"]], af)); n += 1
    print(sp, n, "pairs")
