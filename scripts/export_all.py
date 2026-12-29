"""Run in /scratch/project_2023029/pathogen-sharing. Packs allvall/skani_all.tsv into
tree_input/ani_pairs_all.tsv.gz (genome1, genome2, ANI, AF_max) using ids RUN__bin.N, ANI >= 90 only,
and writes tree_input/genomes_all.tsv (id, species)."""
import csv, gzip, os
os.makedirs("tree_input", exist_ok=True)
S1 = {r["run"].strip() for r in csv.DictReader(open("supp_tables/S01_runs.tsv"), delimiter="\t")}
gid = {}; sp = {}
for r in csv.DictReader(open("supp_tables/S02_genomes.tsv"), delimiter="\t"):
    if r["run"].strip() in S1:
        g = "%s__%s" % (r["run"].strip(), r["bin"].strip()); gid[r["path"].strip()] = g; sp[g] = r["species"].strip()
with open("tree_input/genomes_all.tsv", "w") as o:
    for g in sorted(sp): o.write("%s\t%s\n" % (g, sp[g]))
n = k = 0
with open("allvall/skani_all.tsv") as f, gzip.open("tree_input/ani_pairs_all.tsv.gz", "wt") as o:
    o.write("genome1\tgenome2\tANI\tAF_max\n")
    for x in csv.DictReader(f, delimiter="\t"):
        n += 1
        a = gid.get(x["Ref_file"].strip()); b = gid.get(x["Query_file"].strip())
        if not a or not b: continue
        af = max(float(x["Align_fraction_ref"]), float(x["Align_fraction_query"]))
        if af < 50: continue
        o.write("%s\t%s\t%s\t%.1f\n" % (a, b, x["ANI"], af)); k += 1
print("genomes", len(sp), "pairs read", n, "kept", k)
