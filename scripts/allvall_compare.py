"""Cross-group pairs among ALL refined genomes (not only target species).
Run in /scratch/project_2023029/pathogen-sharing after skani triangle (allvall/skani_all.tsv).
Writes allvall/cross_pairs_990.tsv and prints counts. The Nissle dog study PRJNA1337482 is left out."""
import csv, collections as C
NISSLE = "PRJNA1337482"
rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
s1 = {r["run"].strip(): r for r in rd("supp_tables/S01_runs.tsv")}
info = {}
for r in rd("supp_tables/S02_genomes.tsv"):
    s = s1.get(r["run"].strip())
    if s:
        info[r["path"].strip()] = (r["run"].strip(), r["bin"], r["species"], s["group"].strip(), s["study"].strip())
print("genomes with group:", len(info))
cnt = C.Counter(); sp999 = C.Counter(); rows = []
n = 0
with open("allvall/skani_all.tsv") as f:
    rdr = csv.DictReader(f, delimiter="\t")
    for x in rdr:
        n += 1
        a = info.get(x["Ref_file"].strip()); b = info.get(x["Query_file"].strip())
        if not a or not b: continue
        if a[3] == b[3]: continue                        # same host group
        if NISSLE in (a[4], b[4]): continue
        ani = float(x["ANI"]); af = max(float(x["Align_fraction_ref"]), float(x["Align_fraction_query"]))
        if af < 50: continue
        for t in (99.9, 99.5, 99.0):
            if ani >= t: cnt[t] += 1
        if ani >= 99.0:
            rows.append((ani, af, a, b))
            if ani >= 99.9: sp999[(a[2], b[2])] += 1
print("skani pairs read:", n)
print("cross-group pairs (Nissle study left out): >=99.9: %d  >=99.5: %d  >=99.0: %d" % (cnt[99.9], cnt[99.5], cnt[99.0]))
rows.sort(key=lambda r: -r[0])
with open("allvall/cross_pairs_990.tsv", "w") as o:
    o.write("ANI\tAF_max\trun1\tgroup1\tstudy1\tspecies1\trun2\tgroup2\tstudy2\tspecies2\n")
    for ani, af, a, b in rows:
        o.write("%.2f\t%.1f\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (ani, af, a[0], a[3], a[4], a[2], b[0], b[3], b[4], b[2]))
print("pairs >=99.9 by species:", dict(sp999))
for ani, af, a, b in rows[:15]:
    print("%.2f %.1f %s/%s/%s  %s/%s/%s  %s" % (ani, af, a[0], a[3], a[4], b[0], b[3], b[4], a[2]))
