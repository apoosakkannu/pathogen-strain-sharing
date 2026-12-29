"""Call MLST alleles from BLAST hits of allele sequences against a genome.
Input: hits (genome, locus, allele_id, pident, alnlen, allele_len) and the PubMLST profile table.
A locus is called when an allele matches 100% over its full length; otherwise the closest allele is shown with '~'."""
import sys, csv, collections
hits, prof = sys.argv[1], sys.argv[2]
LOCI = sys.argv[3].split(",") if len(sys.argv) > 3 else ["adk", "fumC", "gyrB", "icd", "mdh", "purA", "recA"]
best = {}
for line in open(hits):
    g, l, q, pid, al, ql = line.rstrip("\n").split("\t")
    pid, al, ql = float(pid), int(al), int(ql)
    exact = pid == 100.0 and al == ql
    key = (g, l)
    score = (exact, pid, al)
    if key not in best or score > best[key][0]:
        best[key] = (score, q.split("_")[-1], exact)
profiles = {}
with open(prof) as f:
    rd = csv.DictReader(f, delimiter="\t")
    if rd.fieldnames and len(rd.fieldnames) == 1: f.seek(0); rd = csv.DictReader(f)
    for r in rd:
        profiles[tuple(r[l] for l in LOCI)] = r.get("ST", "")
genomes = sorted({g for g, _ in best})
print("genome\t" + "\t".join(LOCI) + "\tST")
for g in genomes:
    al, ok = [], True
    for l in LOCI:
        b = best.get((g, l))
        if not b: al.append("none"); ok = False
        elif b[2]: al.append(b[1])
        else: al.append(b[1] + "~"); ok = False
    st = profiles.get(tuple(al), "novel_or_unmatched") if ok else "incomplete_or_novel_allele"
    print(g + "\t" + "\t".join(al) + "\t" + st)
