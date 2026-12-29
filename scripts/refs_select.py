"""Pick RefSeq complete genomes of the 8 screened species from NCBI assembly_summary.txt.
Run: python3 -I refs_select.py refs/assembly_summary.txt
Writes refs/ref_list.tsv (accession species level isolate organism ftp_path) and prints counts."""
import sys, collections
SP={"562":"Ecoli","573":"Kpneumoniae","28901":"Salmonella","1280":"Saureus","1502":"Cperfringens",
    "1352":"Efaecium","1496":"Cdifficile","197":"Campylobacter","195":"Campylobacter"}
src=sys.argv[1]; out=src.rsplit("/",1)[0]+"/ref_list.tsv" if "/" in src else "ref_list.tsv"
n=collections.Counter()
with open(src) as f, open(out,"w") as o:
    o.write("accession\tspecies\tlevel\tisolate\torganism\tftp_path\tbiosample\tgenome_size\n")
    for ln in f:
        if ln.startswith("#"): continue
        x=ln.rstrip("\n").split("\t")
        if len(x)<20: continue
        sp=SP.get(x[6])
        if not sp or x[11]!="Complete Genome" or x[10]!="latest": continue
        o.write("\t".join([x[0],sp,x[11],x[9],x[7],x[19],x[2],x[25] if len(x)>25 else ""])+"\n"); n[sp]+=1
for k,v in sorted(n.items()): print(k,v)
print("total",sum(n.values()),"->",out)
