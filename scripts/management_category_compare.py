"""Re-count near-identical pairs by management category (human / free_living / managed / domestic...).
Run: python3 -I management_category_compare.py   (in /scratch/project_2023029/pathogen-sharing)
Reads refined_compare/std/skani_*.tsv, refined_targets.tsv, ena_count/scale_list_us.tsv, study_management_category.tsv
Writes management_category_summary.tsv. Dog study PRJNA1337482 always excluded. Pilot runs excluded."""
import csv, glob, os, itertools, collections
D="refined_compare/std"; DOG="PRJNA1337482"; CF="PRJNA955235"
THR=[99.9,99.5,99.0]
study={}; group={}
for r in csv.DictReader(open("ena_count/scale_list_us.tsv"),delimiter="\t"):
    study[r["run"]]=r["study"]; group[r["run"]]=r["group"]
category={r["study"]:r["management_category"] for r in csv.DictReader(open("study_management_category.tsv"),delimiter="\t")}
def run_of(p): return os.path.basename(p).split("__")[0]
def cat(run):
    s=study.get(run)
    if s is None or s==DOG: return None
    st=category.get(s,"unknown")
    if group.get(run)=="human": return "human"
    return st
rows=[]
for f in sorted(glob.glob(D+"/skani_*.tsv")):
    sp=os.path.basename(f)[6:-4]
    genomes=set(); pairs=[]
    with open(f) as fh:
        hdr=fh.readline().rstrip("\n").split("\t")
        ia=hdr.index("ANI")
        ir=hdr.index("Ref_file"); iq=hdr.index("Query_file")
        for ln in fh:
            x=ln.rstrip("\n").split("\t")
            try: a=float(x[ia])
            except: continue
            pairs.append((run_of(x[ir]),run_of(x[iq]),a))
            genomes.add(run_of(x[ir])); genomes.add(run_of(x[iq]))
    for variant in ("all","no_CF_infant_study"):
        cnt=collections.Counter(); ng=collections.Counter()
        for g in genomes:
            c=cat(g)
            if c is None or (variant!="all" and study[g]==CF): continue
            ng[c]+=1
        for a,b,ani in pairs:
            ca,cb=cat(a),cat(b)
            if ca is None or cb is None: continue
            if variant!="all" and CF in (study[a],study[b]): continue
            if study[a]==study[b]: continue          # only different studies
            if ca==cb: continue                       # only different management categories
            for t in THR:
                if ani>=t: cnt[(tuple(sorted((ca,cb))),t)]+=1
        for (k,t),n in sorted(cnt.items()):
            rows.append([sp,variant,"%s_vs_%s"%k,t,n])
        rows.append([sp,variant,"genomes_per_management_category",""," ".join("%s=%d"%kv for kv in sorted(ng.items()))])
with open("management_category_summary.tsv","w") as o:
    o.write("species\tvariant\tmanagement_category_pair\tmin_ANI\tpairs_diff_study\n")
    for r in rows: o.write("\t".join(map(str,r))+"\n")
for r in rows: print("\t".join(map(str,r)))
