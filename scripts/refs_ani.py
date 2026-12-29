"""Reference comparison. Two steps.
  python3 -I refs_ani.py prep        -> refs/query_list.txt  (our target genomes: US runs, 90/5, not the dog study listed apart)
  python3 -I refs_ani.py summarise   -> reads refs/ani_search.tsv (skani search output) + refs/biosample_meta.tsv + refs/ref_list.tsv
Writes refs/best_hit.tsv, refs/ref_summary.tsv, refs/ref_links.tsv and prints the main counts."""
import csv, os, sys, collections
DOG="PRJNA1337482"; THR=[99.9,99.5,99.0]
def rd(p): return list(csv.DictReader(open(p),delimiter="\t"))
def queries():
    sc={r["run"]:r for r in rd("ena_count/scale_list_us.tsv")}
    q={}
    for r in rd("refined_targets.tsv"):
        if r["run"] in sc:
            s=sc[r["run"]]
            q[r["path"]]=dict(run=r["run"],bin=r["bin"],species=r["species"],group=s["group"],study=s["study"])
    return q
def prep():
    q=queries()
    open("refs/query_list.txt","w").write("\n".join(sorted(q))+"\n")
    print(len(q),"query genomes ->refs/query_list.txt")
def acc_of(p):
    b=os.path.basename(p)
    return b[:-7] if b.endswith(".fna.gz") else b
def summarise():
    q=queries()
    rl={r["accession"]:r for r in rd("refs/ref_list.tsv")}
    bm={r["biosample"]:r for r in rd("refs/biosample_meta.tsv")}
    def cls(a):
        r=rl.get(a); 
        return bm.get(r["biosample"],{}).get("class","unknown") if r else "unknown"
    best={}; hits=collections.defaultdict(list)
    with open("refs/ani_search.tsv") as f:
        h=f.readline().rstrip("\n").split("\t"); ia=h.index("ANI"); ir=h.index("Ref_file"); iq=h.index("Query_file")
        ifr=h.index("Align_fraction_ref"); ifq=h.index("Align_fraction_query")
        for ln in f:
            x=ln.rstrip("\n").split("\t"); qp=x[iq]; a=float(x[ia])
            if qp not in q: continue
            af=min(float(x[ifr]),float(x[ifq])); ref=acc_of(x[ir])
            hits[qp].append((a,af,ref))
            if qp not in best or a>best[qp][0]: best[qp]=(a,af,ref)
    with open("refs/best_hit.tsv","w") as o:
        o.write("run\tbin\tspecies\tgroup\tstudy\tbest_ANI\talign_frac\tref\tref_species\tref_class\tref_isolate\n")
        for p,v in q.items():
            b=best.get(p)
            if b: a,af,ref=b; r=rl.get(ref,{}); row=[round(a,2),round(af,1),ref,r.get("species",""),cls(ref),r.get("isolate","")]
            else: row=["","","","","no_hit",""]
            o.write("\t".join(map(str,[v["run"],v["bin"],v["species"],v["group"],v["study"]]+row))+"\n")
    # counts: query genomes with a reference at >= threshold, by group and reference class (dog study apart)
    cnt=collections.Counter(); ng=collections.Counter()
    for p,v in q.items():
        g=v["group"]+("_NISSLE_CONTROL" if v["study"]==DOG else ""); ng[g]+=1
        for t in THR:
            cl={cls(ref) for a,af,ref in hits.get(p,[]) if a>=t}
            if cl:
                for c in cl: cnt[(g,c,t)]+=1
                cnt[(g,"ANY",t)]+=1
    with open("refs/ref_summary.tsv","w") as o:
        o.write("group\tref_class\tmin_ANI\tgenomes_with_match\tgenomes_in_group\n")
        for (g,c,t),n in sorted(cnt.items()): o.write(f"{g}\t{c}\t{t}\t{n}\t{ng[g]}\n")
    # indirect links: one reference matched at >=99.9 by genomes of different groups
    byref=collections.defaultdict(set)
    for p,v in q.items():
        if v["study"]==DOG: continue
        for a,af,ref in hits.get(p,[]):
            if a>=99.9: byref[ref].add((v["group"],v["run"]))
    with open("refs/ref_links.tsv","w") as o:
        o.write("ref\tref_class\tspecies\tgroups\truns\n")
        for ref,s in sorted(byref.items()):
            gs=sorted({g for g,_ in s})
            if len(gs)>1: o.write(f"{ref}\t{cls(ref)}\t{rl.get(ref,{}).get('species','')}\t{','.join(gs)}\t{len(s)}\n")
    print("query genomes:",dict(ng))
    for k in sorted(cnt): 
        if k[1]=="ANY": print(k[0],"any reference at >=",k[2],":",cnt[k])
    print("references matched at >=99.9 by genomes of >1 group:",sum(1 for l in open('refs/ref_links.tsv'))-1)
if __name__=="__main__": {"prep":prep,"summarise":summarise}[sys.argv[1]]()
