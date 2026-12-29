"""Build Additional file 1 (tables S1-S14) from the pipeline outputs.
Run in /scratch/project_2023029/pathogen-sharing:  python3 -I build_tables.py
Writes supp_tables/S01_*.tsv ... and supp_tables/Additional_file_1.xlsx (if openpyxl is available).
Missing inputs are reported and skipped, so it can be run before every step is finished."""
import csv, os, glob, collections, shutil
OUT="supp_tables"; os.makedirs(OUT,exist_ok=True)
CLOSE=["SRR16168967","SRR25052234","SRR25052274","SRR24155132","SRR36290935"]
def rd(p): return list(csv.DictReader(open(p),delimiter="\t")) if os.path.exists(p) else None
def wr(name,header,rows):
    p=f"{OUT}/{name}.tsv"
    with open(p,"w",newline="") as o:
        w=csv.writer(o,delimiter="\t",lineterminator="\n"); w.writerow(header); w.writerows(rows)
    print("wrote",p,len(rows),"rows"); return (name,header,rows)
def copy(name,src):
    if not os.path.exists(src): print("MISSING",src,"->",name); return None
    rows=[l.rstrip("\n").split("\t") for l in open(src)]
    return wr(name,rows[0],rows[1:])
def find(pat):
    h=glob.glob(pat)+glob.glob("*/"+pat)
    return h[0] if h else pat
sheets=[]
us=rd("ena_count/scale_list_us.tsv"); usruns={r["run"] for r in us} if us else set()
if us:
    sel=set()
    for f in ("refine_all_runs.txt","refine_us_runs.txt"):
        if os.path.exists(f): sel|={l.split()[0] for l in open(f) if l.strip()}
    have={r["run"] for r in (rd("refined_taxa.tsv") or [])}
    sel=(sel&usruns)|(have&usruns) if sel else usruns
    print("S01: US list",len(usruns),"selected for the pipeline",len(sel),"with refined genomes",len(have&usruns))
    sheets.append(wr("S01_runs",list(us[0].keys())+["refined_genomes"],[list(r.values())+["yes" if r["run"] in have else "no"] for r in us if r["run"] in sel]))
else: print("MISSING ena_count/scale_list_us.tsv")
tx=rd("refined_taxa.tsv")
if tx:
    MINPCT=50  # species must cover at least 50% of the bin (same rule as refined_taxa.py)
    def _ok(r):
        try: return "yes" if r.get("target") and float(r.get("pct") or 0)>=MINPCT else ""
        except ValueError: return ""
    h=list(tx[0].keys())+["used_as_target"]; sheets.append(wr("S02_genomes",h,[list(r.values())+[_ok(r)] for r in tx if r["run"] in usruns]))
else: print("MISSING refined_taxa.tsv")
st=rd("study_management_category.tsv")
if st and us:
    n=collections.Counter(r["study"] for r in us); g={r["study"]:r["group"] for r in us}
    titles={r["study"]:r["title"] for r in (rd("study_titles.tsv") or [])}
    sheets.append(wr("S03_studies",["study","management_category","host_group","runs","title"],[[r["study"],r["management_category"],g.get(r["study"],""),n.get(r["study"],0),titles.get(r["study"],"")] for r in st]))
for nm,src in [("S04_pairs_by_species","refined_compare/std/summary.tsv"),("S05_pairs_by_management_category","management_category_summary.tsv")]:
    c=copy(nm,src); 
    if c: sheets.append(c)
# S06 closest pairs: pair file + marker genes of the five genomes
cp=find("cross_pairs_995_nodog.tsv")
c=copy("S06a_cross_pairs_995",cp if os.path.exists(cp) else "refined_compare/std/cross_pairs_995_nodog.tsv")
if c: sheets.append(c)
# S06c sequence type and phylogroup of the five closest genomes
mr=rd("typing/mlst_result.tsv")
if mr:
    ph={}
    if os.path.exists("typing/phylogroup.tsv"):
        for l in open("typing/phylogroup.tsv"):
            f=l.rstrip("\n").split("\t")
            if len(f)>=3: ph[f[0]]=f[-1]
    sheets.append(wr("S06c_typing_closest",list(mr[0].keys())+["phylogroup"],[list(r.values())+[ph.get(r["genome"],"")] for r in mr]))
else: print("MISSING typing/mlst_result.tsv")
# S06d pairs between host groups among all refined genomes of any species (Nissle study left out)
d6=copy("S06d_cross_pairs_all_species","allvall/cross_pairs_990.tsv")
if d6: sheets.append(d6)
# S06e sequence types of the two E. faecalis genomes in the pair at 99.9%
e6=copy("S06e_typing_faecalis_pair","typing/ef/mlst_result.tsv")
if e6: sheets.append(e6)
gh=rd("refined_genes/gene_hits.tsv")
if gh:
    keep=[r for r in gh if any(r["genome"].startswith(x) for x in CLOSE) and r["db"] in ("vfdb","ecoli_vf")]
    sheets.append(wr("S06b_marker_genes_closest",list(gh[0].keys()),[list(r.values()) for r in keep]))
    # S08 / S10 counts per genome
    gen=[]  # refined_genes/genomes.tsv has no header line: genome, species, path
    if os.path.exists("refined_genes/genomes.tsv"):
        info={r["run"]:(r["group"],r["study"]) for r in us} if us else {}
        for l in open("refined_genes/genomes.tsv"):
            p=l.rstrip("\n").split("\t")
            if len(p)<2: continue
            run=p[0].split("__")[0]
            if usruns and run not in usruns: continue
            gen.append({"genome":p[0],"run":run,"species":p[1],"group":info.get(run,("",""))[0],"study":info.get(run,("",""))[1]})
    for nm,dbs in [("S08_resistance_per_genome",("ncbi",)),("S10_virulence_per_genome",("vfdb","ecoli_vf"))]:
        cnt=collections.defaultdict(set)
        for r in gh:
            if r["db"] in dbs: cnt[r["genome"]].add(r["gene"])
        gid=lambda r: r.get("genome") or r.get("name") or r.get("id") or ""
        rows=[[gid(r),r.get("run",""),r.get("species",""),r.get("group",""),r.get("study",""),"NA" if r.get("study")=="PRJNA1337482" else len(cnt.get(gid(r),()))] for r in gen] if gen else [[k,"","","","",len(v)] for k,v in cnt.items()]
        sheets.append(wr(nm,["genome","run","species","group","study","distinct_genes"],rows))
else: print("MISSING refined_genes/gene_hits.tsv")
for nm,src in [("S09_shared_variants","refined_genes/shared_alleles.tsv"),
               ("S11_same_surroundings",find("context_summary.tsv")),
               ("S12_within_vs_between",find("context_baseline.tsv")),
               ("S13a_plasmid_by_gene","refined_plasmid/plasmid_by_gene.tsv"),
               ("S13b_plasmid_contigs","refined_plasmid/plasmid_contigs.tsv"),
               ("S07_best_public_hit","refs/best_hit.tsv"),
               ("S07b_reference_summary","refs/ref_summary.tsv")]:
    c=copy(nm,src)
    if c: sheets.append(c)
rl=rd("refs/ref_list.tsv"); bm=rd("refs/biosample_meta.tsv")
if rl and bm:
    b={r["biosample"]:r for r in bm}
    rows=[[r["accession"],r["species"],r["isolate"],r["biosample"],b.get(r["biosample"],{}).get("host",""),b.get(r["biosample"],{}).get("isolation_source",""),b.get(r["biosample"],{}).get("class","")] for r in rl]
    sheets.append(wr("S14_public_genomes_source",["accession","species","isolate","biosample","host","isolation_source","class"],rows))
else: print("MISSING refs/ref_list.tsv or refs/biosample_meta.tsv")
try:
    import openpyxl
    wb=openpyxl.Workbook(); wb.remove(wb.active)
    for name,header,rows in sheets:
        ws=wb.create_sheet(name[:31]); ws.append(header)
        for r in rows: ws.append(r)
    wb.save(f"{OUT}/Additional_file_1.xlsx"); print("wrote xlsx with",len(sheets),"sheets")
except ImportError:
    print("openpyxl not available: use the TSV files (or build the workbook on another computer)")
