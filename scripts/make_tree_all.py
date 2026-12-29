import sys; sys.setrecursionlimit(200000)
import sys
sys.setrecursionlimit(100000)
import gzip,csv,numpy as np,matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from scipy.cluster.hierarchy import linkage,dendrogram
from scipy.sparse import coo_matrix
ANI,TAB,OUT=sys.argv[1:4]
NISSLE="PRJNA1337482";MISSING=12.0
TARGET={"Escherichia coli":"E. coli","Clostridium perfringens":"C. perfringens","Klebsiella pneumoniae":"K. pneumoniae","Enterococcus faecium":"E. faecium","Clostridioides difficile":"C. difficile","Campylobacter":"Campylobacter","Staphylococcus aureus":"S. aureus"}
GC={"human":"#257de0","domestic":"#f47230","wild":"#00b894"};GL={"human":"Human","domestic":"Domestic animal","wild":"Wild or zoo animal"}
runs={r["run"]:(r["group"],r["study"]) for r in csv.DictReader(open(f"{TAB}/S01_runs.tsv"),delimiter="\t")}
ids=[];sp=[]
for l in open(f"{ANI}/genomes_all.tsv"):
    g,s=l.rstrip("\n").split("\t");ids.append(g);sp.append(s)
n=len(ids);ix={g:i for i,g in enumerate(ids)}
def key(s):
    for t in TARGET:
        if s==t or (t=="Campylobacter" and s.startswith("Campylobacter")): return TARGET[t]
    return None
tg=[key(s) for s in sp]
print({k:tg.count(k) for k in set(tg)})
G=["wild" if runs[g.split("__")[0]][0].startswith("wild") else runs[g.split("__")[0]][0] for g in ids]
N=[runs[g.split("__")[0]][1]==NISSLE for g in ids]
D=np.full((n,n),MISSING);np.fill_diagonal(D,0);P=[]
for r in csv.DictReader(gzip.open(f"{ANI}/ani_pairs_all.tsv.gz","rt"),delimiter="\t"):
    a,b,v=ix[r["genome1"]],ix[r["genome2"]],float(r["ANI"]);D[a,b]=D[b,a]=100-v;P.append((a,b,v))
iu=np.triu_indices(n,1);Z=linkage(D[iu],"average");del D
d=dendrogram(Z,no_plot=True);order=d["leaves"]
ang=lambda x:2*np.pi*(x-5)/(10*n);H=max(max(y) for y in d["dcoord"]);rad=lambda y:0.91-(y/MISSING)*0.30
fig=plt.figure(figsize=(6.7,6.2));ax=fig.add_axes([.08,.12,.55,.78],projection="polar")
from matplotlib.collections import LineCollection
segs=[]
for ic,dc in zip(d["icoord"],d["dcoord"]):
    if max(dc)>=MISSING-0.01: continue   # joins between species are not measured
    th=[ang(i) for i in ic];r=[rad(y) for y in dc]
    segs.append([(th[0],r[0]),(th[0],r[1])]);segs.append([(th[3],r[3]),(th[3],r[2])])
    if th[2]-th[1]>1e-9:
        tt=np.linspace(th[1],th[2],max(2,int((th[2]-th[1])/.01)+2));segs.append(list(zip(tt,[r[1]]*len(tt))))
ax.add_collection(LineCollection(segs,colors="#777",linewidths=.15))
T={l:ang(5+10*k) for k,l in enumerate(order)};w=2*np.pi/n
th=np.array([T[l] for l in range(n)])
ax.bar(th,[.05]*n,width=w*1.3,bottom=.95,color=[GC[g] for g in G],lw=0)
# grey band marks other species (inner ring)
ax.bar(th,[.03]*n,width=w*1.3,bottom=.915,color=["#222" if t else "#e3e3e3" for t in tg],lw=0)
for l in range(n):
    if N[l]: ax.plot([T[l]],[1.04],marker="v",ms=2,color="k",mew=0)
pts=[(a,b) for a,b,v in P if v>=99.5 and G[a]!=G[b] and not(N[a] or N[b]) and tg[a] and tg[b]]
for a,b in pts:
    for x in (a,b): ax.plot([T[x]],[1.0],marker="o",ms=2.2,mfc="none",mec="k",mew=.4)
pos={}
for k,l in enumerate(order):
    if tg[l]: pos.setdefault(tg[l],[]).append(k)
small=0
for s,ks in sorted(pos.items(),key=lambda x:-len(x[1])):
    t=ang(5+10*np.mean(ks));r=1.12
    if len(ks)<30: r=1.12+0.1*small;small+=1
    ax.text(t,r,s,ha="center",va="center",fontsize=6.3,style="italic",clip_on=False)
ax.set_ylim(0,1.0);ax.set_yticks([]);ax.set_xticks([]);ax.spines["polar"].set_visible(False)
ax.set_theta_zero_location("N");ax.set_theta_direction(-1)
L=[Patch(color=GC[g],label=GL[g]) for g in GC]+[Patch(color="#222",label="Target species (labelled)"),Patch(color="#e3e3e3",label="Other species"),Line2D([],[],marker="v",ls="",color="k",ms=3.5,label="Genome from the Nissle study"),Line2D([],[],marker="o",ls="",mfc="none",mec="k",ms=4,label="Match in another host group\nat 99.5% ANI or higher")]
fig.legend(handles=L,loc="center left",bbox_to_anchor=(.72,.5),frameon=False,fontsize=6.8)
for e in("png","pdf"):fig.savefig(f"{OUT}/Fig3_tree_all.{e}",dpi=300)
print(n,len(pts))
