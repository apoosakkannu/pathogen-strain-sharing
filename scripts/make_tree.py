import sys,gzip,csv,numpy as np,matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from scipy.cluster.hierarchy import linkage,dendrogram
from scipy.spatial.distance import squareform
ANI,TAB,OUT=sys.argv[1:4]
NISSLE="PRJNA1337482"; MISSING=12.0   # pairs not reported by skani (ANI < 90%) get distance 12
SP=["Ecoli","Cperfringens","Kpneumoniae","Efaecium","Cdifficile","Campylobacter","Saureus"]
NM={"Ecoli":"E. coli","Cperfringens":"C. perfringens","Kpneumoniae":"K. pneumoniae","Efaecium":"E. faecium","Cdifficile":"C. difficile","Campylobacter":"Campylobacter","Saureus":"S. aureus"}
GC={"human":"#257de0","domestic":"#f47230","wild":"#00b894"}
GL={"human":"Human","domestic":"Domestic animal","wild":"Wild or zoo animal"}
runs={r["run"]:(r["group"],r["study"]) for r in csv.DictReader(open(f"{TAB}/S01_runs.tsv"),delimiter="\t")}
def load(sps):
    ids=[];spof=[]
    for sp in sps:
        for l in open(f"{ANI}/genomes_{sp}.txt"):
            g=l.strip()
            if g and g.split("__")[1] in runs: ids.append(g);spof.append(sp)
    ix={g:i for i,g in enumerate(ids)};n=len(ids)
    D=np.full((n,n),MISSING);np.fill_diagonal(D,0);P=[]
    for sp in sps:
        for r in csv.DictReader(gzip.open(f"{ANI}/ani_pairs_{sp}.tsv.gz","rt"),delimiter="\t"):
            if r["genome1"] in ix and r["genome2"] in ix:
                a,b,v=ix[r["genome1"]],ix[r["genome2"]],float(r["ANI"])
                D[a,b]=D[b,a]=100-v;P.append((a,b,v))
    G=["wild" if runs[g.split("__")[1]][0].startswith("wild") else runs[g.split("__")[1]][0] for g in ids]
    N=[runs[g.split("__")[1]][1]==NISSLE for g in ids]
    Z=linkage(squareform(D,checks=False),"average")
    return ids,spof,G,N,P,Z
def circ(ax,sps,labels=True):
    ids,spof,G,N,P,Z=load(sps);n=len(ids)
    d=dendrogram(Z,no_plot=True);order=d["leaves"]
    ang=lambda x:2*np.pi*(x-5)/(10*n)
    H=max(max(y) for y in d["dcoord"]);rad=lambda y:0.95-(y/H)*0.8
    for ic,dc in zip(d["icoord"],d["dcoord"]):
        th=[ang(i) for i in ic];r=[rad(y) for y in dc]
        ax.plot([th[0]]*2,[r[0],r[1]],color="#666",lw=.3)
        ax.plot([th[3]]*2,[r[3],r[2]],color="#666",lw=.3)
        tt=np.linspace(th[1],th[2],12);ax.plot(tt,[r[1]]*12,color="#666",lw=.3)
    T={leaf:ang(5+10*k) for k,leaf in enumerate(order)}
    w=2*np.pi/n
    for l in range(n):
        ax.bar(T[l],.06,width=w,bottom=.97,color=GC[G[l]],lw=0)
        if N[l]: ax.plot([T[l]],[1.06],marker="v",ms=2.4,color="k",mew=0)
    pts=[(a,b,v) for a,b,v in P if v>=99.5 and G[a]!=G[b] and not(N[a] or N[b])]
    for a,b,v in pts:
        for x in (a,b): ax.plot([T[x]],[1.0],marker="o",ms=3.4,mfc="none",mec="k",mew=.6)
    if labels:
        small=0
        for sp in sps:
            ks=[k for k,l in enumerate(order) if spof[l]==sp]
            t=ang(5+10*np.mean(ks)); r=1.22
            if len(ks)<20: r=1.22+0.11*small; small+=1
            ax.text(t,r,NM[sp],ha="center",va="center",fontsize=6.5,style="italic",clip_on=False)
    ax.set_ylim(0,1.12);ax.set_yticks([]);ax.set_xticks([]);ax.spines["polar"].set_visible(False)
    ax.set_theta_zero_location("N");ax.set_theta_direction(-1)
    return n,len(pts),order,spof
fig=plt.figure(figsize=(6.7,8.2))
a=fig.add_axes([.12,.50,.42,.40],projection="polar")
n1,p1,order,spof=circ(a,SP)
# species labels placed by hand clean-up: draw with larger radius
a.set_ylim(0,1.12)
b=fig.add_axes([.12,.05,.42,.36],projection="polar")
n2,p2,_,_=circ(b,["Ecoli"],labels=False);b.set_ylim(0,1.12)
fig.text(.03,.97,"a",fontsize=11,weight="bold");fig.text(.03,.44,"b",fontsize=11,weight="bold")
fig.text(.33,.47,f"All target species ({n1} genomes)",ha="center",fontsize=7)
fig.text(.33,.025,f"E. coli ({n2} genomes)",ha="center",fontsize=7,style="italic")
L=[Patch(color=GC[g],label=GL[g]) for g in GC]
L+=[Line2D([],[],marker="v",ls="",color="k",ms=3.5,label="Genome from the Nissle study"),Line2D([],[],marker="o",ls="",mfc="none",mec="k",ms=4,label="Genome with a match in another host\ngroup at 99.5% ANI or higher")]
fig.legend(handles=L,loc="center left",bbox_to_anchor=(.66,.75),frameon=False,fontsize=6.8)
for ext in("png","pdf"):fig.savefig(f"{OUT}/FigS1_target_species_trees.{ext}",dpi=300)
print(n1,p1,n2,p2)
