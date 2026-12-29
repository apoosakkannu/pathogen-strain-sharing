"""Draw the marker-gene tree (GTDB-Tk infer, FastTree): (a) all genomes, (b) target species only.
The tree is drawn as a cladogram (all tips on the ring); branch lengths are not shown.
python3 make_tree_gt.py TREE.nwk DATA_ANI_DIR TABLES_DIR OUT_DIR"""
import sys
sys.setrecursionlimit(100000)
import gzip,csv,numpy as np,matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.collections import LineCollection
from Bio import Phylo
TREE,ANI,TAB,OUT=sys.argv[1:5]
NISSLE="PRJNA1337482"
TARGET={"Escherichia coli":"E. coli","Clostridium perfringens":"C. perfringens","Klebsiella pneumoniae":"K. pneumoniae","Enterococcus faecium":"E. faecium","Clostridioides difficile":"C. difficile","Staphylococcus aureus":"S. aureus"}
GC={"human":"#257de0","domestic":"#f47230","wild":"#00b894"};GL={"human":"Human","domestic":"Domestic animal","wild":"Wild or zoo animal"}
runs={r["run"]:(r["group"],r["study"]) for r in csv.DictReader(open(f"{TAB}/S01_runs.tsv"),delimiter="\t")}
sp={}
for l in open(f"{ANI}/genomes_all.tsv"):
    g,s=l.rstrip("\n").split("\t");sp[g]=s
def key(s):
    if s in TARGET:return TARGET[s]
    if s.startswith("Campylobacter"):return "Campylobacter"
tree=Phylo.read(TREE,"newick")
nodes=[];par=[];st=[(tree.root,-1)]
while st:
    c,p=st.pop();idx=len(nodes);nodes.append(c);par.append(p)
    for ch in reversed(c.clades):st.append((ch,idx))
n=len(nodes)
kids=[[] for _ in range(n)]
for i in range(1,n):kids[par[i]].append(i)
leaves=[i for i in range(n) if not kids[i]]
ids=[nodes[l].name for l in leaves]
G=["wild" if runs[g.split("__")[0]][0].startswith("wild") else runs[g.split("__")[0]][0] for g in ids]
N=[runs[g.split("__")[0]][1]==NISSLE for g in ids]
tg=[key(sp.get(g,"")) for g in ids]
ix={g:i for i,g in enumerate(ids)}
pts=set()
for r in csv.DictReader(gzip.open(f"{ANI}/ani_pairs_all.tsv.gz","rt"),delimiter="\t"):
    a,b=ix.get(r["genome1"]),ix.get(r["genome2"])
    if a is None or b is None or float(r["ANI"])<99.5 or G[a]==G[b] or N[a] or N[b] or not tg[a] or not tg[b]:continue
    pts.add(a);pts.add(b)
leafpos={l:k for k,l in enumerate(leaves)}  # leaf node index -> index in ids

def layout(sel):
    """sel: set of kept indices into ids. Returns segs, ordered list of ids-indices, angles."""
    keepleaf=set(leaves[k] for k in sel)
    kept=[False]*n
    for i in range(n-1,-1,-1):
        kept[i]=(i in keepleaf) or any(kept[k] for k in kids[i])
    kk=[[k for k in kids[i] if kept[k]] for i in range(n)]
    def down(i):
        while len(kk[i])==1:i=kk[i][0]
        return i
    root=down(0)
    h={};ech={};peff={}
    for i in range(n-1,-1,-1):
        if not kept[i]:continue
        if not kk[i]:h[i]=0;continue
        if len(kk[i])>=2 or i==root:
            ech[i]=[down(k) for k in kk[i]]
            for e in ech[i]:peff[e]=i
            h[i]=1+max(h[e] for e in ech[i])
    order=[l for l in leaves if l in keepleaf];L=len(order)
    ang={l:2*np.pi*k/L for k,l in enumerate(order)}
    for i in range(n-1,-1,-1):
        if i in ech:ang[i]=np.mean([ang[e] for e in ech[i]])
    H=h[root]
    rad=lambda i:0.06+0.86*(1-h[i]/H)
    segs=[]
    for e,p in peff.items():
        segs.append([(ang[e],rad(p)),(ang[e],rad(e) if e in ech else 0.92)])
    for i,es in ech.items():
        a0,a1=min(ang[e] for e in es),max(ang[e] for e in es)
        tt=np.linspace(a0,a1,max(2,int((a1-a0)/.01)+2));segs.append(list(zip(tt,[rad(i)]*len(tt))))
    return segs,[leafpos[l] for l in order],L

def panel(ax,sel,lw,ms,label_species):
    segs,order,L=layout(sel)
    ax.add_collection(LineCollection(segs,colors="#777",linewidths=lw))
    th=2*np.pi*np.arange(L)/L;w=2*np.pi/L*1.25
    Gp=[G[k] for k in order];Np=[N[k] for k in order];Tp=[tg[k] for k in order]
    ax.bar(th,[.05]*L,width=w,bottom=.95,color=[GC[g] for g in Gp],lw=0)
    ax.bar(th,[.03]*L,width=w,bottom=.915,color=["#222" if t else "#e3e3e3" for t in Tp],lw=0)
    for j,k in enumerate(order):
        if N[k]:ax.plot([th[j]],[1.045],marker="v",ms=ms,color="k",mew=0,clip_on=False)
        if k in pts:ax.plot([th[j]],[1.012],marker="o",ms=ms*1.1,mfc="none",mec="k",mew=.5,clip_on=False)
    if label_species:
        runs_=[];j=0
        while j<L:
            if Tp[j]:
                s=Tp[j];e=j
                while e+1<L and Tp[e+1]==s:e+=1
                runs_.append((s,j,e));j=e+1
            else:j+=1
        prev=-9;lvl=0
        for s_,a,b in runs_:
            if b-a+1<4:continue
            m=(th[a]+th[b])/2
            lvl=lvl+1 if m-prev<0.45 and lvl<3 else 0
            prev=m;r=1.2+0.13*lvl
            ax.text(m,r,s_,ha="center",va="center",fontsize=6.5,style="italic",clip_on=False)
            ax.plot([m,m],[1.1,r-0.05],color="#555",lw=.4,clip_on=False)
    ax.set_ylim(0,1.0);ax.set_yticks([]);ax.set_xticks([]);ax.spines["polar"].set_visible(False)
    ax.set_theta_zero_location("N");ax.set_theta_direction(-1)
    return L

fig=plt.figure(figsize=(7.2,4.9))
axa=fig.add_axes([.02,.16,.46,.62],projection="polar")
axb=fig.add_axes([.52,.16,.46,.62],projection="polar")
La=panel(axa,set(range(len(ids))),.12,1.6,False)
tsel=set(k for k,t in enumerate(tg) if t)
Lb=panel(axb,tsel,.35,2.6,True)
fig.text(.03,.975,f"a  All genomes ({La:,})",fontsize=8,weight="bold")
fig.text(.53,.975,f"b  Target species ({Lb})",fontsize=8,weight="bold")
Lg=[Patch(color=GC[g],label=GL[g]) for g in GC]+[Patch(color="#222",label="Target species"),Patch(color="#e3e3e3",label="Other species"),Line2D([],[],marker="v",ls="",color="k",ms=3.5,label="Genome from the Nissle study"),Line2D([],[],marker="o",ls="",mfc="none",mec="k",ms=4,label="Match in another host group at 99.5% ANI or higher")]
fig.legend(handles=Lg,loc="lower center",ncol=3,frameon=False,fontsize=6.5,bbox_to_anchor=(.5,.0))
for e in("png","pdf"):fig.savefig(f"{OUT}/Fig2_gtdb_tree.{e}",dpi=300)
print(La,"leaves;",Lb,"target genomes;",len(pts),"genomes with cross-group match")
