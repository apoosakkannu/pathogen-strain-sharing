"""Draw the marker-gene tree (GTDB-Tk infer, FastTree) of all genomes.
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
# iterative walk: node list in pre-order, parent index, branch length
nodes=[];par=[];st=[(tree.root,-1)]
while st:
    c,p=st.pop();idx=len(nodes);nodes.append(c);par.append(p)
    for ch in reversed(c.clades):st.append((ch,idx))
n=len(nodes);bl=np.array([(c.branch_length or 0.0) for c in nodes]);bl[0]=0
kids=[[] for _ in range(n)]
for i in range(1,n):kids[par[i]].append(i)
dist=np.zeros(n)
for i in range(1,n):dist[i]=dist[par[i]]+bl[i]
leaves=[i for i in range(n) if not kids[i]]
pos={l:k for k,l in enumerate(leaves)};L=len(leaves)
ang=np.zeros(n)
for l in leaves:ang[l]=2*np.pi*pos[l]/L
for i in range(n-1,-1,-1):
    if kids[i]:ang[i]=np.mean([ang[k] for k in kids[i]])
R=dist.max();rad=lambda d:0.08+0.80*d/R
segs=[]
for i in range(1,n):
    p=par[i];segs.append([(ang[i],rad(dist[p])),(ang[i],rad(dist[i]))])
for i in range(n):
    if len(kids[i])>1:
        a0,a1=min(ang[k] for k in kids[i]),max(ang[k] for k in kids[i])
        tt=np.linspace(a0,a1,max(2,int((a1-a0)/.01)+2));segs.append(list(zip(tt,[rad(dist[i])]*len(tt))))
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
fig=plt.figure(figsize=(6.7,6.2));ax=fig.add_axes([.08,.12,.55,.78],projection="polar")
ax.add_collection(LineCollection(segs,colors="#777",linewidths=.15))
th=2*np.pi*np.arange(L)/L;w=2*np.pi/L*1.3
ax.bar(th,[.05]*L,width=w,bottom=.95,color=[GC[g] for g in G],lw=0)
ax.bar(th,[.03]*L,width=w,bottom=.915,color=["#222" if t else "#e3e3e3" for t in tg],lw=0)
for k in range(L):
    if N[k]:ax.plot([th[k]],[1.04],marker="v",ms=2,color="k",mew=0)
for k in pts:ax.plot([th[k]],[1.0],marker="o",ms=2.2,mfc="none",mec="k",mew=.4)
pos2={}
for k,t in enumerate(tg):
    if t:pos2.setdefault(t,[]).append(k)
small=0
for s,ks in sorted(pos2.items(),key=lambda x:-len(x[1])):
    r=1.12
    if len(ks)<30:r=1.12+0.1*small;small+=1
    ax.text(np.angle(np.mean(np.exp(1j*th[ks])))%(2*np.pi),r,s,ha="center",va="center",fontsize=6.3,style="italic",clip_on=False)
ax.set_ylim(0,1.0);ax.set_yticks([]);ax.set_xticks([]);ax.spines["polar"].set_visible(False)
ax.set_theta_zero_location("N");ax.set_theta_direction(-1)
Lg=[Patch(color=GC[g],label=GL[g]) for g in GC]+[Patch(color="#222",label="Target species (labelled)"),Patch(color="#e3e3e3",label="Other species"),Line2D([],[],marker="v",ls="",color="k",ms=3.5,label="Genome from the Nissle study"),Line2D([],[],marker="o",ls="",mfc="none",mec="k",ms=4,label="Match in another host group\nat 99.5% ANI or higher")]
fig.legend(handles=Lg,loc="center left",bbox_to_anchor=(.72,.5),frameon=False,fontsize=6.8)
for e in("png","pdf"):fig.savefig(f"{OUT}/Fig3_gtdb_tree.{e}",dpi=300)
print(L,"leaves;",len(pts),"genomes with cross-group match")
