#!/usr/bin/env python3
"""Figures 1-6 for the strain-sharing manuscript. Reads the supplementary tables.
Usage: python3 make_figures.py TABLES_DIR OUT_DIR"""
import sys, re, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
T, OUT = sys.argv[1], sys.argv[2]
rd = lambda n: pd.read_csv(f"{T}/{n}.tsv", sep="\t", low_memory=False)
NISSLE = "PRJNA1337482"
G = ["human", "domestic", "wild_or_zoo"]
GL = {"human": "Human", "domestic": "Domestic animal", "wild_or_zoo": "Wild or zoo animal"}
GC = {"human": "#257de0", "domestic": "#f47230", "wild_or_zoo": "#00b894"}
INK, GREY = "#191919", "#8a8a8a"
SP = {"Ecoli": "E. coli", "Cperfringens": "C. perfringens", "Kpneumoniae": "K. pneumoniae", "Efaecium": "E. faecium",
      "Cdifficile": "C. difficile", "Campylobacter": "Campylobacter", "Saureus": "S. aureus", "Salmonella": "Salmonella"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.edgecolor": GREY, "axes.linewidth": .6,
    "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "axes.labelcolor": INK, "xtick.major.width": .6, "ytick.major.width": .6, "figure.dpi": 150})
def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight", facecolor="white"); plt.close(fig)
def lab(ax, s): ax.text(-0.02, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="right", va="bottom")
def ital(s): return "$\\it{" + s.replace(" ", "\\ ").replace(".", ".") + "}$"
W = 6.7  # 170 mm

# ---------- Fig 1
s1, s3, s2 = rd("S01_runs"), rd("S03_studies"), rd("S02_genomes")
m = s1.merge(s3[["study", "management_category"]], on="study", how="left")
SETN = {"human": "Human", "unknown": "Human, category unknown", "free_living": "Free-living", "managed": "Managed",
        "managed_or_unclear": "Managed or unclear", "laboratory": "Laboratory", "domestic_experimental": "Experimental",
        "domestic_pet_or_farm": "Pet or farm", "domestic_unclear": "Unclear"}
rows = []
for g in G:
    d = m[m.group == g].groupby("management_category").agg(runs=("run", "count"), st=("study", "nunique")).sort_values("runs", ascending=False)
    for s, r in d.iterrows(): rows.append((g, SETN.get(s, s), r.runs, r.st))
fig, (a, b) = plt.subplots(1, 2, figsize=(W, 3.1), gridspec_kw={"width_ratios": [1.15, 1], "wspace": .75})
y = 0; yt = []; yl = []
for g in G:
    for gg, s, n, st in [r for r in rows if r[0] == g]:
        if g == "domestic" and s == "Human": s = "Human (mixed study)"
        a.barh(y, n, color=GC[g], height=.62); a.text(n + 4, y, f"{int(n)} runs, {int(st)} stud{'y' if st==1 else 'ies'}", va="center", fontsize=6.5)
        yt.append(y); yl.append(s); y += 1
    y += .6
a.set_yticks(yt); a.set_yticklabels(yl); a.invert_yaxis(); a.set_xlim(0, 600); a.set_xlabel("Runs")
a.legend(handles=[Patch(color=GC[g], label=GL[g]) for g in G], frameon=False, loc="center right", bbox_to_anchor=(1.12, .5), fontsize=6.8); lab(a, "a")
t = s2[s2.used_as_target == "yes"].merge(s1[["run", "group"]], on="run")
ct = t.groupby(["target", "group"]).size().unstack(fill_value=0).reindex(columns=G, fill_value=0)
ct = ct.loc[ct.sum(1).sort_values(ascending=False).index]
left = np.zeros(len(ct))
for g in G:
    b.barh(range(len(ct)), ct[g], left=left, color=GC[g], height=.62, edgecolor="white", linewidth=.8); left += ct[g].values
for i, (sp, tot) in enumerate(zip(ct.index, ct.sum(1))): b.text(tot + 4, i, str(int(tot)), va="center", fontsize=6.8)
b.set_yticks(range(len(ct))); b.set_yticklabels([ital(x) if x != "Campylobacter" and x != "Salmonella" else (ital(x)) for x in ct.index]); b.invert_yaxis()
b.set_xlim(0, 285); b.set_xlabel("Genomes with at least 90% completeness\nand at most 5% contamination"); lab(b, "b")
save(fig, "Fig1")

# ---------- Fig 2
p = rd("S04_pairs_by_species"); p = p[pd.to_numeric(p.threshold, errors="coerce").notna()].copy()
p["threshold"] = p.threshold.astype(float); p["sp"] = p.species.map(SP)
p = p[p.species.isin(["Ecoli", "Cperfringens", "Cdifficile", "Kpneumoniae", "Efaecium"])]
order = ["E. coli", "C. perfringens", "K. pneumoniae", "C. difficile", "E. faecium"]
C = {"same": "#9bb7d9", "diff": "#257de0", "between": "#f47230", "nissle": "#f2c7aa"}
fig, axs = plt.subplots(1, 3, figsize=(W, 3.0), sharey=True, gridspec_kw={"wspace": .08})
for ax, th in zip(axs, [99.9, 99.5, 99.0]):
    d = p[p.threshold == th].set_index("sp").loc[order]
    for i, sp in enumerate(order):
        r = d.loc[sp]; vals = [("same", r.within_same_study, -.27), ("diff", r.within_diff_study, 0), ("between", r.cross_no_dog, .27)]
        for k, v, off in vals:
            ax.barh(i + off, v, height=.24, color=C[k])
            nis = (r.cross_all - r.cross_no_dog) if (k == "between" and sp == "E. coli") else 0
            ax.text((v + nis) * 1.15 + .6 if (v + nis) > 0 else .6, i + off, f"{int(v)}" + (f"  (+{int(nis)} Nissle)" if nis > 0 else ""), va="center", fontsize=6.2)
        if sp == "E. coli" and r.cross_all > r.cross_no_dog:
            ax.barh(i + .27, r.cross_all - r.cross_no_dog, left=r.cross_no_dog, height=.24, color=C["nissle"], hatch="////", edgecolor="#f47230", linewidth=.3)
    ax.set_xscale("symlog", linthresh=1); ax.set_xlim(0, 12000); ax.set_xticks([0, 1, 10, 100, 1000]); ax.set_xticklabels(["0", "1", "10", "100", "1000"])
    ax.set_title(f"ANI {th:.1f}% or more", fontsize=8, loc="left"); ax.set_xlabel("Genome pairs")
axs[0].set_yticks(range(len(order))); axs[0].set_yticklabels([ital(x) for x in order]); axs[0].invert_yaxis()
axs[0].legend(handles=[Patch(color=C["same"], label="Within a host group, same study"), Patch(color=C["diff"], label="Within a host group, different studies"),
    Patch(color=C["between"], label="Between host groups"), Patch(facecolor=C["nissle"], edgecolor="#f47230", hatch="////", label="Between groups, Nissle 1917 study")],
    frameon=False, fontsize=6.2, loc="lower center", bbox_to_anchor=(1.7, -.3), ncol=2)
save(fig, "Fig3")

# ---------- Fig 3
mk = rd("S06b_marker_genes_closest"); mk = mk[mk.species == "E. coli"]
ty = rd("S06c_typing_closest").set_index("genome")
def n(g, pat): return int(mk[(mk.genome.str.startswith(g)) & mk.gene.str.contains(pat)].gene.nunique())
GEN = [("Coli-\nbactin", "^clb"), ("Yersinia-\nbactin", "^fyuA|^irp|^ybt"), ("K1\ncapsule", "^neu"), ("Group 2\ncapsule", "^kps"),
       ("ibeA", "^ibeA$"), ("vat", "^vat$"), ("hlyE", "^hlyE$"), ("eaeH", "^eaeH$"), ("eaeX", "^eaeX$"), ("stx, eae,\nelt, est,\nipaH", "^stx|^eae$|^elt|^est|^ipaH")]
GR = [("SRR16168967", "human", "Pittsburgh"), ("SRR25052234", "domestic", "Ames, Iowa, turkey"), ("SRR25052274", "domestic", "Ames, Iowa, turkey"),
      ("SRR24155132", "human", "New Hampshire"), ("SRR36290935", "wild_or_zoo", "Colorado, ferret")]
fig, ax = plt.subplots(figsize=(W, 3.5))
YY = [0, 1, 2, 3.7, 4.7]
for (g, grp, where), yy in zip(GR, YY):
    ax.add_patch(plt.Rectangle((-6.2, yy - .4), .2, .8, color=GC[grp], clip_on=False))
    ax.text(-5.85, yy, f"{g}\n{where}", va="center", fontsize=6.2)
    st = ty.loc[g]; stt = "no ST" if "incomplete" in str(st.ST) else f"ST{st.ST}"
    ax.text(-2.15, yy, stt, va="center", ha="center", fontsize=6.6); ax.text(-.75, yy, st.phylogroup, va="center", ha="center", fontsize=6.6)
    for j, (nm, pat) in enumerate(GEN):
        c = n(g, pat); on = c > 0
        ax.add_patch(plt.Rectangle((j + .06, yy - .4), .88, .8, facecolor=GC[grp] if (on and j < 9) else "#f2f2f2", edgecolor="white", linewidth=1))
        ax.text(j + .5, yy, (str(c) if (on and j < 4) else ("+" if on else ("\u2013" if j < 9 else "none"))), ha="center", va="center", fontsize=6.4, color="white" if (on and j < 9) else INK)
for j, (nm, _) in enumerate(GEN): ax.text(j + .5, -.65, nm, ha="center", va="bottom", fontsize=5.7, linespacing=.95)
ax.text(-2.15, -.65, "Sequence\ntype", ha="center", va="bottom", fontsize=6.3, linespacing=.95); ax.text(-.75, -.65, "Phylo-\ngroup", ha="center", va="bottom", fontsize=6.3, linespacing=.95)
for (y0, y1, t_) in [(-.4, 2.4, "99.87% ANI"), (3.3, 5.1, "99.86%")]:
    ax.plot([-6.6, -6.6], [y0, y1], color=GREY, lw=.8, clip_on=False)
    ax.text(-6.9, (y0 + y1) / 2, t_, rotation=90, va="center", ha="center", fontsize=6.6, color=GREY)
ax.set_xlim(-6, 10); ax.set_ylim(6.2, -2.0); ax.axis("off")
ax.legend(handles=[Patch(color=GC[g], label=GL[g]) for g in G], frameon=False, fontsize=6.2, loc="upper left", bbox_to_anchor=(0.0, 1.13), ncol=3, columnspacing=1.2, labelspacing=.25, handlelength=1.2)
ax.text(5.0, 5.55, "Number = genes found; + = found; \u2013 = not found", ha="center", fontsize=6.2, color=GREY)
ax.text(5.0, 5.95, "A third turkey genome (SRR25052189) also matched the Pittsburgh genome at 99.87% ANI and is not shown.", ha="center", fontsize=5.8, color=GREY)
save(fig, "Fig4")

# ---------- Fig 4
s7 = rd("S07_best_public_hit"); s7 = s7[s7.study != NISSLE].copy()
def band(x):
    if pd.isna(x): return "No match"
    return "99.9% or more" if x >= 99.9 else "99.5 to 99.9%" if x >= 99.5 else "99.0 to 99.5%" if x >= 99.0 else "Below 99.0%"
s7["band"] = s7.best_ANI.map(band)
BO = ["99.9% or more", "99.5 to 99.9%", "99.0 to 99.5%", "Below 99.0%", "No match"]
BC = ["#0b3d7a", "#257de0", "#8fbdf0", "#d6e6f8", "#efefef"]
fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.9), gridspec_kw={"width_ratios": [1.05, 1], "wspace": .55})
ctb = s7.groupby(["group", "band"]).size().unstack(fill_value=0).reindex(index=G, columns=BO, fill_value=0)
shr = ctb.div(ctb.sum(1), axis=0) * 100; left = np.zeros(3)
for k, c in zip(BO, BC):
    a.barh(range(3), shr[k], left=left, color=c, height=.6, edgecolor="white", linewidth=.8, label=k)
    for i in range(3):
        if shr[k].iloc[i] > 9: a.text(left[i] + shr[k].iloc[i] / 2, i, f"{shr[k].iloc[i]:.0f}%", ha="center", va="center", fontsize=6.4, color="white" if k in BO[:2] else INK)
    left += shr[k].values
a.set_yticks(range(3)); a.set_yticklabels([f"{GL[g]}\n(n = {int(ctb.loc[g].sum())})" for g in G]); a.invert_yaxis(); a.set_xlim(0, 100)
a.set_xlabel("Share of genomes (%)"); a.legend(title="ANI to the closest\npublic genome", frameon=False, fontsize=6.2, title_fontsize=6.4, loc="upper center", bbox_to_anchor=(.5, -.28), ncol=3); lab(a, "a")
hi = s7[s7.best_ANI >= 99.9]
cls = {"human_clinical": "Human clinical", "human_stool": "Human stool", "human_unspecified": "Human, unspecified", "animal": "Animal", "food": "Food", "environment": "Environment", "unknown": "Unknown"}
co = ["human_clinical", "human_stool", "human_unspecified", "animal", "food", "environment", "unknown"]
CC = ["#0b3d7a", "#257de0", "#8fbdf0", "#f47230", "#f2a600", "#00b894", "#c9c9c9"]
c2 = hi.groupby(["group", "ref_class"]).size().unstack(fill_value=0).reindex(index=G, columns=co, fill_value=0); left = np.zeros(3)
for k, c in zip(co, CC):
    b.barh(range(3), c2[k], left=left, color=c, height=.6, edgecolor="white", linewidth=.8, label=cls[k])
    for i in range(3):
        if c2[k].iloc[i] >= 10: b.text(left[i] + c2[k].iloc[i] / 2, i, str(int(c2[k].iloc[i])), ha="center", va="center", fontsize=6.4, color="white" if k in co[:2] + ["animal"] else INK)
    left += c2[k].values
b.set_yticks(range(3)); b.set_yticklabels([f"{GL[g]}\n(n = {int(c2.loc[g].sum())})" for g in G]); b.invert_yaxis()
b.set_xlabel("Genomes with a match at 99.9% or more"); b.legend(title="Source of the public genome", frameon=False, fontsize=6.2, title_fontsize=6.4, loc="upper center", bbox_to_anchor=(.5, -.28), ncol=3); lab(b, "b")
save(fig, "Fig5")

# ---------- Fig 5
s8 = rd("S08_resistance_per_genome"); s8["distinct_genes"] = pd.to_numeric(s8.distinct_genes, errors="coerce"); s8 = s8.dropna(subset=["distinct_genes"])
sp5 = ["E. coli", "K. pneumoniae", "E. faecium", "C. difficile", "C. perfringens"]
use = {sp: [g for g in G if (s8[(s8.species == sp) & (s8.group == g)].shape[0] >= 3)] for sp in sp5}
fig = plt.figure(figsize=(W, 4.3)); gs = fig.add_gridspec(len(sp5), 2, width_ratios=[1.5, 1], wspace=.5, hspace=.62, height_ratios=[len(use[x]) + .4 for x in sp5])
rng = np.random.default_rng(1); axl = []
for r_, sp in enumerate(sp5):
    a = fig.add_subplot(gs[r_, 0]); axl.append(a)
    for k, g in enumerate(use[sp]):
        d = s8[(s8.species == sp) & (s8.group == g)].distinct_genes.values
        a.scatter(d, k + rng.uniform(-.2, .2, len(d)), s=7, color=GC[g], alpha=.5, linewidths=0)
        a.plot([d.mean()] * 2, [k - .34, k + .34], color=INK, lw=1.5); a.text(19.6, k, f"n = {len(d)}", va="center", ha="right", fontsize=6)
    a.set_ylim(len(use[sp]) - .5, -.5 - .25); a.set_xlim(-.5, 20); a.set_yticks(range(len(use[sp]))); a.set_yticklabels([GL[g] for g in use[sp]], fontsize=6.3)
    a.set_title(ital(sp), loc="left", fontsize=7, pad=1, x=-.42); a.spines["bottom"].set_visible(r_ == len(sp5) - 1)
    if r_ < len(sp5) - 1: a.set_xticks([])
axl[-1].set_xlabel("Resistance genes per genome (black bar = mean)"); lab(axl[0], "a")
b = fig.add_subplot(gs[:, 1])
s11 = rd("S11_same_surroundings"); s11["same"] = np.where(s11.same_neighbourhood > 0, "Same genomic context", "Different genomic context")
c11 = s11.groupby(["species", "same"]).size().unstack(fill_value=0).reindex(columns=["Same genomic context", "Different genomic context"], fill_value=0)
c11 = c11.loc[c11.sum(axis=1).sort_values(ascending=False).index]; left = np.zeros(len(c11))
for k, c in zip(c11.columns, ["#6a4ce2", "#cfc6f5"]):
    b.barh(range(len(c11)), c11[k], left=left, color=c, height=.5, edgecolor="white", linewidth=.8, label=k)
    for i in range(len(c11)):
        if c11[k].iloc[i] >= 15: b.text(left[i] + c11[k].iloc[i] / 2, i, str(int(c11[k].iloc[i])), ha="center", va="center", fontsize=6.6, color="white" if k.startswith("Same") else INK)
    left += c11[k].values
for i, (sp, row) in enumerate(c11.iterrows()):
    if row.sum() < 15: b.text(row.sum() + 3, i, f"{int(row.iloc[0])} same, {int(row.iloc[1])} different", va="center", fontsize=6)
b.set_yticks(range(len(c11))); b.set_yticklabels([ital(x) for x in c11.index]); b.invert_yaxis(); b.set_xlim(0, 200)
b.set_xlabel("Gene variants present in more than one host group"); b.legend(frameon=False, fontsize=6.2, loc="lower right"); lab(b, "b")
save(fig, "Fig6")

# ---------- Fig 6
from matplotlib.colors import LinearSegmentedColormap
cm = LinearSegmentedColormap.from_list("s", ["#eaf2fc", "#257de0", "#0b3d7a"])
s13 = rd("S13a_plasmid_by_gene"); s13["gene"] = s13.gene + "  (" + s13.species + ")"; tot = s13.groupby("gene").hits.sum(); keep = tot[tot >= 10].index
genes = list(tot[keep].sort_values(ascending=False).index)
fig, ax = plt.subplots(figsize=(W * .72, 3.5))
for i, gn in enumerate(genes):
    for j, g in enumerate(G):
        r = s13[(s13.gene == gn) & (s13.group == g)]
        if len(r):
            r = r.iloc[0]; col = cm(r.pct_on_plasmid / 100)
            ax.add_patch(plt.Rectangle((j + .04, i - .44), .92, .88, facecolor=col, edgecolor="white", linewidth=1))
            ax.text(j + .5, i, f"{int(r.on_plasmid_contigs)}/{int(r.hits)}", ha="center", va="center", fontsize=6.4, color="white" if r.pct_on_plasmid > 45 else INK)
        else:
            ax.add_patch(plt.Rectangle((j + .04, i - .44), .92, .88, facecolor="#f7f7f7", edgecolor="white", linewidth=1))
            ax.text(j + .5, i, "\u2013", ha="center", va="center", fontsize=6.4, color=GREY)
ax.set_xlim(0, 3); ax.set_ylim(len(genes) - .5, -.5); ax.set_xticks([.5, 1.5, 2.5]); ax.set_xticklabels([GL[g].replace(" animal", "\nanimal") for g in G], fontsize=6.6)
ax.xaxis.tick_top(); ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontstyle="italic", fontsize=6.3)
for sp_ in ["left", "bottom", "top"]: ax.spines[sp_].set_visible(False)
ax.tick_params(length=0)
cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=matplotlib.colors.Normalize(0, 100), cmap=cm), ax=ax, orientation="horizontal", fraction=.045, pad=.04, aspect=30)
cb.set_label("Share of hits on plasmid contigs (%); cell text = plasmid hits / all hits", fontsize=6.4); cb.ax.tick_params(labelsize=6)
save(fig, "Fig7")
print("done")
