#!/usr/bin/env python3
"""Builds the supplementary workbook and the supplementary figures PDF from the repository.

Run on Roihu, inside the repository folder:
    ../figenv/bin/python -I scripts/make_supplementary.py supplementary

Reads  tables/S*.tsv, figures/FigS1_target_species_trees.png, figures_gt/Fig2_gtdb_tree.png
Writes <outdir>/Supplementary_Tables.xlsx and <outdir>/Supplementary_Figures_and_Tables.pdf
Needs openpyxl, reportlab and Pillow.
"""
import csv, os, sys
from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(R, "supplementary")
os.makedirs(OUT, exist_ok=True)

T = [("S1", "S01_runs", "Runs: accession, study, host, group, country, sequencing depth"),
     ("S2", "S02_genomes", "Metagenome-derived genomes: completeness, contamination, size, species"),
     ("S3", "S03_studies", "Studies: title, host group and management category (unclear: domestic, managed and unknown-host studies are grouped as 'unclear' in the Methods and in Fig. 1a)"),
     ("S4", "S04_pairs_by_species", "Pair counts by species, threshold and host group"),
     ("S5", "S05_pairs_by_management_category", "Pair counts by management category, with and without the infant cystic fibrosis study (unclear: domestic, managed and unknown-host studies are grouped as 'unclear' in the Methods and in Fig. 1a)"),
     ("S6a", "S06a_cross_pairs_995", "Genome pairs between host groups at 99.5% ANI or more"),
     ("S6b", "S06b_marker_genes_closest", "Marker genes of the five genomes in the two closest pairs"),
     ("S6c", "S06c_typing_closest", "Sequence type (seven alleles) and phylogroup of the five closest genomes"),
     ("S6d", "S06d_cross_pairs_all_species", "Genome pairs between host groups at 99.0% ANI or more, all species"),
     ("S6e", "S06e_typing_faecalis_pair", "Sequence type (seven alleles) of the two E. faecalis genomes"),
     ("S7", "S07_best_public_hit", "Closest public complete genome for each metagenome-derived genome"),
     ("S7b", "S07b_reference_summary", "Matches by host group and source class of the public complete genome"),
     ("S8", "S08_resistance_per_genome", "Resistance genes per genome"),
     ("S9", "S09_shared_variants", "Gene variants shared between host groups"),
     ("S10", "S10_virulence_per_genome", "Virulence genes per genome"),
     ("S11", "S11_same_surroundings", "Same-genomic-context test for shared variants"),
     ("S12", "S12_within_vs_between", "Within-group and between-group comparison for resistance variants"),
     ("S13a", "S13a_plasmid_by_gene", "Plasmid contigs by gene and host group"),
     ("S13b", "S13b_plasmid_contigs", "Contigs that carry resistance genes, with the plasmid call"),
     ("S14", "S14_public_genomes_source", "BioSample text and class of each public complete genome")]

rows = {}
for k, f, t in T:
    with open(os.path.join(R, "tables", f + ".tsv"), newline="") as fh:
        r = list(csv.reader(fh, delimiter="\t"))
    rows[k] = [x for x in r if len(x) == len(r[0])]

# Readable management category labels for the workbook and PDF (tables/ keeps the codes the figure scripts read)
CAT = {"human": "human", "free_living": "free-living", "managed": "managed", "laboratory": "laboratory",
       "domestic_experimental": "domestic in experiments", "domestic_pet_or_farm": "domestic pet or farm",
       "domestic_unclear": "unclear (domestic)", "managed_or_unclear": "unclear (managed)",
       "unknown": "unclear (host unknown)"}


def cat_pair(x):
    if x == "genomes_per_management_category":
        return x
    return " vs ".join(CAT.get(c, c) for c in x.split("_vs_"))


def cat_counts(x):
    out = []
    for tok in x.split(" "):
        c, eq, n = tok.partition("=")
        out.append(CAT.get(c, c) + eq + n if eq else tok)
    return "; ".join(out)


h3 = rows["S3"][0].index("management_category")
rows["S3"] = [rows["S3"][0]] + [r[:h3] + [CAT.get(r[h3], r[h3])] + r[h3 + 1:] for r in rows["S3"][1:]]
h5 = rows["S5"][0].index("management_category_pair")
last = len(rows["S5"][0]) - 1
rows["S5"] = [rows["S5"][0]] + [[cat_counts(v) if (j == last and r[h5] == "genomes_per_management_category") else (cat_pair(v) if j == h5 else v) for j, v in enumerate(r)] for r in rows["S5"][1:]]

# Readable host group, source class and column labels for the workbook (tables/ keeps the codes the figure scripts read)
GROUP = {"human": "human", "domestic": "domestic animal", "wild_or_zoo": "wild or zoo animal",
         "domestic_NISSLE_CONTROL": "domestic animal (Nissle 1917 study)"}
CLASS = {"human_clinical": "human clinical", "human_stool": "human stool", "human_unspecified": "human unspecified",
         "ANY": "any", "no_hit": "no hit"}
HEADERS = {"S2": {"target": "pathogen_species", "used_as_target": "used_as_pathogen_species"}}
for k in rows:
    hdr = rows[k][0]
    for j, c in enumerate(hdr):
        if c in ("group", "group1", "group2", "host_group"):
            rows[k][1:] = [r[:j] + [GROUP.get(r[j], r[j])] + r[j + 1:] for r in rows[k][1:]]
        elif c == "groups":
            rows[k][1:] = [r[:j] + [" + ".join(GROUP.get(g, g) for g in r[j].split("+"))] + r[j + 1:] for r in rows[k][1:]]
        elif c == "ref_class":
            rows[k][1:] = [r[:j] + [CLASS.get(r[j], r[j])] + r[j + 1:] for r in rows[k][1:]]
    rows[k][0] = [HEADERS.get(k, {}).get(c, c) for c in hdr]


def num(x):
    try:
        v = float(x)
        return int(v) if v == int(v) and "." not in x and "e" not in x.lower() else v
    except Exception:
        return x


wb = Workbook()
ws = wb.active
ws.title = "Contents"
ws.append(["Table", "Content", "Rows"])
for k, f, t in T:
    ws.append([f"Supplementary Table {k}", t, len(rows[k]) - 1])
ws.append([])
ws.append(["Each table is on its own sheet, named by its table number. S4, S6c and S6e are also in the supplementary figures PDF."])
for c in ws[1]:
    c.font = Font(bold=True)
ws.column_dimensions["A"].width = 26
ws.column_dimensions["B"].width = 80
ws.column_dimensions["C"].width = 8
for k, f, t in T:
    s = wb.create_sheet(k)
    s.append([f"Supplementary Table {k}. {t}"])
    s["A1"].font = Font(bold=True)
    for i, r in enumerate(rows[k]):
        s.append([x if i == 0 else num(x) for x in r])
    for c in s[2]:
        c.font = Font(bold=True)
    s.freeze_panes = "A3"
    for j in range(1, len(rows[k][0]) + 1):
        m = max(len(str(x[j - 1])) for x in rows[k][:200] if len(x) >= j)
        s.column_dimensions[get_column_letter(j)].width = min(max(10, m + 2), 60)
wb.save(os.path.join(OUT, "Supplementary_Tables.xlsx"))
print("wrote Supplementary_Tables.xlsx")

# PDF with the two supplementary figures and tables S4, S6c and S6e
from reportlab.lib.pagesizes import A4, landscape
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, PageBreak
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib import colors
from reportlab.lib.units import mm
from PIL import Image as PI

st = getSampleStyleSheet()
cap = st["BodyText"]
cap.fontSize = 9
cap.leading = 11
doc = SimpleDocTemplate(os.path.join(OUT, "Supplementary_Figures_and_Tables.pdf"), pagesize=landscape(A4),
                        leftMargin=15 * mm, rightMargin=15 * mm, topMargin=15 * mm, bottomMargin=15 * mm,
                        title="Supplementary Figures and Tables")
el = []


def fig(png, c):
    w, h = PI.open(png).size
    sc = min(265 * mm / w, 148 * mm / h)
    el.append(Image(png, w * sc, h * sc))
    el.append(Spacer(1, 4 * mm))
    el.append(Paragraph(c, cap))
    el.append(PageBreak())


fig(os.path.join(R, "figures", "FigS1_target_species_trees.png"),
    "<b>Supplementary Figure S1. Trees of the pathogen species.</b> (a) ANI-based tree of the 405 metagenome-derived genomes of seven pathogen species. (b) ANI-based tree of the 247 <i>E. coli</i> genomes. Rings and marks are as in Fig. 2.")
fig(os.path.join(R, "figures_gt", "Fig2_gtdb_tree.png"),
    "<b>Supplementary Figure S2. Marker-gene tree.</b> Tree of the 6,426 bacterial metagenome-derived genomes built from conserved marker genes (GTDB-Tk, FastTree), drawn without branch lengths. (a) All genomes. (b) The 406 metagenome-derived genomes of the eight pathogen species. The outer ring shows the host group. The inner ring marks the pathogen species. Triangles mark genomes from the <i>E. coli</i> Nissle 1917 study. Open circles mark genomes with a match in another host group at 99.5% ANI or more. Eleven archaeal genomes are not shown.")
for k in ["S4", "S6c", "S6e"]:
    t = [x for x in T if x[0] == k][0]
    el.append(Paragraph(f"<b>Supplementary Table {k}.</b> {t[2]}", cap))
    el.append(Spacer(1, 2 * mm))
    d = [[Paragraph(f"<b>{c}</b>", cap) for c in rows[k][0]]] + [[Paragraph(str(c), cap) for c in r] for r in rows[k][1:]]
    nc = len(d[0])
    cw = [(265 * mm) / nc] * nc if k != "S4" else [30 * mm, 30 * mm] + [(205 * mm) / 7] * 7
    tb = Table(d, repeatRows=1, colWidths=cw)
    tb.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), .25, colors.grey), ("FONTSIZE", (0, 0), (-1, -1), 7), ("VALIGN", (0, 0), (-1, -1), "TOP")]))
    el.append(tb)
    el.append(Spacer(1, 8 * mm))
doc.build(el)
print("wrote Supplementary_Figures_and_Tables.pdf")
