#!/usr/bin/env python3
"""Reapplies classify() of refs_biosample.py to the saved BioSample text (no download).
Run in the study folder: python3 -I <repo>/scripts/refs_reclassify.py
Rewrites refs/biosample_meta.tsv; the earlier file is kept as refs/biosample_meta.before_reclass.tsv."""
import csv, os, shutil, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs_biosample as rb
src="refs/biosample_meta.tsv"; bak="refs/biosample_meta.before_reclass.tsv"
if not os.path.exists(bak): shutil.copy(src,bak)
rows=list(csv.DictReader(open(bak),delimiter="\t"))
old=collections.Counter(r["class"] for r in rows); new=collections.Counter()
for r in rows:
    r["class"]=rb.classify(r["host"],r["isolation_source"],r["isolation_type"]); new[r["class"]]+=1
with open(src,"w",newline="") as o:
    w=csv.DictWriter(o,fieldnames=list(rows[0].keys()),delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(rows)
for c in sorted(set(old)|set(new)): print(c,old[c],"->",new[c])
