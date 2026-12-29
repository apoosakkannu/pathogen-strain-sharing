#!/usr/bin/env python3
# Label every refined genome with its species (Kraken2 contig labels, length-weighted majority).
# Usage: python3 -I refined_taxa.py            (env: P, MINC=90, MAXD=5, MINPCT=50)
import os, sys, collections
P = os.environ.get('P', '/scratch/project_2023029/pathogen-sharing')
MINC = float(os.environ.get('MINC', '90'))
MAXD = float(os.environ.get('MAXD', '5'))
MINPCT = float(os.environ.get('MINPCT', '50'))
N = os.environ.get('NAMES', '/dataset/project_2020345/kraken2/k2_pluspf_20260226/names.dmp')
ROOTS = ['refine_us', 'refine_all', 'refine_test']
TARGETS = [('Escherichia coli', 'E. coli'), ('Klebsiella pneumoniae', 'K. pneumoniae'),
           ('Salmonella', 'Salmonella'), ('Staphylococcus aureus', 'S. aureus'),
           ('Clostridium perfringens', 'C. perfringens'), ('Enterococcus faecium', 'E. faecium'),
           ('Clostridioides difficile', 'C. difficile'), ('Campylobacter', 'Campylobacter')]
if not os.path.exists(N):
    sys.exit('names.dmp missing: ' + N)
nm = {}
for l in open(N):
    f = [x.strip() for x in l.split('|')]
    if len(f) > 3 and f[3] == 'scientific name':
        nm[f[0]] = f[1]
def binomial(name):
    # pool strain, serovar and subspecies labels into genus + species
    w = name.split()
    if not w:
        return 'unclassified'
    if w[0] == 'Candidatus' and len(w) > 2:
        return ' '.join(w[:3])
    return ' '.join(w[:2])
seen = set(); out = []
for root in ROOTS:
    d = os.path.join(P, root)
    if not os.path.isdir(d):
        continue
    for R in sorted(os.listdir(d)):
        if R in seen:
            continue
        q = os.path.join(d, R, 'cm2', 'quality_report.tsv')
        k = os.path.join(P, 'an', R, 'contigs.k2out')
        if not (os.path.exists(q) and os.path.exists(k)):
            continue
        seen.add(R)
        tax = {}; ln = {}
        for l in open(k):
            f = l.rstrip('\n').split('\t')
            if len(f) > 3:
                tax[f[1]] = f[2]; ln[f[1]] = int(f[3])
        for l in open(q):
            f = l.rstrip('\n').split('\t')
            if f[0] == 'Name':
                continue
            try:
                c = float(f[1]); x = float(f[2]); size = f[8]
            except (ValueError, IndexError):
                continue
            if c < MINC or x >= MAXD:
                continue
            fa = os.path.join(d, R, 'refined', f[0] + '.fa')
            cnt = collections.Counter()
            try:
                for s in open(fa):
                    if s[0] == '>':
                        n = s[1:].split()[0]
                        cnt[tax.get(n, '0')] += ln.get(n, 0)
            except OSError:
                continue
            tot = sum(cnt.values()) or 1
            spc = collections.Counter()
            for t, v in cnt.items():
                spc[binomial(nm.get(t, 'unclassified'))] += v
            sp, v = spc.most_common(1)[0]
            pct = round(100.0 * v / tot)
            tg = ''
            for key, lab in TARGETS:
                if sp.startswith(key):
                    tg = lab
            out.append((R, root, f[0], f[1], f[2], size, sp, pct, tg, fa))
hdr = 'run\troot\tbin\tcompleteness\tcontamination\tsize\tspecies\tpct\ttarget\tpath\n'
with open(os.path.join(P, 'refined_taxa.tsv'), 'w') as o:
    o.write(hdr)
    for r in out:
        o.write('\t'.join(str(x) for x in r) + '\n')
with open(os.path.join(P, 'refined_targets.tsv'), 'w') as o:
    o.write(hdr)
    for r in out:
        if r[8] and r[7] >= MINPCT:
            o.write('\t'.join(str(x) for x in r) + '\n')
print('runs', len(seen), 'genomes', len(out), 'targets', sum(1 for r in out if r[8] and r[7] >= MINPCT))
