#!/usr/bin/env python3
# Do shared gene variants sit in the same genetic neighbourhood in genomes of different groups?
# Usage: python3 -I refined_context.py GENEDIR    (GENEDIR = refined_genes with gene_hits.tsv, genomes.tsv)
import os, sys, re, collections, itertools
D = sys.argv[1]
W = int(os.environ.get('WINDOW', '5000'))       # bases kept on each side of the gene
K = 31
MINCONT = float(os.environ.get('MINCONT', '0.95'))
MAXPREV = float(os.environ.get('MAXPREV', '50'))  # gene family must be in under this % of the species' genomes
MAXG = int(os.environ.get('MAXG', '60'))
MINWIN = int(os.environ.get('MINWIN', '3000'))
TR = str.maketrans('ACGTN', 'TGCAN')

def rows(p):
    try:
        f = open(p)
    except OSError:
        return []
    return [l.rstrip('\r\n').split('\t') for l in f if l.strip()]
hits = []
H = rows(os.path.join(D, 'gene_hits.tsv'))
hd = H[0]
for x in H[1:]:
    hits.append(dict(zip(hd, x)))
path = {x[0]: x[2] for x in rows(os.path.join(D, 'genomes.tsv'))}
P = os.environ.get('P', '/scratch/project_2023029/pathogen-sharing')
DOG = os.environ.get('DOGSTUDY', 'PRJNA1337482')
us = {}
_r = rows(os.path.join(P, 'ena_count/scale_list_us.tsv'))
for _x in _r[1:]:
    _d = dict(zip(_r[0], _x))
    if _d.get('run'):
        us[_d['run']] = _d.get('study', '')
nsp = collections.Counter()
for _x in rows(os.path.join(D, 'genomes.tsv')):
    _run = _x[0].split('__')[0]
    if _run in us and us[_run] != DOG:
        nsp[_x[1]] += 1
def fam(g):
    return re.sub(r'-\d+[A-Za-z]*$', '', g)
# prevalence of gene family per species
gen_sp = {}; carr = collections.defaultdict(set)
for h in hits:
    gen_sp[h['genome']] = h['species']
    carr[(h['species'], h['db'], fam(h['gene']))].add(h['genome'])
# candidates: allele in >=2 groups, family not core
al = collections.defaultdict(list)
for h in hits:
    if h['db'] not in ('ncbi', 'vfdb'):
        continue
    al[(h['species'], h['db'], h['gene'], h['allele'])].append(h)
cands = []
for k, hs in al.items():
    if len({h['group'] for h in hs}) < 2 or len(hs) > MAXG:
        continue
    prev = 100.0 * len(carr[(k[0], k[1], fam(k[2]))]) / nsp[k[0]]
    if prev < MAXPREV:
        cands.append((k, hs, prev))
need = collections.defaultdict(set)
for k, hs, prev in cands:
    for h in hs:
        need[h['genome']].add(h['contig'])
seqs = {}
for gname, contigs in need.items():
    p = path.get(gname)
    if not p:
        continue
    cur = None; buf = []
    def flush():
        if cur in contigs:
            seqs[(gname, cur)] = ''.join(buf).upper()
    for l in open(p):
        if l[0] == '>':
            flush(); cur = l[1:].split()[0]; buf = []
        else:
            buf.append(l.strip())
    flush()
def kmers(s):
    out = set()
    for i in range(len(s) - K + 1):
        a = s[i:i + K]
        if 'N' in a:
            continue
        b = a[::-1].translate(TR)
        out.add(a if a < b else b)
    return out
SK = os.environ.get('SKANI', os.path.join(P, 'refined_compare/std'))
ani = {}
for sp_ in {k[0] for k, hs, prev in cands}:
    slug = re.sub(r'[^A-Za-z]', '', sp_)
    for x in rows(os.path.join(SK, 'skani_' + slug + '.tsv'))[1:]:
        try:
            a_ = os.path.basename(x[0])[:-3]; b_ = os.path.basename(x[1])[:-3]
            ani[frozenset((a_, b_))] = float(x[2])
        except (ValueError, IndexError):
            pass
have_ani = bool(ani)
def fisher(a, b, c, d):
    # two-sided Fisher exact test for [[a,b],[c,d]]
    from math import comb
    n = a + b + c + d; r1 = a + b; c1 = a + c
    def pr(x):
        return comb(r1, x) * comb(n - r1, c1 - x) / comb(n, c1)
    p0 = pr(a); tot = 0.0
    for x in range(max(0, c1 - (n - r1)), min(r1, c1) + 1):
        px = pr(x)
        if px <= p0 * (1 + 1e-9):
            tot += px
    return min(1.0, tot)
base = []
out = open(os.path.join(D, 'context_pairs.tsv'), 'w')
out.write('species\tdb\tgene\tallele\tprev_pct\trun1\tgroup1\tstudy1\trun2\tgroup2\tstudy2\tcontainment\tgenome1\tgenome2\twhole_genome_ANI\n')
summ = []
for k, hs, prev in sorted(cands):
    wins = []
    for h in hs:
        s = seqs.get((h['genome'], h['contig']))
        if not s:
            continue
        a = max(0, int(h['start']) - 1 - W); b = min(len(s), int(h['end']) + W)
        w = s[a:b]
        if len(w) >= MINWIN:
            wins.append((h, kmers(w)))
    npairs = 0; nsame = 0; nsame_diffstudy = 0; nisl = 0
    bw = [0, 0]; bc = [0, 0]   # [same, different] neighbourhood among distinct-lineage, different-study pairs
    for (h1, k1), (h2, k2) in itertools.combinations(wins, 2):
        if h1['run'] == h2['run']:
            continue
        sm = k1 if len(k1) <= len(k2) else k2
        c = len(k1 & k2) / max(1, len(sm))
        wg0 = ani.get(frozenset((h1['genome'], h2['genome'])))
        if have_ani and (wg0 is None or wg0 < 99.0) and h1['study'] and h2['study'] and h1['study'] != h2['study']:
            tgt = bw if h1['group'] == h2['group'] else bc
            tgt[0 if c >= MINCONT else 1] += 1
        if h1['group'] == h2['group']:
            continue
        npairs += 1
        if c >= MINCONT:
            nsame += 1
            if h1['study'] != h2['study'] or not h1['study']:
                nsame_diffstudy += 1
            wg = ani.get(frozenset((h1['genome'], h2['genome'])))
            if have_ani and (wg is None or wg < 99.0):
                nisl += 1
            out.write('\t'.join([k[0], k[1], k[2], k[3], '%.0f' % prev, h1['run'], h1['group'], h1['study'], h2['run'], h2['group'], h2['study'], '%.3f' % c, h1['genome'], h2['genome'], 'NA' if wg is None else '%.2f' % wg]) + '\n')
    base.append((k[0], k[1], k[2], k[3], bw[0], bw[1], bc[0], bc[1]))
    summ.append((k[0], k[1], k[2], k[3], '%.0f' % prev, len(wins), npairs, nsame, nsame_diffstudy, nisl if have_ani else 'NA'))
out.close()
with open(os.path.join(D, 'context_summary.tsv'), 'w') as o:
    o.write('species\tdb\tgene\tallele\tprev_pct\twindows\tcross_group_pairs\tsame_neighbourhood\tsame_neighbourhood_diff_study\tsame_neighbourhood_but_genomes_under_99ANI\n')
    for s in summ:
        o.write('\t'.join(str(v) for v in s) + '\n')
with open(os.path.join(D, 'context_baseline.tsv'), 'w') as o:
    o.write('species\tdb\tgene\tallele\twithin_same\twithin_diff\tcross_same\tcross_diff\tfisher_p\n')
    for b in base:
        p = fisher(b[4], b[5], b[6], b[7]) if sum(b[4:8]) else 1.0
        o.write('\t'.join(str(v) for v in list(b) + ['%.3g' % p]) + '\n')
pool = collections.defaultdict(lambda: [0, 0, 0, 0])
for b in base:
    for i in range(4):
        pool[(b[0], b[1])][i] += b[4 + i]
print('Pooled over candidates (distinct lineages, different studies): same / different neighbourhood')
for kk, v in sorted(pool.items()):
    if sum(v):
        print('%s %s  within-group %d/%d (%.0f%%)  cross-group %d/%d (%.0f%%)  p=%.3g' % (kk[0], kk[1], v[0], v[0] + v[1], 100.0 * v[0] / max(1, v[0] + v[1]), v[2], v[2] + v[3], 100.0 * v[2] / max(1, v[2] + v[3]), fisher(*v)))
print('candidates', len(summ), ' with a same-neighbourhood cross-group pair:', sum(1 for s in summ if s[7] > 0),
      ' of those, from different studies:', sum(1 for s in summ if s[8] > 0))
for s in sorted(summ, key=lambda s: (-s[8], -s[7]))[:25]:
    print('\t'.join(str(v) for v in s))
