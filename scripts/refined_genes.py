#!/usr/bin/env python3
# Summarise gene scans (resistance, virulence, toxin) of refined pathogen genomes by group.
# Usage: python3 -I refined_genes.py OUTDIR   (OUTDIR has genomes.tsv and blast/<db>/<genome>.tsv)
import os, sys, hashlib, collections, glob
P = os.environ.get('P', '/scratch/project_2023029/pathogen-sharing')
D = sys.argv[1]
DOG = os.environ.get('DOGSTUDY', 'PRJNA1337482')
MINPID = float(os.environ.get('MINPID', '90')); MINCOV = float(os.environ.get('MINCOV', '80'))
DBS = os.environ.get('DBS', 'ncbi vfdb ecoli_vf').split()
GROUPS = ['human', 'domestic', 'wild_or_zoo']

def rows(path):
    try:
        f = open(path)
    except OSError:
        return []
    return [l.rstrip('\r\n').split('\t') for l in f if l.strip()]
info = {}
INCLUDE_PILOT = os.environ.get('INCLUDE_PILOT') == '1'
us = set()
_r = rows(os.path.join(P, 'ena_count/scale_list_us.tsv'))
for _x in _r[1:]:
    _d = dict(zip(_r[0], _x))
    if _d.get('run'):
        us.add(_d['run'])
for fn in ('ena_count/pilot_list.tsv', 'ena_count/scale_list_us.tsv'):
    r = rows(os.path.join(P, fn))
    if r:
        for x in r[1:]:
            d = dict(zip(r[0], x))
            if d.get('run') and d['run'] not in info:
                info[d['run']] = (d.get('group', '?'), d.get('study', ''), d.get('country', ''))
for x in rows(os.path.join(P, 'download_list.tsv')):
    run = x[0].split('.')[0]
    if len(x) > 1 and run not in info:
        info[run] = (x[1], '', '')

TR = str.maketrans('ACGTN', 'TGCAN')
def allele(seq):
    s = seq.replace('-', '').upper()
    rc = s[::-1].translate(TR)
    return hashlib.sha1(min(s, rc).encode()).hexdigest()[:12]

genomes = {}   # label -> species
for x in rows(os.path.join(D, 'genomes.tsv')):
    genomes[x[0]] = x[1]
excl = 0
pilot_excl = 0
hits = []      # (label, run, species, group, study, db, gene, pid, cov, allele)
kept = {}
for lab, sp in genomes.items():
    run = lab.split('__')[0]
    grp, study, ctry = info.get(run, ('?', '', ''))
    if not (INCLUDE_PILOT or run in us):
        pilot_excl += 1
        continue
    if study == DOG:
        excl += 1
        continue
    kept[lab] = (run, sp, grp, study)
    for db in DBS:
        hs = []
        for x in rows(os.path.join(D, 'blast', db, lab + '.fa.tsv')):
            try:
                contig, qs, qe, sid, pid, ln, slen, bits, seq = x[:9]
                qs, qe = sorted((int(qs), int(qe)))
                pid = float(pid); cov = 100.0 * int(ln) / int(slen); bits = float(bits)
            except (ValueError, IndexError):
                continue
            if pid < MINPID or cov < MINCOV:
                continue
            gene = sid.split('~~~')[1] if '~~~' in sid else sid
            hs.append((bits, contig, qs, qe, gene, pid, cov, seq))
        hs.sort(reverse=True)
        taken = []
        for bits, contig, qs, qe, gene, pid, cov, seq in hs:
            ok = True
            for c2, s2, e2 in taken:
                if c2 == contig:
                    ov = min(qe, e2) - max(qs, s2) + 1
                    if ov > 0.5 * min(qe - qs + 1, e2 - s2 + 1):
                        ok = False; break
            if ok:
                taken.append((contig, qs, qe))
                hits.append((lab, run, sp, grp, study, db, gene, pid, cov, allele(seq), contig, qs, qe))
with open(os.path.join(D, 'gene_hits.tsv'), 'w') as o:
    o.write('genome\trun\tspecies\tgroup\tstudy\tdb\tgene\tpident\tcov\tallele\tcontig\tstart\tend\n')
    for h in hits:
        o.write('\t'.join(str(v) for v in h) + '\n')
ng = collections.Counter((sp, grp) for (r, sp, grp, st) in kept.values())
# prevalence
carr = collections.defaultdict(set)     # (sp, db, gene, grp) -> genomes
for lab, run, sp, grp, study, db, gene, pid, cov, al, ct, qs_, qe_ in hits:
    carr[(sp, db, gene, grp)].add(lab)
with open(os.path.join(D, 'gene_prevalence.tsv'), 'w') as o:
    o.write('species\tdb\tgene\t' + '\t'.join('n_' + g + '\tN_' + g for g in GROUPS) + '\n')
    for (sp, db, gene) in sorted({(k[0], k[1], k[2]) for k in carr}):
        o.write('\t'.join([sp, db, gene] + sum([[str(len(carr.get((sp, db, gene, g), ()))), str(ng[(sp, g)])] for g in GROUPS], [])) + '\n')
# shared alleles
al = collections.defaultdict(lambda: collections.defaultdict(set))
for lab, run, sp, grp, study, db, gene, pid, cov, a, ct, qs_, qe_ in hits:
    al[(sp, db, gene, a)][grp].add(lab)
nshared = collections.Counter(); ntot = collections.Counter()
with open(os.path.join(D, 'shared_alleles.tsv'), 'w') as o:
    o.write('species\tdb\tgene\tallele\tgroups\tn_human\tn_domestic\tn_wild_or_zoo\tstudies_human\tstudies_domestic\tstudies_wild_or_zoo\tspecies_prev_pct\tcore_gene\n')
    for (sp, db, gene, a), gd in sorted(al.items()):
        gs = [g for g in GROUPS if gd.get(g)]
        ntot[(sp, db)] += 1
        if len(gs) > 1:
            nshared[(sp, db)] += 1
            allg = set().union(*[carr.get((sp, db, gene, g2), set()) for g2 in GROUPS])
            nsp = sum(ng[(sp, g2)] for g2 in GROUPS) or 1
            prev = 100.0 * len(allg) / nsp
            sts = [len({kept[l][3] for l in gd.get(g, ()) if kept[l][3]}) for g in GROUPS]
            o.write('\t'.join([sp, db, gene, a, '+'.join(gs)] + [str(len(gd.get(g, ()))) for g in GROUPS] + [str(x) for x in sts] + ['%.0f' % prev, 'core' if prev >= 80 else 'variable']) + '\n')
print('genomes used (dog study excluded: %d, pilot excluded: %d)' % (excl, pilot_excl))
print('species\tgroup\tgenomes\tARG_per_genome\tVF_per_genome')
for sp in sorted({s for (s, g) in ng}):
    for g in GROUPS:
        n = ng[(sp, g)]
        if not n:
            continue
        a = sum(1 for h in hits if h[2] == sp and h[3] == g and h[5] == 'ncbi')
        v = sum(1 for h in hits if h[2] == sp and h[3] == g and h[5] == 'vfdb')
        print('%s\t%s\t%d\t%.1f\t%.1f' % (sp, g, n, a / n, v / n))
print('species\tdb\tdistinct_alleles\talleles_in_2plus_groups')
for (sp, db) in sorted(ntot):
    print('%s\t%s\t%d\t%d' % (sp, db, ntot[(sp, db)], nshared[(sp, db)]))
