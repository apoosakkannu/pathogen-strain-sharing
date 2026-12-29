#!/usr/bin/env python3
# Step 1:  python3 -I refined_plasmid.py extract GENEDIR OUTDIR   -> OUTDIR/contigs.fa (contigs that carry resistance genes)
# Step 2:  python3 -I refined_plasmid.py summarise GENEDIR OUTDIR -> reads the geNomad result, writes plasmid_by_gene.tsv
import os, sys, glob, collections, csv
mode, D, O = sys.argv[1], sys.argv[2], sys.argv[3]
DB = os.environ.get('HITDB', 'ncbi')

def rows(p):
    try:
        f = open(p)
    except OSError:
        return []
    return [l.rstrip('\r\n').split('\t') for l in f if l.strip()]
H = rows(os.path.join(D, 'gene_hits.tsv'))
hd = H[0]
hits = [dict(zip(hd, x)) for x in H[1:] if dict(zip(hd, x)).get('db') == DB]
path = {x[0]: x[2] for x in rows(os.path.join(D, 'genomes.tsv'))}

if mode == 'extract':
    os.makedirs(O, exist_ok=True)
    need = collections.defaultdict(set)
    for h in hits:
        need[h['genome']].add(h['contig'])
    n = 0
    with open(os.path.join(O, 'contigs.fa'), 'w') as out:
        for g, cs in need.items():
            p = path.get(g)
            if not p:
                continue
            cur = None; buf = []
            def flush():
                global n
                if cur in cs:
                    out.write('>%s@%s\n%s\n' % (g, cur, ''.join(buf))); n += 1
            for l in open(p):
                if l[0] == '>':
                    flush(); cur = l[1:].split()[0]; buf = []
                else:
                    buf.append(l.strip())
            flush()
    print('contigs written:', n)
elif mode == 'summarise':
    plas = {}
    for f in glob.glob(os.path.join(O, '*', '*_plasmid_summary.tsv')):
        r = rows(f)
        for x in r[1:]:
            d = dict(zip(r[0], x))
            plas[d['seq_name']] = d
    allseq = set()
    for cp in (os.path.join(O, 'contigs.fa'), os.path.join(O, '..', 'contigs.fa')):
        try:
            for l in open(cp):
                if l[0] == '>':
                    allseq.add(l[1:].split()[0])
            break
        except OSError:
            continue
    print('contigs analysed:', len(allseq), ' called plasmid:', len(plas))
    tab = collections.defaultdict(lambda: [0, 0])
    for h in hits:
        key = (h['species'], h['gene'], h['group'])
        name = h['genome'] + '@' + h['contig']
        tab[key][0] += 1
        if name in plas:
            tab[key][1] += 1
    with open(os.path.join(O, 'plasmid_by_gene.tsv'), 'w') as o:
        o.write('species\tgene\tgroup\thits\ton_plasmid_contigs\tpct_on_plasmid\n')
        for k, v in sorted(tab.items()):
            o.write('\t'.join(list(k) + [str(v[0]), str(v[1]), '%.0f' % (100.0 * v[1] / v[0])]) + '\n')
    # candidate variants of interest
    with open(os.path.join(O, 'plasmid_contigs.tsv'), 'w') as o:
        o.write('species\tgene\tallele\tgroup\tstudy\tgenome\tcontig\tlength\ttopology\tplasmid_score\tconjugation_genes\tamr_genes\n')
        for h in hits:
            name = h['genome'] + '@' + h['contig']
            p = plas.get(name)
            o.write('\t'.join([h['species'], h['gene'], h['allele'], h['group'], h['study'], h['genome'], h['contig'],
                               p.get('length', '') if p else 'not_plasmid', p.get('topology', '') if p else '', p.get('plasmid_score', '') if p else '',
                               p.get('conjugation_genes', '') if p else '', p.get('amr_genes', '') if p else '']) + '\n')
    print('species\tgene(family)\tgroup\thits\ton_plasmid')
    fam = collections.defaultdict(lambda: [0, 0])
    for (sp, g, grp), v in tab.items():
        k = (sp, g.split('(')[0] if g.startswith('tet') else g, grp)
        fam[k][0] += v[0]; fam[k][1] += v[1]
    for k, v in sorted(fam.items(), key=lambda kv: -kv[1][0])[:30]:
        print('%s\t%s\t%s\t%d\t%d (%.0f%%)' % (k[0], k[1], k[2], v[0], v[1], 100.0 * v[1] / v[0]))
