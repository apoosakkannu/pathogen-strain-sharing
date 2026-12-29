#!/usr/bin/env python3
# Compare refined pathogen genomes across groups (human / domestic / wild_or_zoo).
# Usage: python3 -I refined_compare.py LEVELDIR   (LEVELDIR holds skani_<species>.tsv and genomes_<species>.txt)
import os, sys, glob, collections, csv
P = os.environ.get('P', '/scratch/project_2023029/pathogen-sharing')
D = sys.argv[1]
DOG = os.environ.get('DOGSTUDY', 'PRJNA1337482')
THR = [99.9, 99.5, 99.0]
MINAF = float(os.environ.get('MINAF', '50'))

def rows(path):
    try:
        f = open(path)
    except OSError:
        return []
    return [l.rstrip('\r\n').split('\t') for l in f if l.strip()]

info = {}   # run -> (group, study, country)
INCLUDE_PILOT = os.environ.get('INCLUDE_PILOT') == '1'
us = set()
_r = rows(os.path.join(P, 'ena_count/scale_list_us.tsv'))
for _x in _r[1:]:
    _d = dict(zip(_r[0], _x))
    if _d.get('run'):
        us.add(_d['run'])
def keep(run):
    return INCLUDE_PILOT or run in us
for fn in ('ena_count/pilot_list.tsv', 'ena_count/scale_list_us.tsv'):
    r = rows(os.path.join(P, fn))
    if not r:
        continue
    h = r[0]
    for x in r[1:]:
        d = dict(zip(h, x))
        run = d.get('run', '')
        if run and run not in info:
            info[run] = (d.get('group', '?'), d.get('study', ''), d.get('country', ''))
for x in rows(os.path.join(P, 'download_list.tsv')):
    run = x[0].split('.')[0]
    if len(x) > 1 and run not in info:
        info[run] = (x[1], '', '')

def run_of(path):
    return os.path.basename(path).split('__')[0]
def g(run):
    return info.get(run, ('?', '', ''))[0]
def st(run):
    return info.get(run, ('?', '', ''))[1]

pairs_out = []
print('species\tgenomes(h/d/w)\tthreshold\tcross_all\tcross_no_dog\tgenomes_in_cross_no_dog\twithin_all\twithin_same_study\twithin_diff_study')
for gl in sorted(glob.glob(os.path.join(D, 'genomes_*.txt'))):
    sp = os.path.basename(gl)[8:-4]
    gen = [os.path.basename(l.strip()) for l in open(gl) if l.strip()]
    gen = [x for x in gen if keep(x.split('__')[0])]
    cnt = collections.Counter(g(x.split('__')[0]) for x in gen)
    gcount = '%d/%d/%d' % (cnt['human'], cnt['domestic'], cnt['wild_or_zoo'])
    sk = os.path.join(D, 'skani_' + sp + '.tsv')
    data = rows(sk)
    if not data:
        for T in THR:
            print('\t'.join([sp, gcount, str(T), '0', '0', '0', '0', '0', '0']))
        continue
    h = data[0]
    ix = {n: i for i, n in enumerate(h)}
    stats = {T: dict(ca=0, cn=0, gn=set(), wa=0, ws=0, wd=0) for T in THR}
    for x in data[1:]:
        try:
            a = run_of(x[ix['Ref_file']]); b = run_of(x[ix['Query_file']])
            ani = float(x[ix['ANI']])
            af = max(float(x[ix['Align_fraction_ref']]), float(x[ix['Align_fraction_query']]))
        except (KeyError, ValueError, IndexError):
            continue
        if a == b or af < MINAF or not (keep(a) and keep(b)):
            continue
        ga, gb = g(a), g(b)
        dog = DOG in (st(a), st(b))
        for T in THR:
            if ani < T:
                continue
            s = stats[T]
            if ga != gb:
                s['ca'] += 1
                if not dog:
                    s['cn'] += 1
                    s['gn'].add(x[ix['Ref_file']]); s['gn'].add(x[ix['Query_file']])
                    if T == 99.5:
                        pairs_out.append([sp, ani, af, a, ga, st(a), info.get(a, ('', '', ''))[2], b, gb, st(b), info.get(b, ('', '', ''))[2]])
            else:
                s['wa'] += 1
                sa, sb = st(a), st(b)
                if sa and sa == sb:
                    s['ws'] += 1
                elif sa and sb:
                    s['wd'] += 1
    for T in THR:
        s = stats[T]
        print('\t'.join(str(v) for v in [sp, gcount, T, s['ca'], s['cn'], len(s['gn']), s['wa'], s['ws'], s['wd']]))
with open(os.path.join(D, 'cross_pairs_995_nodog.tsv'), 'w') as o:
    o.write('species\tANI\tAF_max\trun1\tgroup1\tstudy1\tcountry1\trun2\tgroup2\tstudy2\tcountry2\n')
    for r in sorted(pairs_out, key=lambda r: (r[0], -r[1])):
        o.write('\t'.join(str(v) for v in r) + '\n')
print('written', os.path.join(D, 'cross_pairs_995_nodog.tsv'), len(pairs_out), 'pairs', file=__import__('sys').stderr)
