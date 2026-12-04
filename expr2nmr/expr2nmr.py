#!/usr/bin/env python3
"""expr2nmr: predict tissue 1H NMR spectra from gene expression.

Pipeline
  1. gene -> EC numbers (eggNOG-mapper .emapper.annotations)
  2. EC -> reactions -> compounds (ModelSEED Biochemistry; currency metabolites removed)
  3. compound -> reference 1H spectrum (GISSMO library, matched by normalized name)
  4. per tissue, weight each compound by the expression of the enzymes linked to it
       presence:   w = 1 if any linked enzyme has TPM >= min_tpm in that tissue
       expression: w = mean log2(TPM + 1) of linked enzymes with TPM >= min_tpm
  5. predicted spectrum = sum_c w_c * reference_c (each reference scaled to unit area)

Usage
  python3 expr2nmr.py --expression expr.csv --gene-col target_id --tissue leaf=mean_tpm_leaf --tissue root=mean_tpm_root \
      --emapper query.emapper.annotations --modelseed ModelSEEDDatabase/Biochemistry --library Gissmo_1100.mat \
      --weights expression --out out_dir
Outputs: out_dir/predicted_compounds.csv, out_dir/predicted_spectra.npz (ppm, one spectrum per tissue)
"""
import argparse, csv, glob, os, re, collections, numpy as np
csv.field_size_limit(10**9)

CURRENCY = {'cpd00001','cpd00067','cpd00002','cpd00008','cpd00018','cpd00003','cpd00004','cpd00005','cpd00006',
            'cpd00010','cpd00009','cpd00012','cpd00007','cpd00011','cpd00013','cpd00025','cpd00015','cpd00982',
            'cpd00038','cpd00031','cpd00062','cpd00014','cpd00052','cpd00096','cpd00242','cpd00971','cpd00205'}
SYN = {'4-hydroxyphenethyl-alcohol': 'tyrosol', 'methyl-oxobutanoic-acid': '3-methyl-2-oxobutanoate',
       'r-lactate': 'd-lactate', 'dehydro-proline': '3,4-dehydro-l-proline'}

def norm(s):
    s = s.lower().strip().strip("'\"")
    s = SYN.get(s, s)
    s = re.sub(r'\s*(disodium|sodium|potassium)?\s*salt$', '', s)
    s = re.sub(r'-(mixture|cadmium)$', '', s)
    s = re.sub(r'^(dl|r|s|rs)-(?=[a-z0-9(])', '', s)
    s = re.sub(r'^\(r\)-|^\(s\)-|^r-\(\+\)-', '', s)
    s = s.replace('(+/-)-', '').replace('(+-)-', '').replace('(+/-)', '')
    s = re.sub(r'[\s\-_,\'"]', '', s)
    s = re.sub(r'icacid$', 'ate', s); s = re.sub(r'acid$', 'ate', s)
    return s

def strip_stereo(s): return re.sub(r'^(d|l|dl)(?=[a-z]{3})', '', s)

def load_modelseed(d):
    ec2rxn = collections.defaultdict(set); rxncpd = {}; deg = collections.Counter()
    for f in sorted(glob.glob(os.path.join(d, 'reaction_*.tsv'))):
        for r in csv.DictReader(open(f), delimiter='\t'):
            if r['is_obsolete'] != '0' or r['ec_numbers'] in ('', 'null'): continue
            cs = set(re.findall(r'cpd\d+', r['compound_ids'])) - CURRENCY
            rxncpd[r['id']] = cs
            for c in cs: deg[c] += 1
            for e in r['ec_numbers'].split('|'): ec2rxn[e.strip()].add(r['id'])
    name2c = collections.defaultdict(set)
    for line in open(os.path.join(d, 'Aliases', 'Unique_ModelSEED_Compound_Names.txt')).readlines()[1:]:
        c, n, _ = line.rstrip('\n').split('\t')
        k = norm(n); name2c[k].add(c); name2c['~' + strip_stereo(k)].add(c)
    return ec2rxn, rxncpd, deg, name2c

def load_library(path):
    from matio import load_from_mat
    g = load_from_mat(path)
    return (np.asarray(g['lib_combined'], float), np.asarray(g['ppm_lib']).ravel(),
            [str(x) for x in np.asarray(g['combined_names']).ravel()])

def map_library(names, name2c, deg):
    out = []
    for n in names:
        k = norm(n); cands = name2c.get(k) or name2c.get('~' + strip_stereo(k)) or set()
        out.append(max(cands, key=lambda x: (deg[x], x)) if cands else '')
    return out

def gene_compounds(emapper, ec2rxn, rxncpd):
    gc = {}
    for l in open(emapper):
        if l.startswith('#'): continue
        x = l.rstrip('\n').split('\t')
        ecs = [e.replace('ec:', '') for e in x[10].split(',') if e != '-' and '-' not in e.replace('ec:', '')]
        cs = set()
        for e in ecs:
            for rx in ec2rxn.get(e, ()): cs |= rxncpd[rx]
        if cs: gc[x[0]] = cs
    return gc

def compound_weights(gc, tpm, cids, mode='expression', min_tpm=1.0):
    """tpm: {gene: value} for one tissue. Returns weight per compound id in cids."""
    vals = collections.defaultdict(list)
    for g, cs in gc.items():
        v = tpm.get(g)
        if v is None or v < min_tpm: continue
        for c in cs: vals[c].append(np.log2(v + 1))
    w = np.array([(1.0 if vals[c] else 0.0) if mode == 'presence' else (np.mean(vals[c]) if vals[c] else 0.0) for c in cids])
    return w

def build(args_or_dict):
    a = args_or_dict
    ec2rxn, rxncpd, deg, name2c = load_modelseed(a['modelseed'])
    L, ppm, names = load_library(a['library'])
    lib_c = map_library(names, name2c, deg)
    gc = gene_compounds(a['emapper'], ec2rxn, rxncpd)
    # collapse library to one reference per compound (first spectrum; unit area)
    ref = {}
    for i, c in enumerate(lib_c):
        if c and deg[c] > 0 and c not in ref: ref[c] = i
    cids = sorted(ref)
    R = np.clip(L[[ref[c] for c in cids]], 0, None); R = R / R.sum(1, keepdims=True)
    expr = list(csv.DictReader(open(a['expression'])))
    out = dict(cids=cids, names=[names[ref[c]] for c in cids], R=R, ppm=ppm, gc=gc, W={}, P={})
    for t, col in a['tissues'].items():
        tpm = {r[a['gene_col']]: float(r[col]) for r in expr}
        w = compound_weights(gc, tpm, cids, a.get('weights', 'expression'), a.get('min_tpm', 1.0))
        out['W'][t] = w; out['P'][t] = w @ R
    return out

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--expression', required=True); p.add_argument('--gene-col', default='target_id')
    p.add_argument('--tissue', action='append', required=True, help='name=column (TPM column for that tissue)')
    p.add_argument('--emapper', required=True); p.add_argument('--modelseed', required=True); p.add_argument('--library', required=True)
    p.add_argument('--weights', choices=['presence', 'expression'], default='expression'); p.add_argument('--min-tpm', type=float, default=1.0)
    p.add_argument('--out', required=True)
    a = p.parse_args()
    cfg = dict(expression=a.expression, gene_col=a.gene_col, tissues=dict(t.split('=', 1) for t in a.tissue), emapper=a.emapper,
               modelseed=a.modelseed, library=a.library, weights=a.weights, min_tpm=a.min_tpm)
    o = build(cfg); os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, 'predicted_compounds.csv'), 'w', newline='') as f:
        w = csv.writer(f); ts = list(o['W'])
        w.writerow(['modelseed_id', 'library_name'] + [f'weight_{t}' for t in ts])
        for i, c in enumerate(o['cids']): w.writerow([c, o['names'][i]] + [round(o['W'][t][i], 4) for t in ts])
    np.savez(os.path.join(a.out, 'predicted_spectra.npz'), ppm=o['ppm'], **{t: o['P'][t] for t in o['P']})
    print(f"{len(o['cids'])} library compounds with metabolic reactions; " +
          ', '.join(f"{t}: {int((o['W'][t] > 0).sum())} predicted present" for t in o['W']))

if __name__ == '__main__':
    main()
