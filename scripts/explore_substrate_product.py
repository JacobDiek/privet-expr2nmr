"""EXPLORATORY 6: source-sink model for well-quantified metabolites.
For each compound, split linked significant enzyme genes into producers (compound is a product of an irreversible
reaction) and consumers (compound is a substrate of an irreversible reaction). Predicted root-vs-shoot direction =
mean root-vs-leaf log2FC of producers minus that of consumers. Compared with paired profiling NMR log2(root/shoot)."""
import os, sys, csv, glob, re, collections, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from network import load, B, CURRENCY
from scipy.stats import spearmanr
d = load()
role = collections.defaultdict(dict)   # rxn -> {cpd: +1 product / -1 substrate}
for f in sorted(glob.glob(B + 'reaction_*.tsv')):
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['is_obsolete'] != '0' or r['reversibility'] not in ('>', '<'): continue
        sgn = 1 if r['reversibility'] == '>' else -1
        for part in r['stoichiometry'].split(';'):
            m = re.match(r'(-?[\d.]+):(cpd\d+):', part)
            if m: role[r['id']][m.group(2)] = sgn * (1 if float(m.group(1)) > 0 else -1)
NMR = {'cpd00027': ('glucose', -2.01), 'cpd00076': ('sucrose', -0.48), 'cpd00035': ('L-alanine', 0.27),
       'cpd00137': ('citrate', 1.65), 'cpd00130': ('malate', 1.49), 'cpd00121': ('myo-inositol', 0.47),
       'cpd03597': ('tyrosol', -0.81)}
print('compound        n_prod n_cons prod_lfc cons_lfc predicted(prod-cons) all_linked  NMR_log2R/S')
pred, allg, obs = [], [], []
for c, (nm, m) in NMR.items():
    prod, cons, linked = [], [], []
    for gi in np.where(d['sig'])[0]:
        rs = [role[rx].get(c) for rx in d['grxn'][gi] if c in role.get(rx, {})]
        if c in d['cids'] and d['A'][gi, d['cids'].index(c)]: linked.append(d['lfc'][gi])
        if 1 in rs: prod.append(d['lfc'][gi])
        if -1 in rs: cons.append(d['lfc'][gi])
    p = np.mean(prod) if prod else 0.0; q = np.mean(cons) if cons else 0.0
    pred.append(p - q); obs.append(m); allg.append(np.mean(linked) if linked else 0.0)
    print(f'{nm:15s} {len(prod):6d} {len(cons):6d} {p:+8.2f} {q:+8.2f} {p-q:+10.2f} {allg[-1]:+10.2f} {m:+10.2f}')
print('sign agreement, source-sink model:', sum(np.sign(a) == np.sign(b) for a, b in zip(pred, obs)), '/', len(obs),
      '; spearman', round(spearmanr(pred, obs)[0], 2))
print('sign agreement, all linked genes:', sum(np.sign(a) == np.sign(b) for a, b in zip(allg, obs)), '/', len(obs),
      '; spearman', round(spearmanr(allg, obs)[0], 2))
