"""EXPLORATORY 3: pathway-level version. For each MetaCyc pathway (ModelSEED reaction annotations) with >=5 significant
privet enzyme genes and >=2 GISSMO compounds with NMR evidence (best score >= 0.5): gene bias = mean root-vs-leaf log2FC
of its significant enzyme genes; NMR bias = mean (best root score - best shoot score) over its compounds.
Spearman across pathways; null = shuffle log2FC among significant enzyme genes (10,000x)."""
import os, sys, csv, glob, re, collections, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from network import load, B
from paths import P
from scipy.stats import rankdata
d = load(); rng = np.random.default_rng(6550)
rxnpw = collections.defaultdict(set); pwname = {}; rxncpd = {}
for f in sorted(glob.glob(B + 'reaction_*.tsv')):
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['is_obsolete'] != '0' or r['pathways'] in ('', 'null'): continue
        for part in r['pathways'].split('|'):
            if not part.startswith('MetaCyc:'): continue
            for m in re.finditer(r'([A-Za-z0-9\-\+_]+) \(([^)]*(?:\([^)]*\)[^)]*)*)\)', part[8:]):
                if 'PWY' in m.group(1) or m.group(1).isupper(): rxnpw[r['id']].add(m.group(1)); pwname[m.group(1)] = m.group(2)
        rxncpd[r['id']] = set(re.findall(r'cpd\d+', r['compound_ids']))
ci = {c: j for j, c in enumerate(d['cids'])}
Dr, Ds = d['C']['root'].max(0), d['C']['shoot'].max(0); D = Dr - Ds; ev = np.maximum(Dr, Ds) >= 0.5
import argparse
ap = argparse.ArgumentParser()
ap.add_argument('--hubs', default='', help='comma-separated ModelSEED ids to drop as hub compounds')
ap.add_argument('--dedup-by-compounds', action='store_true')
ap.add_argument('--csv', help='write the per-pathway table here')
args = ap.parse_args()
HUB = set(args.hubs.split(',')) if args.hubs else set()
for c in HUB:
    if c in ci: ev[ci[c]] = False
DEDUP_CPD = args.dedup_by_compounds
sigidx = np.where(d['sig'])[0]
pw_genes = collections.defaultdict(set); pw_cpds = collections.defaultdict(set)
for gi in range(len(d['genes'])):
    for rx in sorted(d['grxn'][gi]):
        for p in sorted(rxnpw.get(rx, ())):
            if d['sig'][gi]: pw_genes[p].add(gi)
            for c in rxncpd.get(rx, ()):
                if c in ci and ev[ci[c]]: pw_cpds[p].add(ci[c])
pws = [p for p in sorted(pw_genes) if len(pw_genes[p]) >= 5 and len(pw_cpds[p]) >= 2]
# drop pathways with identical gene+compound sets (superpathway duplicates)
seen = {}; 
for p in pws: seen.setdefault(frozenset(pw_cpds[p]) if DEDUP_CPD else (frozenset(pw_genes[p]), frozenset(pw_cpds[p])), p)
pws = sorted(seen.values())
gidx = [np.array(sorted(pw_genes[p])) for p in pws]
nmr = np.array([D[list(pw_cpds[p])].mean() for p in pws])
def gb(v): return np.array([v[g].mean() for g in gidx])
G = gb(d['lfc'])
# Null: shuffle log2FC among significant genes, 10,000 times (same permutations as a loop would draw).
# Pathway means for all permutations come from one matrix product; Spearman = Pearson r of ranks.
gmat = np.zeros((len(d['lfc']), len(pws)))
for k, g in enumerate(gidx): gmat[g, k] = 1.0 / len(g)
V = np.tile(d['lfc'], (10001, 1))
for i in range(1, 10001): V[i, sigidx] = rng.permutation(V[i, sigidx])
rG = rankdata(V @ gmat, axis=1); rG -= rG.mean(1, keepdims=True)
rN = rankdata(nmr); rN -= rN.mean()
allr = (rG @ rN) / (np.linalg.norm(rG, axis=1) * np.linalg.norm(rN))
rho, null = allr[0], allr[1:]                # row 0 is the observed data, scored the same way
p = (1 + (null >= rho).sum()) / 10001
p2 = (1 + (np.abs(null) >= abs(rho)).sum()) / 10001
print(f'two-sided p={p2:.4f}; HUB={sorted(HUB)} dedup_by_compounds={DEDUP_CPD}')
print(f'pathways tested: {len(pws)}; rho={rho:+.3f}; null mean {null.mean():+.3f}; one-sided p={p:.4f}')
order = np.argsort(G)
if args.csv:
    with open(args.csv, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['pathway', 'name', 'n_sig_genes', 'gene_root_vs_leaf_log2fc', 'n_nmr_compounds', 'nmr_root_minus_shoot', 'compounds'])
        for i in order:
            q = pws[i]; w.writerow([q, pwname.get(q, ''), len(gidx[i]), round(G[i], 3), len(pw_cpds[q]), round(nmr[i], 3),
                                    '; '.join(d['name'][d['cids'][j]] for j in pw_cpds[q])])
