"""Do gene-predicted compounds explain unannotated NMR basis sets better than random compounds?"""
import os, sys, csv, numpy as np, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import GISSMO_MAP, P, scores_file
rng = np.random.default_rng(6550)
ALPHA = 0.05; ANNOT = 0.70; NPERM = 10000

gm = list(csv.DictReader(open(GISSMO_MAP)))
sup = {r['modelseed_id']: r for r in csv.DictReader(open(P('results', 'compound_gene_support.csv')))}
S = {t: np.load(scores_file(t)) for t in ['root', 'shoot']}

# collapse GISSMO spectra to compounds (ModelSEED id): score = best over that compound's spectra
cids = sorted({r['modelseed_id'] for r in gm if r['modelseed_id'] in sup})
idx = collections.defaultdict(list)
for r in gm:
    if r['modelseed_id'] in sup: idx[r['modelseed_id']].append(int(r['gissmo_index']))
name = {c: gm[idx[c][0]]['gissmo_name'] for c in cids}
C = {t: np.stack([S[t][:, idx[c]].max(1) for c in cids], 1) for t in S}   # basis x compound
pr = np.array([float(sup[c]['p_root_bias']) for c in cids]); pl = np.array([float(sup[c]['p_leaf_bias']) for c in cids])
pred = {'root': pr < ALPHA, 'shoot': pl < ALPHA}
print(f'network GISSMO compounds: {len(cids)}; root-predicted {pred["root"].sum()}, leaf-predicted {pred["shoot"].sum()}')

best_all = {t: S[t].max(1) for t in S}
res = {}
for t in ['root', 'shoot']:
    U = best_all[t] < ANNOT
    X = C[t][U]
    for setname in ['root', 'shoot']:
        m = pred[setname]; k = m.sum()
        obs = X[:, m].max(1).mean()
        null = np.array([X[:, rng.choice(len(cids), k, replace=False)].max(1).mean() for _ in range(NPERM)])
        p = (1 + (null >= obs).sum()) / (NPERM + 1)
        res[(t, setname)] = (U.sum(), k, obs, null.mean(), p)
        print(f'{t} basis sets (unannotated n={U.sum()}) vs {setname}-predicted set (k={k}): '
              f'mean best score {obs:.3f}, null {null.mean():.3f}, perm p={p:.4f}')

# confident annotations: is the matched compound predicted for that tissue?
print('\nConfident matches (score>=0.70) and gene support:')
for t in ['root', 'shoot']:
    for i in np.where(best_all[t] >= ANNOT)[0]:
        j = C[t][i].argmax(); c = cids[j]; s = sup[c]
        print(t, i + 1, name[c], round(C[t][i, j], 2), 'leaf_up', s['n_leaf_up'], 'root_up', s['n_root_up'],
              'p_root', f"{float(s['p_root_bias']):.3g}", 'p_leaf', f"{float(s['p_leaf_bias']):.3g}")

# candidate identities: best predicted compound for each unannotated basis set
with open(P('results', 'candidate_identities.csv'), 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['tissue', 'basis_set', 'best_any_compound_score', 'predicted_compound', 'score', 'n_leaf_up', 'n_root_up', 'p_tissue_bias'])
    for t in ['root', 'shoot']:
        m = pred[t]; ii = np.where(m)[0]
        for i in np.where(best_all[t] < ANNOT)[0]:
            j = ii[C[t][i, ii].argmax()]; c = cids[j]
            w.writerow([t, i + 1, round(best_all[t][i], 3), name[c], round(C[t][i, j], 3), sup[c]['n_leaf_up'], sup[c]['n_root_up'],
                        sup[c]['p_root_bias' if t == 'root' else 'p_leaf_bias']])
