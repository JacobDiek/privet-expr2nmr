"""EXPLORATORY 2: gene presence/expression as a filter (no tissue direction).
Do GISSMO compounds that are linked to privet enzymes expressed in a tissue explain that tissue's basis sets
better than equally many other metabolic compounds (in any ModelSEED EC reaction, but no expressed privet enzyme)?
Statistic: mean over basis sets of the best score within the set. Null: random equal-size sets from metabolic compounds."""
import os, sys, csv, collections, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from network import load
from paths import FC, GISSMO_MAP, scores_file
rng = np.random.default_rng(6550)
gm = list(csv.DictReader(open(GISSMO_MAP)))
S = {t: np.load(scores_file(t)) for t in ['root', 'shoot']}
# per-compound score over all metabolic compounds (n_ec_reactions>0)
idx = collections.defaultdict(list)
for r in gm:
    if int(r['n_ec_reactions']) > 0: idx[r['modelseed_id']].append(int(r['gissmo_index']))
met = sorted(idx); mi = {c: i for i, c in enumerate(met)}
C = {t: np.stack([S[t][:, idx[c]].max(1) for c in met], 1) for t in S}
d = load(min_tpm=0)
fc = {r['target_id']: r for r in csv.DictReader(open(FC))}
tpm_col = {'root': 'mean_tpm_root', 'shoot': 'mean_tpm_leaf'}
print(f'metabolic GISSMO compounds: {len(met)}')
for thr_tpm in [1, 5]:
    for t in ['root', 'shoot']:
        expressed = np.array([float(fc[g][tpm_col[t]]) >= thr_tpm for g in d['genes']])
        inset = np.zeros(len(met), bool)
        for j in np.where(d['A'][expressed].any(0))[0]:
            c = d['cids'][j]
            if c in mi: inset[mi[c]] = True
        k = inset.sum(); X = C[t]
        obs = X[:, inset].max(1).mean()
        null = np.array([X[:, rng.choice(len(met), k, replace=False)].max(1).mean() for _ in range(10000)])
        p = (1 + (null >= obs).sum()) / 10001
        top_in = inset[X.argmax(1)].sum()
        print(f'TPM>={thr_tpm} {t:5s}: compounds with expressed enzymes k={k}/{len(met)}; mean best score {obs:.3f} vs null {null.mean():.3f} '
              f'(p={p:.4f}); basis sets whose top metabolic hit has an expressed privet enzyme: {top_in}/{len(X)} (expected {len(X)*k/len(met):.1f})')
