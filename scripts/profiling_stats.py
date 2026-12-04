"""Paired root vs shoot test for each basis set using NNLS abundances for the 19 plants with both a root and a shoot profile.
Writes results/profiling_basis_set_tissue_test.csv (Wilcoxon signed-rank p and BH q per basis set)."""
import os, sys, numpy as np, re, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import INTERMEDIATE, P
from scipy.stats import wilcoxon
f = np.load(os.path.join(INTERMEDIATE, 'profiling_fit.npz'), allow_pickle=True)
coef, lab, y, names = f['coef'], list(f['lab']), f['y'], list(f['names'])
plant = {}
for i, n in enumerate(names):
    m = re.match(r'(Root|Shoot)(\d+)', n)
    if m: plant.setdefault(m.group(2), {})[m.group(1)] = i
pairs = [(v['Root'], v['Shoot']) for v in plant.values() if len(v) == 2]
R = coef[[a for a, b in pairs]]; S = coef[[b for a, b in pairs]]
eps = np.percentile(coef[coef > 0], 5)
lfc = np.log2((R + eps) / (S + eps))
rows = []
for j, l in enumerate(lab):
    p = wilcoxon(R[:, j], S[:, j]).pvalue if np.any(R[:, j] != S[:, j]) else 1.0
    rows.append([l, R[:, j].mean(), S[:, j].mean(), np.median(lfc[:, j]), p, (R[:, j] > 0).mean(), (S[:, j] > 0).mean()])
ps = np.array([r[4] for r in rows]); o = np.argsort(ps); q = np.empty_like(ps)
q[o] = np.minimum.accumulate((ps[o] * len(ps) / np.arange(1, len(ps) + 1))[::-1])[::-1]
with open(P('results', 'profiling_basis_set_tissue_test.csv'), 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['basis_set', 'mean_root', 'mean_shoot', 'median_log2_root_over_shoot', 'wilcoxon_p', 'bh_q', 'frac_root_detected', 'frac_shoot_detected'])
    for r, qq in zip(rows, q): w.writerow([r[0]] + [round(x, 5) for x in r[1:4]] + [f'{r[4]:.3g}', f'{qq:.3g}'] + [round(r[5], 2), round(r[6], 2)])
print('pairs', len(pairs), '; basis sets q<0.05:', (q < 0.05).sum(), 'of', len(q),
      '; root-higher', sum(1 for r, qq in zip(rows, q) if qq < 0.05 and r[3] > 0), 'shoot-higher', sum(1 for r, qq in zip(rows, q) if qq < 0.05 and r[3] < 0))
