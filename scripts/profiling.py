"""Quantify fraction-library basis sets in the replicate profiling spectra (Module 7: root and shoot extracts from 19 plants).
Steps: remove ends/water/methanol (as in privet_profiling_class.m), bin to 0.005 ppm, PQN-normalize root+shoot+pooled,
then fit each sample as a non-negative combination of all basis sets (root + shoot, shared pairs merged)."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from matio import load_from_mat
from scipy.optimize import nnls
from paths import PROFILING, MFL, INTERMEDIATE
pr = load_from_mat(PROFILING)
X = np.asarray(pr['X']); ppm = np.asarray(pr['ppm']).ravel(); md = pr['metadata']
y = md['Yvec'].values.astype(int); names = [str(np.asarray(v).ravel()[0]) for v in md['Sample_Name']]
def clean(ppm_):
    return (ppm_ > -0.2) & (ppm_ < 10.1) & ~((ppm_ > 4.78206) & (ppm_ < 4.84862)) & ~((ppm_ > 3.32173) & (ppm_ < 3.38205))
edges = np.arange(0.2, 10.0, 0.005)
def binit(M, ppm_):
    keep = clean(ppm_); o = np.argsort(ppm_[keep]); p = ppm_[keep][o]; Mk = M[:, keep][:, o]
    idx = np.digitize(p, edges)
    out = np.zeros((M.shape[0], len(edges) + 1))
    for j in range(M.shape[0]): out[j] = np.bincount(idx, weights=Mk[j], minlength=len(edges) + 1)
    return out[:, 1:-1]
Xb = binit(np.clip(X, 0, None), ppm)
sel = np.isin(y, [1, 2, 3])
ref = np.median(Xb[sel], 0)
def pqn(M):
    M = M / M.sum(1, keepdims=True) * 100
    r = np.median(M[sel], 0)  # reference after total norm
    q = np.nanmedian(np.where(r > np.percentile(r, 50), M / np.where(r == 0, np.nan, r), np.nan), 1)
    return M / q[:, None]
Xb = Xb[sel]; y = y[sel]; names = [n for n, k in zip(names, sel) if k]; sel = np.ones(len(y), bool)
Xn = pqn(Xb)
print('PQN finite', np.isfinite(Xn).all())
# basis sets
mf = load_from_mat(MFL)
bs, lab = [], []
for t in ['root', 'shoot']:
    s = mf[t + '_SVD_output'][0, 0]; ix = np.asarray(s['rank_idx']).ravel().astype(int) - 1; k = int(np.asarray(s['optimal_k']).ravel()[0])
    B = np.clip(np.asarray(s['consensus_spectra'])[ix][:k], 0, None)
    Bb = binit(B, np.asarray(mf['ppm_' + t]).ravel())
    bs.append(Bb); lab += [f'{t[0].upper()}{i+1}' for i in range(k)]
Bm = np.vstack(bs); Bm = Bm / np.linalg.norm(Bm, axis=1, keepdims=True)
shared = [(1,3),(3,1),(4,7),(5,2),(7,8),(9,9),(12,20),(13,28),(17,14),(22,5),(37,12),(41,15)]
drop = [lab.index(f'S{s}') for r, s in shared]
keepb = [i for i in range(len(lab)) if i not in drop]
Bm = Bm[keepb]; lab = [lab[i] for i in keepb]
for r, s in shared: lab[lab.index(f'R{r}')] = f'R{r}/S{s}'
coef = np.zeros((len(Xn), len(lab))); r2 = np.zeros(len(Xn))
for j in range(len(Xn)):
    c, res = nnls(Bm.T, Xn[j]); coef[j] = c; r2[j] = 1 - res**2 / (Xn[j]**2).sum()
np.savez(os.path.join(INTERMEDIATE, 'profiling_fit.npz'), coef=coef, r2=r2, lab=lab, y=y, names=names, Xn=Xn, edges=edges, Bm=Bm)
print('samples', len(Xn), 'basis sets', len(lab))
for g, n in [(1, 'shoot'), (2, 'root'), (3, 'pooled')]:
    print(n, 'reconstruction R2 (1 - SSres/SStot about 0) median', np.median(r2[y == g]).round(3), 'min', r2[y == g].min().round(3))
