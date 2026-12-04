"""EXPLORATORY 1: does the gene-predicted tissue direction of a compound agree with the NMR tissue evidence?
G_c = mean root-vs-leaf log2FC of significant enzyme genes linked to compound c.
D_c = best cosine to any root basis set - best cosine to any shoot basis set.
Statistic: Spearman rho(G, D) over compounds with NMR evidence (best score >= thr in either tissue).
Null: shuffle log2FC values among enzyme genes (keeps the gene-compound network fixed), 10,000 times."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from network import load
from scipy.stats import rankdata
d = load()
A, lfc, sig = d['A'], d['lfc'], d['sig']
rng = np.random.default_rng(6550)
Dr, Ds = d['C']['root'].max(0), d['C']['shoot'].max(0)
D = Dr - Ds
_M = {}
def G_of(v, mask):
    key = mask.tobytes()
    if key not in _M:                       # built once per mask, then reused
        M = A[mask].astype(float); _M[key] = (M, M.sum(0))
    M, n = _M[key]
    return (v[mask] @ M) / np.where(n == 0, np.nan, n), n
print(f'enzyme genes in network: {len(lfc)} (significant {sig.sum()}); network GISSMO compounds: {len(D)}')
for thr in [0.4, 0.5, 0.6]:
    for label, mask in [('sig genes', sig), ('all expressed', np.ones_like(sig))]:
        G, n = G_of(lfc, mask)
        ok = (np.maximum(Dr, Ds) >= thr) & (n > 0)
        # Draw all 10,000 permutations first (same order as a loop would), then score them together:
        # Spearman rho = Pearson r of the ranks.
        M, nn = _M[mask.tobytes()]
        perms = np.stack([rng.permutation(lfc[mask]) for _ in range(10000)])
        rG = rankdata((perms @ M[:, ok]) / nn[ok], axis=1); rG -= rG.mean(1, keepdims=True)
        rD = rankdata(D[ok]); rD -= rD.mean()
        null = (rG @ rD) / (np.linalg.norm(rG, axis=1) * np.linalg.norm(rD))
        # Score the observed data with the same arithmetic, so a permutation that gives the same
        # ranking ties with it exactly and counts toward p.
        r0 = rankdata((lfc[mask][None] @ M[:, ok]) / nn[ok], axis=1)[0]; r0 -= r0.mean()
        rho = (r0 @ rD) / (np.linalg.norm(r0) * np.linalg.norm(rD))
        p = (1 + (null >= rho).sum()) / (len(null) + 1)
        print(f'thr={thr} {label:13s} n_compounds={ok.sum():3d} rho={rho:+.3f} null mean={null.mean():+.3f} one-sided p={p:.4f}')
