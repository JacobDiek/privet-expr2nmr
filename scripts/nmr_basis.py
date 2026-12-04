"""Load privet fraction-library basis sets and GISSMO; shift-tolerant cosine matching.
Reimplementation for checking against course MATLAB results."""
import numpy as np
from matio import load_from_mat

def load(mfl, gis):
    d = load_from_mat(mfl); g = load_from_mat(gis)
    out = {}
    for t in ['root', 'shoot']:
        s = d[t + '_SVD_output'][0, 0]
        idx = np.asarray(s['rank_idx']).ravel().astype(int) - 1
        k = int(np.asarray(s['optimal_k']).ravel()[0])
        out[t] = dict(B=np.asarray(s['consensus_spectra'])[idx][:k],
                      ppm=np.asarray(d['ppm_' + t]).ravel(),
                      elu=np.asarray(s['consensus_elutions'])[idx][:k])
    lib = dict(L=np.asarray(g['lib_combined']), ppm=np.asarray(g['ppm_lib']).ravel(),
               names=[str(x) for x in np.asarray(g['combined_names']).ravel()])
    return out, lib

def to_axis(B, ppm_from, ppm_to):
    o = np.argsort(ppm_from)
    return np.vstack([np.interp(ppm_to, ppm_from[o], b[o], left=0, right=0) for b in B])

def unit(X):
    X = np.clip(X, 0, None)
    n = np.linalg.norm(X, axis=1, keepdims=True); n[n == 0] = 1
    return X / n

def shift_cos(Q, L, maxshift=50):
    """max over shifts of cosine(Q_i shifted, L_j). Returns score, best shift."""
    Q = unit(Q); L = unit(L)
    best = np.full((len(Q), len(L)), -np.inf); bs = np.zeros_like(best, dtype=int)
    for s in range(-maxshift, maxshift + 1):
        Qs = np.roll(Q, s, axis=1)
        if s > 0: Qs[:, :s] = 0
        elif s < 0: Qs[:, s:] = 0
        S = Qs @ L.T
        m = S > best; best[m] = S[m]; bs[m] = s
    return best, bs


def library_names(gis):
    """Compound names in the GISSMO .mat file, in library order."""
    g = load_from_mat(gis)
    return [str(x) for x in np.asarray(g['combined_names']).ravel()]
