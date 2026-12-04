#!/usr/bin/env python3
"""
evaluate.py: does the spectrum predicted from gene expression look like the real NMR?

expr2nmr.py turns leaf and root gene expression into a predicted 1H NMR spectrum for each
tissue. This script compares those predictions with real NMR spectra from the Module 7
profiling data (root and shoot extracts from 19 plants) and runs three tests.

  T1  Does the predicted root spectrum resemble the real root spectrum (and shoot with shoot)
      more than a spectrum built from randomly chosen compounds would?
  T2  For each real sample, is it more similar to the predicted root spectrum or to the
      predicted shoot spectrum? If the predictions carry tissue information, roots should look
      like predicted-root and shoots like predicted-shoot.
  T3  Does the predicted difference (root minus shoot) line up with the real difference?

How to run:
    python3 expr2nmr/evaluate.py --weights expression --modelseed <path to ModelSEEDDatabase>/Biochemistry
ModelSEED is a public database: git clone https://github.com/ModelSEED/ModelSEEDDatabase
Output: printed results, plus results/eval_<weights>.npz (scripts/make_figure.py reads the expression run for Figure 1).
"""
import os, sys, re, csv, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))          # .../omics-term-project/expr2nmr
sys.path.insert(0, HERE)                                   # so "import expr2nmr" finds the file next to this one
import expr2nmr as E                      # the pipeline itself (gene -> compound -> spectrum)
from matio import load_from_mat           # reads MATLAB .mat files

# --------------------------------------------------------------------------------------
# SETTINGS: input files and options
# --------------------------------------------------------------------------------------
ap = argparse.ArgumentParser()
ap.add_argument('--project', default=os.path.dirname(HERE), help='project folder (default: the folder above expr2nmr/)')
ap.add_argument('--modelseed', default=os.path.join(os.path.dirname(HERE), 'ModelSEEDDatabase', 'Biochemistry'))
ap.add_argument('--weights', choices=['expression', 'presence'], default='expression')
args = ap.parse_args()
D = os.path.join(args.project, '')                         # project folder, with trailing slash
WEIGHTS = args.weights
cfg = dict(
    expression=D + 'results/leaf_root_log2fc.csv',          # per-transcript mean TPM in leaf and root
    gene_col='target_id',
    tissues={'shoot': 'mean_tpm_leaf', 'root': 'mean_tpm_root'},
    emapper=D + 'data/annotation/query.emapper.annotations', # gene -> EC numbers
    modelseed=args.modelseed,                                  # EC -> reactions -> compounds
    library=D + 'data/nmr/Gissmo_1100.mat',                   # reference spectra
    weights=WEIGHTS, min_tpm=1.0)
PROFILING = D + 'data/nmrbox_course/mod7_analytical/Privet_profiling/data_privet_profiling.mat'
N_RANDOM_SETS = 5000       # T1: number of random compound sets
N_GENE_SWAPS = 1000        # T2/T3: number of permutations
rng = np.random.default_rng(6550)   # fixed seed, so the numbers are reproducible

# --------------------------------------------------------------------------------------
# STEP 1. Run the pipeline: predicted compounds and their reference spectra
# --------------------------------------------------------------------------------------
pipe = E.build(cfg)
# pipe['cids']  = list of compounds (ModelSEED ids) that have a reference spectrum
# pipe['R']     = their reference spectra (one row per compound, each scaled to area 1)
# pipe['ppm']   = chemical-shift axis of the reference spectra

# --------------------------------------------------------------------------------------
# STEP 2. Put predicted and observed spectra on the same ppm grid
# The reference library and the profiling data use different ppm axes, so both are summed
# into the same 0.01 ppm bins from 0.5 to 9.5 ppm. Water (4.70-4.90) and methanol
# (3.30-3.40) bins are set to zero, as in the course script privet_profiling_class.m.
# --------------------------------------------------------------------------------------
edges = np.arange(0.5, 9.5001, 0.01)
centers = (edges[:-1] + edges[1:]) / 2
solvent = ((centers > 4.70) & (centers < 4.90)) | ((centers > 3.30) & (centers < 3.40))

def to_grid(spectra, ppm):
    """Sum each spectrum (row) into the shared ppm bins."""
    order = np.argsort(ppm)
    ppm, spectra = ppm[order], np.atleast_2d(spectra)[:, order]
    which_bin = np.digitize(ppm, edges)
    n = len(edges) + 1
    binned = np.stack([np.bincount(which_bin, weights=s, minlength=n)[1:-1] for s in spectra])
    binned[:, solvent] = 0
    return binned

ref_grid = to_grid(pipe['R'], pipe['ppm'])           # reference spectrum of each compound, binned

# --------------------------------------------------------------------------------------
# STEP 3. Load the observed profiling spectra (keep only Root## and Shoot## samples)
# and normalize them with PQN (probabilistic quotient normalization), so that differences
# in overall extract concentration between samples do not matter.
# --------------------------------------------------------------------------------------
prof = load_from_mat(PROFILING)
X = np.clip(np.asarray(prof['X']), 0, None)
ppm_obs = np.asarray(prof['ppm']).ravel()
names = [str(np.asarray(v).ravel()[0]) for v in prof['metadata']['Sample_Name']]
obs = to_grid(X, ppm_obs)
keep = [i for i, n in enumerate(names) if re.match(r'(Root|Shoot)\d+', n)]   # drop blanks, pooled
obs, names = obs[keep], [names[i] for i in keep]

obs = obs / obs.sum(1, keepdims=True)                 # 1) total-area normalization
reference = np.median(obs, 0)                         # 2) median spectrum = PQN reference
big = reference > np.median(reference)                #    use only the stronger bins
quotient = np.array([np.median(s[big] / reference[big]) for s in obs])
obs = obs / quotient[:, None]                         # 3) divide by each sample's median quotient

is_root = np.array([n.startswith('Root') for n in names])
obs_mean = {'root': obs[is_root].mean(0), 'shoot': obs[~is_root].mean(0)}

def cosine(a, b):
    """Cosine similarity between two spectra: 1 = same shape, 0 = nothing in common."""
    return a @ b / np.linalg.norm(a) / np.linalg.norm(b)

# --------------------------------------------------------------------------------------
# STEP 4. Make the predicted spectra
# For each tissue, every compound gets a weight from the expression of its enzymes
# (see expr2nmr.compound_weights). Predicted spectrum = sum over compounds of weight x reference.
# --------------------------------------------------------------------------------------
rows = list(csv.DictReader(open(cfg['expression'])))
genes = [r['target_id'] for r in rows]
tpm_leaf = np.array([float(r['mean_tpm_leaf']) for r in rows])
tpm_root = np.array([float(r['mean_tpm_root']) for r in rows])

# Gene x compound links as a matrix: each permutation then costs two matrix products, not a
# Python loop over every gene. The assert below checks the weights against E.compound_weights.
row_of = {g: i for i, g in enumerate(genes)}              # later rows win, as in dict(zip(genes, v))
cid_col = {c: j for j, c in enumerate(pipe['cids'])}
link_genes = [g for g in pipe['gc'] if g in row_of]
link_rows = np.array([row_of[g] for g in link_genes], dtype=int)
links = np.zeros((len(link_genes), len(pipe['cids'])))
for i, g in enumerate(link_genes):
    for c in pipe['gc'][g]:
        if c in cid_col: links[i, cid_col[c]] = 1.0

def weights_fast(tpm):
    v = tpm[link_rows]
    on = (v >= cfg['min_tpm']).astype(float)          # enzyme counts as expressed
    n = on @ links                                     # expressed enzymes per compound
    if cfg['weights'] == 'presence':
        return (n > 0).astype(float)
    total = (np.log2(v + 1) * on) @ links
    return np.divide(total, n, out=np.zeros_like(total), where=n > 0)

def predict(leaf_tpm, root_tpm):
    """Return predicted spectra {'shoot', 'root'} and compound weights for given TPM values."""
    weights = {t: weights_fast(v) for t, v in [('shoot', leaf_tpm), ('root', root_tpm)]}
    return {t: weights[t] @ ref_grid for t in weights}, weights

slow = E.compound_weights(pipe['gc'], dict(zip(genes, tpm_root)), pipe['cids'], cfg['weights'], cfg['min_tpm'])
assert np.allclose(weights_fast(tpm_root), slow, rtol=1e-12, atol=0), 'fast weights differ from expr2nmr.compound_weights'

pred, weights = predict(tpm_leaf, tpm_root)
print(f"weights={cfg['weights']}; library compounds with reactions={len(pipe['cids'])}")

# --------------------------------------------------------------------------------------
# TEST T1. Predicted vs. observed tissue spectrum, compared with random compounds
# Null: keep the same weights but put them on randomly chosen compounds. If the genes
# picked the right compounds, the real prediction should beat most random ones.
# --------------------------------------------------------------------------------------
for t in ['root', 'shoot']:
    score = cosine(pred[t], obs_mean[t])
    w = weights[t]
    k = (w > 0).sum()               # number of compounds the genes predict as present
    w_nonzero = w[w > 0]
    null = np.array([cosine(w_nonzero @ ref_grid[rng.choice(len(w), k, replace=False)], obs_mean[t])
                     for _ in range(N_RANDOM_SETS)])
    p = (1 + (null >= score).sum()) / (N_RANDOM_SETS + 1)
    print(f'T1 {t}: cosine(predicted, observed mean) = {score:.3f}; random-compound null {null.mean():.3f} '
          f'(95th pct {np.percentile(null, 95):.3f}); p={p:.4f}')
    print(f'   uniform weights over all library compounds: {cosine(np.ones(len(w)) @ ref_grid, obs_mean[t]):.3f}')

# --------------------------------------------------------------------------------------
# TESTS T2 and T3, which share one null model
# T2: a sample is called "root" if it correlates better with predicted-root than with
#     predicted-shoot. Accuracy = fraction of the 38 samples called correctly.
# T3: Pearson r between predicted (root - shoot) and observed (root - shoot).
# Null ("gene swap"): for a random half of the genes, swap the leaf and root TPMs, then predict
# again. This scrambles which tissue each gene points to but keeps every gene's expression
# level, so it tests whether the direction of expression (leaf vs root) carries information.
# --------------------------------------------------------------------------------------
obs_z = obs - obs.mean(1, keepdims=True)
obs_z /= np.linalg.norm(obs_z, axis=1, keepdims=True)    # each sample centred and scaled, for Pearson r

def pearson_each(v):
    """Pearson r between every observed sample and spectrum v."""
    v = v - v.mean()
    return obs_z @ (v / np.linalg.norm(v))

def t2_t3(p):
    diff = pearson_each(p['root']) - pearson_each(p['shoot'])
    accuracy = ((diff > 0) == is_root).mean()
    r = np.corrcoef(p['root'] - p['shoot'], obs_mean['root'] - obs_mean['shoot'])[0, 1]
    return accuracy, r

acc, r = t2_t3(pred)
null_acc, null_r = [], []
for _ in range(N_GENE_SWAPS):
    swap = rng.random(len(tpm_leaf)) < 0.5
    a_, r_ = t2_t3(predict(np.where(swap, tpm_root, tpm_leaf), np.where(swap, tpm_leaf, tpm_root))[0])
    null_acc.append(a_); null_r.append(r_)
na, nr = np.array(null_acc), np.array(null_r)
n1 = N_GENE_SWAPS + 1
print(f'T2 sample classification accuracy = {acc:.3f} (n={len(obs)}); gene-swap null mean {na.mean():.3f} '
      f'(2.5-97.5%: {np.percentile(na, 2.5):.3f}-{np.percentile(na, 97.5):.3f}); '
      f'one-sided p={(1 + (na >= acc).sum()) / n1:.4f}; p(acc<=obs)={(1 + (na <= acc).sum()) / n1:.4f}')
print(f'T3 difference-spectrum r = {r:+.3f}; gene-swap null mean {nr.mean():+.3f}; '
      f'one-sided p={(1 + (nr >= r).sum()) / n1:.4f}; two-sided p={(1 + (np.abs(nr) >= abs(r)).sum()) / n1:.4f}')

# Save what Figure 1 needs
np.savez(D + 'results/eval_' + cfg['weights'] + '.npz', na=na, nr=nr, acc=acc, r=r,
         edges=edges, Pr=pred['root'], Ps=pred['shoot'], Or=obs_mean['root'], Os=obs_mean['shoot'],
         Og=obs, isroot=is_root)
