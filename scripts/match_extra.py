#!/usr/bin/env python3
"""
match_extra.py: add the HMDB / NP-MRD reference spectra in data/nmr/reference_extra/ to the GISSMO
library, rematch the fraction-library basis sets, and rerun the planned (pre-specified) test.

What it does
 1. Loads the root and shoot basis sets and GISSMO (same code as nmr_basis.py, which reproduces the
    course MATLAB results), and the extra spectra (expr2nmr/extra_refs.py). Each extra file is checked:
    it must be 1H, its embedded formula must match the compound, and its peaks must fall in a normal
    1H range; files that fail are listed and left out.
 2. Scores every basis set against every reference with the shift-tolerant cosine (+/-50 points).
 3. Reports, for each new compound, its best root and shoot basis set, whether that beats the basis
    set's previous best GISSMO match, and the tissue difference of that basis set in the 19-plant
    profiling data. Matches to predicted spectra are labelled TENTATIVE.
 4. Reruns the planned test with the new compounds added to the compound pool (those linked to a
    privet enzyme through ModelSEED). Unannotated basis sets are still defined by the original
    GISSMO score (< 0.70), as pre-specified.

Run:
    python3 scripts/match_extra.py
Writes results/extra_reference_matches.csv and results/extra_reference_output.txt
"""
import os, sys, csv, collections
import numpy as np

PROJECT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(PROJECT, 'scripts'))
sys.path.insert(0, os.path.join(PROJECT, 'expr2nmr'))
import nmr_basis as nb
import extra_refs as xr

P = lambda *a: os.path.join(PROJECT, *a)
ANNOT, ALPHA, NPERM, MAXSHIFT, HWHM = 0.70, 0.05, 10000, 50, 0.0016   # HWHM matches GISSMO line width (~0.003 ppm FWHM)
rng = np.random.default_rng(6550)

# compound -> (molecular formula as written in HMDB/NP-MRD files, ModelSEED id or None)
EXTRA = {
    'mannitol': ('C6H14O6', 'cpd00314'), 'quinic_acid': ('C7H12O6', 'cpd00248'),
    'chlorogenic_acid': ('C16H18O9', 'cpd00634'), 'galactinol': ('C12H22O11', 'cpd00910'),
    'raffinose': ('C18H32O16', 'cpd00382'), 'stachyose': ('C24H42O21', 'cpd01133'),
    'hydroxytyrosol': ('C8H10O3', 'cpd32505'), 'salidroside': ('C14H20O7', 'cpd03599'),
    'echinacoside': ('C35H46O20', None), 'nuezhenide': ('C31H42O17', None),
    'oleuropein': ('C25H32O13', None), 'ligustroside': ('C25H32O12', None),
    'acteoside': ('C29H36O15', None), 'verbascoside': ('C29H36O15', None), 'specnuezhenide': ('C31H42O17', None),
}

# ModelSEED gene links known to be annotation artifacts. The only ModelSEED reaction that links privet genes
# to mannitol is "D-Mannitol:NAD+ 2-oxidoreductase", which carries the wrong EC numbers 3.2.1.14 (chitinase) and
# 2.5.1.18 (glutathione transferase). No privet protein has a real mannitol EC (1.1.1.224, 1.1.1.255).
ARTIFACT_LINKS = {'cpd00314': 'mannitol: linked only through chitinase/GST ECs on a mis-annotated reaction'}

out_lines = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out_lines.append(s)

# ---- 1. load ---------------------------------------------------------------------------------
bs, lib = nb.load(P('data/nmr/Privet_mFL_data.mat'), P('data/nmr/Gissmo_1100.mat'))
ax = lib['ppm']
names, X, meta = xr.load_extra(P('data/nmr/reference_extra'), ax, hwhm=HWHM,
                               expected_formula={k: v[0] for k, v in EXTRA.items()})
keep = []
for i, m in enumerate(meta):
    # sanity check: real 1H spectra of these compounds have peaks between 1 and 9 ppm
    sig = ax[X[i] > X[i].max() * 0.05]
    if len(sig) == 0 or sig.max() < 1.0:
        say(f'skipped {m["file"]}: peaks all below 1 ppm (broken prediction)')
        continue
    keep.append(i)
names = [names[i] for i in keep]; X = X[keep]; meta = [meta[i] for i in keep]
say(f'\nUsable extra spectra: {len(meta)}')
for m in meta:
    say(f'  {m["compound"]:17s} {m["source"]:5s} {m["kind"]:4s} {m["solvent"]:5s} {m["mhz"]:>4s} MHz  '
        f'{m["n_peaks"]} peaks  ' + ('experimental' if not m['tentative'] else
              'TENTATIVE (' + ', '.join(x for x in [('predicted' if m['kind'] != 'exp' else ''),
              ('non-aqueous solvent' if m['solvent'].upper() not in xr.AQUEOUS else '')] if x) + ')'))

# ---- 2. score ----------------------------------------------------------------------------------
S_g, S_x = {}, {}
for t in ['root', 'shoot']:
    Q = nb.to_axis(bs[t]['B'], bs[t]['ppm'], ax)
    S_g[t], _ = nb.shift_cos(Q, lib['L'], MAXSHIFT)
    # per-reference shift window: +/-50 points (~0.04 ppm) for aqueous references, wider for CD3OD/methanol-d4
    S_x[t] = np.zeros((len(Q), len(X)))
    step = float(np.median(np.abs(np.diff(ax))))
    for j, m in enumerate(meta):
        w = max(MAXSHIFT, int(round(m['shift_tol_ppm'] / step)))
        S_x[t][:, j] = nb.shift_cos(Q, X[j:j + 1], w)[0][:, 0]
best_g = {t: S_g[t].max(1) for t in S_g}

# profiling tissue test for basis sets (66 unique; shared pairs merged)
prof = {}
pf = P('results/profiling_basis_set_tissue_test.csv')
if os.path.exists(pf):
    for r in csv.DictReader(open(pf)):
        prof[r.get('basis_set', r.get(list(r)[0]))] = r

# ---- 3. matches per compound -------------------------------------------------------------------
rows = []
say('\nBest basis-set match for each new compound (score >= 0.70 = confident, as for GISSMO):')
for j, m in enumerate(meta):
    for t in ['root', 'shoot']:
        i = int(S_x[t][:, j].argmax()); sc = S_x[t][i, j]
        g = best_g[t][i]; gname = lib['names'][int(S_g[t][i].argmax())]
        beats = sc > g
        label = ('confident' if sc >= ANNOT else 'weak') + (' TENTATIVE' if m['tentative'] else '')
        rows.append(dict(compound=m['compound'], file=m['file'], kind=m['kind'], tissue=t, basis_set=i + 1,
                         score=round(float(sc), 3), previous_best_gissmo=gname, previous_score=round(float(g), 3),
                         beats_gissmo=beats, was_unannotated=g < ANNOT, label=label))
        say(f'  {m["compound"]:17s} {t:5s} basis set {i + 1:2d}: {sc:.2f} ({label}); '
            f'previous best {gname} {g:.2f}{"  <- new best" if beats else ""}')

newly = [r for r in rows if r['was_unannotated'] and r['score'] >= ANNOT and r['beats_gissmo']]
say(f'\nUnannotated basis sets that now have a confident match: {len(newly)}')
for r in newly:
    say(f'  {r["tissue"]} {r["basis_set"]}: {r["compound"]} {r["score"]:.2f} ({r["label"]})')

with open(P('results/extra_reference_matches.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

# ---- 4. planned test with the extra compounds added ----------------------------------------------
gm = list(csv.DictReader(open(P('results/gissmo_to_modelseed.csv'))))
sup = {r['modelseed_id']: r for r in csv.DictReader(open(P('results/compound_gene_support.csv')))}
idx = collections.defaultdict(list)
for r in gm:
    if r['modelseed_id'] in sup:
        idx[r['modelseed_id']].append(int(r['gissmo_index']))
extra_cid = {}
for j, m in enumerate(meta):
    cid = EXTRA.get(m['compound'], (None, None))[1]
    if cid and cid in sup:
        extra_cid.setdefault(cid, []).append(j)
say(f'\nNew compounds linked to a privet enzyme (ModelSEED): {len(extra_cid)} '
    f'({", ".join(meta[js[0]]["compound"] for js in extra_cid.values())})')


def run(include_extra, drop_artifacts=False):
    cids = sorted(set(idx) | (set(extra_cid) if include_extra else set()))
    if drop_artifacts:
        cids = [c for c in cids if c not in ARTIFACT_LINKS]
    C = {}
    for t in S_g:
        cols = []
        for c in cids:
            v = S_g[t][:, idx[c]].max(1) if idx.get(c) else np.zeros(len(S_g[t]))
            if include_extra and c in extra_cid:
                v = np.maximum(v, S_x[t][:, extra_cid[c]].max(1))
            cols.append(v)
        C[t] = np.stack(cols, 1)
    pr = np.array([float(sup[c]['p_root_bias']) for c in cids])
    pl = np.array([float(sup[c]['p_leaf_bias']) for c in cids])
    pred = {'root': pr < ALPHA, 'shoot': pl < ALPHA}
    res = {}
    for t in ['root', 'shoot']:
        U = best_g[t] < ANNOT                      # pre-specified: unannotated by the original GISSMO
        Xu = C[t][U]; msk = pred[t]; k = msk.sum()
        obs = Xu[:, msk].max(1).mean()
        null = np.array([Xu[:, rng.choice(len(cids), k, replace=False)].max(1).mean() for _ in range(NPERM)])
        res[t] = (U.sum(), k, obs, null.mean(), (1 + (null >= obs).sum()) / (NPERM + 1))
    return len(cids), res


for inc, drop, label in [(False, False, 'original library'), (True, False, 'with the extra spectra'),
                         (True, True, 'with the extra spectra, artifact gene links removed')]:
    n, res = run(inc, drop)
    say(f'\nPlanned test, {label} ({n} network compounds):')
    for t, (nu, k, obs, nm, p) in res.items():
        say(f'  {t}: {nu} unannotated basis sets, {k} {t}-predicted compounds, mean best {obs:.3f} vs null {nm:.3f}, p = {p:.3f}')

say('\nArtifact gene links removed in the last run:')
for c, why in ARTIFACT_LINKS.items():
    say(f'  {c} {why}')

open(P('results/extra_reference_output.txt'), 'w').write('\n'.join(out_lines) + '\n')
