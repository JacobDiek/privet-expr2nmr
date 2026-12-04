"""Semi-quantitative root/shoot ratios for confidently matched compounds (best GISSMO score >= 0.75; single-singlet
matches excluded). Component intensity = sum(elution profile) x sum(positive spectrum), as a fraction of that tissue's
total library intensity. Libraries were not normalized to each other, so ratios are rough."""
import os, sys, numpy as np, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from matio import load_from_mat
from network import load
from paths import MFL, GISSMO, P
from nmr_basis import library_names
raw = load_from_mat(MFL)
d = load()
SINGLET = {'Tetramethylammonium', 'Pyruvic-acid', 'L-carnitine', 'D-carnitine'}   # single-singlet matches: tentative
names = library_names(GISSMO)
frac = {}
for t in ['root', 'shoot']:
    s = raw[t + '_SVD_output'][0, 0]
    ix = np.asarray(s['rank_idx']).ravel().astype(int) - 1; k = int(np.asarray(s['optimal_k']).ravel()[0])
    sp = np.clip(np.asarray(s['consensus_spectra'])[ix][:k], 0, None); el = np.clip(np.asarray(s['consensus_elutions'])[ix][:k], 0, None)
    tot = np.clip(np.asarray(raw['mFL_' + t]), 0, None).sum()
    inten = el.sum(1) * sp.sum(1) / tot
    S = d['S'][t]
    for i in range(k):
        j = S[i].argmax(); n = names[j]
        if S[i, j] >= 0.75 and n not in SINGLET:
            key = n.lower().replace("'", '').replace('-', ' ').replace('(+/ ) ', '')
            frac.setdefault(key, {}).setdefault(t, []).append((i + 1, inten[i]))
# gene support (mean root-vs-leaf log2FC of significant linked enzyme genes)
A, lfc, sig = d['A'], d['lfc'], d['sig']
cname = {d['name'][c].lower().replace("'", '').replace('-', ' ').replace('(+/ ) ', ''): j for j, c in enumerate(d['cids'])}
rows = []
for k_, v in frac.items():
    r = sum(x[1] for x in v.get('root', [])); s_ = sum(x[1] for x in v.get('shoot', []))
    j = cname.get(k_) if k_ in cname else cname.get('l ' + k_)
    g = n = ''
    if j is not None:
        m = A[:, j] & sig; n = int(m.sum()); g = round(float(lfc[m].mean()), 3) if n else ''
    rows.append([k_, v.get('root'), v.get('shoot'), round(r, 5), round(s_, 5),
                 round(np.log2(r / s_), 2) if r and s_ else ('root only' if r else 'shoot only'), g, n])
w = csv.writer(open(P('results', 'metabolite_ratios_exploratory.csv'), 'w', newline=''))
w.writerow(['compound', 'root_basis_sets(id,frac)', 'shoot_basis_sets(id,frac)', 'root_fraction_of_library', 'shoot_fraction_of_library',
            'log2_root_over_shoot_nmr', 'mean_root_vs_leaf_log2fc_sig_enzymes', 'n_sig_enzyme_genes'])
w.writerows(rows)
for r in rows: print(r[0], r[5], r[6], r[7])
