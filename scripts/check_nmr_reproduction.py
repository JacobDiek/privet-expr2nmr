"""Reproduce the course fraction-library results: root/shoot shared basis-set pairs and the best GISSMO match
for each basis set (same numbers as the course MATLAB scripts). Also saves the basis-set x GISSMO score
matrices that the later scripts use, and the top 3 GISSMO matches per basis set.
Run:  python3 scripts/check_nmr_reproduction.py   (needs numpy and mat-io)
Writes results/intermediate/{root,shoot}_gissmo_scores.npy and results/gissmo_top3_matches.csv"""
import os, sys, csv, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nmr_basis import load, to_axis, unit, shift_cos
from paths import MFL, GISSMO, P, scores_file
bs, lib = load(MFL, GISSMO)
R = bs['root']; S = bs['shoot']
Sr = to_axis(S['B'], S['ppm'], R['ppm'])
sim = unit(R['B']) @ unit(Sr).T
print('root1-shoot3', sim[0, 2].round(4))
pairs = [(i + 1, j + 1, sim[i, j].round(3)) for i in range(len(sim)) for j in range(sim.shape[1]) if sim[i, j] > 0.9]
print(len(pairs), pairs)
top3 = []
for t in ['root', 'shoot']:
    Q = to_axis(bs[t]['B'], bs[t]['ppm'], lib['ppm'])
    sc, sh = shift_cos(Q, lib['L'])
    np.save(scores_file(t), sc)
    for i in range(len(Q)):
        j = sc[i].argmax(); print(t, i + 1, lib['names'][j], sc[i, j].round(2), sh[i, j])
        for rank, j in enumerate(np.argsort(-sc[i], kind='stable')[:3], 1):
            top3.append([t, i + 1, rank, lib['names'][j], round(float(sc[i, j]), 4), int(sh[i, j])])
with open(P('results', 'gissmo_top3_matches.csv'), 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['tissue', 'basis_set', 'rank', 'compound', 'score', 'shift_points']); w.writerows(top3)
