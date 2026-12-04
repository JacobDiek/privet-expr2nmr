"""Leaf vs root direction for each transcript, from Kallisto per-sample TPMs.

Sleuth's likelihood ratio test (Lab 12) gives q values but no fold change, so the
direction comes from mean TPM per tissue:
    log2FC = log2((mean leaf TPM + 1) / (mean root TPM + 1))   (positive = higher in leaf)
The +1 pseudocount keeps transcripts with zero TPM in one tissue finite.
Standard library only. Run:  python3 scripts/leaf_root_fold_change.py
Output: results/leaf_root_log2fc.csv
"""
import csv, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import RNASEQ as RNA, RESULTS, FC
samples = list(csv.DictReader(open(os.path.join(RNA, 'samples.csv'))))
tpm = {}  # transcript -> {sample: tpm}
for s in samples:
    path = os.path.join(RNA, s['path'], 'abundance.tsv')
    for row in csv.DictReader(open(path), delimiter='\t'):
        tpm.setdefault(row['target_id'], {})[s['sample']] = float(row['tpm'])

leaf = [s['sample'] for s in samples if s['condition'] == 'leaf']
root = [s['sample'] for s in samples if s['condition'] == 'root']
sleuth = {r['target_id']: r for r in csv.DictReader(open(os.path.join(RNA, 'LeafRoot_Table.csv')))}

os.makedirs(RESULTS, exist_ok=True)
n = {'leaf': 0, 'root': 0}
with open(FC, 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['target_id', 'mean_tpm_leaf', 'mean_tpm_root', 'log2fc_leaf_vs_root',
                'qval', 'significant_q05', 'higher_in'] + leaf + root)
    for t, d in tpm.items():
        ml = math.fsum(d[s] for s in leaf) / len(leaf)
        mr = math.fsum(d[s] for s in root) / len(root)
        fc = math.log2((ml + 1) / (mr + 1))
        q = sleuth.get(t, {}).get('qval', '')
        sig = q != '' and q != 'NA' and float(q) <= 0.05
        hi = ('leaf' if fc > 0 else 'root') if sig else ''
        if hi: n[hi] += 1
        w.writerow([t, round(ml, 4), round(mr, 4), round(fc, 4), q, sig, hi] +
                   [d[s] for s in leaf + root])
print(f'{len(tpm)} transcripts; significant at q<=0.05: {n["leaf"]} higher in leaf, {n["root"]} higher in root')
