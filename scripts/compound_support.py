"""Gene expression support for each metabolite: privet gene -> EC (eggNOG) -> ModelSEED reactions -> compounds.
For each compound, count significant (q<=0.05) enzyme genes higher in leaf vs higher in root, and test
for tissue bias with a one-sided binomial test against the genome-wide DE ratio."""
import os, sys, csv, glob, re, collections, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.stats import binom
csv.field_size_limit(10**9)
from paths import B, EMAPPER as EM, FC, RESULTS
OUT = RESULTS + '/'

from network import CURRENCY   # currency metabolites (H2O, H+, ATP, NAD(P)H, CoA, Pi, CO2, NH3, ...)

ec2rxn = collections.defaultdict(set); rxncpd = {}; rxnname = {}
for f in sorted(glob.glob(B + 'reaction_*.tsv')):
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['is_obsolete'] != '0' or r['ec_numbers'] in ('', 'null'): continue
        rxncpd[r['id']] = set(re.findall(r'cpd\d+', r['compound_ids'])) - CURRENCY
        rxnname[r['id']] = r['name']
        for e in r['ec_numbers'].split('|'): ec2rxn[e.strip()].add(r['id'])

gene_ec = {}
for l in open(EM):
    if l.startswith('#'): continue
    x = l.rstrip('\n').split('\t')
    ecs = [e.replace('ec:', '') for e in x[10].split(',') if e != '-' and '-' not in e.replace('ec:', '')]
    if ecs: gene_ec[x[0]] = ecs

fc = {r['target_id']: r for r in csv.DictReader(open(FC))}
n_leaf = sum(r['higher_in'] == 'leaf' for r in fc.values()); n_root = sum(r['higher_in'] == 'root' for r in fc.values())
p_root = n_root / (n_leaf + n_root)

cpd_genes = collections.defaultdict(lambda: {'leaf': set(), 'root': set(), 'ns': set()})
gene_rows = []
for g, ecs in gene_ec.items():
    r = fc.get(g)
    if not r or (float(r['mean_tpm_leaf']) + float(r['mean_tpm_root'])) == 0: continue
    d = r['higher_in'] or 'ns'
    cs = set()
    for e in ecs:
        for rx in ec2rxn.get(e, ()): cs |= rxncpd[rx]
    for c in cs: cpd_genes[c][d].add(g)
    gene_rows.append((g, ';'.join(ecs), d, r['log2fc_leaf_vs_root'], r['qval'], len(cs)))

with open(OUT + 'enzyme_genes.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['gene', 'ec', 'higher_in', 'log2fc_leaf_vs_root', 'qval', 'n_compounds']); w.writerows(gene_rows)

rows = []
for c, d in sorted(cpd_genes.items()):
    L, R, N = len(d['leaf']), len(d['root']), len(d['ns'])
    n = L + R
    pr = binom.sf(R - 1, n, p_root) if n else 1.0   # P(>=R root-up genes)
    pl = binom.sf(L - 1, n, 1 - p_root) if n else 1.0
    rows.append(dict(modelseed_id=c, n_leaf_up=L, n_root_up=R, n_not_de=N,
                     p_root_bias=pr, p_leaf_bias=pl,
                     log2_root_leaf_gene_ratio=math.log2((R + 0.5) / (L + 0.5))))
with open(OUT + 'compound_gene_support.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f'genes with full EC: {len(gene_ec)}; expressed and in network: {len(gene_rows)}; '
      f'DE: {sum(r[2] != "ns" for r in gene_rows)}; compounds linked: {len(rows)}; genome p_root={p_root:.3f}')
