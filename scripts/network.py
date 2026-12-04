"""Shared loader: gene x compound incidence (privet enzyme genes -> EC -> ModelSEED reactions -> compounds),
gene log2FC, and per-compound NMR scores (best cosine over GISSMO spectra) for root and shoot basis sets."""
import os, sys, csv, glob, re, collections, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(10**9)
from paths import B, EMAPPER as EM, FC, GISSMO_MAP, scores_file
CURRENCY = {'cpd00001','cpd00067','cpd00002','cpd00008','cpd00018','cpd00003','cpd00004','cpd00005','cpd00006',
            'cpd00010','cpd00009','cpd00012','cpd00007','cpd00011','cpd00013','cpd00025','cpd00015','cpd00982',
            'cpd00038','cpd00031','cpd00062','cpd00014','cpd00052','cpd00096','cpd00242','cpd00971','cpd00205'}

def load(min_tpm=1.0):
    ec2rxn = collections.defaultdict(set); rxncpd = {}; rxnpw = {}
    for f in sorted(glob.glob(B + 'reaction_*.tsv')):
        for r in csv.DictReader(open(f), delimiter='\t'):
            if r['is_obsolete'] != '0' or r['ec_numbers'] in ('', 'null'): continue
            rxncpd[r['id']] = set(re.findall(r'cpd\d+', r['compound_ids'])) - CURRENCY
            rxnpw[r['id']] = set(m.group(1) for m in re.finditer(r'(PWY[\w\-]+|[A-Z0-9\-]+-PWY[\w\-]*) \(', r['pathways'])) if r['pathways'] not in ('', 'null') else set()
            rxnpw[r['id']] |= set(re.findall(r'MetaCyc: ([^;|]+?) \(', r['pathways'])) if r['pathways'] not in ('', 'null') else set()
            for e in r['ec_numbers'].split('|'): ec2rxn[e.strip()].add(r['id'])
    fc = {r['target_id']: r for r in csv.DictReader(open(FC))}
    genes, gcpd, grxn, lfc, sig = [], [], [], [], []
    for l in open(EM):
        if l.startswith('#'): continue
        x = l.rstrip('\n').split('\t')
        ecs = [e.replace('ec:', '') for e in x[10].split(',') if e != '-' and '-' not in e.replace('ec:', '')]
        r = fc.get(x[0])
        if not ecs or not r: continue
        if max(float(r['mean_tpm_leaf']), float(r['mean_tpm_root'])) < min_tpm: continue
        rx = set().union(*[ec2rxn.get(e, set()) for e in ecs])
        cs = set().union(*[rxncpd[q] for q in rx]) if rx else set()
        if not cs: continue
        genes.append(x[0]); gcpd.append(cs); grxn.append(rx)
        lfc.append(-float(r['log2fc_leaf_vs_root']))   # positive = higher in root
        sig.append(r['significant_q05'] == 'True')
    gm = list(csv.DictReader(open(GISSMO_MAP)))
    S = {t: np.load(scores_file(t)) for t in ['root', 'shoot']}
    allc = set().union(*gcpd)
    idx = collections.defaultdict(list)
    for r in gm:
        if r['modelseed_id'] in allc: idx[r['modelseed_id']].append(int(r['gissmo_index']))
    cids = sorted(idx)
    ci = {c: i for i, c in enumerate(cids)}
    A = np.zeros((len(genes), len(cids)), bool)
    for g, cs in enumerate(gcpd):
        for c in cs:
            if c in ci: A[g, ci[c]] = True
    keep = A.any(1)
    name = {c: gm[idx[c][0]]['gissmo_name'] for c in cids}
    C = {t: np.stack([S[t][:, idx[c]].max(1) for c in cids], 1) for t in S}
    return dict(genes=[g for g, k in zip(genes, keep) if k], A=A[keep], lfc=np.array(lfc)[keep], sig=np.array(sig)[keep],
                cids=cids, name=name, C=C, S=S, grxn=[r for r, k in zip(grxn, keep) if k], rxnpw=rxnpw,
                all_genes=genes, all_lfc=np.array(lfc), all_sig=np.array(sig), all_grxn=grxn)
