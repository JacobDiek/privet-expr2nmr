"""Map GISSMO compound names to ModelSEED compound IDs by normalized name."""
import os, sys, csv, glob, re, collections
csv.field_size_limit(10**9)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import B, GISSMO, GISSMO_MAP
from nmr_basis import library_names
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'expr2nmr'))
from expr2nmr import norm, strip_stereo   # same name normalization as the pipeline


rxn = {}
for f in sorted(glob.glob(B + 'reaction_*.tsv')):
    for r in csv.DictReader(open(f), delimiter='\t'):
        if r['is_obsolete'] == '0': rxn[r['id']] = r
deg = collections.Counter()
for r in rxn.values():
    if r['ec_numbers'] not in ('', 'null'):
        for c in set(re.findall(r'cpd\d+', r['compound_ids'])): deg[c] += 1

name2c = collections.defaultdict(set)
for line in open(B + 'Aliases/Unique_ModelSEED_Compound_Names.txt').readlines()[1:]:
    c, n, _ = line.rstrip('\n').split('\t')
    k = norm(n); name2c[k].add(c); name2c['~' + strip_stereo(k)].add(c)

names = library_names(GISSMO)
out = []
for i, n in enumerate(names):
    k = norm(n)
    cands = name2c.get(k) or name2c.get('~' + strip_stereo(k)) or set()
    c = max(cands, key=lambda x: (deg[x], x)) if cands else ''
    out.append((i, n, c, deg[c] if c else 0))
with open(GISSMO_MAP, 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['gissmo_index', 'gissmo_name', 'modelseed_id', 'n_ec_reactions']); w.writerows(out)
m = sum(1 for o in out if o[2]); mr = sum(1 for o in out if o[3] > 0)
print(f'{len(names)} GISSMO entries; mapped {m}; in >=1 EC reaction {mr}')
