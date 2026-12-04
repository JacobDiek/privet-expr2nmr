"""Figure 1 for the term paper. Run after expr2nmr/evaluate.py:  python3 scripts/make_figure.py
Reads results/eval_expression.npz and writes figures/figure1.png and figures/figure1.pdf."""
import os, numpy as np, matplotlib, csv
matplotlib.use('Agg')
import matplotlib.pyplot as plt
PROJECT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # folder above scripts/
ROOT, SHOOT, INK, INK2, GRID = '#f47230', '#257de0', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'font.family': 'DejaVu Sans'})
e = np.load(os.path.join(PROJECT, 'results', 'eval_expression.npz'))
c = (e['edges'][:-1] + e['edges'][1:]) / 2
fig = plt.figure(figsize=(7.2, 9.4))
gs = fig.add_gridspec(3, 2, height_ratios=[1.15, 1, 1.05], hspace=0.5, wspace=0.32)
# A: observed vs predicted spectra
ax = fig.add_subplot(gs[0, :])
sc = lambda v: v / v.max()
ax.plot(c, sc(e['Or']) + 1.15, color=ROOT, lw=0.8); ax.plot(c, sc(e['Os']) + 1.15, color=SHOOT, lw=0.8)
ax.plot(c, -sc(e['Pr']) * 0.9, color=ROOT, lw=0.8); ax.plot(c, -sc(e['Ps']) * 0.9, color=SHOOT, lw=0.8)
ax.axhline(0, color=GRID, lw=0.6)
ax.set_xlim(9.5, 0.5); ax.set_yticks([]); ax.spines['left'].set_visible(False)
ax.set_xlabel('Chemical shift (ppm)')
ax.text(9.4, 1.95, 'Observed (mean of 19 paired plants, PQN)', color=INK, fontsize=8)
ax.text(9.4, -0.95, 'Predicted from gene expression (expr2nmr)', color=INK, fontsize=8)
ax.plot([], [], color=ROOT, label='Root'); ax.plot([], [], color=SHOOT, label='Shoot / leaf')
ax.legend(frameon=False, loc='upper right', fontsize=8)
ax.set_title('A', loc='left', fontweight='bold')
# B: metabolite vs gene direction
ax = fig.add_subplot(gs[1, 0])
pts = [('glucose', 0.30, -2.01), ('sucrose', 0.17, -0.48), ('alanine', -0.69, 0.27), ('citrate', 1.15, 1.65),
       ('malate', -0.32, 1.49), ('myo-inositol', -1.04, 0.47), ('tyrosol', 0.31, -0.81)]
ax.axhline(0, color=GRID, lw=0.8, zorder=0); ax.axvline(0, color=GRID, lw=0.8, zorder=0)
for n, g, m in pts:
    ax.scatter(g, m, s=36, color=INK2, edgecolor='white', linewidth=1.5, zorder=3)
    ax.annotate(n, (g, m), xytext=(4, 3), textcoords='offset points', fontsize=7, color=INK)
ax.set_xlabel('Linked enzyme genes, mean log2 root/leaf')
ax.set_ylabel('Metabolite NMR, median log2 root/shoot')
ax.set_xlim(-1.4, 1.6); ax.set_ylim(-2.4, 2.1)
ax.text(1.55, -2.3, 'sign agreement 1 of 7', ha='right', fontsize=7, color=INK2)
ax.set_title('B', loc='left', fontweight='bold')
# C: sample classification null
ax = fig.add_subplot(gs[1, 1])
ax.hist(e['na'], bins=np.linspace(0, 1, 39), color='#b6d5f8', edgecolor='white', linewidth=0.5)
ax.axvline(float(e['acc']), color=INK, lw=1.5)
ax.text(0.98, 0.95, f"observed {float(e['acc']):.2f}\nlower-tail\np = 0.04", transform=ax.transAxes, ha='right', va='top', fontsize=7, color=INK)
ax.set_xlabel('Samples assigned to the correct tissue')
ax.set_ylabel('Gene-swap permutations')
ax.set_title('C', loc='left', fontweight='bold')
# D: PlantCyc-style sugar / organic acid map. Metabolites coloured by NMR log2 root/shoot (19 paired plants),
# enzyme boxes coloured by median log2 root/leaf of significant (q<=0.05) genes with that EC number.
from matplotlib.colors import LinearSegmentedColormap
cmap = LinearSegmentedColormap.from_list('rs', [SHOOT, '#efefef', ROOT]); lim = 3.0
col = lambda v: '#ffffff' if v is None else cmap((max(-lim, min(lim, v)) + lim) / (2 * lim))
fcrows = {r['target_id']: r for r in csv.DictReader(open(os.path.join(PROJECT, 'results', 'leaf_root_log2fc.csv')))}
ec_genes = {}
for l in open(os.path.join(PROJECT, 'data', 'annotation', 'query.emapper.annotations')):
    if l.startswith('#'): continue
    x = l.rstrip('\n').split('\t')
    for e in x[10].split(','): ec_genes.setdefault(e.replace('ec:', ''), []).append(x[0])
def enz(ecs):
    sig = [fcrows[g] for e in ecs for g in ec_genes.get(e, []) if g in fcrows and fcrows[g]['significant_q05'] == 'True']
    R = sum(r['higher_in'] == 'root' for r in sig); L = len(sig) - R
    return (float(np.median([-float(r['log2fc_leaf_vs_root']) for r in sig])) if sig else None), R, L
ax = fig.add_subplot(gs[2, :]); ax.set_xlim(0, 10.6); ax.set_ylim(0.5, 4.5); ax.axis('off')
M = {'Sucrose': (1.0, 3.0, -0.48), 'Glucose': (3.4, 3.7, -2.01), 'Fructose': (3.4, 2.3, None), 'G6P': (5.6, 3.7, None),
     'F6P': (5.6, 2.3, None), 'myo-Inositol': (8.2, 3.7, 0.47), 'Pyruvate': (7.6, 2.3, None), 'Alanine': (7.6, 1.0, 0.27),
     'Citrate': (9.6, 2.3, 1.65), 'Malate': (9.6, 1.0, 1.49)}
for n, (x, y, v) in M.items():
    ax.scatter(x, y, s=520, color=col(v), edgecolor=INK2 if v is None else 'white', linewidth=1.0 if v is None else 2, zorder=3)
    top = y > 3 or n in ('Pyruvate', 'Citrate')
    ax.text(x, y + 0.36 if top else y - 0.36, n, ha='center', va='bottom' if top else 'top', fontsize=7, color=INK)
E = [('Sucrose', 'Glucose', ['2.4.1.13'], 'SuSy'), ('Sucrose', 'Fructose', ['3.2.1.26'], 'INV'), ('Glucose', 'G6P', ['2.7.1.1'], 'HXK'),
     ('Fructose', 'F6P', ['2.7.1.4'], 'FRK'), ('G6P', 'F6P', ['5.3.1.9'], 'PGI'), ('G6P', 'myo-Inositol', ['5.5.1.4'], 'MIPS'),
     ('F6P', 'Pyruvate', ['2.7.1.40'], 'PK'), ('Pyruvate', 'Alanine', ['2.6.1.2'], 'AlaAT'), ('Pyruvate', 'Citrate', ['2.3.3.1'], 'CS'),
     ('Citrate', 'Malate', ['4.2.1.2', '1.1.1.37'], 'FUM/MDH')]
for a, b, ecs, lab in E:
    (x1, y1, _), (x2, y2, _) = M[a], M[b]
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle='-|>', color=INK2, lw=1, shrinkA=13, shrinkB=13))
    v, R, L = enz(ecs)
    vert = x1 == x2
    ax.text((x1 + x2) / 2 + (0.32 if vert else 0), (y1 + y2) / 2, f'{lab}\n{R}R/{L}L', ha='left' if vert else 'center', va='center', fontsize=6.5, color=INK,
            bbox=dict(boxstyle='round,pad=0.25', fc=col(v), ec='white', lw=1), zorder=4)
ax.annotate('', xy=(M['Sucrose'][0] - 0.25, 3.0), xytext=(0.05, 3.0), arrowprops=dict(arrowstyle='-|>', color=INK2, lw=1))
ax.text(0.05, 3.25, 'from leaf', fontsize=6.5, color=INK2)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-lim, lim))
cb = fig.colorbar(sm, ax=ax, orientation='horizontal', fraction=0.04, pad=0.0, aspect=40, shrink=0.45, anchor=(0.02, 1.0))
cb.set_label('log2 root / shoot (circles: NMR; boxes: enzyme genes)', fontsize=7); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=6.5)
ax.set_title('D', loc='left', fontweight='bold')
os.makedirs(os.path.join(PROJECT, 'figures'), exist_ok=True)
fig.savefig(os.path.join(PROJECT, 'figures', 'figure1.png'), dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(PROJECT, 'figures', 'figure1.pdf'), bbox_inches='tight')
