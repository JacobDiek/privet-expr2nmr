#!/usr/bin/env python3
"""
extra_refs.py: turn downloaded HMDB / NP-MRD peak lists into reference spectra on the GISSMO ppm axis.

Put files in data/nmr/reference_extra/, named <compound>_<source>_<exp|pred>_<solvent>_<MHz>.<ext>
(for example mannitol_hmdb_pred_D2O.txt). Readable formats:
  - JCAMP-DX (.jdx/.dx): full spectrum (XYDATA, plain or compressed) or peak table
Peak-list text files:
  - HMDB "Peak List" TXT: rows with a ppm value and a height (other columns are ignored)
  - a hand-copied shift table: rows "ppm  [multiplicity]  [nH]"; nH is used as the height
Every peak is drawn as a Lorentzian line (default half-width 0.002 ppm) and the spectrum is scaled
to area 1, the same as the GISSMO references in expr2nmr.py.

Usage as a module:
    from extra_refs import load_extra
    names, spectra, meta = load_extra('data/nmr/reference_extra', ppm_axis)
meta[i] = dict(compound, source, kind ('exp' or 'pred'), solvent, file, n_peaks)
Computed spectra (kind 'pred') must be reported separately from experimental ones.
"""
import os, re
import numpy as np

AQUEOUS = {'D2O', 'H2O', 'WATER'}
SHIFT_TOL_AQUEOUS = 0.03   # ppm; our aqueous extracts vs. aqueous references
SHIFT_TOL_ORGANIC = 0.15   # ppm; CD3OD / methanol-d4 references can sit up to ~0.1-0.15 ppm off in water
NUM = re.compile(r'[-+]?\d*\.\d+|[-+]?\d+')


def parse_peaks(path):
    """Return a list of (ppm, height) from a peak-list or shift-table text file."""
    peaks = []
    lines = open(path, errors='ignore').read().splitlines()
    low = [l.lower() for l in lines]
    if any(l.startswith('list of peaks') for l in low):          # HMDB / NP-MRD peak-list export
        i = next(k for k, l in enumerate(low) if l.startswith('list of peaks'))
        j = next((k for k in range(i + 1, len(low)) if low[k].startswith('list of ')), len(low))
        lines = lines[i + 1:j]
    for line in lines:
        if line.strip().startswith(('#', '/', '<')):
            continue
        vals = [float(v) for v in NUM.findall(line)]
        # first value between 0 and 14 that has a decimal point is the shift
        tokens = NUM.findall(line)
        ppm = next((float(t) for t in tokens if '.' in t and 0 <= float(t) <= 14), None)
        if ppm is None:
            continue
        rest = [v for t, v in zip(tokens, vals) if float(t) != ppm]
        height = rest[-1] if rest and rest[-1] > 0 else 1.0
        peaks.append((ppm, height))
    return peaks


# ---------------- JCAMP-DX (.jdx / .dx) ----------------
SQZ = {c: i for i, c in enumerate('@ABCDEFGHI')}; SQZ.update({c: -i for i, c in enumerate('@abcdefghi') if i})
DIF = {c: i for i, c in enumerate('%JKLMNOPQR')}; DIF.update({c: -i for i, c in enumerate('%jklmnopqr') if i})
DUP = {c: i for i, c in enumerate('STUVWXYZs', start=1)}


def _asdf_line(line):
    """Decode one JCAMP XYDATA line (plain numbers or SQZ/DIF/DUP compression). Returns list of y."""
    m = re.match(r'\s*[-+]?\d*\.?\d+', line)          # leading x value (no exponent: 'E' is a SQZ digit)
    body = line[m.end():] if m else line
    toks = re.findall(r'[@A-Ia-i%J-Rj-rS-Zs]\d*|[-+]?\d*\.?\d+', body)
    out, last_kind = [], None
    for t in toks:
        c = t[0]
        if c in SQZ:
            out.append(float(str(SQZ[c]) + t[1:])); last_kind = 'v'
        elif c in DIF:
            out.append(out[-1] + float(str(DIF[c]) + t[1:])); last_kind = 'd'
        elif c in DUP:
            n = int(str(DUP[c]) + t[1:])
            for _ in range(n - 1):
                out.append(out[-1] + (out[-1] - out[-2] if last_kind == 'd' and len(out) > 1 else 0))
        else:
            out.append(float(t)); last_kind = 'v'
    return out, last_kind == 'd'


def parse_jcamp(path):
    """Return ('peaks', [(ppm, h)]) or ('spectrum', (ppm_array, y_array))."""
    hdr, data, peaks, mode, prev_dif, line_x = {}, [], [], None, False, []
    for line in open(path, errors='ignore'):
        line = line.strip()
        if line.startswith('##'):
            k, _, v = line[2:].partition('=')
            k = k.strip().upper(); hdr[k] = v.strip()
            mode = 'xy' if k == 'XYDATA' else 'peak' if k in ('PEAK TABLE', 'PEAKTABLE', 'XYPOINTS') else None
            continue
        if mode == 'xy' and line:
            ys, ended_dif = _asdf_line(line)
            mx = re.match(r'\s*[-+]?\d*\.?\d+', line)
            line_x.append((float(mx.group()) if mx else np.nan, len(data) + (1 if (data and ys and prev_dif) else 0)))
            # if the previous line ended in DIF form, this line starts with a repeat of its last value
            if data and ys and prev_dif:
                ys = ys[1:]
            data.extend(ys)
            prev_dif = ended_dif
        elif mode == 'peak' and line:
            # pairs written as "x, y" or "(x, y)" or "x,y;x,y"; extra columns (width) are ignored
            for a_, b_ in re.findall(r'([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*,\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)', line):
                peaks.append((float(a_), float(b_)))
    def f(k, d=None):
        try: return float(hdr.get(k, d))
        except (TypeError, ValueError): return d
    freq = f('.OBSERVE FREQUENCY', 600.0)
    hz = 'HZ' in hdr.get('XUNITS', '').upper()
    if peaks:
        return 'peaks', [((p / freq) if hz else p, h) for p, h in peaks]
    if data:
        # x of each point: start from the x value written at the head of its line, step = (LASTX-FIRSTX)/(NPOINTS-1)
        n = int(f('NPOINTS', len(data)))
        step = (f('LASTX') - f('FIRSTX')) / (n - 1)
        x = np.empty(len(data))
        starts = [(xv * f('XFACTOR', 1.0), i) for xv, i in line_x] + [(None, len(data))]
        for (x0, i0), (_, i1) in zip(starts[:-1], starts[1:]):
            # the line's x value refers to its first *new* ordinate
            x[i0 - (1 if i0 > 0 and i0 != i1 and False else 0):i1] = x0 + step * np.arange(i1 - i0)
        if 'HZ' in hdr.get('XUNITS', '').upper():
            pass
        if hz:
            x = x / freq
        return 'spectrum', (x, np.array(data) * f('YFACTOR', 1.0))
    if peaks:
        return 'peaks', [((p / freq) if hz else p, h) for p, h in peaks]
    return 'peaks', []


# ---------------- literature shift tables ----------------
SPLIT = {'s': 1, 'd': 2, 't': 3, 'q': 4}


def parse_lit(path, mhz=400.0):
    """Read a literature 1H table: rows 'ppm  multiplicity  J(Hz, comma-separated or -)  nH  [assignment]'.
    ppm may be a range 'a-b' (overlapped protons spread evenly). Lines are expanded with first-order
    splitting at the stated field; 'm' and 'br' signals become a short cluster of lines. Returns (ppm, height)."""
    lines = []
    for row in open(path, errors='ignore'):
        if not row.strip() or row.lstrip().startswith('#'):
            continue
        f = row.rstrip('\n').split('\t')
        if len(f) < 4:
            continue
        ppm_s, mult, js, nh = f[0].strip(), f[1].strip().lower(), f[2].strip(), float(f[3])
        if '-' in ppm_s[1:]:
            a, b = (float(x) for x in ppm_s.split('-'))
            centers = list(np.linspace(min(a, b), max(a, b), max(int(round(nh)), 2)))
            for c in centers:
                lines += [(c + d, nh / len(centers) / 3) for d in (-0.004, 0, 0.004)]
            continue
        p = float(ppm_s)
        J = [float(x) for x in js.replace(' ', '').split(',') if x and x != '-']
        core = mult.replace('br', '')
        if core in ('m', '') or (not J and core not in ('s',)):
            lines += [(p + d, nh / 5) for d in (-0.012, -0.006, 0, 0.006, 0.012)] if core == 'm' else [(p + d, nh / 3) for d in (-0.003, 0, 0.003)]
            continue
        sub = [(p, nh)]
        letters = [c for c in core if c in SPLIT]
        for k, c in enumerate(letters):
            n = SPLIT[c]
            if n == 1:
                continue
            j = (J[k] if k < len(J) else J[-1]) / mhz
            w = [1] if n == 1 else [float(x) for x in np.round(np.array([__import__('math').comb(n - 1, i) for i in range(n)]))]
            w = np.array(w) / sum(w)
            sub = [(q + (i - (n - 1) / 2) * j, h * w[i]) for q, h in sub for i in range(n)]
        lines += sub
    return lines


def render(peaks, ppm_axis, hwhm=0.002):
    """Sum Lorentzian lines on ppm_axis and scale to area 1."""
    x = np.asarray(ppm_axis, float)
    s = np.zeros_like(x)
    for p, h in peaks:
        s += h * hwhm ** 2 / ((x - p) ** 2 + hwhm ** 2)
    total = s.sum()   # same convention as expr2nmr.py: values sum to 1
    return s / total if total > 0 else s


SOURCES = ('hmdb', 'npmrd', 'bmrb', 'manual', 'lit')


def parse_name(stem):
    """<compound>_<source>_<exp|pred>_<solvent>_<MHz>[_extra]; compound may contain underscores."""
    parts = stem.split('_')
    i = next((k for k, p in enumerate(parts) if p.lower() in SOURCES), len(parts))
    get = lambda k: parts[k] if k < len(parts) else '?'
    return dict(compound='_'.join(parts[:i]), source=get(i), kind=get(i + 1), solvent=get(i + 2),
                mhz=get(i + 3), extra='_'.join(parts[i + 4:]))


def jcamp_nucleus(path):
    for line in open(path, errors='ignore'):
        if line.upper().startswith('##.OBSERVE NUCLEUS'):
            return line.split('=', 1)[1].strip().upper()
    return '?'


def jcamp_formula(path):
    for line in open(path, errors='ignore'):
        if line.upper().startswith('##MOLFORM'):
            return line.split('=', 1)[1].strip().replace(' ', '')
    return '?'


def load_extra(folder, ppm_axis, hwhm=0.002, expected_formula=None):
    """Load one reference per file stem. JCAMP (.jdx) is preferred over the TXT peak list for the same
    stem. 2D files (stem ends in _hsqc) and non-1H JCAMP files are skipped. expected_formula
    ({compound: 'C6H14O6'}) rejects files whose embedded formula does not match."""
    names, spectra, meta = [], [], []
    if not os.path.isdir(folder):
        return names, np.zeros((0, len(ppm_axis))), meta
    stems = {}
    for f in sorted(os.listdir(folder)):
        stem, ext = os.path.splitext(f)
        if f.startswith('.') or ext.lower() in ('.nmrml', '.xml', '.zip', '.png', '.pdf'):
            continue
        stems.setdefault(stem, []).append(f)
    for stem, files in stems.items():
        info = parse_name(stem)
        if 'hsqc' in info['extra'].lower():
            print(f'skipped {stem}: 2D HSQC, not a 1H 1D spectrum')
            continue
        jdx = [f for f in files if f.lower().endswith(('.jdx', '.dx', '.jcamp'))]
        f = jdx[0] if jdx else files[0]
        path = os.path.join(folder, f)
        formula = '?'
        if jdx:
            nuc, formula = jcamp_nucleus(path), jcamp_formula(path)
            if nuc not in ('1H', '?'):
                print(f'skipped {f}: nucleus is {nuc}, not 1H')
                continue
            exp = (expected_formula or {}).get(info['compound'])
            if exp and formula != '?' and formula != exp:
                print(f'skipped {f}: file is {formula}, expected {exp} for {info["compound"]} (wrong compound)')
                continue
            kind_read, content = parse_jcamp(path)
        elif info['source'].lower() == 'lit':
            try:
                field = float(info['mhz'])
            except ValueError:
                field = 400.0
            kind_read, content = 'peaks', parse_lit(path, field)
        else:
            kind_read, content = 'peaks', parse_peaks(path)
        if kind_read == 'spectrum':
            x, y = content
            o = np.argsort(x)
            spec = np.clip(np.interp(ppm_axis, x[o], y[o], left=0, right=0), 0, None)
            spec = spec / spec.sum() if spec.sum() > 0 else spec
            n_peaks = 'full spectrum'
        else:
            if not content:
                print(f'skipped {f}: no peaks found')
                continue
            spec, n_peaks = render(content, ppm_axis, hwhm), len(content)
        aqueous = info['solvent'].upper() in AQUEOUS
        names.append(info['compound'])
        spectra.append(spec)
        meta.append(dict(compound=info['compound'], source=info['source'], kind=info['kind'],
                         solvent=info['solvent'], mhz=info['mhz'], file=f, formula=formula, n_peaks=n_peaks,
                         shift_tol_ppm=SHIFT_TOL_AQUEOUS if aqueous else SHIFT_TOL_ORGANIC,
                         tentative=(info['kind'] != 'exp') or not aqueous))
    return names, np.array(spectra) if spectra else np.zeros((0, len(ppm_axis))), meta


if __name__ == '__main__':
    import sys
    folder = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), '..', 'data', 'nmr', 'reference_extra')
    axis = np.linspace(10, -0.5, 30000)
    n, S, m = load_extra(folder, axis)
    for x in m:
        print(x)
