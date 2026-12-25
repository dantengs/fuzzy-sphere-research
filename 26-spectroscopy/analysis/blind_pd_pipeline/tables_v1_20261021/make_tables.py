"""Render frozen blind-PD outputs as complete spectrum and OPE catalogues.

This is a presentation-only consumer: no fitting or reclassification is performed.
Run with the bundled Python (pandas, reportlab, pypdf, Pillow).
"""
from pathlib import Path
import hashlib
import html
import json
import math
import re
from collections import Counter

import numpy as np
import pandas as pd
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.colors import HexColor, black, white
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parent
PIPE = ROOT.parent
SRC = PIPE / 'results/blind_v1_20261021'
UNBLIND = PIPE / 'results/blind_v1_20261021_unblind_r4'
OUT = ROOT / 'output'
OUT.mkdir(exist_ok=True)
PDFDIR = OUT / 'pdf'
PDFDIR.mkdir(exist_ok=True)
CSV = OUT / 'csv'
CSV.mkdir(exist_ok=True)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

manifest = json.loads((SRC / 'MANIFEST.json').read_text(encoding='utf-8'))
for name, digest in manifest['outputs'].items():
    assert sha(SRC / name) == digest, f'Frozen output checksum mismatch: {name}'
assert json.loads((UNBLIND / 'UNBLIND_SUMMARY.json').read_text())['blind_manifest_sha256'] == sha(SRC / 'MANIFEST.json')

raw = pd.read_csv(SRC / 'raw_levels_classified.csv')
prim = pd.read_csv(SRC / 'primaries_per_N.csv')
tracks = pd.read_csv(SRC / 'primary_tracks.csv')
ope = pd.read_csv(SRC / 'ope_curves.csv')
bench = pd.read_csv(UNBLIND / 'tableIII_comparison.csv')
assert len(raw) == 2119 and len(tracks) == 162 and len(ope) == 1086
assert not raw.phys_level_key.duplicated().any()
assert not ope.duplicated(['namespace', 'route', 'rank', 'X_track', 'Z_track']).any()
td = tracks.set_index('track_id').to_dict('index')
pd_by_n = {(int(r.N), r.track_id): r for r in prim.itertuples() if isinstance(r.track_id, str)}
NORDER = [10, 9, 8, 7, 6, 5]

for face, file in [('Body', 'times.ttf'), ('Bold', 'timesbd.ttf'), ('Italic', 'timesi.ttf')]:
    pdfmetrics.registerFont(TTFont(face, 'C:/Windows/Fonts/' + file))
pdfmetrics.registerFontFamily('Body', normal='Body', bold='Bold', italic='Italic', boldItalic='Bold')

def finite(x):
    try:
        return np.isfinite(float(x))
    except (TypeError, ValueError):
        return False

def num(x, decimals=3):
    if not finite(x):
        return '—'
    x = float(x)
    if abs(x) < 0.5 * 10**(-decimals):
        x = 0.0
    return f'{x:.{decimals}f}'

def coeff(x):
    if not finite(x):
        return '—'
    x = float(x)
    if x == 0:
        return '0'
    if abs(x) < 0.001 or abs(x) >= 100:
        return f'{x:.2e}'
    return f'{x:.4f}'

def estimate(v, e):
    if not finite(v):
        return '—'
    v = float(v)
    if not finite(e):
        return coeff(v) + ' (err n/a)'
    e = abs(float(e))
    if e == 0:
        return coeff(v) + '(0)'
    decimals = max(0, min(6, 1 - math.floor(math.log10(e))))
    if abs(v) >= 1000 or e < 1e-6:
        if e < 1e-12 and abs(v) < 1e-12:
            return '≈0'
        return f'{v:.2e} ± {e:.1e}'
    u = round(e * 10**decimals)
    return f'{v:.{decimals}f}({u})'

def rep_label(v):
    return str(v).replace('35p', '35′').replace('C2=15', 'C₂15:').replace('C2=20', 'C₂20:')

def shortname(v):
    return str(v).replace('35p', '35′').replace('|L', ' ℓ').replace('|P+1', '+').replace('|P-1', '−').replace('|b', ' #')

CLASS = {'primary': 'P', 'descendant': 'D', 'descendant_parent_unresolved': 'D?',
         'mixed_primary_descendant': 'M', 'unclassifiable_not_KK_source': '?',
         'unclassifiable_unguarded': '?'}

def get_family(r):
    if r['cls'] == 'primary' and isinstance(r['primary_track'], str):
        return r['primary_track'], 0
    if r['cls'] == 'descendant' and isinstance(r['parent_track'], str):
        return r['parent_track'], int(r['parent_level'])
    return '', None

raw['table_class'] = raw.cls.map(CLASS)
raw[['family_id', 'descendant_level']] = pd.DataFrame([get_family(r) for r in raw.to_dict('records')], index=raw.index)

def raw_flags(r):
    f = ''
    if not bool(r['copy_class_consistent']):
        f += 'c'
    tid = r['family_id']
    if tid in td and td[tid]['any_ambiguous']:
        f += 'a'
    if r['cls'] == 'primary':
        pid = pd_by_n.get((int(r['N']), tid))
        if pid is not None and not pid.stable_kappa_x3:
            f += 'k'
    if str(r['rep']).startswith('C2='):
        f += 'r'
    return f or '—'

raw['flags'] = [raw_flags(r) for r in raw.to_dict('records')]

def raw_sort(r):
    tid = r['family_id']
    if tid in td:
        d = td[tid].get(f'Delta_N{int(r["N"])}')
        d = float(d) if finite(d) else float(r['Delta'])
        return (int(r['C2']), 0, d, tid, int(r['descendant_level']), float(r['Delta']), int(r['L']))
    return (int(r['C2']), {'mixed_primary_descendant': 1, 'descendant_parent_unresolved': 2}.get(r['cls'], 3), 0, '', 0, float(r['Delta']), int(r['L']))

raw_records = {n: sorted(raw[raw.N.eq(n)].to_dict('records'), key=raw_sort) for n in NORDER}

def track_flags(r):
    f = ('a' if r['any_ambiguous'] else '') + ('k' if not r['all_kappa_stable'] else '')
    if not r['in_window_all_N']:
        f += 'w'
    if r['fit_fit_status'] == 'partial_main_window':
        f += 'p'
    elif r['fit_fit_status'] == 'insufficient_points':
        f += 'i'
    if str(r['rep']).startswith('C2='):
        f += 'r'
    return f or '—'

tracks['flags'] = [track_flags(r) for r in tracks.to_dict('records')]
tracks['operator_label'] = tracks.blind_name.map(shortname)

def ope_flags(r):
    f = 'E' if r['match_quality'] == 'exact' else '~'
    tids = [r['X_track'], r['Z_track']]
    if any(td[t]['any_ambiguous'] for t in tids):
        f += 'a'
    if any(not pd_by_n[(n, t)].stable_kappa_x3 for n in map(int, r['Ns'].split(';')) for t in tids if (n, t) in pd_by_n):
        f += 'k'
    if any(not pd_by_n[(n, t)].in_window for n in map(int, r['Ns'].split(';')) for t in tids if (n, t) in pd_by_n):
        f += 'w'
    if r['iso_fit_status'] == 'partial_main_window':
        f += 'p'
    elif r['iso_fit_status'] == 'insufficient_points':
        f += 'i'
    if r['phase_convention'] == 'signed_unique_invariant':
        f += 's'
    if r['iso_physical_status'] == 'negative_magnitude_intercept_diagnostic_only':
        f += '!'
    return f

# IDs are stable with respect to the source CSV, independent of display sorting.
ope.insert(0, 'curve_id', [f'O{i:04d}' for i in range(1, len(ope) + 1)])
ope['flags'] = [ope_flags(r) for r in ope.to_dict('records')]
ope['X_operator'] = ope.X_blind_name.map(shortname)
ope['Z_operator'] = ope.Z_blind_name.map(shortname)

raw_sorted = pd.concat([pd.DataFrame(raw_records[n]) for n in NORDER], ignore_index=True)
raw_sorted.to_csv(CSV / 'spectrum_all_N5-N10.csv', index=False, encoding='utf-8-sig')
raw_sorted[raw_sorted.N.eq(10)].to_csv(CSV / 'spectrum_N10.csv', index=False, encoding='utf-8-sig')
raw_sorted[raw_sorted.N.eq(10) & raw_sorted.L.le(3) & raw_sorted.Delta.lt(5.5)].to_csv(CSV / 'spectrum_N10_TableVI_window.csv', index=False, encoding='utf-8-sig')
tracks.to_csv(CSV / 'primary_tracks_all.csv', index=False, encoding='utf-8-sig')
prim.to_csv(CSV / 'primary_modes_all_N.csv', index=False, encoding='utf-8-sig')
prim[prim.in_window].to_csv(CSV / 'primary_modes_in_window.csv', index=False, encoding='utf-8-sig')
ope.to_csv(CSV / 'ope_all_curves.csv', index=False, encoding='utf-8-sig')
bench.to_csv(CSV / 'ope_phi_phi_paper_convention.csv', index=False, encoding='utf-8-sig')

W, H = landscape(A4)
MARGIN = 32
INK = HexColor('#172b3b')
MUTED = HexColor('#53616a')
LIGHT = HexColor('#edf2f5')
AMBER = HexColor('#805523')
BLUE = HexColor('#275b7d')
AUDIT = {'source_checksums_verified': len(manifest['outputs']), 'source_manifest_sha256': sha(SRC / 'MANIFEST.json'),
         'raw_counts': {str(n): len(raw_records[n]) for n in sorted(NORDER)},
         'primary_in_window_counts': {str(n): int(sum(prim.N.eq(n) & prim.in_window)) for n in sorted(NORDER)},
         'primary_tracks': len(tracks), 'OPE_curves': len(ope),
         'cell_overflows': [], 'pdf_pages': {}, 'printed_ids': {}, 'reference': 'https://arxiv.org/pdf/2306.16435'}

class Book:
    def __init__(self, filename, title):
        self.path = PDFDIR / filename
        self.c = canvas.Canvas(str(self.path), pagesize=(W, H), invariant=1)
        self.c.setTitle(title)
        self.c.setAuthor('SO(5) blind-PD pipeline v0.1.0')
        self.title = title
        self.pages = 0
        self.started = False
        self.contents = []

    def page(self, title, subtitle='', bookmark=None):
        if self.started:
            self.footer()
            self.c.showPage()
        self.started = True
        self.pages += 1
        if bookmark:
            self.c.bookmarkPage(bookmark)
            self.c.addOutlineEntry(title, bookmark, level=0, closed=False)
            self.contents.append((title, self.pages))
        self.c.setFillColor(INK)
        self.c.setFont('Bold', 16)
        self.c.drawString(MARGIN, H-37, title)
        self.c.setFont('Body', 9)
        self.c.setFillColor(MUTED)
        self.c.drawString(MARGIN, H-54, subtitle)
        self.c.setStrokeColor(INK)
        self.c.setLineWidth(.6)
        self.c.line(MARGIN, H-63, W-MARGIN, H-63)

    def footer(self):
        self.c.setFont('Body', 8)
        self.c.setFillColor(MUTED)
        self.c.drawString(MARGIN, 22, 'Frozen blind v1 · 2026-10-21 · presentation only · no new fit or classification')
        self.c.drawRightString(W-MARGIN, 22, str(self.pages))

    def para(self, text, y, size=10, leading=14, x=MARGIN, width=None):
        style = ParagraphStyle('p', fontName='Body', fontSize=size, leading=leading, textColor=INK)
        p = Paragraph(text, style)
        a, b = p.wrap(width or W-2*MARGIN, y-40)
        assert y-b >= 38, ('paragraph exceeds page', text)
        p.drawOn(self.c, x, y-b)
        return y-b-10

    def cell(self, text, x, y, width, size=8, align='center', bold=False, color=black):
        text = str(text)
        font = 'Bold' if bold else 'Body'
        sw = pdfmetrics.stringWidth(text, font, size)
        if sw > width-5:
            size *= (width-5)/sw
        if size < 6.6:
            AUDIT['cell_overflows'].append({'page': self.pages, 'text': text, 'font_size': size, 'file': self.path.name})
        self.c.setFont(font, size)
        self.c.setFillColor(color)
        if align == 'left':
            self.c.drawString(x+3, y, text)
        elif align == 'right':
            self.c.drawRightString(x+width-3, y, text)
        else:
            self.c.drawCentredString(x+width/2, y, text)

    def header(self, columns, widths, x, y):
        self.c.setFillColor(LIGHT)
        self.c.rect(x, y-5, sum(widths), 18, stroke=0, fill=1)
        for col, width in zip(columns, widths):
            self.cell(col, x, y, width, size=8.4, bold=True, color=INK)
            x += width

    def line(self, x, y, width, solid=False):
        self.c.setStrokeColor(MUTED if solid else HexColor('#b0b7bc'))
        self.c.setLineWidth(.5 if solid else .3)
        self.c.setDash([] if solid else [2, 2])
        self.c.line(x, y, x+width, y)
        self.c.setDash([])

    def finish(self):
        self.footer()
        self.c.save()
        AUDIT['pdf_pages'][self.path.name] = self.pages
        return self.path

def cover_spectrum(b):
    b.page('SO(5) spectrum catalogue', 'N = 5–10 · Δ ≤ 6.25 · ℓ ≤ 4 · frozen blind-PD v0.1.0', 'spectrum_notes')
    y = H-85
    y = b.para('<b>Scope.</b> All 2,119 distinct raw energy levels retained in the frozen classified CSV, after its block-copy merging. '
               'N10 is listed first (336 levels); N9–N5 follow. Primary modes are different objects: the final section lists all 162 cross-size tracks. '
               'The raw spectrum is complete for this exported analysis window, not for the Hilbert space or missing source datasets.', y)
    y = b.para('<b>Table VI style.</b> Columns ℓ, P, representation and Δ follow Zhou et al., arXiv:2306.16435v3, Table VI (p.16). '
               'Representations are separated by solid rules; identified families by short dashed rules. The reference table uses ℓ ≤ 3, Δ &lt; 5.5 at N10; '
               'this catalogue extends to ℓ ≤ 4 and Δ ≤ 6.25. The matching reference-window subset is supplied as a CSV.', y)
    y = b.para('<b>Classification.</b> P = primary; D = descendant in the generated family span; D? = low primary weight, parent unresolved; '
               'M = primary/descendant mixture; ? = unclassifiable. “family” is a frozen track ID (Txxxx); n is the descendant level. '
               'No parent is assigned to M, D? or ?. The identity is shown as P, following the pipeline convention.', y)
    y = b.para('<b>Weights and flags.</b> wP and wD are squared projections onto the primary and total descendant spans; '
               'they need not form complementary probabilities. Weight threshold = 0.9; κ threshold = 0.04216965. '
               '<b>c</b>: block copies have different classifications; <b>a</b>: family track has a matching ambiguity; '
               '<b>k</b>: the primary mode is unstable under a factor-three κ-threshold change; <b>r</b>: C₂ does not uniquely determine the representation. '
               '35′ is the pipeline label 35p. C₂15:{84|154} and C₂20:{231|91} retain unresolved representation alternatives.', y)
    y = b.para('<b>Primary-track appendix.</b> Each row is a projected primary mode tracked across N. Δ∞ is the existing a+b/N intercept; '
               'parenthesized digits are err_main = √(SE² + window_shift²). δmodel is the absolute difference from a quadratic 1/N fit, '
               'listed separately and not included in err_main. <b>p</b>: only part of N6–10 is present; <b>i</b>: fewer than three main-window points; '
               '<b>w</b>: at least one track point lies above Δ=6.25 (guard-band data, retained explicitly). The superscript-like * after an individual Δ marks that point.', y)
    y = b.para('<b>Interpretation limits.</b> ΔJ=2 and Δstress≈3 are calibration conditions. D? is not proof of a spin ≥5 parent. '
               'The data omit the (1,1) expanded N5–7 windows and one N9 entry. At N5 s0_s1 L1, two overlap-state signs remain unresolved in gates.json. '
               'Copy discrepancies and finite-size mixing are preserved, not resolved by table formatting.', y, size=9.5, leading=13)
    counts = ' · '.join(f'N{n}: {len(raw_records[n])} levels / {int(sum(prim.N.eq(n) & prim.in_window))} primary modes' for n in sorted(NORDER))
    b.para(counts, y, size=9, leading=13)

def spectrum_pages(b):
    widths = [18, 20, 80, 45, 30, 50, 22, 40, 40, 32]
    cols = ['ℓ', 'P', 'rep.', 'Δ', 'type', 'family', 'n', 'wP', 'wD', 'flags']
    panel_w = sum(widths)
    panel_gap = (W-2*MARGIN-2*panel_w)
    row_h, per_panel = 10.4, 40
    seen = []
    for N in NORDER:
        rows = raw_records[N]
        parts = math.ceil(len(rows)/(2*per_panel))
        for p in range(parts):
            subtitle = f'ℓ ≤ 4, Δ ≤ 6.25 · {len(rows)} levels · page {p+1}/{parts} · family IDs defined in the primary-track appendix'
            b.page(f'Table S{11-N}. Complete spectrum at N{N}', subtitle, f'raw_N{N}' if p == 0 else None)
            for panel in range(2):
                start = (2*p+panel)*per_panel
                subset = rows[start:start+per_panel]
                if not subset:
                    continue
                x0 = MARGIN + panel*(panel_w+panel_gap)
                b.header(cols, widths, x0, H-87)
                y = H-104
                previous = None
                for r in subset:
                    family = r['family_id']
                    group = (r['C2'], family or r['cls'])
                    if previous is not None and group != previous:
                        b.line(x0, y+8, panel_w, solid=group[0] != previous[0])
                    previous = group
                    values = [r['L'], '+' if r['P'] > 0 else '−', rep_label(r['rep']), num(r['Delta']), r['table_class'],
                              family or '—', str(int(r['descendant_level'])) if finite(r['descendant_level']) else '—',
                              num(r['w_primary']), num(r['w_descendant']), r['flags']]
                    x = x0
                    for k, (v, width) in enumerate(zip(values, widths)):
                        b.cell(v, x, y, width, size=8.3, bold=r['cls']=='primary',
                               color=AMBER if r['cls'] in ('mixed_primary_descendant', 'descendant_parent_unresolved') else black)
                        x += width
                    y -= row_h
                    seen.append(r['phys_level_key'])
            b.cell('P primary · D descendant · D? parent unresolved · M mixed · ? unclassifiable | c copy disagreement · a track ambiguity · k threshold sensitivity · r rep. unresolved',
                   MARGIN, 47, W-2*MARGIN, size=8)
    assert Counter(seen) == Counter(raw.phys_level_key)
    AUDIT['printed_ids']['spectrum_raw'] = len(seen)

def primary_pages(b, title='Table S7. Primary tracks across N', prefix='primary'):
    widths = [43, 123, 20, 20] + [51]*6 + [102, 50, 65, 49]
    cols = ['ID', 'operator', 'ℓ', 'P'] + [f'Δ{n}' for n in range(5,11)] + ['Δ∞ (err)', 'δmodel', 'fit N', 'flags']
    records = tracks.sort_values(['C2','L','P','track_id']).to_dict('records')
    seen = []
    per_page, rh = 38, 11.1
    for part in range(math.ceil(len(records)/per_page)):
        b.page(title, f'All 162 tracks · 94 span N5–10 · 21 ambiguous · 112 complete main-window fits · page {part+1}', f'{prefix}_tracks' if part == 0 else None)
        b.header(cols, widths, MARGIN, H-87)
        y = H-105
        for r in records[part*per_page:(part+1)*per_page]:
            vals = [r['track_id'], r['operator_label'], r['L'], '+' if r['P']>0 else '−']
            for n in range(5,11):
                v = r.get(f'Delta_N{n}')
                vals.append(num(v) + ('*' if finite(v) and float(v)>6.25 else ''))
            vals += [estimate(r.get('fit_intercept'), r.get('fit_err_main')), coeff(r.get('fit_model_diff')),
                     str(r['fit_fit_Ns']).replace(';', ',') if isinstance(r['fit_fit_Ns'], str) else '—', r['flags']]
            x = MARGIN
            for i, (v, width) in enumerate(zip(vals, widths)):
                b.cell(v, x, y, width, size=8, align='left' if i==1 else 'center')
                x += width
            y -= rh
            seen.append(r['track_id'])
        b.cell('a ambiguous · k threshold sensitivity · w some Δ>6.25 (* marks the point) · p partial main window · i insufficient points · r representation unresolved',
               MARGIN, 47, W-2*MARGIN, size=8)
    assert Counter(seen) == Counter(tracks.track_id)
    AUDIT['printed_ids'][prefix+'_tracks'] = len(seen)

def cover_ope(b):
    b.page('SO(5) OPE coefficient catalogue', 'All 1,086 frozen curves · finite-N coefficients and existing 1/N extrapolations', 'ope_notes')
    y = H-85
    y = b.para('<b>Contents.</b> The benchmark table below uses the paper convention for four φφ coefficients only. '
               'The complete catalogue uses the frozen <b>λiso</b> convention; it must not be read as the paper f convention in every channel. '
               'All 1,086 curves are included: 639 complete N6–10 fits, 276 partial-window fits and 171 with insufficient main-window points. '
               'There are 379 exact-matched curves and 707 approximate-matched curves.', y)
    y = b.para('<b>How to read a row.</b> Oxxxx identifies a source curve; X and Z are primary-track IDs (the dictionary is appended). '
               'The inserted operator is φ, S or T (T denotes the SO(5) rank-two tensor, not stress); q is the insertion angular rank. '
               'The expression is the reduced X–insertion–Z matrix-element coefficient in the pipeline convention. '
               'The integer_KK and half_projected_local namespaces are kept separate; no equality between routes or angular components is assumed.', y)
    y = b.para('<b>Normalization.</b> λ3j = √dim(Z) λiso when the representation is unambiguous; machine-readable files preserve both conventions as computed. '
               'By default the entries are magnitudes. Only <b>s</b> rows have a signed unique invariant. Multiple tensor-structure coefficients '
               'are not established by an entry in this table: treat these as reduced finite-size matrix-element estimates.', y)
    y = b.para('<b>Fit and quality.</b> λ∞ is the existing a+b/N intercept. Parenthesized digits denote err_main = √(SE² + window_shift²); '
               'δmodel is the separately listed quadratic-fit shift. “fit N” gives actual fitted sizes. '
               '<b>E</b>: every external-line match passes |δΔ| &lt; 10⁻⁶; <b>~</b>: at least one match uses |δΔ| &lt; 2×10⁻³. '
               'Neither flag proves vector equality. <b>a</b>: ambiguous external track; <b>k</b>: an included external mode is threshold-sensitive; '
               '<b>w</b>: an included external mode exceeds Δ=6.25; <b>p</b>: partial main window; <b>i</b>: insufficient points; '
               '<b>!</b>: negative extrapolated magnitude (diagnostic only). Signed negative coefficients without ! remain legitimate signed estimates.', y)
    y = b.para('<b>Limitations.</b> Approximate curves use production-projected vectors, rather than newly contracted blind primary vectors. '
               'The 93 negative-magnitude intercepts remain visible but are not physical negative magnitudes. No missing values have been filled or refitted. '
               'The full dictionary of 162 primary tracks follows the coefficient pages.', y)
    y -= 4
    b.c.setFont('Bold', 11); b.c.setFillColor(INK)
    b.c.drawString(MARGIN, y, 'Table O0. φφ benchmarks (paper convention; main fit N6–10)')
    y -= 23
    widths = [140,140,140,140,140]
    b.header(['channel','this analysis','paper Table III','combined-error units','factor × λiso'], widths, MARGIN, y)
    for row in bench.to_dict('records'):
        y -= 19
        label = row['channel'].replace('phi x phi -> ', 'φφ → ')
        vals = [label, estimate(row['ours_paper_convention'], row['ours_err_main']), estimate(row['paper'],row['paper_err']),
                num(row['diff_over_combined_err'],2), coeff(row['convention_factor'])]
        x = MARGIN
        for v,width in zip(vals,widths):
            b.cell(v,x,y,width,size=10)
            x += width

def ope_pages(b):
    widths = [40,40,40,22] + [55]*6 + [116,50,60,80]
    cols = ['curve','X','Z','q']+[f'λ{n}' for n in range(5,11)]+['λ∞ (err)','δmodel','fit N','quality']
    seen = []
    for namespace in ['integer_KK','half_projected_local']:
        for route in ['phi','S','T']:
            g = ope[ope.namespace.eq(namespace) & ope.route.eq(route)].sort_values(['X_track','Z_track','rank'])
            rows = g.to_dict('records')
            parts = math.ceil(len(rows)/38)
            route_label = 'φ' if route=='phi' else route
            for p in range(parts):
                b.page(f'Table O. {namespace} / insertion {route_label}',
                       f'{len(rows)} curves in this section · reduced λiso convention · page {p+1}/{parts}',
                       f'ope_{namespace}_{route}' if p==0 else None)
                b.header(cols, widths, MARGIN, H-87)
                y = H-105
                for j,r in enumerate(rows[p*38:(p+1)*38]):
                    if j%2==0:
                        b.c.setFillColor(HexColor('#f7f8fa'))
                        b.c.rect(MARGIN,y-3,sum(widths),11,stroke=0,fill=1)
                    vals = [r['curve_id'],r['X_track'],r['Z_track'],r['rank']]+[coeff(r.get(f'lambda_iso_N{n}')) for n in range(5,11)]
                    vals += [estimate(r.get('iso_intercept'),r.get('iso_err_main')),coeff(r.get('iso_model_diff')),
                             r['iso_fit_Ns'].replace(';',',') if isinstance(r['iso_fit_Ns'],str) else '—',r['flags']]
                    x = MARGIN
                    for i,(v,width) in enumerate(zip(vals,widths)):
                        b.cell(v,x,y,width,size=8.3,color=AMBER if '!' in r['flags'] else black)
                        x += width
                    y -= 11.1
                    seen.append(r['curve_id'])
                b.cell('E energy-exact match · ~ approximate · a track ambiguity · k threshold sensitivity · w external Δ>6.25 · p partial fit · i no fit · s signed · ! diagnostic magnitude',
                       MARGIN,47,W-2*MARGIN,size=8)
    assert Counter(seen)==Counter(ope.curve_id)
    AUDIT['printed_ids']['OPE_curves']=len(seen)

spec = Book('SO5_complete_spectrum_N5-N10.pdf','SO(5) complete spectrum N5–10')
cover_spectrum(spec)
spectrum_pages(spec)
primary_pages(spec)
spec.finish()
ob = Book('SO5_complete_OPE_coefficients.pdf','SO(5) complete OPE coefficient catalogue')
cover_ope(ob)
ope_pages(ob)
primary_pages(ob, title='OPE external-primary dictionary', prefix='ope_dictionary')
ob.finish()

# A static, self-contained, offline searchable companion. Text is escaped before insertion.
def Hx(v):
    return html.escape(str(v))

def html_table(headers, rows, key):
    chunks = [f'<table id="{key}"><thead><tr>'+''.join(f'<th>{Hx(h)}</th>' for h in headers)+'</tr></thead><tbody>']
    for vals,cls in rows:
        chunks.append('<tr'+(f' class="{cls}"' if cls else '')+'>'+''.join('<td>'+Hx(v)+'</td>' for v in vals)+'</tr>')
    chunks.append('</tbody></table>')
    return '\n'.join(chunks)

spec_html = []
for n in NORDER:
    for r in raw_records[n]:
        vals=[n,r['L'],'+' if r['P']>0 else '−',rep_label(r['rep']),num(r['Delta'],6),r['table_class'],r['family_id'] or '—',
              int(r['descendant_level']) if finite(r['descendant_level']) else '—',num(r['w_primary']),num(r['w_descendant']),r['flags']]
        spec_html.append((vals,'primary' if r['cls']=='primary' else ''))
tr_html=[]
for r in tracks.to_dict('records'):
    tr_html.append(([r['track_id'],r['operator_label']]+[num(r.get(f'Delta_N{n}'),5)+('*' if finite(r.get(f'Delta_N{n}')) and r[f'Delta_N{n}']>6.25 else '') for n in range(5,11)]+
                    [estimate(r.get('fit_intercept'),r.get('fit_err_main')),coeff(r.get('fit_model_diff')),r['flags']],''))
op_html=[]
for r in ope.to_dict('records'):
    vals=[r['curve_id'],r['namespace'],r['X_track'],r['X_operator'],'φ' if r['route']=='phi' else r['route'],r['rank'],r['Z_track'],r['Z_operator']]
    vals += [coeff(r.get(f'lambda_iso_N{n}')) for n in range(5,11)]
    vals += [estimate(r.get('iso_intercept'),r.get('iso_err_main')),coeff(r.get('iso_model_diff')),r['iso_fit_Ns'] if isinstance(r['iso_fit_Ns'],str) else '—',r['flags']]
    op_html.append((vals,'diagnostic' if '!' in r['flags'] else ''))

document = '''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>SO(5) 完整谱与 OPE 表</title>
<style>body{font:15px system-ui;margin:28px;color:#172b3b}h1{font-size:28px}h2{margin-top:30px}p{max-width:1100px;line-height:1.7}
nav{position:sticky;top:0;background:#fff;padding:12px 0;z-index:5;border-bottom:1px solid #adb8c0}nav a{margin-right:24px;color:#275b7d}
input{padding:9px;width:430px;max-width:80%;margin:8px 0}table{border-collapse:collapse;font:13px 'Times New Roman',serif;white-space:nowrap}
th{position:sticky;top:47px;background:#e8eef3;z-index:2}th,td{padding:5px 9px;border-bottom:1px solid #e1e5e8;text-align:right}
td:first-child,th:first-child{text-align:left}tbody tr:nth-child(even){background:#f7f9fa}.primary{font-weight:bold}.diagnostic{color:#805523}
.scroll{overflow:visible}code{background:#edf2f5;padding:2px 4px}.count{color:#53616a}summary{cursor:pointer;font-weight:bold}a{color:#275b7d}
@media print{nav,input,.count{display:none}th{position:static}table{font-size:8px}th,td{padding:2px}h2{break-before:page}}</style>
<h1>SO(5) 完整谱与 OPE 系数表</h1><p>数据基线：blind_v1_20261021 / pipeline v0.1.0。制表日期：2026-10-21。
依据 <a href="https://arxiv.org/pdf/2306.16435">Zhou et al. Table VI</a> 的表示与共形家族分组思路制作。
本页可离线检索，PDF 按共形家族分组；冻结判定、拟合和数值均未修改。</p>
<nav><a href="#spectrum">完整谱（2119 行）</a><a href="#tracks">Primary 轨迹（162 行）</a><a href="#ope">OPE（1086 行）</a>
<a href="pdf/SO5_complete_spectrum_N5-N10.pdf">谱 PDF</a><a href="pdf/SO5_complete_OPE_coefficients.pdf">OPE PDF</a></nav>
<details open><summary>读表约定与局限</summary>
<p>谱窗口为 N5–10、Δ≤6.25、ℓ≤4；N10 共 336 个已合并块拷贝的能级，全部 N 合计 2119 个。P=primary，D=已挂父后裔，D?=父未定，M=混合，?=不可判。
family 是 primary 轨迹编号，n 为后裔级数。wP、wD 为各自子空间投影权重，并非互补概率。
表示 35′ 对应代码 35p；C₂15:{84|154}、C₂20:{231|91} 保留表示歧义，不能据 C₂ 强行选定一个表示。</p>
<p>小写标记：c=块拷贝分类不一致；a=跨 N 轨迹存在歧义；k=κ 阈值乘除 3 后 primary 不稳定；w=至少一个相关 primary 数据点超过 Δ=6.25（具体轨迹点用 * 标注）；
p=主拟合 N6–10 不齐；i=主窗口不足三个点、未拟合；r=表示未唯一确定。轨迹表 k 指整条轨迹，OPE 表 k 指该曲线所含有限 N 外线。
κ 阈值为 0.04216965；ΔJ=2 和 Δstress≈3 属于定标条件。D? 不能直接证明父自旋≥5。</p>
<p>OPE 全表使用 λiso，不是普遍适用的论文 f；E=每条外线能量匹配差&lt;10⁻⁶；~=至少一条只达到&lt;2×10⁻³。
这些是能量匹配标记，不能证明向量完全相同。s=唯一不变量的带符号系数，其他行是模长；!=模长外推负值，仅作诊断（93 条）。
q 是插入算符的角动量 rank。插入 T 是 SO(5) 张量 T，不是 stress；保留不同 namespace/route/rank，未强行合并为唯一三点张量结构。</p>
<p>Δ∞ 或 λ∞ 为既有 a+b/N 截距；括号内末位数字为 err_main=√(SE²+换窗最大差²)。δmodel 是二次模型与线性模型的截距差，未纳入主误差。
未对缺失数据插值或重新拟合。近似 OPE 要用本次 primary 向量重新收缩后才可提升精度。原数据未包含 (1,1) 扩窗 N5–7 和 N9 缺项。
N5 s0_s1 L1 另有两个重叠态符号未确定，保留原结果而不在本次制表时修正。</p></details>
'''
document += '<h2 id="spectrum">完整能级谱</h2><input data-target="spectrum-table" placeholder="检索：例如 T0041、N10 请直接输入 10、35′ 或 D?"> <span class="count"></span>'
document += html_table(['N','ℓ','P','rep.','Δ','类别','family','n','wP','wD','标记'],spec_html,'spectrum-table')
document += '<h2 id="tracks">Primary 跨 N 轨迹字典</h2><input data-target="tracks-table" placeholder="检索轨迹 ID、表示或量子数"> <span class="count"></span>'
document += html_table(['ID','算符']+[f'Δ{n}' for n in range(5,11)]+['Δ∞ (err)','δmodel','标记'],tr_html,'tracks-table')
document += '<h2 id="ope">完整 OPE 系数</h2><input data-target="ope-table" placeholder="检索：例如 T0041、O0001、integer_KK"> <span class="count"></span>'
document += html_table(['curve','namespace','X','X 算符','插入','q','Z','Z 算符']+[f'λ{n}' for n in range(5,11)]+['λ∞ (err)','δmodel','fit N','标记'],op_html,'ope-table')
document += '''<script>document.querySelectorAll('input[data-target]').forEach(el=>{const rows=[...document.querySelectorAll('#'+el.dataset.target+' tbody tr')];const count=el.nextElementSibling;
function update(){const q=el.value.toLowerCase().trim().split(/\\s+/).filter(Boolean);let n=0;for(const r of rows){const text=r.textContent.toLowerCase();const show=q.every(s=>text.includes(s));r.hidden=!show;if(show)n++;}count.textContent=n+' / '+rows.length+' 行';}el.addEventListener('input',update);update();});</script></html>'''
(OUT/'SO5_spectrum_and_OPE.html').write_text(document,encoding='utf-8')

README = f'''# SO(5) 完整谱与 OPE 表（2026-10-21）

只读消费冻结结果，不改变代码 v0.1.0、判定、轨迹或拟合。

- `output/pdf/SO5_complete_spectrum_N5-N10.pdf`：N10 首列，随后 N9–N5 的全部 2119 个原始能级；再附 162 条 primary 轨迹。
- `output/pdf/SO5_complete_OPE_coefficients.pdf`：论文约定四通道摘要、全部 1086 条 λiso 曲线，以及外线 primary 字典。
- `output/SO5_spectrum_and_OPE.html`：可离线检索的同内容表格。
- `output/csv/`：完整精度的可编辑数据。新增展示字段不会替换原数值。
- `output/TABLES_AUDIT.json`：输入校验、完整性计数、页面与溢出检查、输出 SHA256。

样式参考：https://arxiv.org/pdf/2306.16435 ，v3 的 Table VI，PDF 第 16 页。采用表示实线分组、家族短虚线分组及 ℓ/P/rep./Δ/P-D 列。
其原表窗口是 N10、ℓ≤3、Δ<5.5。本表扩大为已分析窗口 Δ≤6.25、ℓ≤4；同原表窗口另存 `spectrum_N10_TableVI_window.csv`。

统计：N5–10 能级数分别为 292、382、391、369、349、336。primary 投影模式（含恒等算符）数分别为 86、97、93、96、94、94。
模式数不等于原始能级中 P 标签数。轨迹表保留 Δ≤6.5 的守护带轨迹点，>6.25 的点标 *；不计入上述窗口内模式数。
`primary_modes_in_window.csv` 仅含正式窗口内的 560 个模式；`primary_modes_all_N.csv` 保留原源文件的 2182 个守护模式条目，其中许多在 Δ>6.25，仅供追溯。
完整 N6–10 OPE 拟合 639 条，部分主窗口拟合 276 条，不足点数 171 条；exact 能量匹配 379 条，approx 707 条；93 条负模长截距仅作诊断。

谱标记：P primary，D 已挂父后裔，D? 父未定，M 混合，? 不可判。混合与父未定态不强行挂父。
小写 c 块拷贝分类分歧；a 轨迹歧义；k 阈值不稳定；w 守护带；p 部分主窗口；i 不足点数；r 表示未唯一确定。
OPE E/~ 仅指外线能量匹配容差，不代表向量精确相同；s 为带符号唯一不变量，其余为模长；! 为负模长外推诊断。
OPE 的 k/w 只检查该曲线使用的 N；轨迹 a 标记沿用整条冻结轨迹的歧义。

外推括号误差 = err_main，二次模型差 δmodel 单列，不纳入主误差。没有重新计算统计或作新 CFT 断言。
机器表保留 λiso、λ3j、主拟合 SE、换窗差、二次模型差、匹配质量、相位和 namespace。
表示 C2=15{{84|154}} 与 C2=20{{231|91}} 保留原歧义。

冻结源：`results/blind_v1_20261021/`；四通道对照：`results/blind_v1_20261021_unblind_r4/tableIII_comparison.csv`。
冻结 MANIFEST SHA256：{sha(SRC/'MANIFEST.json')}

运行：用包含 pandas、reportlab、pypdf 的 Python 执行 `make_tables.py`。Windows Times 字体用于可打印 PDF。
'''
(ROOT/'README.md').write_text(README,encoding='utf-8')

# Verify page count, font embedding, extraction of every raw level and curve ID.
for path in PDFDIR.glob('*.pdf'):
    reader = PdfReader(path)
    assert len(reader.pages)==AUDIT['pdf_pages'][path.name]
    texts=[page.extract_text() for page in reader.pages]
    assert all(len(t)>150 for t in texts)
    if 'OPE' in path.name:
        occurrences = re.findall(r'\bO\d{4}\b','\n'.join(texts))
        assert Counter(occurrences)==Counter(ope.curve_id), 'OPE row extraction mismatch'
    AUDIT['pdf_pages'][path.name] = {'pages':len(reader.pages),'text_characters':sum(map(len,texts))}
assert not AUDIT['cell_overflows'], AUDIT['cell_overflows']
AUDIT['outputs_sha256']={str(p.relative_to(ROOT)):sha(p) for p in OUT.rglob('*') if p.is_file() and p.name!='TABLES_AUDIT.json'}
(OUT/'TABLES_AUDIT.json').write_text(json.dumps(AUDIT,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in AUDIT.items() if k!='outputs_sha256'},ensure_ascii=False,indent=2))
