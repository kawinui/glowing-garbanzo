#!/usr/bin/env python3
"""M14 report builder: every number in results/M14_tables.md and REPORT_M14_OH8_UNPOLARIZED_BKL.md is read from
results/M14_results.json (no number is typed by hand).

placeholders in M14_report_template.md
  {{v:KEY|FMT}}   value of results[KEY]; nested access with '/', e.g. {{v:p4.cmb/fp2/Om_s_crit|%.3e}}
  {{t:NAME}}      a generated table (the same tables are written to results/M14_tables.md)
  {{x:NAME}}      a generated sentence whose wording depends on the results (verdict, answers, limits)
"""
import json, math, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.environ.get('M14_RESULTS', os.path.join(HERE, 'results', 'M14_results.json'))
TPL = os.path.join(HERE, 'M14_report_template.md')
OUT_T = os.environ.get('M14_TABLES_OUT', os.path.join(HERE, 'results', 'M14_tables.md'))
OUT_R = os.environ.get('M14_REPORT_OUT', os.path.join(HERE, 'REPORT_M14_OH8_UNPOLARIZED_BKL.md'))
R = json.load(open(RES))
MISSING = []
CLS_TH = {'GS': 'GS', 'SP': 'SP', 'PARTIAL': 'PARTIAL', 'KT': 'KT', 'CRASH': 'CRASH', 'INFEASIBLE': 'INFEAS.', 'ERROR': 'ERROR'}
PRED_TH = {'GS': 'GS → ไม่ใช่ GS (Ω_σ^max(end) ≥ 10⁻⁴)', 'fs95': 'f_s ≥ 0.95 → < 0.95 (ขอบ SP/PARTIAL)',
           'notKT': 'ไม่ใช่ KT → KT (f_K ≥ 0.5)'}


def get(key, default=None):
    parts = key.split('/')
    v = R.get(parts[0], None)
    for p in parts[1:]:
        if isinstance(v, dict):
            v = v.get(p, None)
        elif isinstance(v, list):
            try:
                v = v[int(p)]
            except (ValueError, IndexError):
                v = None
        else:
            v = None
    if v is None:
        MISSING.append(key)
        return default
    return v


def f(x, fmt='%.4g'):
    if x is None:
        return 'n/a'
    if isinstance(x, bool):
        return 'ใช่' if x else 'ไม่'
    if isinstance(x, int):
        return str(x)
    if isinstance(x, float):
        if x != x:
            return 'n/a'
        return fmt % x
    if isinstance(x, (list, tuple)):
        return '[' + ', '.join(f(y, fmt) for y in x) + ']'
    if isinstance(x, dict):
        return '; '.join('%s = %s' % (k, f(v, fmt)) for k, v in x.items())
    if isinstance(x, str) and x.strip().lower() == 'nan':
        return 'n/a'
    return str(x)


def _esc(s):
    return re.sub(r'(?<!\\)\|', r'\\|', s)


def table(head, rows):
    out = ['| ' + ' | '.join(_esc(h) for h in head) + ' |', '|' + '|'.join(['---'] * len(head)) + '|']
    for r in rows:
        out.append('| ' + ' | '.join(_esc(c) if isinstance(c, str) else _esc(f(c)) for c in r) + ' |')
    return '\n'.join(out)


def ok_mark(b):
    return 'n/a' if b is None else ('✅ ผ่าน' if b else '❌ ไม่ผ่าน')


def reg(k):
    return get('ref.' + k)


def thr(fam, pred):
    return get('p2.thr.%s.%s' % (fam, pred), {}) or {}


def thr_s(fam, pred, fmt='%.4f'):
    t_ = thr(fam, pred)
    st = t_.get('status', '')
    if t_.get('thr') is not None and 'bisected' in st:
        return '%s [%s, %s]' % (f(t_['thr'], fmt), f(t_.get('lo'), fmt), f(t_.get('hi'), fmt))
    if 'above grid' in st:
        return '> %s (ทุกจุดในกริดผ่าน)' % f(t_.get('grid_lo'), '%.3g')
    if 'below grid' in st:
        return '< %s (จุดแรกของกริดไม่ผ่าน)' % f(t_.get('grid_hi'), '%.3g')
    return f(t_.get('thr'), fmt) + (' (%s)' % st if st else '')


# ------------------------------------------------------------------------------------------ tables
CRIT_TH = {
    'SymPy residual 0 (all identities, canonical + DBI + geometry + Weyl)': 'SymPy residual = 0 (ทุกเอกลักษณ์: canonical + DBI + geometry + Weyl)',
    '40-digit pointwise check < 1e-38': 'ตรวจรายจุดด้วยความแม่นยำ 40 หลัก: residual < 10⁻³⁸',
    'Benchmark 1A homogeneous limit rel. diff < 1e-10': 'Benchmark 1A: homogeneous limit, rel. diff < 10⁻¹⁰',
    'Benchmark 1B polarized suppression boundary: Phase 3 value 0.263 reproduced at some window Delta tau in [2, 20]':
        'Benchmark 1B: ขอบ suppression 0.263 ของ Phase 3 ถูก reproduce ที่หน้าต่าง Δτ หนึ่งใน [2, 20]',
    'Benchmark 1B polarized Kasner-trapped threshold (f_K >= 0.5) vs Phase 3 (|diff| <= 0.03)':
        'Benchmark 1B: ขอบ Kasner-trapped (f_K ≥ 0.5) เทียบ Phase 3 (|Δ| ≤ 0.03)',
    'Benchmark 1C vacuum unpolarized spike (v* > 1 kept, v -> 2 - v elsewhere)':
        'Benchmark 1C: vacuum unpolarized spike (v* > 1 คงอยู่, ที่อื่น v → 2 − v)',
    '4-resolution convergence of max_t ||H||_2, ||M||_2 (order >= 3 above the round-off / time-step floor)':
        'การลู่เข้า 4 ความละเอียดของ max_τ ‖H‖₂, ‖M‖₂ (อันดับ ≥ 3 เหนือ floor ของ round-off / time step)',
    'Initial data constraint-consistent (< 1e-11)': 'ข้อมูลเริ่มต้นสอดคล้อง constraint (< 10⁻¹¹)',
    'Free-evolution constraints monitored (no projection), max |H|_inf, |M|_inf':
        'ติดตาม constraint ระหว่าง free evolution (ไม่มี projection): max ‖H‖_∞, ‖M‖_∞',
    'Unpolarized GS basin not reduced vs polarized (tolerance 0.01)': 'basin GS ของ unpolarized ไม่หดเมื่อเทียบ polarized (ค่าคลาดเคลื่อน 0.01)',
    'No spec-literal spike-punctured unpolarized run (apex Omega_sigma >= 0.3 or curvature not suppressed)':
        'ไม่มี SPIKE-PUNCTURED ตามนิยาม spec ใน unpolarized (apex Ω_σ ≥ 0.3 หรือความโค้งไม่ถูกกด)',
    'DBI comparison (c = 5)': 'เปรียบเทียบ DBI กับ canonical (c = 5)',
    'FP-1 & FP-2: every pixel of the GS / near-critical profiles crosses the bounce':
        'FP-1 & FP-2: ทุก pixel ของโปรไฟล์ GS / near-critical ข้าม bounce',
    'Worst spike pixel: no local fold / cusp / superluminality (all mapped cases)':
        'worst spike pixel: ไม่มี local fold / cusp / superluminality (ทุกเคสที่ map)',
    'CMB |beta| < 4.5e-9 for the GS / near-critical profiles': 'CMB |β| < 4.5×10⁻⁹ สำหรับโปรไฟล์ GS / near-critical',
    'Spike apex vs background e-folds |delta(Delta ln a)| < 1e-5 (GS / near-critical profiles)':
        'e-fold ข้าม bounce: apex เทียบพื้นหลัง |δ(Δ ln a)| < 10⁻⁵ (GS / near-critical)',
    '3+1D honesty: 1+1D + ultralocal Bianchi IX do not capture 3D twists or colliding spikes':
        'ความซื่อสัตย์ต่อขอบเขต 3+1D: 1+1D + ultralocal Bianchi IX ไม่ครอบคลุม 3D twist และ spike ที่ชนกัน',
    'Local bounce failure not over a wider amplitude range than polarized (onset of fold / cusp / superluminality)':
        'local bounce failure (fold / cusp / superluminality) ไม่เกิดในช่วงแอมพลิจูดที่กว้างกว่า polarized',
}


def T_score():
    rows = []
    for i, s in enumerate(get('p5.scorecard', []) or []):
        v = s.get('value')
        if isinstance(v, float):
            vs = f(v, '%.3e')
        elif isinstance(v, list) and v and isinstance(v[0], (list, tuple)):
            vs = '; '.join(' '.join(f(y, '%.3g') for y in x) for x in v)
        elif isinstance(v, dict):
            vs = '; '.join('%s: %s' % (k, f(x, '%.3e') if isinstance(x, float) else (f(x) if not isinstance(x, dict) else
                           ', '.join('%s %s' % (a, b) for a, b in x.items()))) for k, x in v.items())
        else:
            vs = f(v, '%.3e')
        rows.append([i + 1, CRIT_TH.get(s['criterion'], s['criterion']), ok_mark(s['ok']), vs, s.get('note', '')])
    return table(['#', 'เกณฑ์', 'ผล', 'ค่า (จาก JSON)', 'หมายเหตุ'], rows)


def T_proofs():
    rows = []
    sy = get('p1.sympy', {}) or {}
    for blk, res in sy.items():
        for nm, v in res.items():
            rows.append(['SymPy (%s)' % blk, nm, 'residual = 0' if v['zero'] else 'residual ≠ 0 (%d terms)' % v['nterms'],
                         ok_mark(v['zero'])])
    mp_ = get('p1.mp40', {}) or {}
    agg = {}
    for key, vals in mp_.items():
        kin, pt, shell = key.split('.')
        w = max((x for k, x in vals.items() if k != 'W2_value'), default=None)
        agg.setdefault((kin, shell), []).append(w)
    for (kin, shell), ws in sorted(agg.items()):
        rows.append(['mpmath 40 หลัก (%s, %s)' % (kin, 'on-shell' if shell == 'onshell' else 'off-shell'),
                     '%d จุด generic: max |residual|' % len(ws), f(max(ws), '%.2e'), ok_mark(max(ws) < 1e-38)])
    return table(['ชุดตรวจ', 'เอกลักษณ์ / สมการ', 'ผล', 'สถานะ'], rows)


def T_1A():
    rows = []
    for c in (4, 5):
        for dt in ('0.001', '0.0005'):
            d = get('p1.1A.c%d.dt%s' % (c, dt), {}) or {}
            rows.append([c, dt, f(d.get('tau_end'), '%g'), f(d.get('Sig2_end_ode'), '%.10e'), f(d.get('Sig2_end_pde'), '%.10e'),
                         f(d.get('rel'), '%.2e'), f(d.get('rel_field'), '%.2e'), f(d.get('slope_ode'), '%.4f'),
                         f(d.get('slope_attr'), '%.4f'), f(d.get('CH_end'), '%.1e'), f(d.get('CM_end'), '%.1e')])
    return table(['c', 'Δτ_max', 'τ_end', 'Σ²(end) DOP853', 'Σ²(end) PDE', 'rel. diff', 'rel. diff (ทุกฟิลด์)',
                  'd ln Ω_σ/dτ (ODE)', '12/c² − 2', '‖C_H‖_∞(end)', '‖C_M‖_∞(end)'], rows)


def T_1B():
    t_ = get('p1.1B.thr', {}) or {}
    rows = []
    for T in ('2', '4', '6', '8', '12', '16', '20'):
        rows.append(['ขอบ suppression ≥ 100× ที่ Δτ = %s' % T, f(t_.get('supp100.T%s' % T), '%.4f'),
                     'Phase 3: Ω_σ^max,0 ≤ %s' % f(reg('p3.oh8.sup_max'), '%.3f')])
    rows.append(['ขอบ GS (Ω_σ^max(τ=20) < 10⁻⁴)', f(t_.get('GS'), '%.4f'), ''])
    rows.append(['ขอบ f_s ≥ 0.95', f(t_.get('fs95'), '%.4f'), ''])
    rows.append(['ขอบ KT (f_K ≥ 0.5, นิยามตาม spec)', f(t_.get('KT'), '%.4f'),
                 'Phase 3: ≥ %s' % f(reg('p3.oh8.trapped_min'), '%.2f')])
    rows.append(['ขอบ "worst pixel ค้าง Kasner" (Ω_σ^max(end) ≥ 0.3)', f(t_.get('KT_worst'), '%.4f'), 'การอ่านแบบที่สอง (ไม่ใช่เกณฑ์ผ่าน)'])
    rows.append(['หน้าต่าง Δτ ที่ขอบ suppression = 0.263', f(get('p1.1B.window_match_sup'), '%.3f'), 'Phase 3 sup_max'])
    out = table(['ปริมาณ (polarized, c = 4)', 'M14', 'อ้างอิง'], rows)
    cw = get('p1.1B.cls_windows', {}) or {}
    if cw:
        rr = []
        for T, row in cw.items():
            cnt = row.get('counts', {})
            rr.append([T.replace('T', 'Δτ = '), f(row.get('GS'), '%.4f'), f(row.get('fs95'), '%.4f'), f(row.get('notKT'), '%.4f'),
                       '%s/%s/%s/%s' % (cnt.get('GS'), cnt.get('SP'), cnt.get('PARTIAL'), cnt.get('KT'))])
        out += '\n\n' + table(['หน้าต่างจำแนก', 'ขอบ GS', 'ขอบ fs95', 'ขอบ KT', 'จำนวน GS/SP/PARTIAL/KT'], rr)
    cm = get('p1.1B.cons_max', {}) or {}
    out += '\n\nconstraint ของ 1B: ‖C_H‖_∞(0) ≤ %s, ‖C_M‖_∞(0) ≤ %s; ระหว่าง free evolution ‖C_H‖_∞ ≤ %s, ‖C_M‖_∞ ≤ %s' % (
        f(cm.get('CH_inf_0'), '%.1e'), f(cm.get('CM_inf_0'), '%.1e'), f(cm.get('CH_inf'), '%.1e'), f(cm.get('CM_inf'), '%.1e'))
    return out


def T_1C():
    va = get('p1.1C', {}) or {}
    rows = []
    for nm, x in va.items():
        if 'v_spike' not in x:
            rows.append([nm, x.get('status', 'n/a')] + [''] * 10)
            continue
        ca = x.get('cons_at', {})
        rows.append([nm, f(x.get('N')), f(x.get('Sig2_0'), '%.2f'), f(x.get('v0_spike'), '%.4f'), f(x.get('v_spike'), '%.4f'),
                     f(x.get('v_far_max'), '%.4f'), f(x.get('bounce_res_med'), '%.4f'), f(x.get('P_spike_h'), '%.3f'),
                     f(x.get('P_spike_fwhm'), '%.3f'), f(x.get('dist_Qzero'), '%.4f'),
                     f(ca.get('15', ca.get('10', ca.get('5', {}))).get('CH_2'), '%.2e'),
                     f(ca.get('15', ca.get('10', ca.get('5', {}))).get('CM_2'), '%.2e')])
    out = table(['run', 'N', 'Σ²₀', 'v(θ*)₀', 'v(θ*)(end)', 'max v (นอก spike)', 'median |v − (2 − v₀)|', 'ความสูง spike ของ P',
                 'FWHM', '|θ_s − θ(Q_θ = 0)|', '‖C_H‖₂ (τ สุดท้าย)', '‖C_M‖₂ (τ สุดท้าย)'], rows)
    cv = get('p1.1C.conv', {}) or {}
    rr = [[q, f(d.get('values'), '%.6g'), f(d.get('order'), '%.2f')] for q, d in cv.items()]
    out += '\n\n' + table(['ปริมาณ (N = 256 → 2048)', 'ค่า', 'อันดับการลู่เข้า log₂ ratio'], rr)
    dt = get('p1.1C.dt_halving', {}) or {}
    out += '\n\nΔτ → Δτ/2 (N รองสุดท้าย): |Δ ความสูง spike| = %s, |Δ FWHM| = %s, |Δ v_s| = %s; spike ก่อตัว (v_s > 1 ทุก N, v ไกล < 1, ความสูง > 1): %s; ผ่าน 1C: %s' % (
        f(dt.get('dP_h'), '%.1e'), f(dt.get('dfwhm'), '%.1e'), f(dt.get('dv'), '%.1e'), f(get('p1.1C.spike_formed')), f(get('p1.1C.pass')))
    return out


def _cell(s):
    if s is None:
        return '—'
    c = CLS_TH.get(s.get('cls'), s.get('cls'))
    if s.get('max_end') is None:
        return c
    return '%s (%s)' % (c, f(s['max_end'], '%.1e'))


def T_U1():
    runs = get('p2.u1.runs', []) or []
    out = []
    for c in (4.0, 5.0):
        oms = sorted({s['Om0'] for s in runs if s.get('c') == c})
        rows = []
        for o in oms:
            row = ['%.2f' % o]
            for fQ in (0.0, 0.5, 1.0, 2.0):
                cs = [s for s in runs if s.get('c') == c and s.get('Om0') == o and s.get('fQ') == fQ]
                cs.sort(key=lambda s: s.get('seed', 0))
                row.append(' / '.join(_cell(s) for s in cs) if cs else '—')
            rows.append(row)
        out.append('**c = %g** (ช่อง = class (Ω_σ^max ที่ τ = 20) ต่อ seed 1 / seed 2)\n\n' % c +
                   table(['Ω_σ^max,0', 'POL f_Q = 0', 'U1 f_Q = 0.5', 'U1 f_Q = 1', 'U1 f_Q = 2'], rows))
    return '\n\n'.join(out)


def T_U2():
    runs = get('p2.u2.runs', []) or []
    rows = []
    for s in sorted(runs, key=lambda s: (s.get('c', 0), s.get('g0', 0), s.get('v', 0), s.get('Om_star', 0))):
        rows.append([f(s.get('c'), '%g'), f(s.get('v'), '%g'), f(s.get('g0'), '%g'), f(s.get('Om_star'), '%.2f'),
                     CLS_TH.get(s.get('cls'), s.get('cls')), f(s.get('max_end'), '%.2e'), f(s.get('apex_end'), '%.2e'),
                     f(s.get('f_s'), '%.3f'), f(s.get('f_K'), '%.3f'), f(s.get('slope_apex'), '%.3f'), f(s.get('P_spike_h_max'), '%.3f'),
                     f(s.get('n_seeds_v_gt1')), f(s.get('CM_inf_max'), '%.1e')])
    return table(['c', 'v(θ*)', 'Ω_grad,0', 'Ω_σ(θ*),0', 'class', 'Ω_σ^max(end)', 'Ω_σ(θ*)(end)', 'f_s', 'f_K',
                  'd ln Ω_σ(θ*)/dτ (4 τ สุดท้าย)', 'max ความสูง spike ของ P', '# seed v > 1', 'max ‖C_M‖_∞'], rows)


def T_U3():
    fl = get('p2.u3.floor_nominal', []) or []
    rows = [[f(d['c'], '%g'), f(d['Om0'], '%.2f'), f(d['dPhi'], '%.2f'), 'ไม่มีข้อมูลที่สอดคล้อง constraint' if d['floor'] is None
             else f(d['floor'], '%.4f'), 'ได้' if d['feasible'] else 'ไม่ได้ (floor > Ω_σ,0)'] for d in fl]
    out = table(['c', 'Ω_σ^max,0 เป้าหมาย', 'δΦ nominal', 'shear floor max Σ² ที่ GW = 0', 'สร้างได้?'], rows)
    dm = get('p2.u3.dphi_max', []) or []
    rows = [[f(d['c'], '%g'), f(d['Om0'], '%.2f'), f(d.get('dphi_max'), '%.4f'), f(d.get('floor_at_max'), '%.4f')] for d in dm]
    out += '\n\n' + table(['c', 'Ω_σ^max,0', 'δΦ_max (bisection)', 'floor ที่ δΦ_max'], rows)
    runs = get('p2.u3.runs', []) or []
    rows = []
    for s in sorted(runs, key=lambda s: (s.get('c', 0), s.get('Om0', 0), s.get('frac', 0))):
        oa = s.get('offattr') or {}
        rows.append([f(s.get('c'), '%g'), f(s.get('Om0'), '%.2f'), f(s.get('frac'), '%g'), f(s.get('dPhi'), '%.4f'),
                     CLS_TH.get(s.get('cls'), s.get('cls')), f(s.get('max_end'), '%.2e'), f(s.get('f_s'), '%.3f'),
                     f(s.get('shear_floor'), '%.3f'), '[%s, %s]' % (f(oa.get('y2_ratio_min'), '%.3g'), f(oa.get('y2_ratio_max'), '%.3g')),
                     f(oa.get('frac_off2'), '%.2f'), '[%s, %s] (x_att = %s)' % (f(oa.get('x_min'), '%.3f'), f(oa.get('x_max'), '%.3f'),
                                                                           f(oa.get('x_att'), '%.3f'))])
    out += '\n\n' + table(['c', 'Ω_σ^max,0', 'δΦ/δΦ_max', 'δΦ', 'class', 'Ω_σ^max(end)', 'f_s', 'shear floor',
                           'y²/y²_shape (min, max)', 'สัดส่วน pixel นอก ×2', 'x = Φ̇/(√6 H)'], rows)
    return out


def T_DBI_rows():
    runs = get('p2.dbi.runs', []) or []
    rows = []
    for s in sorted(runs, key=lambda s: (s.get('fam', ''), s.get('q_dbi', 0), s.get('Om0', s.get('Om_star', 0)))):
        rows.append([s.get('fam'), f(s.get('q_dbi'), '%g'), f(s.get('Om0', s.get('Om_star')), '%.2f'), CLS_TH.get(s.get('cls'), s.get('cls')),
                     f(s.get('max_end'), '%.2e'), f(s.get('f_s'), '%.3f'), f(s.get('cphi_min_end'), '%.4f'), f(s.get('XL4_max_end'), '%.3f')])
    return table(['family', '|X|/L₄ (ปลายช่วง)', 'Ω_σ^max,0', 'class', 'Ω_σ^max(end)', 'f_s', 'min c_Φ²(end)', 'max |X|/L₄(end)'], rows)


def T_thr():
    rows = []
    for k in sorted(k for k in R if k.startswith('p2.thr.')):
        t_ = R[k]
        fam, pred = k[len('p2.thr.'):].rsplit('.', 1)
        rows.append([fam, PRED_TH.get(pred, pred), thr_s(fam, pred), t_.get('status'), len(t_.get('evals', []) or [])])
    return table(['family', 'ขอบเขต', 'ค่า [bracket]', 'สถานะ', '# การประเมินใน bisection'], rows)


def T_cmp():
    cmpd = get('p2.cmp', {}) or {}
    rows = []
    for c in (4, 5):
        for pred in ('GS', 'fs95', 'notKT'):
            r = cmpd.get('c%d.%s' % (c, pred), {})
            rows.append([c, PRED_TH.get(pred, pred), f(r.get('POL'), '%.4f'), f(r.get('U1_f1'), '%.4f'), f(r.get('U1_f2'), '%.4f'),
                         f(r.get('U2'), '%.4f'), f(r.get('d_f1'), '%+.4f'), f(r.get('d_f2'), '%+.4f'),
                         ', '.join('%s: %s' % (a, r.get(a + '_status')) for a in ('POL', 'U1_f1', 'U1_f2', 'U2') if r.get(a + '_status') != 'bisected') or 'bisected ทั้งหมด'])
    return table(['c', 'ขอบเขต', 'polarized (Q = 0)', 'U1 f_Q = 1', 'U1 f_Q = 2', 'U2 v = 1.5', 'Δ (U1 f1 − POL)', 'Δ (U1 f2 − POL)',
                  'สถานะที่ไม่ใช่ bisection'], rows)


def T_counts():
    cn = get('p2.counts', {}) or {}
    rows = [[g, v.get('GS'), v.get('SP'), v.get('PARTIAL'), v.get('KT'), v.get('CRASH'), v.get('INFEASIBLE'), v.get('ERROR')]
            for g, v in sorted(cn.items())]
    out = table(['กลุ่ม', 'GS', 'SP', 'PARTIAL', 'KT', 'CRASH', 'INFEASIBLE', 'ERROR'], rows)
    sp = get('p2.sp_runs', []) or []
    out += '\n\nrun ที่เป็น SPIKE-PUNCTURED: %d (ในนั้น apex ค้าง Kasner Ω_σ(θ*) ≥ 0.3: %d, เฉพาะ unpolarized: %d)' % (
        len(sp), len(get('p2.sp_strong_runs', []) or []), len(get('p2.sp_strong_runs_unpol', []) or []))
    if sp:
        allr = {s_['name']: s_ for k_ in ('p2.u1.runs', 'p2.u2.runs', 'p2.u3.runs', 'p2.dbi.runs') for s_ in (get(k_, []) or [])}
        rows = []
        for nm in sp[:40]:
            s_ = allr.get(nm, {}) if isinstance(nm, str) else nm
            rows.append([s_.get('name', nm), f(s_.get('max_end'), '%.2e'), f(s_.get('f_s'), '%.4f'), f(s_.get('th_max_end'), '%.3f'),
                         'ใช่' if s_.get('sp_kasner') else 'ไม่', 'ใช่' if s_.get('sp_curv') else 'ไม่'])
        out += '\n\n' + table(['run (SP)', 'Ω_σ^max(end)', 'f_s', 'θ ของจุดสูงสุด', 'apex ≥ 0.3', 'ความโค้งไม่ถูกกด'], rows)
    return out


def T_conv():
    cv = get('p3.conv', {}) or {}
    out = []
    for tag in ('A', 'B'):
        b = cv.get(tag)
        src = get('p3.case_%s' % tag, {}) or {}
        if not b:
            continue
        rows = []
        for i, N in enumerate(b['N']):
            rows.append([N, b['cls'][i], f(b.get('P_spike_h_max', [None] * 9)[i], '%.4f'), f(b['CH_2_max'][i], '%.3e'),
                         f(b['CM_2_max'][i], '%.3e'), f(b['CH_inf_max'][i], '%.3e'), f(b['CM_inf_max'][i], '%.3e'),
                         f(b['wall_s'][i], '%.0f')])
        out.append('**เคส %s** (%s)\n\n' % (tag, src.get('source')) +
                   table(['N', 'class', 'max ความสูง spike ของ P', 'max_τ ‖C_H‖₂', 'max_τ ‖C_M‖₂', 'max_τ ‖C_H‖_∞', 'max_τ ‖C_M‖_∞', 'เวลา (s)'], rows))
        Tk = [k for k in b if k.startswith('T')]
        rr = []
        for T in Tk:
            for q in ('max_Sig2', 'apex_Sig2', 'P_spike_h', 'P_max', 'W2_apex', 'CH_2', 'CM_2'):
                d = b[T].get(q)
                if d:
                    rr.append([T.replace('T', 'τ = '), q, f(d['values'], '%.6e'), f(d['order'], '%.2f')])
        out.append(table(['เวลา', 'ปริมาณ', 'ค่า N = ' + ', '.join(str(n) for n in b['N']), 'อันดับ'], rr))
        dtb = b.get('dt_halving', {})
        rr = [[N_, q, f(d['dt'], '%.6e'), f(d['dt2'], '%.6e'), f(d['rel'], '%.1e')] for N_, blk in dtb.items() for q, d in blk.items()]
        if rr:
            out.append(table(['N', 'ปริมาณ (τ สุดท้าย)', 'Δτ', 'Δτ/2', 'rel. diff'], rr))
    co = get('p5.conv_orders', []) or []
    if co:
        out.append('อันดับการลู่เข้าของ constraint (คู่ความละเอียดสุดท้ายที่อยู่เหนือ floor 10⁻¹⁰):\n\n' + table(
            ['เคส', 'norm', 'ค่า N = 256 → 2048', 'สถานะ', 'ผ่าน (≥ 3 หรือ round-off)'],
            [[c_['case'], c_['q'], f(c_['values'], '%.2e'), c_['status'], ok_mark(c_['ok'])] for c_ in co]))
    return '\n\n'.join(out)


def T_dbi_cmp():
    d = get('p3.dbi', {}) or {}
    rows = []
    for base, blk in d.items():
        can = blk.get('can', {})
        for q in ('0.01', '0.1', '0.5'):
            x = blk.get('q' + q)
            if not x:
                continue
            rows.append([base, q, CLS_TH.get(can.get('cls'), can.get('cls')), CLS_TH.get(x.get('cls'), x.get('cls')),
                         f(can.get('max_end'), '%.3e'), f(x.get('max_end'), '%.3e'), f(blk.get('ratio_max_q' + q), '%.4f'),
                         f(blk.get('ratio_avg_q' + q), '%.4f'), f(x.get('cphi_min_end'), '%.4f'), f(x.get('XL4_max_end'), '%.3f')])
    out = table(['ข้อมูลตั้งต้น', '|X|/L₄ ปลายช่วง', 'class canonical', 'class DBI', 'Ω_σ^max canonical', 'Ω_σ^max DBI',
                 'อัตราส่วน max (DBI/can)', 'อัตราส่วน volume avg', 'min c_Φ²', 'max |X|/L₄'], rows)
    out += '\n\nคำตัดสิน DBI: **%s** (ช่วงอัตราส่วนที่ |X|/L₄ = 0.5: %s)' % (f(get('p3.dbi.verdict')), f(get('p3.dbi.ratio_range_q0.5'), '%.4f'))
    return out


def T_port():
    rows = []
    for nm, lab in (('fp1', 'FP-1'), ('fp2', 'FP-2')):
        v = get('p4.port/' + nm, {}) or {}
        s2 = v.get('s2', {})
        rows.append([lab, f(v.get('xB'), '%.15f'), f(v.get('xB_M13'), '%.15f'), f(v.get('min_pd'), '%.6f'), f(v.get('min_pd_M13'), '%.6f'),
                     f(v.get('min_pd_reldiff'), '%.1e'), f(s2.get('GS_min'), '%.6f'), f(s2.get('FS_min'), '%.6f'),
                     f(s2.get('cs2_min'), '%.5f'), f(s2.get('cs2_max'), '%.5f'), ok_mark(v.get('ok'))])
    out = table(['โมเดล', 'φ_B (M14)', 'φ_B (M13)', 'min φ̇_c (M14)', 'min φ̇_c (M13)', 'rel. diff', 'G_S min', 'F_S min',
                 'c_s² min', 'c_s² max', 'สถานะ'], rows)
    fid = get('p4.fid', {}) or {}
    out += '\n\nfiducial: ' + '; '.join('%s: φ_c(t_B + 20) = %s, Δ ln a(fiducial) = %s' % (
        {'fp1': 'FP-1', 'fp2': 'FP-2'}[k], f(v.get('phi_end'), '%.6f'), f(v.get('dlna_ref'), '%.6f')) for k, v in fid.items())
    out += '; port ผ่าน: %s' % f(get('p4.port.pass'))
    return out


def T_entry():
    pr = get('p4.entry_probes', []) or []
    rows = [[{'fp1': 'FP-1', 'fp2': 'FP-2'}[p['model']], f(p['Om_s'], '%g'), f(p['Om_r'], '%g'), f(p['dF'], '%g'), p.get('cls'),
             f(p.get('beta'), '%.3e')] for p in pr]
    out = table(['โมเดล', 'Ω_σ (entry)', 'Ω_r (entry)', 'δΦ_entry', 'ผล', 'β = Σ(t_B + 20)'], rows)
    et = get('p4.entry_thr', []) or []
    if et:
        out += '\n\nเกณฑ์ที่หาได้ด้วย bisection (12 ขั้น):\n\n' + table(
            ['โมเดล', 'ตัวแปร', 'คงที่', 'ขอบ [ผ่าน, ไม่ผ่าน]', 'ผลที่ฝั่งไม่ผ่าน'],
            [[{'fp1': 'FP-1', 'fp2': 'FP-2'}[t['model']], t['key'], f(t['fixed']), '%s [%s, %s]' % (f(t['thr'], '%.5f'), f(t['lo'], '%.5f'), f(t['hi'], '%.5f')),
              next((e['cls'] for e in reversed(t.get('evals', [])) if not e['ok']), 'n/a')] for t in et])
    return out


def T_cmb():
    rows = []
    for nm, lab in (('fp1', 'FP-1'), ('fp2', 'FP-2')):
        c = get('p4.cmb/' + nm, {}) or {}
        rows.append([lab, f(c.get('k'), '%.4e'), f(c.get('k_spread'), '%.1e'), f(c.get('beta_bound'), '%.4e'), f(c.get('Om_s_crit'), '%.4e'),
                     f(c.get('beta_at_crit'), '%.4e')])
    out = table(['โมเดล', 'k ใน β = k √Ω_σ,entry', 'การกระจายของ k (rel.)', 'ขอบ CMB |β|', 'Ω_σ,entry วิกฤต (CMB)', 'β ที่จุดวิกฤต'], rows)
    rr = []
    for nm, lab in (('fp1', 'FP-1'), ('fp2', 'FP-2')):
        for s in (get('p4.cmb/%s/series' % nm, []) or []):
            rr.append([lab, f(s['Om_s'], '%.0e'), f(s.get('Om_s_exit'), '%.3e'), f(s.get('beta'), '%.4e'), ok_mark(s.get('ok'))])
    out += '\n\n' + table(['โมเดล', 'Ω_σ,entry', 'Ω_σ(t_B + 20)', 'β', 'ข้าม bounce'], rr)
    return out


def T_pixmap():
    pm = get('p4.pixmap', {}) or {}
    rows = []
    for case, d in pm.items():
        head = [case, d.get('source'), f(d.get('n_pix')), f(d.get('Sig2_max'), '%.3e'), f(d.get('Omg_max'), '%.2e'),
                '[%s, %s]' % (f(d.get('dF_min'), '%.4f'), f(d.get('dF_max'), '%.4f')), f(d.get('x_min'), '%.3f')]
        for key, s in (d.get('summary') or {}).items():
            rows.append(head + [key, '%s/%s' % (s.get('n_pass'), s.get('n')), s.get('worst_cls'), f(s.get('min_Dhat_min'), '%.4f'),
                                f(s.get('min_pd_min'), '%.5f'), f(s.get('cs2_max'), '%.6f'), f(s.get('beta_max'), '%.3e'),
                                f(s.get('ddlna_max'), '%.2e')])
            head = [''] * 7
    return table(['เคส', 'ที่มา (run)', '# pixel', 'max Ω_σ(θ)', 'max Ω_grad(θ)', 'δΦ_entry ช่วง', 'min x(θ)', 'โมเดล.Ω_grad →',
                  'ผ่าน/ทั้งหมด', 'pixel แย่สุด', 'min D̂_c', 'min φ̇_c', 'max c_s²', 'max β', 'max |δ(Δ ln a)|'], rows)


def T_ddlna():
    dd = get('p5.ddlna', {}) or {}
    rows = [[k, v.get('n'), f(v.get('apex_minus_median'), '%+.3e'), f(v.get('spread_max'), '%.3e'), f(v.get('median_vs_fiducial'), '%+.3e'),
             f(v.get('max_abs_vs_fiducial'), '%.3e'), ok_mark(abs(v.get('apex_minus_median') or 0) < 1e-5 and v.get('spread_max', 1) < 1e-5)]
            for k, v in dd.items()]
    return table(['เคส.โมเดล.Ω_grad →', '# pixel', 'apex − median', 'max |pixel − median|', 'median − fiducial', 'max |pixel − fiducial|',
                  'ผ่าน 10⁻⁵ (apex และ spread)'], rows)


def T_fine():
    fi = get('p4.fine', {}) or {}
    rows = []
    for key, d in fi.items():
        s2k = next((k for k in d if k.startswith('s2_')), None)
        s2 = d.get(s2k, {}) if s2k else {}
        rows.append([key, s2k[3:] if s2k else 'n/a', d.get('cls'), f(d.get('Om_s'), '%.3e'), f(d.get('dF'), '%.4f'), f(d.get('min_Dhat'), '%.4f'),
                     f(d.get('min_pd'), '%.5f'), f(s2.get('GS_min'), '%.5f'), f(s2.get('FS_min'), '%.5f'), f(s2.get('cs2_min'), '%.5f'),
                     f(s2.get('cs2_max'), '%.6f'), '%s/%s/%s' % (s2.get('n_ghost'), s2.get('n_grad'), s2.get('n_super')),
                     f(s2.get('omc_50d'), '%.3e')])
    return table(['เคส.โมเดล', 'กริด (t × k)', 'ผล', 'Ω_σ pixel แย่สุด', 'δΦ_entry', 'min D̂_c', 'min φ̇_c', 'G_S min', 'F_S min',
                  'c_s² min', 'c_s² max', '# ghost/gradient/superluminal', '50 หลัก: min(1 − c_s²)'], rows)


def T_crit():
    cb = get('p4.crit_bounce', {}) or {}
    rows = []
    for key, d in cb.items():
        ver = (d.get('verify') or {}).get('summary', {}) or {}
        vs = '; '.join('%s %s/%s β ≤ %s' % (k, v.get('n_pass'), v.get('n'), f(v.get('beta_max'), '%.2e')) for k, v in ver.items())
        rows.append([key, f(d.get('Om_crit'), '%.3e'), '%s [%s, %s]' % (f(d.get('thr'), '%.4f'), f(d.get('lo'), '%.4f'), f(d.get('hi'), '%.4f')),
                     d.get('status'), f((d.get('verify') or {}).get('max_end'), '%.3e'), vs or 'n/a'])
    return table(['family.โมเดล', 'เป้าหมาย Ω_σ^max(τ = 20) ≤ (CMB)', 'Ω_σ^{crit,bounce} [bracket]', 'สถานะ',
                  'Ω_σ^max(end) ที่ lo', 'ตรวจซ้ำ: pixel ผ่าน/ทั้งหมด และ β สูงสุด'], rows)


def T_onset():
    on = get('p4.onset', {}) or {}
    rows = []
    for fn, d in on.items():
        first_fail = next((e for e in d.get('evals', []) if not e.get('ok')), None)
        ff = '; '.join('%s/%s: %s' % (x.get('model', '-'), x.get('gmode', '-'), x.get('cls')) for x in (first_fail or {}).get('fails', [])[:4])
        rows.append([fn, '%s ∈ [%s, %s]' % (d.get('key'), f((d.get('range') or [None, None])[0], '%.4f'), f((d.get('range') or [None, None])[1], '%.4f')),
                     d.get('status'), f(d.get('onset'), '%.4f'), '[%s, %s]' % (f(d.get('lo'), '%.4f'), f(d.get('hi'), '%.4f')),
                     len(d.get('evals', [])), ff or '—'])
    out = table(['family (c = 5)', 'ช่วงที่ค้น', 'สถานะ', 'แอมพลิจูดเริ่มล้ม (onset)', 'bracket [ผ่าน, ล้ม]', '# PDE run', 'pixel ที่ล้มครั้งแรก (โมเดล/Ω_grad: ผล)'],
                rows)
    fl = get('p5.flags', {}) or {}
    out += '\n\nที่มาของ flag fold/cusp: %s → **%s**' % (f(fl.get('fold_source')), 'กว้างกว่า polarized' if fl.get('fold_or_cusp') else 'ไม่กว้างกว่า polarized')
    return out


def T_bix():
    sy = get('p4.bix.sympy', {}) or {}
    out = table(['เอกลักษณ์ SymPy (Bianchi IX, Misner)', 'residual'],
                [['³R − สูตร SU(2) (Milnor)', sy.get('R3_minus_SU2_formula')], ['สูตร SU(2) + (3/2) a⁻² V_M(b)', sy.get('SU2_formula_plus_1p5_VM')],
                 ['σ²/2 − 3(ḃ₊² + ḃ₋²)', sy.get('sigma2_residual')]])
    sm = get('p4.bix.summary', {}) or {}
    out += '\n\nสรุป: %s IC, integrate สำเร็จ %s, ถูกกดเรียบ %s, ค้าง Kasner %s, จำนวนการชนกำแพงสูงสุด %s (เฉลี่ย %s), max |C| = %s, max Σ²(end) = %s' % (
        f(sm.get('n')), f(sm.get('n_ok')), f(sm.get('smoothed')), f(sm.get('trapped')), f(sm.get('walls_max')), f(sm.get('walls_mean'), '%.2f'),
        f(sm.get('cons_max'), '%.1e'), f(sm.get('Sig2_end_max'), '%.2e'))
    tb = get('p4.bix.table', []) or []
    rows = [['[%s, %s)' % (f(t['lo'], '%.2f'), f(t['hi'], '%.2f')), t['n_bix'], t['bix_smoothed'], t['bix_trapped'], f(t['bix_walls_mean'], '%.2f'),
             t['n_pde'], t['pde_GS'], f(t['pde_fs_mean'], '%.2f')] for t in tb]
    out += '\n\n' + table(['Ω_σ,0 bin', '# Bianchi IX', 'กดเรียบ', 'ค้าง Kasner', 'กำแพงเฉลี่ย', '# PDE c = 5 (U1/U2)', 'PDE เป็น GS',
                           'PDE f_s เฉลี่ย'], rows)
    return out


def _grid_bracket(runs, pred):
    ok = sorted([s for s in runs if s.get('cls') not in ('INFEASIBLE', 'ERROR', None)], key=lambda s: s.get('Om0', s.get('Om_star')))
    lo = hi = None
    for s in ok:
        o = s.get('Om0', s.get('Om_star'))
        if pred(s):
            lo = o
        elif hi is None:
            hi = o
    return lo, hi


def T_h2h():
    att = {4: 12 / 16 - 2, 5: 12 / 25 - 2}
    dbi = get('p2.dbi.runs', []) or []
    d_u1 = [s for s in dbi if s.get('fam') == 'U1' and s.get('q_dbi') == 0.5]
    lo, hi = _grid_bracket(d_u1, lambda s: s['cls'] == 'GS')
    lo2, hi2 = _grid_bracket(d_u1, lambda s: s['cls'] in ('GS', 'SP'))
    cb = get('p4.crit_bounce', {}) or {}
    sl = get('p2.slopes.U2', {}) or {}

    def crit(k):
        return '%s / %s' % (f((cb.get(k + '.fp1') or {}).get('thr'), '%.4f'), f((cb.get(k + '.fp2') or {}).get('thr'), '%.4f'))
    bsum = get('p4.bix.summary', {}) or {}
    rows = [
        ['ขอบ GLOBALLY SMOOTHED (Ω_σ^max,0)', '≤ %s' % f(reg('p3.oh8.sup_max'), '%.3f'), thr_s('POL_c4_f0', 'GS'), thr_s('U1_c4_f1', 'GS'),
         thr_s('U1_c5_f1', 'GS'), thr_s('U2_c5_v1.5', 'GS'), 'GS ≤ %s, ไม่ใช่ GS ≥ %s (กริด, |X|/L₄ = 0.5)' % (f(lo, '%.2f'), f(hi, '%.2f')),
         '%s/%s IC ถูกกดเรียบ' % (bsum.get('smoothed'), bsum.get('n_ok'))],
        ['ขอบ SP → PARTIAL (f_s = 0.95)', 'n/a (Phase 3 ไม่มี SP)', thr_s('POL_c4_f0', 'fs95'), thr_s('U1_c4_f1', 'fs95'),
         thr_s('U1_c5_f1', 'fs95'), thr_s('U2_c5_v1.5', 'fs95'), 'f_s ≥ 0.95 ≤ %s, < 0.95 ≥ %s' % (f(lo2, '%.2f'), f(hi2, '%.2f')), 'n/a (ultralocal)'],
        ['ขอบ KASNER-TRAPPED (f_K ≥ 0.5)', '≥ %s' % f(reg('p3.oh8.trapped_min'), '%.2f'), thr_s('POL_c4_f0', 'notKT'), thr_s('U1_c4_f1', 'notKT'),
         thr_s('U1_c5_f1', 'notKT'), thr_s('U2_c5_v1.5', 'notKT'), 'n/a', '%s IC ค้าง Kasner' % bsum.get('trapped')],
        ['อัตราการกด d ln Ω_σ/dτ (attractor 12/c² − 2)', f(reg('nb.oh8.ekp.H7.slope_s'), '%.4f') + ' (Bianchi IX, c = 4)', f(att[4], '%.4f'),
         f(att[4], '%.4f'), f(att[5], '%.4f'), 'apex %s / generic %s (median U2)' % (f(sl.get('apex_med'), '%.3f'), f(sl.get('generic_med'), '%.3f')),
         'n/a', 'n/a'],
        ['Ω_σ^{crit,bounce} (FP-1 / FP-2)', 'n/a', crit('POL_c5_f0') + ' (POL c = 5)', 'n/a', crit('U1_c5_f1'), crit('U2_c5_v1.5'),
         crit('U2_c5_v1.5_DBI'), 'n/a'],
    ]
    return table(['ปริมาณ', 'Phase 3 polarized (Q = 0, c = 4)', 'M14 polarized (Q = 0, c = 4)', 'Unpolarized U1 (c = 4)',
                  'Unpolarized U1 canonical (c = 5)', 'Unpolarized U2 spike (c = 5)', 'Unpolarized DBI (FP-1 kinetic, c = 5)',
                  '3+1D ultralocal Bianchi IX (c = 5)'], rows)


def T_cons():
    c = get('p2.cons', {}) or {}
    ul = get('p2.ul', {}) or {}
    rows = [['ข้อมูลเริ่มต้น (ทุก run ใน Part 2)', f(c.get('CH_inf_0'), '%.2e'), f(c.get('CM_inf_0'), '%.2e'), ''],
            ['free evolution: max_τ ‖·‖_∞', f(c.get('CH_inf_max'), '%.2e'), f(c.get('CM_inf_max'), '%.2e'), 'ไม่มี constraint projection'],
            ['free evolution: max_τ ‖·‖₂', f(c.get('CH_2_max'), '%.2e'), f(c.get('CM_2_max'), '%.2e'), ''],
            ['run ที่ล่ม (CRASH)', f(c.get('n_crash')), '', '']]
    out = table(['ช่วง', '‖C_H‖', '‖C_M‖', 'หมายเหตุ'], rows)
    out += '\n\nultralocal Bianchi I เทียบ PDE: class ตรงกัน %s/%s; median |Δ log₁₀ Σ²| ใน run GS: median %s, max %s dex (Phase 3: %s dex)' % (
        f(ul.get('class_agree')), f(ul.get('n')), f(ul.get('dex_med_GS_median'), '%.3f'), f(ul.get('dex_med_GS_max'), '%.3f'),
        f(reg('p3.oh8.ultralocal_dex'), '%.2f'))
    dis = get('p2.ul_disagree', []) or []
    if dis:
        out += '\n\n' + table(['run ที่ ultralocal ไม่ตรง', 'PDE', 'ultralocal', 'PDE max', 'ultralocal max'],
                              [[d[0], d[1], d[2], f(d[3], '%.3e'), f(d[4], '%.3e')] for d in dis[:20]])
    return out


def T_scope():
    rows = [
        ['ระบบ', '1+1D T²-symmetric (Gowdy-type) Einstein–scalar, unpolarized Q ≠ 0, CMC zero-shift, back-reacting V = V₀e^{−cΦ}',
         '3+1D ทั่วไป, twist (T² ที่ไม่ใช่ Gowdy), spike ชนกันใน 3D'],
        ['ค่า c', 'c = 4, c = 5 (canonical) และ DBI kinetic term ของ FP-1 ที่ c = 5', 'c อื่น / kinetic term อื่น'],
        ['ข้อมูลเริ่มต้น', 'ตระกูล U1 (%d run), U2 (%d), U3 (%d), DBI (%d) + bisection; ทุกชุดสอดคล้อง constraint < 10⁻¹¹' % (
            len(get('p2.u1.runs', []) or []), len(get('p2.u2.runs', []) or []), len(get('p2.u3.runs', []) or []), len(get('p2.dbi.runs', []) or [])),
         'ข้อมูลเริ่มต้นนอกตระกูลเหล่านี้ (เช่น spike หลายจุดที่ซ้อนกัน, Ω_grad ใหญ่)'],
        ['หน้าต่างเวลา', 'Δτ = Δ ln|H| = %s (classification ที่ τ = 12/16/20)' % f(get('p1.settings/TAU_END'), '%g'), 'ผลที่ Δτ ยาวกว่า'],
        ['bounce', 'แผนที่ pixel-by-pixel แบบ separate-universe เข้า FP-1/FP-2 (M13 port) ที่ t_B + 20',
         'การ evolve 1+1D ผ่าน bounce, gradient coupling ระหว่าง pixel ระหว่าง bounce'],
        ['CMB β', 'β := Σ(t_B + 20) ของ pixel (proxy เงื่อนไข) เทียบ |β| < %s' % f(reg('m6.beta_bound'), '%.2e'),
         'transfer ของ anisotropy ไปจนถึง last scattering'],
        ['Bianchi IX', '3+1D ultralocal (homogeneous) + ekpyrosis c = 5, %s IC' % f(get('p4.bix.summary/n')), 'BKL inhomogeneous 3+1D'],
    ]
    return table(['ด้าน', 'สิ่งที่ M14 อ้าง (claim)', 'สิ่งที่ไม่ได้อ้าง (open)'], rows)


TABLES = dict(score=T_score, proofs=T_proofs, b1A=T_1A, b1B=T_1B, b1C=T_1C, u1=T_U1, u2=T_U2, u3=T_U3, dbi_rows=T_DBI_rows,
              thr=T_thr, cmp=T_cmp, counts=T_counts, conv=T_conv, dbi_cmp=T_dbi_cmp, port=T_port, entry=T_entry, cmb=T_cmb,
              pixmap=T_pixmap, ddlna=T_ddlna, fine=T_fine, crit=T_crit, onset=T_onset, bix=T_bix, h2h=T_h2h, cons=T_cons, scope=T_scope)
TITLES = dict(score='Scorecard', proofs='SymPy residual-0 และ mpmath 40 หลัก', b1A='Benchmark 1A: homogeneous limit (PDE vs DOP853)',
              b1B='Benchmark 1B: polarized Q = 0, c = 4 เทียบ Phase 3', b1C='Benchmark 1C: vacuum unpolarized spike',
              u1='Phase diagram U1 (รวม polarized f_Q = 0)', u2='Phase diagram U2 (spike ที่ก่อตัวแล้ว)',
              u3='Phase diagram U3 (Φ, Φ̇ ไม่สม่ำเสมอ + unpolarized GW)', dbi_rows='Phase diagram แถว DBI (c = 5)',
              thr='ขอบเขตระหว่าง regime (bisection)', cmp='polarized vs unpolarized: ขอบเขตเทียบกัน', counts='จำนวน run ตาม class',
              conv='การลู่เข้า 4 ความละเอียด + Δτ/2', dbi_cmp='DBI vs canonical (ข้อมูลเริ่มต้นเดียวกัน)',
              port='FP-1/FP-2 port validation (เทียบ M13)', entry='bounce-entry probes (homogeneous)', cmb='β ↔ shear ขาเข้า และขอบ CMB',
              pixmap='แผนที่ pixel → bounce (Ω_σ(θ), Ω_grad(θ), δΦ(θ))', ddlna='δ(Δ ln a(θ)) ข้าม bounce: apex เทียบพื้นหลัง', fine='worst pixel บนกริดละเอียด + 50 หลัก',
              crit='Ω_σ^{crit,bounce} (แอมพลิจูดเริ่มต้นสูงสุดที่รอด bounce + CMB)', onset='จุดเริ่มเกิด local bounce failure (polarized vs unpolarized)', bix='3+1D ultralocal Bianchi IX + ekpyrosis c = 5',
              h2h='ตารางเปรียบเทียบหัวชนหัว', cons='constraint และ ultralocal', scope='ขอบเขตของ claim OH-8')


# ------------------------------------------------------------------------------------------ texts
def texts():
    X = {}
    v = get('p5.verdict', 'n/a')
    fl = get('p5.flags', {}) or {}
    cmpd = get('p2.cmp', {}) or {}
    red = {k: (cmpd.get(k, {}) or {}) for k in ('c4.GS', 'c5.GS')}
    why = []
    if fl.get('reduced_basin'):
        why.append('ขอบ GS ของ unpolarized ต่ำกว่า polarized เกินค่าคลาดเคลื่อน 0.01: c = 4 Δ = %s / %s, c = 5 Δ = %s / %s (f_Q = 1 / 2)' % (
            f(red['c4.GS'].get('d_f1'), '%+.4f'), f(red['c4.GS'].get('d_f2'), '%+.4f'), f(red['c5.GS'].get('d_f1'), '%+.4f'),
            f(red['c5.GS'].get('d_f2'), '%+.4f')))
    if fl.get('sp_strong_unpol'):
        why.append('มี run unpolarized ที่เป็น SPIKE-PUNCTURED โดย apex ค้าง Kasner (Ω_σ(θ*) ≥ 0.3) %s run' % fl.get('sp_strong_unpol'))
    if fl.get('fold_or_cusp'):
        why.append('local bounce failure (fold / cusp / superluminality / integration failure) เริ่มที่แอมพลิจูดเริ่มต้นต่ำกว่า polarized: '
                   'polarized %s vs unpolarized %s' % (f(fl.get('onset_pol'), '%.4f'), '; '.join('%s %s' % (k, f(v, '%.4f'))
                                                                                            for k, v in (fl.get('onset_unpol') or {}).items())))
    X['verdict'] = '**%s**' % v + ((' — เหตุผล: ' + '; '.join(why) + '.') if why else
                                    ' — ไม่พบ basin ที่หดเกินค่าคลาดเคลื่อน, ไม่พบ SP ที่ apex ค้าง Kasner และไม่พบ fold/cusp ที่ pixel แย่สุด.')
    if v.startswith('UNPOLARIZED'):
        X['verdict'] += ' ผลนี้เป็นผล 1+1D (T²-symmetric) **ไม่ใช่บทพิสูจน์ BKL 3+1D**'
    # q1: vacuum benchmark + polarized consistency
    hi = None
    va = get('p1.1C', {}) or {}
    ks = [k for k in va if k.startswith('VAC_N') and not k.endswith('dt2')]
    if ks:
        hi = va[max(ks, key=lambda k: int(k[5:]))]
    t1 = get('p1.1B.thr', {}) or {}
    X['q1'] = ('Benchmark 1C: %s — ที่ N สูงสุด v(θ*) = %s (> 1 คงอยู่), v นอก spike สูงสุด %s, median |v − (2 − v₀)| = %s, ความสูง spike ของ P = %s, '
               'จุด spike ห่างจากศูนย์ของ Q_θ %s. Benchmark 1B (polarized): ขอบ suppression ≥ 100× ขึ้นกับหน้าต่าง (Δτ = 2 → 20: %s → %s; Phase 3 = %s); '
               'ขอบ KT (f_K ≥ 0.5) = %s เทียบ Phase 3 ≥ %s → %s' % (
                   'ผ่าน' if get('p1.1C.pass') else '**ไม่ผ่าน**', f((hi or {}).get('v_spike'), '%.4f'), f((hi or {}).get('v_far_max'), '%.4f'),
                   f((hi or {}).get('bounce_res_med'), '%.4f'), f((hi or {}).get('P_spike_h'), '%.3f'), f((hi or {}).get('dist_Qzero'), '%.4f'),
                   f(t1.get('supp100.T2'), '%.3f'), f(t1.get('supp100.T20'), '%.3f'), f(reg('p3.oh8.sup_max'), '%.3f'), f(t1.get('KT'), '%.3f'),
                   f(reg('p3.oh8.trapped_min'), '%.2f'),
                   'สอดคล้อง' if get('p1.1B.trapped_consistent') else '**ไม่สอดคล้อง** (ภายในตระกูลข้อมูลเริ่มต้นและหน้าต่าง τ = 20 ของ M14)'))
    # q2: basin shrink + SP
    sp = get('p2.sp_runs', []) or []
    X['q2'] = ('ขอบ GS: c = 4 polarized %s vs unpolarized f_Q = 1: %s, f_Q = 2: %s, U2 (spike v = 1.5): %s; c = 5 polarized %s vs %s, %s, U2 %s. '
               'run SP ทั้งหมด %d (apex ค้าง Kasner %d, unpolarized %d)' % (
                   f(red['c4.GS'].get('POL'), '%.4f'), f(red['c4.GS'].get('U1_f1'), '%.4f'), f(red['c4.GS'].get('U1_f2'), '%.4f'),
                   f(red['c4.GS'].get('U2'), '%.4f'), f(red['c5.GS'].get('POL'), '%.4f'), f(red['c5.GS'].get('U1_f1'), '%.4f'),
                   f(red['c5.GS'].get('U1_f2'), '%.4f'), f(red['c5.GS'].get('U2'), '%.4f'), len(sp), len(get('p2.sp_strong_runs', []) or []),
                   len(get('p2.sp_strong_runs_unpol', []) or [])))
    # q3: DBI
    X['q3'] = ('DBI vs canonical (ข้อมูลเริ่มต้นเดียวกัน, c = 5): **%s**; อัตราส่วน Ω_σ^max(DBI)/Ω_σ^max(canonical) ที่ |X|/L₄ = 0.5 อยู่ในช่วง %s '
               '(เกณฑ์: < 0.5 = ช่วย, > 2 = แย่ลง)' % (f(get('p3.dbi.verdict')), f(get('p3.dbi.ratio_range_q0.5'), '%.4f')))
    # q4: FP mapping
    pm = get('p4.pixmap', {}) or {}
    parts = []
    for case, d in pm.items():
        sm = d.get('summary') or {}
        tot = sum(s.get('n', 0) for s in sm.values())
        ps = sum(s.get('n_pass', 0) for s in sm.values())
        bm = max((s.get('beta_max') or 0) for s in sm.values()) if sm else None
        parts.append('%s (max Ω_σ = %s): %d/%d pixel-model ผ่าน, β สูงสุด %s' % (case, f(d.get('Sig2_max'), '%.2e'), ps, tot, f(bm, '%.2e')))
    cb = get('p4.crit_bounce', {}) or {}
    cbs = '; '.join('%s = %s' % (k, f(d.get('thr'), '%.4f')) for k, d in cb.items())
    ddl = get('p5.ddlna', {}) or {}
    dds = '; '.join('%s: apex − พื้นหลัง %s, spread %s' % (case, f(max((abs(v.get('apex_minus_median') or 0) for k, v in ddl.items()
                                                                       if k.startswith(case + '.')), default=None), '%.2e'),
                                                       f(max((v.get('spread_max') or 0 for k, v in ddl.items() if k.startswith(case + '.')),
                                                             default=None), '%.2e')) for case in pm)
    on = get('p4.onset', {}) or {}
    ons = '; '.join('%s: %s' % (k, ('onset %s' % f(d.get('onset'), '%.4f')) if d.get('onset') is not None else d.get('status')) for k, d in on.items())
    X['q4'] = ('%s. ขอบ CMB (β proxy): Ω_σ,entry วิกฤต FP-1 = %s, FP-2 = %s. Ω_σ^{crit,bounce} (initial amplitude สูงสุดที่รอดทั้ง bounce และ CMB): %s. '
               'แอมพลิจูดที่เริ่มเกิด local bounce failure: %s. |δ(Δ ln a(θ))| เทียบ ~10⁻⁵: %s' % (
                   '; '.join(parts), f(get('p4.cmb/fp1/Om_s_crit'), '%.3e'), f(get('p4.cmb/fp2/Om_s_crit'), '%.3e'), cbs or 'n/a',
                   ons or 'n/a', dds or 'n/a'))
    X['conditions'] = ('(i) β ของ CMB ใช้ proxy β := Σ(t_B + 20) ของ pixel (สมมติฐานเงื่อนไข: ไม่ได้ transfer ถึง last scattering); '
                       '(ii) ผลจำแนกที่หน้าต่าง Δτ = %s; (iii) ตระกูลข้อมูลเริ่มต้น U1/U2/U3 ที่สร้างให้สอดคล้อง constraint '
                       '(Ω_grad,0 = %s, potential แบบ shape rule); (iv) 1+1D T²-symmetric เท่านั้น' % (
                           f(get('p1.settings/TAU_END'), '%g'), f(get('p1.settings/G0'), '%g')))
    lim = []
    dm = get('p2.u3.dphi_max', []) or []
    if dm:
        lim.append('- **U3 ถูกจำกัดโดย momentum constraint:** flux x Φ′ บังคับ S₊ ผ่าน constraint จึงมี shear floor; δΦ ที่สร้างได้สูงสุด: ' +
                   '; '.join('c = %s, Ω_σ,0 = %s → δΦ_max = %s' % (f(d['c'], '%g'), f(d['Om0'], '%.2f'), f(d.get('dphi_max'), '%.4f')) for d in dm) +
                   ' — แอมพลิจูด nominal ที่ใหญ่กว่านี้สร้างข้อมูลที่สอดคล้อง constraint ไม่ได้ (ไม่ได้ "โยนโปรไฟล์ที่ละเมิด constraint")')
    if not get('p1.1B.trapped_consistent'):
        lim.append('- **1B ไม่ reproduce ขอบ trapped ของ Phase 3 ที่ %s:** M14 ได้ KT (f_K ≥ 0.5) = %s และ "worst pixel ค้าง Kasner" = %s '
                   '— ตระกูลข้อมูลเริ่มต้นและหน้าต่างเวลาต่างจาก Phase 3 จึงเทียบตัวเลขตรง ๆ ไม่ได้' % (
                       f(reg('p3.oh8.trapped_min'), '%.2f'), f(t1.get('KT'), '%.4f'), f(t1.get('KT_worst'), '%.4f')))
    lim.append('- **β proxy:** Σ(t_B + 20) ไม่ใช่ |β| ที่ last scattering; ค่าเกณฑ์ Ω_σ,entry วิกฤตจึงเป็นเงื่อนไข')
    lim.append('- **separate universe ระหว่าง bounce:** แต่ละ pixel ข้าม bounce แยกกัน (ไม่มี gradient coupling ระหว่าง bounce)')
    lim.append('- **1+1D ≠ 3+1D:** ไม่มี twist, ไม่มี spike ที่ชนกันในหลายทิศทาง; Bianchi IX ที่ใช้เป็น ultralocal')
    X['limits'] = '\n'.join(lim)
    ok_all = v.startswith('OH-8')
    X['next'] = ('แนะนำ **Working Paper v2.1** ก่อน (รวมผล OH-8 1+1D unpolarized + ขอบเขต Ω_σ^{crit,bounce} เข้า paper) แล้วจึง Mission 10 (OH-6)'
                 if ok_all else
                 'แนะนำ **Working Paper v2.1** เพื่อบันทึกข้อจำกัดนี้ (ลด claim OH-8 เป็น "basin ลดลง/มีเงื่อนไข" พร้อม Ω_σ^{crit,bounce}) ก่อนไป Mission 10 (OH-6); '
                 'OH-6 (3D lattice) เป็นปัญหาแยกที่ไม่ได้รับผลจากข้อสรุปนี้')
    return X


def main():
    X = texts()
    tabs = {k: fn() for k, fn in TABLES.items()}
    os.makedirs(os.path.dirname(OUT_T), exist_ok=True)
    with open(OUT_T, 'w') as fh:
        fh.write('# M14 tables (auto-generated from results/M14_results.json by M14_report_tables.py)\n\n')
        for i, (k, t) in enumerate(tabs.items()):
            fh.write('## T%d. %s\n\n%s\n\n' % (i + 1, TITLES[k], t))
    tpl = open(TPL).read()

    def rep(m):
        kind, body = m.group(1), m.group(2)
        if kind == 't':
            return tabs[body]
        if kind == 'x':
            return X[body]
        key, _, fmt = body.partition('|')
        return f(get(key), fmt or '%.4g')
    lines_ = []
    for line in tpl.split('\n'):
        if line.startswith('|'):
            lines_.append(re.sub(r'\{\{([vx]):([^}]+)\}\}', lambda m: _esc(rep(m)), line))
        else:
            lines_.append(line)
    out = re.sub(r'\{\{([vtx]):([^}]+)\}\}', rep, '\n'.join(lines_))
    with open(OUT_R, 'w') as fh:
        fh.write(out)
    left = re.findall(r'\{\{[^}]*\}\}', out)
    print('tables -> %s; report -> %s; unresolved placeholders %d; missing keys %d %s' % (
        OUT_T, OUT_R, len(left), len(set(MISSING)), sorted(set(MISSING))[:20]))


if __name__ == '__main__':
    main()
