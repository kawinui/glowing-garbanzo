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
    """value at key ('a/b/c' walks into dicts/lists); a key that is absent is logged in MISSING, a stored null is not"""
    parts = key.split('/')
    if parts[0] not in R:
        MISSING.append(key)
        return default
    v = R[parts[0]]
    for p in parts[1:]:
        if isinstance(v, dict) and p in v:
            v = v[p]
        elif isinstance(v, list):
            try:
                v = v[int(p)]
            except (ValueError, IndexError):
                MISSING.append(key)
                return default
        else:
            if v is not None:
                MISSING.append(key)
            return default
    return default if v is None else v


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
    'Spike-punctured apex not caused by spikes / gradients (unpolarized SP apex also Kasner-trapped ultralocally)':
        'apex ของ SPIKE-PUNCTURED ไม่ได้เกิดจาก spike/gradient (apex ของ unpolarized SP ค้าง Kasner แม้ evolve แบบ ultralocal)',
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


def _b1_runs():
    return [r for r in (get('p1.1B.runs', []) or []) if r.get('cls') not in ('INFEASIBLE', 'ERROR', None)]


def b1_thr(key, fmt='%.4f'):
    """1B threshold; a missing crossing is spelled out from the scan itself (never reached vs never failed)"""
    v = (get('p1.1B.thr', {}) or {}).get(key)
    if v is not None:
        return f(v, fmt)
    rs = _b1_runs()
    if not rs:
        return 'n/a'
    top = f(max(r['Om0'] for r in rs), '%.2f')
    if key.startswith('supp100.T'):
        T = key[len('supp100.T'):]
        ys = [(r.get('max_at') or {}).get(T) / r['max0'] for r in rs if (r.get('max_at') or {}).get(T) is not None and r.get('max0')]
        if ys and min(ys) > 1e-2:
            return 'ไม่มี (ไม่มีแอมพลิจูดใดถูกกดถึง 100×)'
        if ys and max(ys) <= 1e-2:
            return '> %s (ถูกกดถึง 100× ทุกแอมพลิจูด)' % top
    if key == 'KT' and all(r.get('f_K', 0) < 0.5 for r in rs):
        return '> %s (ไม่เกิด f_K ≥ 0.5 ในการสแกน)' % top
    if key == 'fs95' and all(r.get('f_s', 1) >= 0.95 for r in rs):
        return '> %s (f_s ≥ 0.95 ทุกแอมพลิจูด)' % top
    return 'n/a'


def T_1B():
    t_ = get('p1.1B.thr', {}) or {}
    rows = []
    for T in ('2', '4', '6', '8', '12', '16', '20'):
        rows.append(['ขอบ suppression ≥ 100× ที่ Δτ = %s' % T, b1_thr('supp100.T%s' % T),
                     'Phase 3: Ω_σ^max,0 ≤ %s' % f(reg('p3.oh8.sup_max'), '%.3f')])
    rows.append(['ขอบ GS (Ω_σ^max(τ=20) < 10⁻⁴)', b1_thr('GS'),
                 'ประมาณจากกริด %d จุด (interpolation แบบ log); bisection ของตระกูลเดียวกัน POL_c4_f0 (ตาราง 4.5) = %s' % (
                     len(_b1_runs()), f(thr('POL_c4_f0', 'GS').get('thr'), '%.4f'))])
    rows.append(['ขอบ f_s ≥ 0.95', b1_thr('fs95'), ''])
    rows.append(['ขอบ KT (f_K ≥ 0.5, นิยามตาม spec)', b1_thr('KT'),
                 'Phase 3: ≥ %s' % f(reg('p3.oh8.trapped_min'), '%.2f')])
    rows.append(['ขอบ "worst pixel ค้าง Kasner" (Ω_σ^max(end) ≥ 0.3)', b1_thr('KT_worst'), 'การอ่านแบบที่สอง (ไม่ใช่เกณฑ์ผ่าน)'])
    w_ = get('p1.1B.window_match_sup')
    rows.append(['หน้าต่าง Δτ ที่ขอบ suppression = 0.263', f(w_, '%.3f') if w_ is not None else 'ไม่มีหน้าต่างใดใน [2, 20]', 'Phase 3 sup_max'])
    out = table(['ปริมาณ (polarized, c = 4)', 'M14', 'อ้างอิง'], rows)
    cw = get('p1.1B.cls_windows', {}) or {}
    if cw:
        rr = []
        for T, row in cw.items():
            cnt = row.get('counts', {})
            nb = 'ไม่เปลี่ยนในการสแกน'
            rr.append([T.replace('T', 'Δτ = '), f(row.get('GS'), '%.4f') if row.get('GS') is not None else nb,
                       f(row.get('fs95'), '%.4f') if row.get('fs95') is not None else nb,
                       f(row.get('notKT'), '%.4f') if row.get('notKT') is not None else nb,
                       '%s/%s/%s/%s' % (cnt.get('GS'), cnt.get('SP'), cnt.get('PARTIAL'), cnt.get('KT'))])
        out += '\n\n' + table(['หน้าต่างจำแนก', 'ขอบ GS', 'ขอบ fs95', 'ขอบ KT', 'จำนวน GS/SP/PARTIAL/KT'], rr)
    cm = get('p1.1B.cons_max', {}) or {}
    out += '\n\nconstraint ของ 1B: ‖C_H‖_∞(0) ≤ %s, ‖C_M‖_∞(0) ≤ %s; ระหว่าง free evolution ‖C_H‖_∞ ≤ %s, ‖C_M‖_∞ ≤ %s' % (
        f(cm.get('CH_inf_0'), '%.1e'), f(cm.get('CM_inf_0'), '%.1e'), f(cm.get('CH_inf'), '%.1e'), f(cm.get('CM_inf'), '%.1e'))
    return out


def T_1C():
    va = get('p1.1C', {}) or {}
    rows = []
    for nm, x in sorted(va.items(), key=lambda kv: (kv[0].startswith('VAC_trend'), (kv[1] or {}).get('N') or 0, kv[0])):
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
    out = table(['c', 'v(θ*)', 'Ω_grad,0', 'Ω_σ(θ*),0', 'class', 'Ω_σ^max(end)', 'Ω_σ(θ*)(end)', 'f_s', 'f_K',
                 'd ln Ω_σ(θ*)/dτ (4 τ สุดท้าย)', 'max ความสูง spike ของ P', '# seed v > 1', 'max ‖C_M‖_∞'], rows)
    inf = [s for s in runs if s.get('cls') == 'INFEASIBLE']
    if inf:
        out += '\n\nเหตุผลของ INFEAS. (ข้อความจาก solver ข้อมูลเริ่มต้น): ' + '; '.join(sorted(set(
            'c = %s, v = %s, Ω_σ(θ*) = %s: %s' % (f(s.get('c'), '%g'), f(s.get('v'), '%g'), f(s.get('Om_star'), '%.2f'),
                                                   str(s.get('status', '')).replace('infeasible: ', '')) for s in inf)))
    return out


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
    inf = [s for s in runs if s.get('cls') == 'INFEASIBLE']
    if inf:
        out += '\n\nเหตุผลของ INFEAS. (ข้อความจาก solver ข้อมูลเริ่มต้น): ' + '; '.join(
            'c = %s, Ω_σ,0 = %s, δΦ/δΦ_max = %s: %s' % (f(s.get('c'), '%g'), f(s.get('Om0'), '%.2f'), f(s.get('frac'), '%g'),
                                                         str(s.get('status', '')).replace('infeasible: ', '')) for s in inf)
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
        Tk = sorted((k for k in b if k.startswith('T') and isinstance(b[k], dict)), key=lambda k: float(k[1:]))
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
        src = d.get('source')
        src_s = ('%s%s' % (src.get('name'), (' (DBI |X|/L₄ = %s)' % f(src.get('q_dbi'))) if src.get('kin') == 'dbi' else '')
                 if isinstance(src, dict) else f(src))
        head = [case, src_s, f(d.get('n_pix')), f(d.get('Sig2_max'), '%.3e'), f(d.get('Omg_max'), '%.2e'),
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
                     f(s2.get('cs2_max'), '%.6f'),
                     'n/a' if all(s2.get(k_) is None for k_ in ('n_ghost', 'n_grad', 'n_super')) else
                     '/'.join(f(s2.get(k_)) for k_ in ('n_ghost', 'n_grad', 'n_super')),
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

    def _on(v_, k_):
        return '%s (%s)' % (f(v_, '%.4f'), {'onset': 'onset จาก bisection', 'lower bound': 'ขอบล่าง: ไม่ล้มจนถึงค่านี้'}.get(k_, f(k_)))
    if fl.get('onset_pol') is not None or fl.get('onset_unpol'):
        src = 'polarized POL_c5_f0 %s เทียบ unpolarized %s' % (
            _on(fl.get('onset_pol'), fl.get('onset_pol_kind')),
            '; '.join('%s %s' % (k_, _on(v_, (fl.get('onset_unpol_kind') or {}).get(k_))) for k_, v_ in (fl.get('onset_unpol') or {}).items()))
    else:
        src = f(fl.get('fold_source'))
    out += '\n\nที่มาของ flag fold/cusp: %s → **%s**' % (src, 'กว้างกว่า polarized' if fl.get('fold_or_cusp') else 'ไม่กว้างกว่า polarized')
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


def _amp(s):
    return s.get('Om0') if s.get('Om0') is not None else s.get('Om_star')


def _grid_bracket(runs, pred):
    ok = sorted([s for s in runs if s.get('cls') not in ('INFEASIBLE', 'ERROR', None)], key=_amp)
    lo = hi = None
    for s in ok:
        o = _amp(s)
        if pred(s):
            lo = o
        elif hi is None:
            hi = o
    return lo, hi


def _grid_cell(runs, pred):
    """bracket of a regime boundary from a plain amplitude grid (no bisection)"""
    amps = [_amp(s) for s in runs if s.get('cls') not in ('INFEASIBLE', 'ERROR', None)]
    if not amps:
        return 'n/a'
    lo, hi = _grid_bracket(runs, pred)
    if hi is None:
        return '> %s (ทุกจุดในกริดผ่าน)' % f(max(amps), '%.4g')
    if lo is None:
        return '< %s (จุดแรกของกริดไม่ผ่าน)' % f(hi, '%.4g')
    return 'ระหว่าง %s (ผ่าน) และ %s (ไม่ผ่าน), กริด' % (f(lo, '%.4g'), f(hi, '%.4g'))


def _slope_cell(key):
    sl = get('p2.slopes', {}) or {}
    out = []
    for grp_, lab in (('GS', 'GS'), ('nonGS', 'SP/PARTIAL/KT')):
        d = sl.get('%s.%s' % (key, grp_))
        if d:
            out.append('%s (%s run): apex %s / generic %s' % (lab, f(d.get('n')), f(d.get('apex_med'), '%.4f'), f(d.get('generic_med'), '%.4f')))
    return '; '.join(out) or 'n/a'


def T_h2h():
    dbi = get('p2.dbi.runs', []) or []
    # DBI |X|/L4 = 0.5, U1 family: Part 2 grid plus the Part 3 near-critical / 0.98 comparison runs (same family and q)
    d_u1 = [s for s in dbi if s.get('fam') == 'U1' and s.get('q_dbi') == 0.5]
    d_u1 += [blk['q0.5'] for blk in (get('p3.dbi', {}) or {}).values() if (blk.get('q0.5') or {}).get('fam') == 'U1']
    cb = get('p4.crit_bounce', {}) or {}

    def crit(k):
        return '%s / %s' % (f((cb.get(k + '.fp1') or {}).get('thr'), '%.4f'), f((cb.get(k + '.fp2') or {}).get('thr'), '%.4f'))
    bsum = get('p4.bix.summary', {}) or {}
    rows = [
        ['ขอบ GLOBALLY SMOOTHED (Ω_σ^max,0)', '≤ %s (ขอบ suppression ของ Phase 3; ตัวแปรเวลา/หน้าต่างต่างจาก M14, ดู 3.2)' % f(reg('p3.oh8.sup_max'), '%.3f'),
         thr_s('POL_c4_f0', 'GS'), thr_s('U1_c4_f1', 'GS'),
         thr_s('U1_c5_f1', 'GS'), thr_s('U2_c5_v1.5', 'GS'), _grid_cell(d_u1, lambda s: s['cls'] == 'GS'),
         '%s/%s IC ถูกกดเรียบ' % (bsum.get('smoothed'), bsum.get('n_ok'))],
        ['ขอบ SP → PARTIAL (f_s = 0.95)', 'n/a (Phase 3 ไม่มี SP)', thr_s('POL_c4_f0', 'fs95'), thr_s('U1_c4_f1', 'fs95'),
         thr_s('U1_c5_f1', 'fs95'), thr_s('U2_c5_v1.5', 'fs95'), _grid_cell(d_u1, lambda s: s['cls'] in ('GS', 'SP')), 'n/a (ultralocal)'],
        ['ขอบ KASNER-TRAPPED (f_K ≥ 0.5)', '≥ %s' % f(reg('p3.oh8.trapped_min'), '%.2f'), thr_s('POL_c4_f0', 'notKT'), thr_s('U1_c4_f1', 'notKT'),
         thr_s('U1_c5_f1', 'notKT'), thr_s('U2_c5_v1.5', 'notKT'), _grid_cell(d_u1, lambda s: s['cls'] != 'KT'),
         '%s IC ค้าง Kasner' % bsum.get('trapped')],
        ['อัตราการกด d ln Ω_σ/dτ ช่วง 4 หน่วยสุดท้ายของ τ, median (attractor 12/c² − 2 = %s ที่ c = 4, %s ที่ c = 5)' % (
            f(12 / 16 - 2, '%.4f'), f(12 / 25 - 2, '%.4f')),
         f(reg('nb.oh8.ekp.H7.slope_s'), '%.4f') + ' (Bianchi IX, c = 4)', _slope_cell('POL_c4'), _slope_cell('U1_c4'), _slope_cell('U1_c5'),
         _slope_cell('U2_c5'), _slope_cell('U1_c5_dbi0.5'), 'n/a'],
        ['Ω_σ^{crit,bounce} (FP-1 / FP-2)', 'n/a', crit('POL_c5_f0') + ' (POL c = 5)', 'n/a', crit('U1_c5_f1'), crit('U2_c5_v1.5'),
         crit('U2_c5_v1.5_DBI') + ' (ตระกูล U2, v = 1.5)', 'n/a'],
    ]
    return table(['ปริมาณ', 'Phase 3 polarized (Q = 0, c = 4)', 'M14 polarized (Q = 0, c = 4)', 'Unpolarized U1 (c = 4)',
                  'Unpolarized U1 canonical (c = 5)', 'Unpolarized U2 spike (c = 5)', 'Unpolarized U1 DBI (FP-1 kinetic, |X|/L₄ = 0.5, c = 5)',
                  '3+1D ultralocal Bianchi IX (c = 5)'], rows)


def T_cons():
    c = get('p2.cons', {}) or {}
    ul = get('p2.ul', {}) or {}
    rows = [['ข้อมูลเริ่มต้น (ทุก run ใน Part 2)', f(c.get('CH_inf_0'), '%.2e'), f(c.get('CM_inf_0'), '%.2e'), ''],
            ['free evolution: max_τ ‖·‖_∞', f(c.get('CH_inf_max'), '%.2e'), f(c.get('CM_inf_max'), '%.2e'), 'ไม่มี constraint projection'],
            ['free evolution: max_τ ‖·‖₂', f(c.get('CH_2_max'), '%.2e'), f(c.get('CM_2_max'), '%.2e'), ''],
            ['run ที่ล่ม (CRASH)', f(c.get('n_crash')), '', '']]
    for k, d in (get('p5.cons_by_class', {}) or {}).items():
        rows.append(['แยกตาม class: %s (%s run) max_τ ‖·‖_∞' % (k, f(d.get('n'))), f(d.get('CH_inf_max'), '%.2e'), f(d.get('CM_inf_max'), '%.2e'),
                     'แย่สุด: %s' % d.get('worst')])
        rows.append(['แยกตาม class: %s ที่ τ สุดท้าย ‖·‖_∞' % k, f(d.get('CH_inf_end'), '%.2e'), f(d.get('CM_inf_end'), '%.2e'), ''])
    out = table(['ช่วง', '‖C_H‖', '‖C_M‖', 'หมายเหตุ'], rows)
    out += '\n\nultralocal Bianchi I เทียบ PDE: class ตรงกัน %s/%s; median |Δ log₁₀ Σ²| ใน run GS: median %s, max %s dex (Phase 3: %s dex)' % (
        f(ul.get('class_agree')), f(ul.get('n')), f(ul.get('dex_med_GS_median'), '%.3f'), f(ul.get('dex_med_GS_max'), '%.3f'),
        f(reg('p3.oh8.ultralocal_dex'), '%.2f'))
    dis = get('p2.ul_disagree', []) or []
    if dis:
        out += '\n\n' + table(['run ที่ ultralocal ไม่ตรง', 'PDE', 'ultralocal', 'PDE max', 'ultralocal max'],
                              [[d[0], d[1], d[2], f(d[3], '%.3e'), f(d[4], '%.3e')] for d in dis[:20]])
    return out


def T_convloc():
    loc = get('p5.conv_loc', {}) or {}
    rows = []
    for tag, blk in loc.items():
        for N, o in sorted(blk.items(), key=lambda kv: int(kv[0])):
            pk, en = o.get('peak') or {}, o.get('end') or {}
            rows.append([tag, N, f(pk.get('CM_inf'), '%.3e'), f(pk.get('tau'), '%.2f'), f(pk.get('th_CM'), '%.3f'), f(pk.get('th_apex'), '%.3f'),
                         f(en.get('th_CM'), '%.3f'), f(en.get('Sig2_at_CM'), '%.3f'), f(en.get('P_at_CM'), '%.2f'), f(en.get('CM_inf'), '%.2e'),
                         f(o.get('onset_tail_Sx_1e8'), '%.2f'), f(o.get('tail_Sx_max'), '%.1e')])
    return table(['เคส', 'N', 'max_τ ‖C_M‖_∞ (dsnap 0.25)', 'τ ที่ max', 'θ ที่ max', 'θ ของ apex (max Σ²) ณ เวลานั้น',
                  'θ ของ max |C_M| ที่ τ สุดท้าย', 'Ω_σ ที่จุดนั้น (τ สุดท้าย)', 'P ที่จุดนั้น', '‖C_M‖_∞ ที่ τ สุดท้าย',
                  'τ ที่ spectral tail ของ S× > 10⁻⁸', 'max tail ของ S×'], rows)


MECH_TH = {'ultralocal': 'ultralocal (Kasner trapping แบบ homogeneous)', 'gradient-driven': 'gradient/spike เป็นตัวขัดขวาง',
           'gradient-assisted': 'gradient ช่วยให้เรียบขึ้น', 'same class': 'class เดียวกัน'}


def T_attr():
    s = get('p5.sp_summary', {}) or {}
    att = get('p5.sp_attr', []) or []
    fs = s.get('first_sp_grid', {}) or {}
    head = table(['ปริมาณ', 'ค่า'], [
        ['run SP ตามนิยาม spec (apex Ω_σ ≥ 0.3 หรือความโค้งไม่ถูกกด) ทั้งหมด', f(s.get('n_sp_strong'))],
        ['— ใน polarized (f_Q = 0)', f(s.get('n_sp_strong_pol'))],
        ['— ใน unpolarized', f(s.get('n_sp_strong_unpol'))],
        ['unpolarized SP ที่ apex ค้าง Kasner แม้ไม่มี gradient (ultralocal)', f(s.get('n_unpol_apex_ultralocal'))],
        ['unpolarized SP ที่ apex ค้าง Kasner เพราะ gradient/spike (ultralocal ไม่ค้าง)', f(s.get('n_unpol_apex_gradient'))],
        ['run ที่ bulk แย่กว่า ultralocal (gradient ขัดขวาง) / ดีกว่า (gradient ช่วย)',
         '%s / %s' % (f(s.get('n_bulk_gradient_driven')), f(s.get('n_bulk_gradient_assisted')))],
        ['run ที่ PDE เป็น GS แต่ ultralocal ไม่เป็น GS (gradient ช่วยกดเรียบ pixel ที่ ultralocal ค้าง)',
         '%d: %s' % (len([d for d in (get('p2.ul_disagree', []) or []) if d[1] == 'GS']),
                     ', '.join('%s (PDE %s, ultralocal %s)' % (d[0], f(d[3], '%.1e'), f(d[4], '%.2f'))
                               for d in (get('p2.ul_disagree', []) or []) if d[1] == 'GS') or '—')],
        ['แอมพลิจูด Ω_σ,0 แรกบนกริด U1 ที่พบ SP: c = 4 polarized / unpolarized',
         '%s / %s' % (f(fs.get('c4.POL'), '%.2f'), f(fs.get('c4.U1'), '%.2f'))],
        ['แอมพลิจูด Ω_σ,0 แรกบนกริด U1 ที่พบ SP: c = 5 polarized / unpolarized',
         '%s / %s' % (f(fs.get('c5.POL'), '%.2f'), f(fs.get('c5.U1'), '%.2f'))]])
    rows = [[a['name'], a['fam'], CLS_TH.get(a['cls'], a['cls']), f(a['max_end'], '%.3f'), f(a['f_s'], '%.4f'), f(a['f_K'], '%.4f'),
             CLS_TH.get(a['ul_cls'], a['ul_cls']), f(a['ul_max'], '%.3f'), MECH_TH.get(a['apex'], a['apex']), MECH_TH.get(a['bulk'], a['bulk'])]
            for a in att]
    return head + '\n\n' + table(['run', 'ตระกูล', 'class PDE', 'max Ω_σ (PDE)', 'f_s', 'f_K', 'class ultralocal', 'max Ω_σ (ultralocal)',
                                  'กลไกที่ apex', 'กลไกของ bulk'], rows)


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
              pixmap=T_pixmap, ddlna=T_ddlna, fine=T_fine, crit=T_crit, onset=T_onset, bix=T_bix, h2h=T_h2h, cons=T_cons, scope=T_scope,
              attr=T_attr, convloc=T_convloc)
TITLES = dict(score='Scorecard', proofs='SymPy residual-0 และ mpmath 40 หลัก', b1A='Benchmark 1A: homogeneous limit (PDE vs DOP853)',
              b1B='Benchmark 1B: polarized Q = 0, c = 4 เทียบ Phase 3', b1C='Benchmark 1C: vacuum unpolarized spike',
              u1='Phase diagram U1 (รวม polarized f_Q = 0)', u2='Phase diagram U2 (spike ที่ก่อตัวแล้ว)',
              u3='Phase diagram U3 (Φ, Φ̇ ไม่สม่ำเสมอ + unpolarized GW)', dbi_rows='Phase diagram แถว DBI (c = 5)',
              thr='ขอบเขตระหว่าง regime (bisection)', cmp='polarized vs unpolarized: ขอบเขตเทียบกัน', counts='จำนวน run ตาม class',
              conv='การลู่เข้า 4 ความละเอียด + Δτ/2', dbi_cmp='DBI vs canonical (ข้อมูลเริ่มต้นเดียวกัน)',
              port='FP-1/FP-2 port validation (เทียบ M13)', entry='bounce-entry probes (homogeneous)', cmb='β ↔ shear ขาเข้า และขอบ CMB',
              pixmap='แผนที่ pixel → bounce (Ω_σ(θ), Ω_grad(θ), δΦ(θ))', ddlna='δ(Δ ln a(θ)) ข้าม bounce: apex เทียบพื้นหลัง', fine='worst pixel บนกริดละเอียด + 50 หลัก',
              crit='Ω_σ^{crit,bounce} (แอมพลิจูดเริ่มต้นสูงสุดที่รอด bounce + CMB)', onset='จุดเริ่มเกิด local bounce failure (polarized vs unpolarized)', bix='3+1D ultralocal Bianchi IX + ekpyrosis c = 5',
              h2h='ตารางเปรียบเทียบหัวชนหัว', cons='constraint และ ultralocal', scope='ขอบเขตของ claim OH-8',
              attr='กลไกของ SP / PARTIAL / KT: PDE เทียบ ultralocal Bianchi I (โปรไฟล์เดียวกัน)',
              convloc='ตำแหน่งและเวลาของ constraint violation ในเคสการลู่เข้า (dsnap 0.25)')


# ------------------------------------------------------------------------------------------ texts
def texts():
    X = {}
    v = get('p5.verdict', 'n/a')
    fl = get('p5.flags', {}) or {}
    cmpd = get('p2.cmp', {}) or {}
    red = {k: (cmpd.get(k, {}) or {}) for k in ('c4.GS', 'c5.GS')}
    why = []
    def lb(row, k):
        return str(row.get('%s_status' % k, '')).startswith('lower bound')
    if fl.get('reduced_basin'):
        why.append('ขอบ GS ของ unpolarized ต่ำกว่า polarized เกินค่าคลาดเคลื่อน 0.01: c = 4 Δ = %s / %s, c = 5 Δ %s %s / %s (f_Q = 1 / 2)%s' % (
            f(red['c4.GS'].get('d_f1'), '%+.4f'), f(red['c4.GS'].get('d_f2'), '%+.4f'), '≤' if lb(red['c5.GS'], 'POL') else '=',
            f(red['c5.GS'].get('d_f1'), '%+.4f'), f(red['c5.GS'].get('d_f2'), '%+.4f'),
            (' — ที่ c = 5 polarized ยังเป็น GS ถึงจุดสูงสุดของกริด (%s) จึงเป็นขอบล่าง และการหดเป็นค่าอย่างน้อย' %
             f(red['c5.GS'].get('POL'), '%.2f')) if lb(red['c5.GS'], 'POL') else ''))
    if fl.get('sp_strong_unpol'):
        why.append('มี run unpolarized ที่เป็น SPIKE-PUNCTURED โดย apex ค้าง Kasner (Ω_σ(θ*) ≥ 0.3) %s run' % fl.get('sp_strong_unpol'))
    def onset_s(v_, kind):
        return ('≥ %s (ไม่ล้มถึงแอมพลิจูดสูงสุดที่ทดสอบ)' % f(v_, '%.4f')) if kind == 'lower bound' else f(v_, '%.4f')
    if fl.get('fold_or_cusp'):
        why.append('local bounce failure (fold / cusp / superluminality / integration failure) เริ่มที่แอมพลิจูดเริ่มต้นต่ำกว่า polarized: '
                   'polarized %s vs unpolarized %s' % (onset_s(fl.get('onset_pol'), fl.get('onset_pol_kind')), '; '.join(
                       '%s %s' % (k, onset_s(v, (fl.get('onset_unpol_kind') or {}).get(k))) for k, v in (fl.get('onset_unpol') or {}).items())))
    X['verdict'] = '**%s**' % v + ((' — เหตุผล: ' + '; '.join(why) + '.') if why else
                                    ' — ไม่พบ basin ที่หดเกินค่าคลาดเคลื่อน, ไม่พบ SP ที่ apex ค้าง Kasner และไม่พบ fold/cusp ที่ pixel แย่สุด.')
    ss = get('p5.sp_summary', {}) or {}
    if ss.get('n_sp_strong'):
        fs = ss.get('first_sp_grid', {}) or {}
        X['verdict'] += (' **กลไกของ SP (ตาราง 4.6b):** unpolarized SP %s run — apex ค้าง Kasner แม้ evolve แบบ ultralocal (ไม่มี gradient) %s run, '
                         'ค้างเพราะ gradient/spike %s run; polarized (f_Q = 0) ก็เป็น SP %s run; แอมพลิจูด Ω_σ,0 แรกบนกริด U1 ที่พบ SP: '
                         'c = 4 polarized %s / unpolarized %s, c = 5 polarized %s / unpolarized %s.' % (
                             f(ss.get('n_sp_strong_unpol')), f(ss.get('n_unpol_apex_ultralocal')), f(ss.get('n_unpol_apex_gradient')),
                             f(ss.get('n_sp_strong_pol')), f(fs.get('c4.POL'), '%.2f'), f(fs.get('c4.U1'), '%.2f'), f(fs.get('c5.POL'), '%.2f'),
                             f(fs.get('c5.U1'), '%.2f')))
        if ss.get('n_sp_strong_unpol') and not ss.get('n_unpol_apex_gradient'):
            X['verdict'] += (' ดังนั้น apex ที่ค้าง Kasner ทุก run เป็น pixel ที่หลุดจาก basin ของ attractor แบบ homogeneous (สัดส่วนสนามสเกลาร์ต่ำ; '
                             'ultralocal ให้ผลเดียวกัน) ไม่ได้ถูกสร้างโดย spike — ผลเฉพาะของ unpolarized คือการเลื่อนขอบ GS (ตาราง 4.5–4.6).')
        elif ss.get('n_unpol_apex_gradient'):
            X['verdict'] += (' มี %s run ที่ apex ค้าง Kasner เฉพาะเมื่อมี gradient (ultralocal ไม่ค้าง) — เป็นหลักฐานโดยตรงว่า spike/gradient '
                             'ขัดขวางการกดเรียบ.' % f(ss.get('n_unpol_apex_gradient')))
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
                   b1_thr('supp100.T2', '%.3f'), b1_thr('supp100.T20', '%.3f'), f(reg('p3.oh8.sup_max'), '%.3f'), b1_thr('KT', '%.3f'),
                   f(reg('p3.oh8.trapped_min'), '%.2f'),
                   'สอดคล้อง' if get('p1.1B.trapped_consistent') else '**ไม่สอดคล้อง** (ภายในตระกูลข้อมูลเริ่มต้นและหน้าต่าง τ = 20 ของ M14)'))
    X['q1'] += ('; ถ้านิยาม trapped ด้วย worst pixel (max Ω_σ ≥ 0.3) ได้ขอบ %s เทียบ Phase 3 %s → %s (|Δ| ≤ 0.03)' % (
        f(t1.get('KT_worst'), '%.4f'), f(reg('p3.oh8.trapped_min'), '%.2f'),
        'สอดคล้อง' if get('p5.trapped_worst_consistent') else 'ไม่สอดคล้อง'))
    # q2: basin shrink + SP
    sp = get('p2.sp_runs', []) or []
    def tv(row, k):
        return ('≥ ' if lb(row, k) else '') + f(row.get(k), '%.4f')
    X['q2'] = ('ขอบ GS (bisection ที่ N = 512; "≥" = ยังเป็น GS ถึงจุดสูงสุดของกริด): c = 4 polarized %s vs unpolarized f_Q = 1: %s, f_Q = 2: %s, '
               'U2 (spike v = 1.5): %s; c = 5 polarized %s vs %s, %s, U2 %s. run SP ทั้งหมด %d (apex ค้าง Kasner %d, unpolarized %d)' % (
                   tv(red['c4.GS'], 'POL'), tv(red['c4.GS'], 'U1_f1'), tv(red['c4.GS'], 'U1_f2'), tv(red['c4.GS'], 'U2'),
                   tv(red['c5.GS'], 'POL'), tv(red['c5.GS'], 'U1_f1'), tv(red['c5.GS'], 'U1_f2'), tv(red['c5.GS'], 'U2'),
                   len(sp), len(get('p2.sp_strong_runs', []) or []), len(get('p2.sp_strong_runs_unpol', []) or [])))
    if ss:
        fs = ss.get('first_sp_grid', {}) or {}
        X['q2'] += ('; polarized (f_Q = 0) เป็น SP %s run; แอมพลิจูดแรกที่พบ SP บนกริด: c = 4 %s (polarized) / %s (unpolarized), '
                    'c = 5 %s / %s; apex ของ unpolarized SP ที่ ultralocal ก็ค้าง Kasner: %s/%s run' % (
                        f(ss.get('n_sp_strong_pol')), f(fs.get('c4.POL'), '%.2f'), f(fs.get('c4.U1'), '%.2f'), f(fs.get('c5.POL'), '%.2f'),
                        f(fs.get('c5.U1'), '%.2f'), f(ss.get('n_unpol_apex_ultralocal')), f(ss.get('n_sp_strong_unpol'))))
        pk = [a_ for a_ in (get('p5.sp_attr', []) or []) if a_.get('cls') in ('PARTIAL', 'KT')]
        if pk:
            X['q2'] += ('; run ที่เป็น PARTIAL/KT %d run: %s — ultralocal (ไม่มี gradient) ของข้อมูลเดียวกันได้ %s%s' % (
                len(pk), ', '.join('%s (%s, f_s = %s, f_K = %s)' % (a_['name'], a_['cls'], f(a_.get('f_s'), '%.2f'), f(a_.get('f_K'), '%.2f'))
                                   for a_ in pk),
                ', '.join(sorted(set(str(a_.get('ul_cls')) for a_ in pk))),
                (' ทุก run (การค้างเป็นแบบ homogeneous; gradient ทำให้ PDE เรียบกว่า ultralocal ใน %d run)' %
                 sum(1 for a_ in pk if a_.get('bulk') == 'gradient-assisted')) if all(a_.get('apex') == 'ultralocal' for a_ in pk) else ''))
        dl = [red[k_].get(d_) for k_ in ('c4.GS', 'c5.GS') for d_ in ('d_f1', 'd_f2') if red[k_].get(d_) is not None]
        if dl:
            X['q2'] += ('. ขนาดการหดของ basin GS: |Δ| = %s–%s ใน Ω_σ,0 (U1 เทียบ polarized; ที่ c = 5 เป็นค่าอย่างน้อย)' % (
                f(min(abs(x_) for x_ in dl), '%.4f'), f(max(abs(x_) for x_ in dl), '%.4f')))
        if ss.get('n_sp_strong_unpol'):
            X['q2'] += ('. **ตอบ:** มี SPIKE-PUNCTURED regime จริงที่ Ω_σ,0 สูงกว่าขอบ GS' +
                        (' แต่ pixel ที่ค้าง Kasner เกิดใน polarized ด้วย (%s run)' % f(ss.get('n_sp_strong_pol')) if ss.get('n_sp_strong_pol') else
                         ' และไม่เกิดใน polarized'))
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
    fam_c = {}
    for kc, dc in cb.items():
        if dc.get('thr') is not None:
            fam_c.setdefault(kc.rsplit('.', 1)[0], []).append(dc['thr'])
    fam_c = {kc: min(xs) for kc, xs in fam_c.items()}
    pol_c = fam_c.get('POL_c5_f0')
    cmp_c = []
    for kc, thc in fam_c.items():
        if kc == 'POL_c5_f0':
            continue
        gs_ = (R.get('p2.thr.%s.GS' % kc) or {}).get('thr')
        cmp_c.append('%s %s%s%s' % (kc, ('%+.4f เทียบ polarized' % (thc - pol_c)) if pol_c is not None else '',
                                    ' (คนละตระกูลข้อมูลเริ่มต้น)' if kc.startswith('U2') else '',
                                    (', ต่างจากขอบ GS ของตัวเองที่ N = 512 %+.4f' % (thc - gs_)) if gs_ is not None else ''))
    if cmp_c:
        cbs += ' (min ของ FP-1/FP-2: %s)' % '; '.join(cmp_c)
    ddl = get('p5.ddlna', {}) or {}

    def dd_case(case):
        ap = [abs(v['apex_minus_median']) for k, v in ddl.items() if k.startswith(case + '.') and v.get('apex_minus_median') is not None]
        sp_ = [v['spread_max'] for k, v in ddl.items() if k.startswith(case + '.') and v.get('spread_max') is not None]
        return '%s: apex − พื้นหลัง %s, spread %s' % (case, f(max(ap), '%.2e') if ap else 'n/a (apex ไม่ข้าม bounce)',
                                                     f(max(sp_), '%.2e') if sp_ else 'n/a')
    dds = '; '.join(dd_case(case) for case in pm)
    on = get('p4.onset', {}) or {}
    ons = '; '.join('%s: %s' % (k, ('onset %s' % f(d.get('onset'), '%.4f')) if d.get('onset') is not None else d.get('status')) for k, d in on.items())
    X['q4'] = ('%s. ขอบ CMB (β proxy): Ω_σ,entry วิกฤต FP-1 = %s, FP-2 = %s. Ω_σ^{crit,bounce} (initial amplitude สูงสุดที่รอดทั้ง bounce และ CMB): %s. '
               'แอมพลิจูดที่เริ่มเกิด local bounce failure: %s. |δ(Δ ln a(θ))| เทียบ ~10⁻⁵: %s' % (
                   '; '.join(parts), f(get('p4.cmb/fp1/Om_s_crit'), '%.3e'), f(get('p4.cmb/fp2/Om_s_crit'), '%.3e'), cbs or 'n/a',
                   ons or 'n/a', dds or 'n/a'))
    # 1B: the shortest window cannot reach 100x suppression at any amplitude (attractor-rate bound)
    r1b = get('p1.1B.runs', []) or []
    sup2 = [r['max_at']['2'] / r['max0'] for r in r1b if (r.get('max_at') or {}).get('2') is not None and r.get('max0')]
    c1b = r1b[0].get('c') if r1b else None
    if sup2 and c1b:
        X['b1B_note'] = ('หมายเหตุ: ที่หน้าต่าง Δτ = 2 ไม่มีแอมพลิจูดใดในการสแกน (%d ค่า, Ω_σ,0 = %s–%s) ที่กด Ω_σ^max ได้ถึง 100×: อัตราส่วนที่ดีที่สุด = %s '
                         '(≈ %s×) ซึ่งอยู่ระดับเดียวกับการกดตามอัตรา attractor e^{Δτ(12/c² − 2)} = %s (≈ %s×) ที่ c = %s; ขอบ 0.263 ของ Phase 3 จึงไม่ใช่ขอบ "กด 100× ภายใน '
                         'Δ ln|H| = 2" ของ M14 (ตัวแปรเวลา/หน้าต่างต่างกัน) — ตัวเลขทั้งสองเทียบกันตรง ๆ ไม่ได้ และ 1B ข้อนี้รายงานว่าไม่ผ่านตามเกณฑ์ที่ตั้งไว้' % (
                             len(r1b), f(min(r['Om0'] for r in r1b), '%.2f'), f(max(r['Om0'] for r in r1b), '%.2f'), f(min(sup2), '%.4f'),
                             f(1.0 / min(sup2), '%.0f'), f(math.exp(2.0 * (12.0 / c1b ** 2 - 2.0)), '%.4f'),
                             f(math.exp(-2.0 * (12.0 / c1b ** 2 - 2.0)), '%.0f'), f(c1b, '%g')))
    else:
        X['b1B_note'] = ''
    X['q1'] += '. ' + X['b1B_note'] if X['b1B_note'] else ''
    X['conditions'] = ('(i) β ของ CMB ใช้ proxy β := Σ(t_B + 20) ของ pixel (สมมติฐานเงื่อนไข: ไม่ได้ transfer ถึง last scattering); '
                       '(ii) ผลจำแนกที่หน้าต่าง Δτ = %s; (iii) ตระกูลข้อมูลเริ่มต้น U1/U2/U3 ที่สร้างให้สอดคล้อง constraint '
                       '(Ω_grad,0 = %s, potential แบบ shape rule); (iv) 1+1D T²-symmetric เท่านั้น' % (
                           f(get('p1.settings/TAU_END'), '%g'), f(get('p1.settings/G0'), '%g')))
    co = get('p5.conv_obs', {}) or {}
    cs = []
    for tag, o in co.items():
        cs.append('เคส %s: class ที่ N = 256→2048 = %s, max Ω_σ(%s) ต่างกันระหว่าง N = 1024/2048 %s (relative), '
                  'max_τ ‖C_M‖_∞ (N = 2048)/(N = 256) = %s' % (tag, '/'.join(o.get('cls') or []), (o.get('T_last') or '').replace('T', 'τ = '),
                                                             f(o.get('max_Sig2_rel_finest'), '%.1e'), f(o.get('CM_inf_max_trend'), '%.2g')))
    if cs:
        X['conditions'] += '; (v) การลู่เข้า (ตาราง 5.1): ' + '; '.join(cs)
    lim = []
    dm = get('p2.u3.dphi_max', []) or []
    if dm:
        lim.append('- **U3 ถูกจำกัดโดย momentum constraint:** flux x Φ′ บังคับ S₊ ผ่าน constraint จึงมี shear floor; δΦ ที่สร้างได้สูงสุด: ' +
                   '; '.join('c = %s, Ω_σ,0 = %s → δΦ_max = %s' % (f(d['c'], '%g'), f(d['Om0'], '%.2f'), f(d.get('dphi_max'), '%.4f')) for d in dm) +
                   ' — แอมพลิจูด nominal ที่ใหญ่กว่านี้สร้างข้อมูลที่สอดคล้อง constraint ไม่ได้ (ไม่ได้ "โยนโปรไฟล์ที่ละเมิด constraint")')
    if not get('p1.1B.trapped_consistent'):
        lim.append('- **Benchmark 1B ไม่ reproduce ตัวเลขของ Phase 3 ตามเกณฑ์ที่ตั้งไว้:** (a) ขอบ Kasner-trapped ตามนิยาม spec (f_K ≥ 0.5 โดยปริมาตร): '
                   '%s เทียบ Phase 3 ≥ %s; ถ้าอ่าน "trapped" เป็น worst pixel (Ω_σ^max(end) ≥ 0.3) ได้ %s ซึ่ง%sกับ Phase 3 (|Δ| ≤ 0.03) — '
                   'ตัวเลข Phase 3 จึงน่าจะตรงกับการอ่านแบบ worst pixel มากกว่า (ไม่ได้ตรวจกับโค้ด Phase 3); (b) ขอบ suppression %s ของ Phase 3 '
                   'ไม่ถูก reproduce ที่หน้าต่างใดใน Δτ ∈ [2, 20] (M14: %s ที่ Δτ = 4 ถึง %s ที่ Δτ = 20; ที่ Δτ = 2 %s) — ตัวแปรเวลาและหน้าต่างของ '
                   'Phase 3 ต่างจาก Δ ln|H| ของ M14 จึงเทียบตรง ๆ ไม่ได้' % (
                       b1_thr('KT'), f(reg('p3.oh8.trapped_min'), '%.2f'), b1_thr('KT_worst'),
                       'สอดคล้อง' if get('p5.trapped_worst_consistent') else 'ไม่สอดคล้อง', f(reg('p3.oh8.sup_max'), '%.3f'),
                       b1_thr('supp100.T4'), b1_thr('supp100.T20'), b1_thr('supp100.T2')))
    ob = co.get('B') or {}
    cvb = (get('p3.conv', {}) or {}).get('B') or {}
    if ob and ob.get('CM_inf_max_trend') is not None and ob['CM_inf_max_trend'] > 0.5:
        lb = (get('p5.conv_loc', {}) or {}).get('B') or {}
        Ns_ = sorted(lb, key=int)
        ons = [(lb[n].get('onset_tail_Sx_1e8')) for n in Ns_]
        dif = [b - a for a, b in zip(ons, ons[1:]) if a is not None and b is not None]
        kk = (math.log(2.0) / (sum(dif) / len(dif))) if dif and sum(dif) > 0 else None
        t8 = ((cvb.get('T8') or {}).get('CM_inf') or {}).get('order')
        lim.append('- **SP case ไม่ลู่เข้าใน constraint:** เคส B (%s) มี max_τ ‖C_M‖_∞ = %s และ max_τ ‖C_H‖_∞ = %s ที่ N = %s '
                   '(ไม่ลดลงตาม N) ขณะที่ class (%s) และ max Ω_σ ที่ τ สุดท้ายลู่เข้า (ต่างกัน %s ระหว่าง N = 1024/2048); ที่ τ = 8 '
                   '‖C_M‖_∞ ยังลู่เข้าด้วยอันดับ %s. ตาราง 5.1b: |C_M| สูงสุดอยู่ที่ θ = %s ไม่ใช่ที่ apex ที่ค้าง Kasner (θ = %s); จุดนั้นยังมี '
                   'Ω_σ(τ สุดท้าย) = %s และ P = %s; spectral tail ของ S× เกิน 10⁻⁸ ที่ τ = %s (N = %s) — การเพิ่ม N สองเท่าเลื่อนออกเพียง %s '
                   '(อัตราแคบลงประมาณ k = ln 2/Δτ ≈ %s ต่อหน่วย τ) ซึ่งเป็นลักษณะของโครงสร้าง spike ที่แคบลงแบบ exponential จนกริด N ≤ 2048 '
                   'ตามไม่ทันภายในหน้าต่าง Δτ = %s. ดังนั้นตัวเลขของ run SP ช่วงปลายหน้าต่างมี error ของ constraint ที่ไม่ได้ควบคุม '
                   '(class SP และ apex รองรับด้วย ultralocal แต่ค่า Ω_σ ที่จุด spike ที่สองไม่ใช่ผลที่ลู่เข้า)' % (
                       (get('p3.case_B', {}) or {}).get('source'), f(cvb.get('CM_inf_max'), '%.2e'), f(cvb.get('CH_inf_max'), '%.2e'),
                       f(cvb.get('N'), '%d'), '/'.join(ob.get('cls') or []), f(ob.get('max_Sig2_rel_finest'), '%.1e'), f(t8, '%.2f'),
                       f([(lb[n].get('peak') or {}).get('th_CM') for n in Ns_], '%.3f'),
                       f([(lb[n].get('peak') or {}).get('th_apex') for n in Ns_], '%.3f'),
                       f([(lb[n].get('end') or {}).get('Sig2_at_CM') for n in Ns_], '%.3f'),
                       f([(lb[n].get('end') or {}).get('P_at_CM') for n in Ns_], '%.1f'), f(ons, '%.2f'), ', '.join(Ns_), f(dif, '%.2f'),
                       f(kk, '%.2f'), f(get('p1.settings/TAU_END'), '%g')))
    pm_ = get('p4.pixmap', {}) or {}
    bcmb = reg('m6.beta_bound')
    for case in ('NC_U1', 'NC_U2'):
        sm = (pm_.get(case) or {}).get('summary') or {}
        bm = max((s.get('beta_max') or 0) for s in sm.values()) if sm else None
        if bm is not None and bcmb is not None and bm >= bcmb:
            lim.append('- **GS ≠ ผ่าน CMB:** โปรไฟล์ %s (max Ω_σ = %s < 10⁻⁴ จึงเป็น GS) ให้ β สูงสุด %s ≥ %s; ต้องมี Ω_σ,entry < %s (FP-1) / %s (FP-2) '
                       'ที่ทุก pixel จึงผ่าน CMB proxy' % (case, f((pm_.get(case) or {}).get('Sig2_max'), '%.2e'), f(bm, '%.2e'), f(bcmb, '%.2e'),
                                                      f(get('p4.cmb/fp1/Om_s_crit'), '%.2e'), f(get('p4.cmb/fp2/Om_s_crit'), '%.2e')))
    lim.append('- **β proxy:** Σ(t_B + 20) ไม่ใช่ |β| ที่ last scattering; ค่าเกณฑ์ Ω_σ,entry วิกฤตจึงเป็นเงื่อนไข')
    lim.append('- **separate universe ระหว่าง bounce:** แต่ละ pixel ข้าม bounce แยกกัน (ไม่มี gradient coupling ระหว่าง bounce)')
    lim.append('- **1+1D ≠ 3+1D:** ไม่มี twist, ไม่มี spike ที่ชนกันในหลายทิศทาง; Bianchi IX ที่ใช้เป็น ultralocal')
    X['limits'] = '\n'.join(lim)
    # run history (results/M14_log.txt is append-only): which run produced each stored part
    runs_ = []
    lp = os.path.join(os.path.dirname(RES), 'M14_log.txt')
    if os.path.exists(lp):
        for ln in open(lp, encoding='utf-8'):
            if 'M14 start: parts ' in ln:
                body = ln.split('M14 start: parts ', 1)[1]
                runs_.append((body.split(', nproc')[0].strip(), body.split('nproc ')[1].split(',')[0].strip() if 'nproc ' in body else '?'))
    if runs_:
        last = {}
        for i_, (pp, _) in enumerate(runs_, 1):
            for p_ in pp.split(','):
                last[p_.strip()] = i_
        X['runlog'] = ('ประวัติการรันใน `results/M14_log.txt` (บันทึกต่อท้าย, เรียงตามเวลา): %s. ค่าใน `results/M14_results.json` มาจากการรันครั้งล่าสุดของแต่ละ part: %s. '
                       'Part 5 (วิเคราะห์จากผลที่เก็บไว้ + rerun เคสลู่เข้าแบบ snapshot ถี่) ถูกรันซ้ำหลังแก้ตรรกะ onset ของ fold และรูปแบบตัวเลขใน scorecard; '
                       'Part 2 ถูกรันซ้ำหลังแก้การรวม slope ให้แยกตาม c (เดิมรวม median ของ c = 4 กับ c = 5) — ทุก run ถูก evolve ใหม่และได้ค่าตรงกับการรันก่อนหน้า '
                       'ทุกค่า (เทียบ part_part2.json ทั้งไฟล์; ต่างเฉพาะคีย์ slope ที่แก้) จึงไม่ได้รัน Part 3/4 ที่ใช้ขอบจาก Part 2 ซ้ำ' % (
                           ' → '.join('ครั้งที่ %d: parts %s (nproc %s)' % (i_, pp, np_) for i_, (pp, np_) in enumerate(runs_, 1)),
                           ', '.join('Part %s ← ครั้งที่ %d' % (k_, last[k_]) for k_ in sorted(last))))
    else:
        X['runlog'] = ''
    ok_all = v.startswith('OH-8')
    X['next'] = ('แนะนำ **Working Paper v2.1** ก่อน (รวมผล OH-8 1+1D unpolarized + ขอบเขต Ω_σ^{crit,bounce} เข้า paper) แล้วจึง Mission 10 (OH-6)'
                 if ok_all else
                 'แนะนำ **Working Paper v2.1** เพื่อบันทึกข้อจำกัดนี้ (ลด claim OH-8 เป็น "basin ลดลง/มีเงื่อนไข" พร้อม Ω_σ^{crit,bounce} '
                 'และเงื่อนไข CMB ต่อ pixel) ก่อนไป Mission 10 (OH-6 3D lattice continuum limit); M14 ไม่ได้ทดสอบคำถามของ OH-6 '
                 'และข้อจำกัด 1+1D ≠ 3+1D ในหัวข้อ 8 ยังเปิดอยู่')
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
