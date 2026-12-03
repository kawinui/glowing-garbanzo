#!/usr/bin/env python3
"""M13 report builder: every number in results/M13_tables.md and REPORT_M13_FP2_FULL_AUDIT.md is read from
results/M13_results.json (no number is typed by hand).

placeholders in M13_report_template.md
  {{v:KEY|FMT}}   value of results[KEY]; nested access with '/', e.g. {{v:p2.s2.8001x121/GS_min|%.6g}}
  {{t:NAME}}      a generated table (the same tables are written to results/M13_tables.md)
  {{x:NAME}}      a generated sentence whose wording depends on the results (verdict, answers, trap status)
"""
import json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.environ.get('M13_RESULTS', os.path.join(HERE, 'results', 'M13_results.json'))
TPL = os.path.join(HERE, 'M13_report_template.md')
OUT_T = os.path.join(HERE, 'results', 'M13_tables.md')
OUT_R = os.path.join(HERE, 'REPORT_M13_FP2_FULL_AUDIT.md')
R = json.load(open(RES))
MISSING = []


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
        s = fmt % x
        return s
    if isinstance(x, (list, tuple)):
        return '[' + ', '.join(f(y, fmt) for y in x) + ']'
    if isinstance(x, str) and x.strip().lower() == 'nan':
        return 'n/a'
    return str(x).replace('|', '\\|')


def _esc(s):
    # escape the pipes of a table-cell text (|t|, |z|, ...) so that it stays one markdown cell; already escaped pipes are kept
    return re.sub(r'(?<!\\)\|', r'\\|', s)


def table(head, rows):
    out = ['| ' + ' | '.join(_esc(h) for h in head) + ' |', '|' + '|'.join(['---'] * len(head)) + '|']
    for r in rows:
        out.append('| ' + ' | '.join(_esc(c) if isinstance(c, str) else f(c) for c in r) + ' |')
    return '\n'.join(out)


def kap_s(k):
    return 'k%g' % k


MODELS = [('fp1', 'FP-1'), ('fp2', 'FP-2'), ('fp2b', 'FP-2b')]


# ------------------------------------------------------------------------------------------ tables
def T_verdict():
    c = get('p5.criteria_list', [])
    rows = [[k, 'PASS' if v else '**FAIL**'] for k, v in c]
    rows.append(['**รวม**', '%s/%s' % (get('p5.criteria_pass'), get('p5.criteria_n'))])
    rows.append(['**คำตัดสิน**', '**%s**' % get('p5.verdict')])
    return table(['เกณฑ์ (FP-2 fiducial)', 'ผล'], rows)


def T_fd():
    rows = []
    for nn in (192, 384):
        for n in (1, 2, 3, 4):
            d = get('p1.fd.%d.S%d' % (nn, n), {})
            rows.append(['S%d' % n, nn, f(d.get('fd'), '%.16g'), f(d.get('ve'), '%.16g'), f(d.get('rel_h'), '%.2e'), f(d.get('rel'), '%.2e'),
                         f(d.get('imag_ve'), '%.1e')])
    return table(['order', 'GL nodes', 'covariant FD (Richardson h, h/2)', 'vertex engine (SymPy -> ADM)', 'rel. err (single h)',
                  'rel. err (Richardson)', '|Im| engine'], rows)


def T_identities():
    rows = [
        ['SymPy: L0 = d/dt[a^3(M0 - 2H)] (M-trick)', f(get('p1.sym.L0_identity'))],
        ['SymPy: tadpole alpha -> C2, pi -> phidot C1', '%s / %s' % (f(get('p1.sym.tadpole_alpha_is_C2')), f(get('p1.sym.tadpole_pi_is_phidot_C1')))],
        ['SymPy: no pi-dot^2 in L2 (0-DOF clock); K22 = 0', '%s / %s' % (f(get('p1.sym.no_pidot2_in_L2')), f(get('p1.sym.K22_zero')))],
        ['SymPy: det K(H = 0)', f(get('p1.sym.detK_H0'))],
        ['SymPy: no bare 1/mu^2 in G_S', f(get('p1.sym.no_bare_inv_mu2'))],
        ['Faà di Bruno identities: number / all residuals exactly 0', '%s / %s' % (f(get('p1.sym.faa_di_bruno_n')), f(get('p1.sym.faa_di_bruno_zero')))],
        ['Taylor-mode jets vs SymPy series (35 digits)', f(get('p1.jet_vs_sympy_30d'), '%.2e')],
        ['(G_S, F_S) closed form vs engine (30 digits, 12 points)', f(get('p1.s2x.max_rel'), '%.2e')],
        ['covariant <-> ADM pointwise identity (40 digits, 4 points)', f(get('p1.cov_adm.max_rel'), '%.2e')],
        ['minisuperspace Euler-Lagrange (40 digits, %s checks)' % f(get('p2.fid.el40_n')), f(get('p2.fid.el40_max'), '%.2e')],
        ['static zero-reconstruction audit (final source)', 'CLEAN' if get('p5.audit/clean') else 'VIOLATION'],
    ]
    return table(['identity / cross-check', 'result'], rows)


def T_basin():
    rows = [['801x41', get('p2.basin.pass_801x41')], ['8001x121', get('p2.basin.pass_8001x121')], ['16001x241', get('p2.basin.pass_16001x241')],
            ['all grids + 50 digits', get('p2.basin.pass_all')], ['FP-2b: first Halton points, 801x41', get('p5.fp2b.basin20')]]
    recs = get('p2.basin.records', [])
    if recs:
        rows.append(['range min phidot_c over basin', f(min(r.get('min_pd', 9) for r in recs), '%.4g')])
        rows.append(['range min Dhat over basin', f(min(r.get('min_Dhat', 9) for r in recs), '%.4g')])
    return table(['basin (phi_c,i in [-22,-18], dPhi in [-0.25,0.25], Omega_r, Omega_sigma in [0,0.3])',
                  'pass / %s (FP-2b: / %s)' % (len(recs) if recs else 'n/a', f(get('p5.fp2b.basin_n')))], rows)


def T_box():
    cl = get('p2.box5.classes', {})
    rows = [[k, v] for k, v in sorted(cl.items(), key=lambda kv: -kv[1])]
    rows.append(['**pass / total**', '%s/%s' % (get('p2.box5.pass'), get('p2.box5.total'))])
    return table(['5D box (h0, V0, c2, kap, lam) x {0.75, 1, 1.25}, 801x41: class', 'count'], rows)


def T_edges():
    e = get('p2.edges', {})
    rows = []
    for p, d in e.items():
        if not isinstance(d, dict):
            continue
        cls = '; '.join('%s: %d' % (k, v) for k, v in sorted(d.get('classes', {}).items(), key=lambda kv: -kv[1]))
        rows.append([p, '%s/%s' % (d.get('n_pass'), d.get('n')), f(d.get('range'), '%.4g'), cls])
    rows.append(['clock stops', 'folds %s, cusps %s' % (get('p2.edges.n_fold'), get('p2.edges.n_cusp')), '', 'fold = D_c -> 0 event; cusp = Num -> 0 event'])
    return table(['parameter (1D sweep)', 'pass', 'pass range', 'failure classes'], rows)


def T_edges_fine():
    fe = get('p5.edges_fine', {})
    rows = []
    for key in sorted(fe):
        d = fe[key]
        nm, par = key.split('.', 1)
        lab = {'fp2': 'FP-2', 'fp1': 'FP-1'}.get(nm, nm)
        if not d.get('fiducial_pass'):
            rows.append([lab, par, 'fiducial fails: %s' % d.get('class_fid'), '', '', '', ''])
            continue
        reg = ''
        if nm == 'fp1':
            reg = '%s/%s' % (f(get('reg.m12.edge.%s.n_pass' % par)), f(get('reg.m12.edge.%s.n' % par)))
        rows.append([lab, par, f(d.get('fiducial'), '%.6g'), '[%s, %s]' % (f(d['window'][0], '%.6g'), f(d['window'][1], '%.6g')),
                     '[%s, %s]' % (f(d['window_factor'][0], '%.4f'), f(d['window_factor'][1], '%.4f')),
                     f(d.get('rel_width'), '%.4f'), f(d.get('bracket_res'), '%.1e'),
                     '%s/%s' % (d.get('coarse_pass'), d.get('coarse_n')) + ((' (M12: %s)' % reg) if reg else ''),
                     '%s | %s' % (d.get('class_lo'), d.get('class_hi'))])
    return table(['model', 'parameter', 'fiducial', 'pass window (refined)', 'window / fiducial', 'relative width', 'bracket resolution',
                  'coarse re-sweep pass (geomspace 1/3..3)', 'failure below | above'], rows)


def T_regularity():
    rows = []
    for k in sorted(R):
        if k.startswith('p3.reg.') and isinstance(R[k], dict) and 'pp' in R[k]:
            d = R[k]
            nn = sorted(d['pp'], key=int)
            rows.append([d['label'], d.get('ncomp'), f(d['pp'][nn[-1]], '%.2e'), f(d['pp'][nn[0]], '%.2e'), f(d.get('trunc'), '%.1e'),
                         f(d.get('t'), '%.4f'), f(d.get('r'), '%.3g')])
    return table(['centre', 'components', 'principal part (96 nodes)', '(48 nodes)', 'series truncation', 't_c - t_B', 'contour radius'], rows)


def T_lambda():
    rows = []
    for nm, lab in MODELS:
        for g in (1, 2):
            p = 'p3.sc.%s.g%d.' % (nm, g)
            if p + 'EBmax3' not in R:
                continue
            rows.append(['%s (%dx %s)' % (lab, g, f(R.get(p + 'grid'))), f(R[p + 'EBmax3'], '%.4e'), f(R.get(p + 'EBmax4'), '%.4e'),
                         f(R.get(p + 'L3min.1e+15'), '%.4g'), f(R.get(p + 'L4min.1e+15'), '%.4g'), f(R.get(p + 'L3_tB.1e+15'), '%.4g'),
                         f(R.get(p + 'EBmax3_far'), '%.3e'), '%s / %s / %s' % (f(R.get(p + 'slope3_UV'), '%.3f'), f(R.get(p + 'slope4_UV'), '%.3f'),
                                                                        f(R.get(p + 'slope3_IR'), '%.3f'))])
    rows.append(['FP-1 (M12 registry, M12 definition)', f(get('reg.m12.EBmax3'), '%.4e'), f(get('reg.m12.EBmax4'), '%.4e'),
                 f(get('reg.m12.L3_1e15'), '%.4g'), f(get('reg.m12.L4_1e15'), '%.4g'), '', '', ''])
    rows.append(['FP-2 transferred to the M12 normalisation', f(get('p5.EBmax_transferred.fp2'), '%.4e'), '', '', '', '', '', ''])
    rows.append(['FP-2b transferred to the M12 normalisation', f(get('p5.EBmax_transferred.fp2b'), '%.4e'), '', '', '', '', '', ''])
    return table(['model (grid t x k x q)', 'E_B,max^(3) [GeV]', 'E_B,max^(4) [GeV]', 'Lambda3_min/H_B (1e15)', 'Lambda4_min/H_B (1e15)',
                  'Lambda3(t_B)/H_B (1e15)', 'E_B,max^(3) far', 'UV slope R3 / R4, IR slope R3'], rows)


def T_scales():
    rows = []
    for nm, lab in MODELS:
        if 'p3.hm.%s.MH_min_global' % nm not in R:
            continue
        for EB in ('1e+11', '1e+13', '1e+14', '1e+15', '1e+16'):
            L = R.get('p3.hm.%s.Lmin.%s' % (nm, EB))
            MH = R['p3.hm.%s.MH_min_global' % nm]
            ol = R.get('p3.loop.%s.%s' % (nm, EB), {})
            rows.append([lab, EB, f(MH, '%.4f'), f(L, '%.4g'), 'yes' if (L and 1 < MH <= L) else '**no**', f(R.get('p3.hm.%s.Tb_over_L.%s' % (nm, EB)), '%.3g'),
                         f(ol.get('max'), '%.2e')])
    return table(['model', 'E_B [GeV]', 'M_H,min/H_B', 'Lambda_sc,min/H_B', 'H_B < M_H <= Lambda_sc', 'T_b/Lambda_min', 'one-loop max'], rows)


def T_closing():
    rows = []
    for nm, lab in MODELS:
        if 'p3.hm.%s.MH_min_global' % nm not in R:
            continue
        rows.append([lab, f(R.get('p3.hm.%s.MH_min_global' % nm), '%.4f'), f(R.get('p3.hm.%s.MH_min_bounce' % nm), '%.4f'),
                     f(R.get('p3.hm.%s.EB_close.global' % nm), '%.4e'), f(R.get('p3.hm.%s.EB_hier3.global' % nm), '%.4e'),
                     f(R.get('p5.EBmax_M13.%s' % nm), '%.4e'), f(R.get('p3.hm.%s.ratio_1e15' % nm), '%.4f')])
    rows.append(['FP-1 (M12 registry)', f(get('reg.m12.MH'), '%.4f'), '', f(get('reg.m12.EB_close'), '%.4e'), f(get('reg.m12.EB_hier3'), '%.4e'),
                 f(get('reg.m12.EBmax'), '%.4e'), ''])
    return table(['model', 'M_H,min (global)', 'M_H (at t_B)', 'E_B: ordering closes', 'E_B: 3x hierarchy', 'E_B,max', 'Lambda_min/M_H (1e15)'], rows)


def T_R42():
    rows = []
    for nm, lab in MODELS:
        a = R.get('p3.hm.%s.audit' % nm)
        if not a:
            continue
        for ml, d in a['MH'].items():
            rows.append([lab, ml, f(d['MH'], '%.4g'), f(d['R42_sup'], '%.3e'), f(d['R42_pt'], '%.3e'), f(d['Jdd_pt'], '%.3e'), f(d['chiH_max'], '%.3e'),
                         f(d['MHeff2_min'], '%.4g')])
        rows.append([lab, 'eps_X = 2 c2 |X| (max)', '', f(a.get('epsX'), '%.4g'), '', '', 'J~ zero crossings: %s' % a.get('n_zero_cross'), ''])
    for nm, lab in (('fp2', 'FP-2'), ('fp2b', 'FP-2b')):
        u = R.get('p3.uv.%s' % nm)
        if u:
            rows.append([lab, 'UV: K_UV = 1 - 2 sqrt(2c2) J~ = -2 P_X', '', 'min %s' % f(u['Kuv_min'], '%.5f'), 't_B %s' % f(u['Kuv_tB'], '%.5f'),
                         'identity %s' % f(u['identity'], '%.1e'), 'c_UV^2 = %s' % f(u['cUV2']), ''])
    return table(['model', 'mass scale', 'M [H_B]', 'R_4/2 sup', 'R_4/2 pointwise', '|J~dd|/(M^2 J~)', 'max chi_H', 'min M_H,eff^2'], rows)


def T_hessian():
    rows = []
    for nm, lab in MODELS:
        if 'p3.hess.%s.meff2_tB' % nm not in R:
            continue
        ol = R.get('p3.loop.%s.1e+15' % nm, {})
        rows.append([lab, f(R['p3.hess.%s.VPP_tB' % nm], '%.4f'), f(R['p3.hess.%s.meff2_tB' % nm], '%.4f'), f(R.get('p3.hess.%s.window' % nm), '%.3f'),
                     f(R.get('p3.hess.%s.Cphi_min_abs' % nm), '%.3e'), f(R.get('p3.ward.%s' % nm), '%.2e'),
                     '; '.join('%s %.1e' % (k, v) for k, v in ol.items() if k != 'max')])
    return table(['model', 'bare V_PhiPhi(t_B)', 'screened m_eff^2(t_B)', 'm_eff^2 > 0 on t - t_B in', 'min |C_phi|', 'Ward', 'one loop at 1e15 GeV'], rows)


def T_matter():
    rows = []
    for nm, lab in (('fp2', 'FP-2'), ('fp1', 'FP-1')):
        w = R.get('p4.matter.%s.weyl' % nm, {})
        rows.append([lab, f(R.get('p4.matter.%s.order_absmax' % nm), '%.2e'), '; '.join('%s: %s' % (k, f(v, '%.4g')) for k, v in w.items())])
    rows.append(['FP-1 (M12 registry)', f(get('reg.m12.matter_order'), '%.2e'), 'k=1 max %s' % f(get('reg.m12.weyl_k1'), '%.4g')])
    for nm, lab in (('fp2', 'FP-2'), ('fp1', 'FP-1')):
        rows.append(['%s transfer |T_zeta - 1|' % lab, 'slope %s' % f(R.get('p4.transfer.%s.slope' % nm), '%.4f'),
                     'k^2 coefficient %s' % f(R.get('p4.transfer.%s.coef' % nm), '%.4g')])
    return table(['model', 'max |local order| at t_B, Hdot = 0', 'max |Phi_B + Psi_B| (zeta_i = 1) [min, max over runs]'], rows)


def T_fnl():
    rows = []
    for nm, lab in MODELS:
        for kap in (1.0, 0.003):
            for sh in ('equil', 'squeezed', 'folded'):
                p = 'p4.fnl.%s.%s.%s' % (nm, sh, kap_s(kap))
                if p + '.te' not in R:
                    continue
                te = R[p + '.te']
                es = R.get(p + '.eps_scan.20')
                rows.append([lab, sh, f(kap), f(R.get(p + '.t_start'), '%.4g'), f(te.get('20.0', {}).get('fnl'), '%.5g'), f(te.get('160.0', {}).get('fnl'), '%.5g'),
                             f(R.get(p + '.inf'), '%.5g'), f(es, '%.5g') if es else '', f(R.get(p + '.eps0.20'), '%.5g'),
                             f(R.get(p + '.eps0.inf'), '%.5g'), f(te.get('20.0', {}).get('boundary_share'), '%.2e')])
    rows.append(['FP-1 (M12 registry)', 'equil', '0.003', '', '', '', f(get('reg.m12.fnl_inf'), '%.5g'), '', '', '', ''])
    return table(['model', 'shape', 'kappa', 't_start', 'f_NL(t_e=20)', 'f_NL(t_e=160)', 't_e -> inf (eps=0.1)', 'eps = 0.2/0.1/0.05 at t_e=20',
                  'eps -> 0 (t_e=20)', 'eps -> 0, t_e -> inf', 'boundary share'], rows)


def T_tensor():
    rows = []
    for nm, lab in MODELS:
        d = R.get('p4.tensor.%s' % nm)
        if d:
            rows.append([lab, f(d['60']['I3'], '%.6g'), f(d['120']['I3'], '%.6g'), f(d['120']['kpeak'], '%.4g'), f(d['120']['norm_err'], '%.1e')])
    rows.append(['FP-1 (M12 registry)', '', f(get('reg.m12.I3'), '%.6g'), '', ''])
    return table(['model', 'I3 (60 k)', 'I3 (120 k)', 'k_peak', 'max ||alpha|^2 - |beta|^2 - 1|'], rows)


def T_plugin():
    rows = []
    for nm, lab in (('fp2', 'FP-2'), ('fp1', 'FP-1')):
        p = 'p4.plugin.%s.' % nm
        rows.append([lab, '%s/20' % R.get(p + 'cycles_ok'), '%s/7' % R.get(p + 'stress_ok'), f(R.get(p + 'friedmann_max'), '%.2e'), f(R.get(p + 'pd_range'), '%.4f'),
                     f(R.get(p + 'dlna_spread'), '%.1e'), f(R.get(p + 'dF_exit_max'), '%.3e'), f(R.get(p + 'newton_vs_clock_H'), '%.1e'),
                     f(R.get(p + 'free_radau_C2_max'), '%.1e')])
    rows.append(['FP-1 (M12 registry)', '%s/20' % f(get('reg.m12.ncycles')), '%s/7' % f(get('reg.m12.nstress')), f(get('reg.m12.plugin_constraint'), '%.2e'),
                 '', '', '', '', ''])
    return table(['model', 'cycles', 'stress tests', 'max Friedmann residual', "phi_c' range", 'cycle spread Delta ln a', 'max exit dPhi',
                  '2x2-Newton vs clock |dH|', 'free Radau C2 drift'], rows)


def T_stress():
    rows = []
    for nm, lab in (('fp2', 'FP-2'), ('fp1', 'FP-1')):
        for s in R.get('p4.plugin.%s.stress' % nm, []):
            rows.append([lab, f(s.get('Om_r')), f(s.get('Om_s')), f(s.get('dF')), 'bounce' if s.get('ok') else '**' + str(s.get('reason')) + '**',
                         f(s.get('friedmann'), '%.1e'), f(s.get('pd_min'), '%.4f'), f(s.get('min_Dhat'), '%.4f')])
    return table(['model', 'Omega_r', 'Omega_sigma', 'dPhi', 'outcome', 'Friedmann', "min phi_c'", 'min Dhat'], rows)


def T_h2h():
    rows = [[r['item'], f(r['M11']), f(r['FP1_M12']), f(r['FP1_M13']), f(r['FP2']), f(r['FP2b']), r.get('note', '')] for r in get('p5.h2h', [])]
    return table(['item', 'B1+K (M11)', 'FP-1 (M12 registry)', 'FP-1 (M13 recomputed)', 'FP-2 (fiducial)', 'FP-2b', 'note'], rows)


def T_score():
    rows = []
    for r in get('p5.scorecard', []):
        st = r['status']
        st = st if st == 'PASS' else '**%s**' % st
        rows.append([r['category'], r['quantity'], f(r['prediction'], '%.6g'), f(r['observation']), f(r['z'], '%.3f') if r['z'] is not None else '',
                     st, f(r['fp1_M12']) if r['fp1_M12'] else '', r['source'], r.get('note', '')])
    sc = get('p5.score', {})
    rows.append(['**รวม**', ', '.join('%s %d' % (k, v) for k, v in sorted(sc.items())), '', '', 'max |z| %s' % f(get('p5.score.max_abs_z'), '%.3f'), '',
                 'M12 FP-1: PASS %s / %s' % (f(get('reg.m12.score_pass')), f(get('reg.m12.score_total'))), '', ''])
    return table(['category', 'quantity', 'FP-2 prediction', 'observation / criterion', 'z', 'status', 'FP-1 (M12)', 'source', 'note'], rows)


def T_conv():
    rows = []
    for r in get('p5.convergence', []):
        a_, b_ = r.get('value_a'), r.get('value_b')
        if isinstance(b_, (int, float)) and b_ == 0 and isinstance(a_, (int, float)):
            d_ = 'residual (exact value 0): %s' % f(abs(a_), '%.2e')          # a residual against an exact identity: absolute size
        elif 'principal parts' in r['item'] or 'single h vs Richardson' in r['item']:
            d_ = 'b/a = %s' % (f(abs(b_ / a_), '%.1e') if a_ else 'n/a')  # refinement: ratio of the errors, not a relative difference
        else:
            d_ = f(r.get('rel'), '%.2e')
        rows.append([r['item'], f(a_, '%.10g'), f(b_, '%.10g'), d_, r.get('note', '')])
    return table(['quantity', 'value a', 'value b', 'rel. difference (or residual / error drop)', 'note'], rows)


TABLES = dict(verdict=T_verdict, identities=T_identities, fd=T_fd, basin=T_basin, box=T_box, edges=T_edges, edges_fine=T_edges_fine, regularity=T_regularity,
              lambda_sc=T_lambda, scales=T_scales, closing=T_closing, R42=T_R42, hessian=T_hessian, matter=T_matter, fnl=T_fnl, tensor=T_tensor,
              plugin=T_plugin, stress=T_stress, h2h=T_h2h, score=T_score, conv=T_conv)
TITLES = dict(verdict='Executive Verdict', identities='Symbolic identities and cross-checks', fd='50-digit covariant FD (S1-S4)', basin='Basin',
              box='5D box', edges='1D edges / folds', edges_fine='Refined 1D edges (fine-tuning)', regularity='96-node regularity (50 digits)', lambda_sc='Lambda_sc^(3,4) and E_B,max',
              scales='Scale ordering H_B < M_H <= Lambda_sc', closing='Closing energies of the scale ordering', R42='Heavy mediator: R_4/2, chi_H, M_H,eff^2, UV',
              hessian='Screened Hessian, Ward identity and one loop', matter='Minimal matter and transfer', fnl='In-in f_NL (i-epsilon)',
              tensor='Tensor Bogoliubov I3', plugin='20-cycle coupled plug-in', stress='Plug-in stress tests', h2h='Head-to-head',
              score='Grand Scorecard 2026', conv='Convergence table')


# ------------------------------------------------------------------------------------------ registry values used in the tables
def _registry():
    p = os.path.join(HERE, 'inputs', 'v2_master_metrics.json')
    M = json.load(open(p))['metrics']
    T = json.load(open(p))['tables']
    R['reg.m12.EBmax3'] = M['m12.EBmax3']; R['reg.m12.EBmax4'] = M['m12.EBmax4']; R['reg.m12.EBmax'] = M['m12.EBmax']
    R['reg.m12.L3_1e15'] = M['m12.sc.min_L3_bounce.1e15']; R['reg.m12.L4_1e15'] = M['m12.sc.min_L4_bounce.1e15']
    R['reg.m12.EB_close'] = M['m12.EB_ordering_closes']; R['reg.m12.EB_hier3'] = M['m12.EB_hierarchy3']
    R['reg.m12.MH'] = T['scale_ordering'][0]['MH']
    R['reg.m12.fnl_inf'] = M['m12.fnl_equil_inf']; R['reg.m12.I3'] = M['m12.I3']
    R['reg.m12.matter_order'] = M['m12.matter.order_absmax']; R['reg.m12.weyl_k1'] = M['m12.weyl_k1']
    R['reg.m12.ncycles'] = M['m12.plugin.ncycles.1e15']; R['reg.m12.nstress'] = M['m12.plugin.nstress.1e15']
    R['reg.m12.plugin_constraint'] = M['m12.plugin.constraint_max.1e15']
    R['reg.m12.score_pass'] = M['m12.score.PASS']; R['reg.m12.score_total'] = M['m12.score.total']
    R['reg.m12.fp2_status'] = M['m12.fp2_status']
    R['reg.m12.headline'] = M['m12.headline']
    R['reg.obs.fnl_eq'] = [M['obs.fnl_eq.val'], M['obs.fnl_eq.err']]
    R['reg.m12.phidot_min'] = M['m12.fid.phidot_min']
    for k_, v_ in M.items():
        if k_.startswith('m12.edge.'):
            R['reg.' + k_] = v_
    rows = {r['quantity']: r for r in T['scorecard_M12']}
    pre = lambda s_: rows[[q for q in rows if q.startswith(s_)][0]]
    R['reg.m12.meff2'] = pre('screened Hessian m_eff^2 at t_B (bare V_PhiPhi = ')['prediction']
    R['reg.m12.GS'] = rows['ghost-free: min G_S (8001x121, |t| <= 20, k/k_B in [1e-4, 1e2])']['prediction']
    R['reg.m12.FS'] = rows['gradient-stable: min F_S (8001x121)']['prediction']
    R['reg.m12.cs2max'] = pre('max c_s^2 (8001x121; 50-digit min 1 - c_s^2 = ')['prediction']


# ------------------------------------------------------------------------------------------ result-dependent sentences (Thai)
def texts():
    X = {}
    c = get('p5.criteria', {})
    fail = get('p5.criteria_failed', [])
    v = get('p5.verdict')
    X['verdict'] = '**%s**' % v + ('' if not fail else ' — เกณฑ์ที่ไม่ผ่าน: ' + ', '.join('`%s`' % k for k in fail))
    q1 = []
    q1.append('S3/S4/constraint บน contour 96 จุด: principal part ≤ %s %s' % (f(get('p3.reg.fp2.max_96'), '%.1e'),
                                                                       '(ไม่มีขั้ว)' if c.get('S3_S4_regular_96') else '(**มีขั้ว**)'))
    q1.append('50-digit covariant FD: S2/S3/S4 rel ≤ %s (%s)' % (f(max((get('p1.fd.384.S%d/rel' % n, 1) for n in (2, 3, 4))), '%.1e'),
                                                              'ผ่าน' if c.get('covariant_FD_50digit') else '**ไม่ผ่าน**'))
    q1.append('minimal matter: %s' % ('ปกติ (REGULAR)' if c.get('matter_regular') else '**ไม่ปกติ**'))
    q1.append('Planck f_NL^equil: z = %s (%s)' % (f(get('p5.z.fnl_eq.fp2'), '%.3f'), 'ผ่าน' if c.get('fNL_planck') else '**ไม่ผ่าน**'))
    q1.append('20-cycle plug-in: %s/20 cycles, %s/7 stress (%s)' % (get('p4.plugin.fp2.cycles_ok'), get('p4.plugin.fp2.stress_ok'),
                                                                    'ผ่าน' if c.get('plugin_20_cycles') else '**ไม่ผ่าน**'))
    X['q1'] = '; '.join(q1)
    r = get('p5.EB_ratio_fp2_fp1')
    X['q2'] = ('**หน้าต่าง E_B ไม่แคบกว่า FP-1 ภายใต้นิยามของ M12 แต่ Λ_sc ที่ t_B ถูกกดลงจริง** — ภายใต้นิยาม M13 เดียวกัน E_B,max(FP-2) / E_B,max(FP-1) = %s; Λ3_min(1e15)/H_B = %s (FP-2) เทียบ %s (FP-1). '
               'ภายใต้นิยามของ M12 (min บน |t| ≤ 2) ค่า c2 ที่ใหญ่และ c_Φ²(t_B) = %s ไม่ได้ทำให้หน้าต่าง E_B แคบลง. '
               '**แต่ที่ t_B เอง c2 กดค่า cutoff ลงจริง:** Λ3(t_B)/H_B ของ FP-2/FP-1 = %s. ถ้าใช้เกณฑ์เฉพาะที่ t_B (Λ(t_B) ≥ 10H_B) '
               'จะได้ E_B,max = %s (FP-2) เทียบ %s GeV (FP-1), อัตราส่วน %s. ค่าที่จำกัดหน้าต่างจริงคือขอบ |t| = 2 ซึ่ง FP-2 สูงกว่า' % (
                   f(r, '%.4f'), f(get('p3.sc.fp2.g1.L3min.1e+15'), '%.4g'), f(get('p3.sc.fp1.g1.L3min.1e+15'), '%.4g'), f(get('p2.fid.cphi2_tB'), '%.5f'),
                   f(get('p5.L3tB_ratio_fp2_fp1'), '%.4f'), f(get('p5.EBmax_tBonly.fp2'), '%.4e'), f(get('p5.EBmax_tBonly.fp1'), '%.4e'),
                   f(get('p5.EB_tBonly_ratio_fp2_fp1'), '%.4f'))
               if not get('p5.Q2_crushed') else
               '**บี้** — E_B,max(FP-2)/E_B,max(FP-1) = %s < 1: หน้าต่าง E_B ของ FP-2 แคบกว่า FP-1' % f(r, '%.4f'))
    X['q2_short'] = ('E_B,max(FP-2)/E_B,max(FP-1) = %s (นิยาม M12, |t| ≤ 2) แต่ = %s ถ้าใช้เกณฑ์เฉพาะที่ t_B; Λ3(t_B) ของ FP-2/FP-1 = %s' % (
        f(r, '%.4f'), f(get('p5.EB_tBonly_ratio_fp2_fp1'), '%.4f'), f(get('p5.L3tB_ratio_fp2_fp1'), '%.4f')))
    X['q2b'] = ('เทอมที่ทิ้ง −(∂J̃)²/(2M_H⁴) เทียบกับเทอมที่เก็บ J̃²/2: R_4/2 (sup) = %s, pointwise = %s %s' % (
        f(get('p3.hm.fp2.audit/MH/M_H,min/R42_sup'), '%.3e'), f(get('p3.hm.fp2.audit/MH/M_H,min/R42_pt'), '%.3e'),
        '→ เล็ก (ผ่าน)' if c.get('heavy_mediator_R42') else '→ **ไม่เล็ก**'))
    b1 = get('p5.Q3_fp2b_beats_fp1'); b2 = get('p5.Q3_fp2b_beats_fp2')
    X['q3'] = ('FP-2b (c2 = %s, κ̂ = %s, λ = %s, h0 = %s, V0 = %s): E_B,max = %s GeV (FP-1 %s, FP-2 %s), Λ_min/M_H(1e15) = %s (FP-1 %s, FP-2 %s) — %s' % (
        f(get('p2.fp2b.best_pv/c2'), '%.4g'), f(get('p2.fp2b.best_pv/kap'), '%.4g'), f(get('p2.fp2b.best_pv/lam'), '%.4g'), f(get('p2.fp2b.best_pv/h0'), '%.4g'),
        f(get('p2.fp2b.best_pv/V0'), '%.4g'), f(get('p5.EBmax_M13.fp2b'), '%.4e'), f(get('p5.EBmax_M13.fp1'), '%.4e'), f(get('p5.EBmax_M13.fp2'), '%.4e'),
        f(get('p3.hm.fp2b.ratio_1e15'), '%.3f'), f(get('p3.hm.fp1.ratio_1e15'), '%.3f'), f(get('p3.hm.fp2.ratio_1e15'), '%.3f'),
        ('**ชนะ FP-1**' if b1 else 'ไม่ชนะ FP-1 ในทุกตัวชี้วัด') + (' และชนะ FP-2 fiducial' if b2 else ' (ไม่ชนะ FP-2 fiducial ในทุกตัวชี้วัด)')))
    # traps
    ebs = [get('p5.EBmax_M13.fp2'), get('p5.EBmax_tBonly.fp2'), get('p5.EBmax_transferred.fp2')]
    allabove = all(e is not None and e >= 1e15 for e in ebs)
    X['trap_a'] = ('Λ_sc ไม่ยุบจนเสียหน้าต่าง: E_B,max = %s (นิยาม M13), %s (เกณฑ์ t_B), %s GeV (สเกล M12) — %s; แต่ถูกกดที่ t_B: %s' % (
        f(ebs[0], '%.4e'), f(ebs[1], '%.4e'), f(ebs[2], '%.4e'), 'ทุกค่า ≥ 1e15' if allabove else '**มีค่าที่ < 1e15**', X['q2_short'])
        if not get('p5.Q2_crushed') else '**Λ_sc ยุบ**: ' + X['q2'])
    ex = get('p3.hm.fp2.audit/epsX', 9)
    X['trap_b'] = (X['q2b'] + '. เทอม X³: ใน heavy-mediator completion J̃ เป็นเชิงเส้นใน X จึง**ไม่มี X³ ที่ tree level**; ค่าที่เกิดจาก loop ประมาณ '
                   'c3X³/(c2X²) ~ (one loop) × ε_X = %s (%s). แต่ ε_X = 2c2|X| สูงสุด = %s %s' % (
                       f(get('p5.X3_radiative'), '%.2e'), 'เล็ก' if (get('p5.X3_radiative', 1) < 1e-2) else '**ไม่เล็ก**', f(ex, '%.4g'),
                       '(< 1: อ่านเป็น EFT ที่ขยายใน X ได้)' if ex < 1 else
                       '(**≥ 1: FP-2 ไม่ใช่ EFT ที่ X เล็ก** — ถ้า UV เป็นแบบ DBI ที่มี c3 = 2c2² ที่ tree level เทอม X³ จะใหญ่กว่า X² ถึง ε_X เท่า; '
                       'ความถูกต้องของ FP-2 จึงขึ้นกับ heavy-mediator completion โดยเฉพาะ → CONDITIONAL)'))
    X['trap_c'] = ('M_H,eff² = M_H² − κ̂ sech⁸φ_c ≥ 0 กำหนดขอบล่าง M_H ≥ M_H,min = %s H_B (ที่ขอบล่างนี้ min M_H,eff² = %s คือ 0 โดยนิยาม); '
                   'ที่ขอบบน M_H = Λ_sc,min(1e15) = %s H_B ได้ min M_H,eff² = %s > 0. max χ_H = J̃/M_H = %s M_Pl ที่ M_H,min (%s)' % (
                       f(get('p3.hm.fp2.MH_min_global'), '%.4f'), f(get('p3.hm.fp2.audit/MH/M_H,min/MHeff2_min'), '%.1e'),
                       f(get('p3.hm.fp2.audit/MH/Lambda_sc,min(1e+15)/MH'), '%.4g'), f(get('p3.hm.fp2.audit/MH/Lambda_sc,min(1e+15)/MHeff2_min'), '%.4g'),
                       f(get('p3.hm.fp2.audit/MH/M_H,min/chiH_max'), '%.3e'),
                       'ผ่าน' if (c.get('heavy_mediator_MHeff2') and c.get('heavy_mediator_chiH')) else '**ไม่ผ่าน**'))
    X['trap_d'] = 'fiducial: min φ̇_c = %s, min D̂ = %s (ไม่มี fold/cusp); ขอบ 1D: fold %s ครั้ง, cusp %s ครั้ง (เป็นขอบของบริเวณที่ใช้ได้ ไม่ใช่จุด fiducial)' % (
        f(get('p2.fid.min_phidot'), '%.4g'), f(get('p2.fid.min_Dhat'), '%.4g'), get('p2.edges.n_fold'), get('p2.edges.n_cusp'))
    fe = get('p5.edges_fine', {})
    thin = ['%s %s: ช่วงผ่านกว้าง %s ของค่า fiducial' % ({'fp2': 'FP-2', 'fp1': 'FP-1'}.get(k_.split('.')[0]), k_.split('.', 1)[1],
                                                       f(100 * d['rel_width'], '%.1f%%')) for k_, d in sorted(fe.items()) if d.get('fiducial_pass')]
    if thin:
        X['trap_d'] += '; ช่วงแคบที่สุดหลังแบ่งละเอียด: ' + ', '.join(thin)
    X['edges_fine_note'] = ('พารามิเตอร์ที่การกวาดหยาบผ่านเพียงจุดเดียว (FP-2: n_pass ≤ 1 ใน Part 2; FP-1: n_pass ≤ 1 ใน registry ของ M12) ถูกกวาดซ้ำด้วย '
                            'engine ของ M13 แล้วแบ่งช่วงละเอียด 3 รอบ (รอบละ 6 จุด, 801×41). ' + ('ผล: ' + '; '.join(thin) + '. ' if thin else '') +
                            'นี่คือการวัด fine-tuning ของแต่ละโมเดล ไม่ใช่เกณฑ์ผ่าน/ไม่ผ่าน')
    X['trap_e'] = ('c_π = ∞ เป็นสมบัติของ cuscuton (0 DOF, ไม่มีโหมดแพร่) — ไม่ใช่สัญญาณ; เหนือ M_H: K_UV = 1 − 2√(2c2)J̃ = −2P_X มีค่าต่ำสุด %s '
                   '(identity %s), c_UV² = 1 ตรง ๆ → %s' % (f(get('p3.uv.fp2/Kuv_min'), '%.5f'), f(get('p3.uv.fp2/identity'), '%.1e'),
                                                         'ไม่มี superluminality/ghost ใน UV' if c.get('UV_luminal_ghost_free') else '**มีปัญหาใน UV**'))
    X['conditions'] = ('\n\n' + '\n'.join('- ' + c_ for c_ in get('p5.conditions', []))) if get('p5.conditions', []) else 'ไม่มี'
    hits = get('p5.part1_audit_name_hit', [])
    X['audit_note'] = ('รอบ Part 1 (revision ก่อนหน้า) รายงาน VIOLATION เพราะชื่อของฟังก์ชัน audit เองมีคำว่า "reconstruct" อยู่ (%s). ไม่ได้มีการเรียก reconstruction จริง. '
                       'ได้เปลี่ยนชื่อเป็น `part1_static_source_audit` แล้ว audit ซ้ำบน source สุดท้ายใน Part 5: %s (%s AST nodes, forbidden hits %s, import M8–M12 %s). '
                       'บรรทัด VIOLATION เดิมยังเก็บไว้ใน log และ JSON (`p1.zero_reconstruction`) ไม่ได้ลบทิ้ง' % (
                           ', '.join(sorted(set(hits))) or '-', 'CLEAN' if get('p5.audit/clean') else '**VIOLATION**', get('p5.audit/n_nodes'),
                           len(get('p5.audit/hits', [])), len(get('p5.audit/bad_imports', []))))
    X['norm_note'] = ('บน FP-1: M12/M13 = %s สำหรับ E_B,max^(3) และ %s สำหรับ ^(4); Λ_min(1e15): %s (cubic), %s (quartic). '
                      'ตรวจความสอดคล้องของ cubic: (Λ3-ratio)² = %s ≈ E3-ratio = %s (Λ/H_B ∝ E_B^(−1/2)); quartic ไม่ได้สเกลแบบนี้พอดีในนิยามของ M12 จึงโอนผ่าน E4-ratio โดยตรง. ทุกการเปรียบเทียบ FP-1 กับ FP-2 ใช้นิยาม M13 เดียวกัน; '
                      'ค่าในสเกล M12 = ค่า M13 × อัตราส่วนนี้: FP-2 E_B,max ≈ %s GeV, FP-2b ≈ %s GeV' % (
                          f(get('p5.norm.E3'), '%.4f'), f(get('p5.norm.E4'), '%.4f'), f(get('p5.norm.L3'), '%.4f'), f(get('p5.norm.L4'), '%.4f'),
                          f((get('p5.norm.L3') or 0) ** 2, '%.4f'), f(get('p5.norm.E3'), '%.4f'), f(get('p5.EBmax_transferred.fp2'), '%.4e'),
                          f(get('p5.EBmax_transferred.fp2b'), '%.4e')))
    z2 = get('p5.z.fnl_eq.fp2'); z1 = get('p5.z.fnl_eq.fp1_M13')
    obs = get('reg.obs.fnl_eq')
    zm12 = ((get('reg.m12.fnl_inf') - obs[0]) / obs[1]) if obs else None
    a_, b_ = get('p5.fnl_eq.fp1_M13'), get('reg.m12.fnl_inf')
    agree = (a_ is not None and b_ is not None and abs(a_ - b_) <= 0.1 * max(1.0, abs(b_)))
    X['fnl_limit'] = ('engine ของ M13 กับค่าใน registry ของ M12 ไม่ตรงกันสำหรับ FP-1 (M13 %s, M12 %s) ดังนั้น f_NL^equil ที่ใช้ในคำตัดสินด้าน Planck มาจาก M13' % (
        f(a_, '%.4g'), f(b_, '%.4g')) if not agree else 'engine ของ M13 ตรงกับ M12 บน FP-1 (M13 %s, M12 %s)' % (f(a_, '%.4g'), f(b_, '%.4g')))
    lg = get('p5.fnl_legacy_switch.fp1_k1', {})
    leg = [lg.get(k) for k in ('-20.0', '-100.0', '-400.0')]
    s1 = ('ใช้ iε ที่ระบุชัดเจน (damping exp(−εΦ), เริ่มลึกใต้ขอบฟ้าเสียง, Richardson ε → 0) แทน tanh switch-on ของ prototype. '
          'สวิตช์แบบเดิมไม่ลู่เข้าเมื่อเปลี่ยน t_i: FP-1 κ = 1, t_e = 20 ได้ f_NL(t_i = −20, −100, −400) = %s. ' % f(leg, '%.4g'))
    s2 = ('ผล engine M13 บน FP-1 (κ = 0.003, t_e → ∞, ε → 0) = %s เทียบ M12 = %s: %s. ' % (
        f(a_, '%.5g'), f(b_, '%.5g'), 'ตรงกัน' if agree else '**ไม่ตรงกัน** (ไม่มีโค้ด M12 ให้ไล่หาสาเหตุ; ที่เป็นไปได้คือสถานะเริ่มต้น/การ regularize หรือ convention เครื่องหมายของ ζ)'))
    allok = all(v is not None and abs(v) <= 2 for v in (z2, z1, zm12))
    s3 = ('ค่า z เทียบ Planck: FP-2 (M13) %s, FP-1 (M13) %s, FP-1 (M12) %s → %s' % (
        f(z2, '%.3f'), f(z1, '%.3f'), f(zm12, '%.3f'),
        'คำตัดสินด้าน Planck ไม่ขึ้นกับว่า engine ใดถูก (|z| ≤ 2 ทั้งหมด)' if allok else '**คำตัดสินด้าน Planck ขึ้นกับ engine**'))
    s4 = ''
    parts4 = []
    for nm, lab in (('fp2', 'FP-2'), ('fp1', 'FP-1')):
        te = get('p4.fnl.%s.equil.k1.te' % nm, {})
        if isinstance(te, dict) and '10.0' in te and '160.0' in te:
            parts4.append('%s: P(t_e = 10) = %s → P(t_e = 160) = %s, f_NL = %s → %s' % (
                lab, f(te['10.0'].get('P'), '%.3g'), f(te['160.0'].get('P'), '%.3g'), f(te['10.0'].get('fnl'), '%.4g'), f(te['160.0'].get('fnl'), '%.4g')))
    if parts4:
        s4 = ('. ที่ κ = 1 (k ~ k_B) โหมดไม่แข็งตัวหลัง bounce: ' + '; '.join(parts4) +
              ' — สเปกตรัมลดลงตาม t_e จึงทำให้ f_NL = (5/6)B/ΣPP โตตาม t_e ทั้งสองโมเดล (ไม่ใช่ observable ที่อนุรักษ์); '
              'การเทียบกับ Planck จึงใช้ κ = 0.003 (สเกล CMB) เท่านั้น.')
    X['fnl_note'] = s1 + s2 + s3 + s4
    # extra limitation bullets (all numbers from the JSON)
    lim = []
    sp2 = get('p4.fnl.fp2.equil.k0.003.eps0.te')
    if isinstance(sp2, list) and len(sp2) >= 2:
        lim.append('- **f_NL ที่ κ = 0.003 ยังลดลงตาม t_e:** ε → 0 ที่ t_e = 10…160 ได้ %s; ค่า t_e → ∞ = %s มาจากการ extrapolate (ความไม่แน่นอน ~ %s จากผลต่างสองจุดสุดท้าย) — |z| เทียบ Planck ยังเล็กกว่า 2 มาก' % (
            f(sp2, '%.3g'), f(get('p4.fnl.fp2.equil.k0.003.eps0.inf'), '%.3g'), f(abs(sp2[-1] - sp2[-2]), '%.2g')))
    lim.append('- **f_NL ที่ κ = 1:** ไม่ลู่เข้าตาม t_e (โหมดไม่แข็งตัวหลัง bounce) ทั้ง FP-1 และ FP-2 จึงไม่ใช้เป็น observable')
    fe = get('p5.edges_fine', {})
    if fe:
        lim.append('- **fine-tuning:** ' + '; '.join('%s %s: ช่วงผ่าน [%s, %s] (กว้าง %s ของค่า fiducial)' % (
            {'fp2': 'FP-2', 'fp1': 'FP-1'}.get(k_.split('.')[0]), k_.split('.', 1)[1], f(d['window'][0], '%.5g'), f(d['window'][1], '%.5g'),
            f(100 * d['rel_width'], '%.1f%%')) for k_, d in sorted(fe.items()) if d.get('fiducial_pass')) +
            ' — ตรวจเฉพาะทิศทาง 1D; กล่อง 5D ±25%% ผ่าน %s/%s' % (get('p2.box5.pass'), get('p2.box5.total')))
    lim.append('- **นาฬิกา (clock):** min φ̇_c ของ registry M12 (%s) เป็นค่าต่ำสุดตลอดการ integrate ซึ่งเกิดที่จุดเริ่มต้นในอดีตไกล; M13 คำนวณซ้ำได้ %s (FP-1) และ %s (FP-2). '
               'ค่าบนช่วง |t − t_B| ≤ 20 คือ %s (FP-1) และ %s (FP-2)' % (
                   f(get('reg.m12.phidot_min'), '%.4e'), f(get('p5.min_pd_fullrun.fp1/min'), '%.4e'), f(get('p5.min_pd_fullrun.fp2/min'), '%.4e'),
                   f(get('p2.fp1.min_phidot'), '%.4g'), f(get('p2.fid.min_phidot'), '%.4g')))
    X['limits_extra'] = '\n'.join(lim)
    return X


def main():
    _registry()
    X = texts()
    tabs = {k: fn() for k, fn in TABLES.items()}
    with open(OUT_T, 'w') as fh:
        fh.write('# M13 tables (auto-generated from results/M13_results.json by M13_report_tables.py)\n\n')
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
            # inside a template table row: substituted texts must not open new cells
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
