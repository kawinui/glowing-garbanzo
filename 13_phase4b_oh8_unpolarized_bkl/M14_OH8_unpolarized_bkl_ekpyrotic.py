#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Phase 4B - Mission 9 (M14): 1+1D unpolarized T^2-symmetric BKL spike dynamics with a back-reacting
ekpyrotic scalar (c = 4, c = 5, DBI) and a direct bounce-entry survivability audit of FP-1 and FP-2 (OH-8).

Metric (signature (-,+,+,+), M_Pl,red = 1, theta periodic on [0, 2 pi)):
    ds^2 = -N^2 dt^2 + e^{2 alpha} dtheta^2 + R [ e^P (dx + Q dy)^2 + e^{-P} dy^2 ],   R = e^lambda.
Matter: S_m = int sqrt(-g) [ P_K(X) - V(Phi) ],  X = g^{mu nu} d_mu Phi d_nu Phi,  V = -V0 exp(-c Phi),
    canonical P_K = -X/2;  DBI (FP-1 kinetic term) P_K = -L4 (sqrt(1 + X/L4) - 1),  c_Phi^2 = 1 + X/L4.
Gauge: zero shift, constant-mean-curvature (CMC) slices with K = -nabla.n = 3|H| = 3 e^tau, i.e. tau = ln|K/3|
(contraction, H < 0).  The lapse N = Nn e^{-tau} solves the CMC elliptic equation at every Runge-Kutta stage.
Hubble-normalized variables (N_c = -ln a, d/dN_c = (1/Nn) d/dtau along the normal):
    alpha_tau = Nn (2 S+ - 1),  lambda_tau = -2 Nn (1 + S+),  P_tau = -2 sqrt3 Nn S-,
    Q_tau = -2 sqrt3 Nn e^{-P} Sx,  Phi_tau = -sqrt6 Nn c_Phi x,   E = e^{-alpha}/|H|,  y^2 = -V/(3 H^2).
The evolution equations are the theta-theta and trace-free x-y components of G_ab = T_ab and the scalar
equation; the lapse equation is the CMC form of the Raychaudhuri equation.  Every equation is checked
against the 4D Einstein tensor of the metric above (SymPy residual 0, and a 40-digit mpmath pointwise check
built from Christoffel symbols of the 4-metric, independent of SymPy).

The FP-1 / FP-2 bounce module (Part 4) is a self-contained port of the M13 forward model (same constraint-
exact reduced equations, phi_c used as the clock); it is validated against the copied M13 results.

Usage:  python M14_OH8_unpolarized_bkl_ekpyrotic.py --parts 1,2,3,4,5 [--quick] [--nproc 4]
"""
import os, sys, json, time, math, argparse, pickle, hashlib, itertools
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.environ.get('M14_RES', os.path.join(HERE, 'results'))     # M14_RES: smoke-test redirect only
INP = os.path.join(HERE, 'inputs')
os.makedirs(RES, exist_ok=True)
JSON_PATH = os.path.join(RES, 'M14_results.json')
LOG_PATH = os.path.join(RES, 'M14_log.txt')
CACHE = os.path.join(RES, 'cache')
os.makedirs(CACHE, exist_ok=True)
PARTIALS = os.path.join(RES, 'partials')
os.makedirs(PARTIALS, exist_ok=True)
T_START = time.time()
S3, S6 = math.sqrt(3.0), math.sqrt(6.0)

# ----------------------------------------------------------------------------------------------
# 0. results store / log (each part writes its own partial file; merge_results() assembles the JSON)
# ----------------------------------------------------------------------------------------------
R = {}
MY_KEYS = set()
PART_TAG = ['misc']


def _conv(v):
    if isinstance(v, dict):
        return {str(k): _conv(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_conv(x) for x in v]
    if isinstance(v, np.ndarray):
        return [_conv(x) for x in v.tolist()]
    if isinstance(v, (np.floating,)):
        v = float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, mp.mpf):
        v = float(v)
    if isinstance(v, float) and (math.isnan(v) or math.isinf(v)):
        return str(v)
    return v


def put(key, val):
    R[key] = _conv(val)
    MY_KEYS.add(key)


def save():
    mine = {k_: R[k_] for k_ in sorted(MY_KEYS)}
    mine['meta.wall_s.%s' % PART_TAG[0]] = time.time() - T_START
    path = os.path.join(PARTIALS, 'part_%s.json' % PART_TAG[0])
    with open(path + '.tmp', 'w') as f:
        json.dump(mine, f, indent=1, sort_keys=True)
    os.replace(path + '.tmp', path)


def merge_results():
    out = {}
    for fn in sorted(os.listdir(PARTIALS)):
        if fn.endswith('.json'):
            out.update(json.load(open(os.path.join(PARTIALS, fn))))
    with open(JSON_PATH + '.tmp', 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True)
    os.replace(JSON_PATH + '.tmp', JSON_PATH)
    R.update(out)
    return out


def load_merged():
    for fn in sorted(os.listdir(PARTIALS)):
        if fn.endswith('.json'):
            for k_, v in json.load(open(os.path.join(PARTIALS, fn))).items():
                R.setdefault(k_, v)


def log(msg):
    line = '[%8.1fs]%s %s' % (time.time() - T_START, ('[%s]' % PART_TAG[0]) if PART_TAG and PART_TAG[0] else '', msg)
    print(line, flush=True)
    with open(LOG_PATH, 'a') as f:
        f.write(line + '\n')


# ----------------------------------------------------------------------------------------------
# 1. read-only reference inputs (copied into inputs/ with provenance)
# ----------------------------------------------------------------------------------------------
def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


INPUT_FILES = {
    'v2_master_metrics.json': ['11_working_paper_v2/v2_master_metrics.json', '12_phase4b_fp2_audit/inputs/v2_master_metrics.json'],
    'M13_results.json': ['12_phase4b_fp2_audit/results/M13_results.json'],
}
REG, M13R = {}, {}


def load_inputs():
    root = os.path.dirname(HERE)
    prov = {}
    for fn, origins in INPUT_FILES.items():
        p = os.path.join(INP, fn)
        rec = dict(copy='inputs/' + fn, sha256_copy=sha256(p))
        for o in origins:
            op = os.path.join(root, o)
            if os.path.exists(op):
                rec['origin'] = o
                rec['sha256_origin'] = sha256(op)
                rec['identical'] = rec['sha256_origin'] == rec['sha256_copy']
                break
        else:
            rec['origin'] = 'not present in workspace (copy is the reference)'
        prov[fn] = rec
    reg = json.load(open(os.path.join(INP, 'v2_master_metrics.json')))
    REG.update(reg['metrics'] if 'metrics' in reg else reg)
    M13R.update(json.load(open(os.path.join(INP, 'M13_results.json'))))
    prov['v2_master_metrics.json']['note'] = ('the registry was extracted in M13 from the uploaded WORKING_PAPER_V2_ALL_FILES.md '
                                              '(the folder 11_working_paper_v2/ is not in this repository); read-only')
    return prov


def reg(key):
    if key not in REG:
        raise KeyError('registry key missing: %s' % key)
    return REG[key]


# ----------------------------------------------------------------------------------------------
# 2. pointwise physics kernel.  ONE implementation, evaluated with numpy (PDE), mpmath (40 digits) and
#    SymPy (residual-0 proofs).  J holds the fields and their theta-derivatives at a point:
#    al, al1, (al2); la, la1, la2; P, P1, P2; Q, Q1, Q2; F, F1, F2; Sp, Sp1; Sm, Sm1; Sx, Sx1; xx, xx1;
#    Nn, Nn1, Nn2.   prm: c, V0, kin ('canon' | 'dbi'), L4.
# ----------------------------------------------------------------------------------------------
class NPB:
    exp = staticmethod(np.exp); sqrt = staticmethod(np.sqrt); s3 = S3; s6 = S6; s32 = math.sqrt(1.5)


class MPB:
    exp = staticmethod(mp.exp); sqrt = staticmethod(mp.sqrt)

    @property
    def s3(self):
        return mp.sqrt(3)

    @property
    def s6(self):
        return mp.sqrt(6)

    @property
    def s32(self):
        return mp.sqrt(mp.mpf(3) / 2)


class SPB:
    exp = staticmethod(sp.exp); sqrt = staticmethod(sp.sqrt); s3 = sp.sqrt(3); s6 = sp.sqrt(6); s32 = sp.sqrt(sp.Rational(3, 2))


def matter(J, tau, prm, B):
    """scalar-field quantities normalized by H^2 (H^2 = e^{2 tau}):  returns dict with
       E, E2, EP, y2, w (= -2 P_X), cphi, Fn (= Phi_n/|H|), rho (= rho/H^2), p (= p/H^2), rpS (= (rho+S)/(2H^2)),
       rho_hom (rho/H^2 with Phi_theta -> 0)."""
    E = B.exp(-J['al'] - tau); E2 = E * E
    y2 = prm['V0'] * B.exp(-prm['c'] * J['F'] - 2 * tau) / 3
    xx = J['xx']; g = E2 * J['F1'] ** 2
    if prm.get('kin', 'canon') == 'canon':
        w = 1; cphi = 1
        rho = 3 * xx * xx + g / 2 - 3 * y2
        p = 3 * xx * xx - g / 2 + 3 * y2
        rpS = 6 * xx * xx + 3 * y2
        rho_hom = 3 * xx * xx - 3 * y2
    else:
        ell = prm['L4'] * B.exp(-2 * tau)          # L4/H^2
        pp = 6 * xx * xx
        # c_Phi = sqrt(1 + X/L4) with Phi_n = c_Phi pi_Phi;  the symbolic proof passes c_Phi as a function C(tau, theta)
        cphi = B.Cphi if hasattr(B, 'Cphi') else B.sqrt((ell + g) / (ell + pp))
        lcm1 = ell * (g - pp) / ((ell + pp) * (cphi + 1))   # (L4/H^2)(c_Phi - 1), cancellation-free
        w = 1 / cphi
        rho = 6 * cphi * xx * xx + lcm1 - 3 * y2
        p = -lcm1 + 3 * y2
        rpS = 3 * cphi * xx * xx + g / (2 * cphi) - lcm1 + 3 * y2
        if hasattr(B, 'Cphi'):
            rho_hom = rho
        else:
            c0 = B.sqrt(ell / (ell + pp)); lcm10 = -ell * pp / ((ell + pp) * (c0 + 1))
            rho_hom = 6 * c0 * xx * xx + lcm10 - 3 * y2
    return dict(E=E, E2=E2, EP=B.exp(J['P']), y2=y2, w=w, cphi=cphi, Fn=-B.s6 * cphi * xx, rho=rho, p=p, rpS=rpS,
                rho_hom=rho_hom, g=g)


def lapse_coeffs(J, tau, prm, B, m=None):
    """CMC lapse equation  a2 Nn'' + a1 Nn' + a0 Nn = 3  (Raychaudhuri form, a0 = K_ij K^ij/H^2 + (rho+S)/(2H^2) > 0)."""
    m = m or matter(J, tau, prm, B)
    Sig2 = J['Sp'] ** 2 + J['Sm'] ** 2 + J['Sx'] ** 2
    a2 = -m['E2']
    a1 = -m['E2'] * (J['la1'] - J['al1'])
    a0 = 3 + 6 * Sig2 + m['rpS']
    return a2, a1, a0


def rhs_point(J, tau, prm, B, m=None):
    """tau-derivatives of (al, la, P, Q, F, Sp, Sm, Sx, xx) at a point."""
    m = m or matter(J, tau, prm, B)
    Nn, Nn1 = J['Nn'], J['Nn1']
    E2, EP = m['E2'], m['EP']
    Sp, Sm, Sx, xx = J['Sp'], J['Sm'], J['Sx'], J['xx']
    P1, Q1, F1, la1, al1 = J['P1'], J['Q1'], J['F1'], J['la1'], J['al1']
    Sig2 = Sp * Sp + Sm * Sm + Sx * Sx
    G1 = Nn1 + Nn * (la1 - al1)      # (E/R) d_th(Nn R E f_th) = E2 (Nn f'' + G1 f')
    Tth = m['w'] * m['g'] + m['p']   # T_thth / (e^{2 al} H^2)
    out = {}
    out['al'] = Nn * (2 * Sp - 1)
    out['la'] = -2 * Nn * (1 + Sp)
    out['P'] = -2 * B.s3 * Nn * Sm
    out['Q'] = -2 * B.s3 * Nn * Sx / EP
    out['F'] = Nn * m['Fn']
    out['Sp'] = Nn * (3 * (1 + Sig2) / 2 + 3 * Sp + E2 * (P1 * P1 + EP * EP * Q1 * Q1 - la1 * la1) / 8 + Tth / 2) \
        - E2 * la1 * Nn1 / 2 - Sp - 1
    out['Sm'] = Nn * (3 * Sm - 2 * B.s3 * Sx * Sx) - Sm + B.s3 / 6 * E2 * (Nn * EP * EP * Q1 * Q1 - Nn * J['P2'] - G1 * P1)
    out['Sx'] = Nn * (3 * Sx + 2 * B.s3 * Sm * Sx) - Sx - B.s3 / 6 * E2 * EP * (Nn * J['Q2'] + G1 * Q1 + 2 * Nn * P1 * Q1)
    src = Nn * (3 * xx + B.s32 * prm['c'] * m['y2']) - xx
    if prm.get('kin', 'canon') == 'canon':
        out['xx'] = src - E2 / B.s6 * (Nn * J['F2'] + G1 * F1)
    else:
        ell = prm['L4'] * B.exp(-2 * tau); pp = 6 * xx * xx; g = m['g']; c = m['cphi']
        g1 = E2 * (2 * F1 * J['F2'] - 2 * al1 * F1 * F1); pp1 = 12 * xx * J['xx1']
        c1 = (g1 * (ell + pp) - (ell + g) * pp1) / (2 * c * (ell + pp) ** 2)
        out['xx'] = src - E2 / B.s6 * ((Nn * J['F2'] + G1 * F1) / c - Nn * F1 * c1 / (c * c))
    return out


def constraints_point(J, tau, prm, B, m=None):
    """normalized Hamiltonian constraint C_H = (G_nn - T_nn)/(3H^2) and frame momentum constraint
       C_M = e^{-alpha}(G_{n theta} - T_{n theta})/H^2 = E * Mb (Mb = coordinate bracket)."""
    m = m or matter(J, tau, prm, B)
    E2, EP = m['E2'], m['EP']
    Sig2 = J['Sp'] ** 2 + J['Sm'] ** 2 + J['Sx'] ** 2
    Om_grav = E2 / 12 * (J['P1'] ** 2 + EP * EP * J['Q1'] ** 2 + 3 * J['la1'] ** 2 + 4 * J['la2'] - 4 * J['al1'] * J['la1'])
    CH = 1 - Sig2 - m['rho'] / 3 - Om_grav
    Mb = 2 * J['Sp1'] + 3 * J['la1'] * J['Sp'] + B.s3 * (J['P1'] * J['Sm'] + EP * J['Q1'] * J['Sx']) + B.s6 * J['xx'] * J['F1']
    return CH, m['E'] * Mb, Mb, Om_grav + (m['rho'] - m['rho_hom']) / 3


def weyl_point(J, tau, prm, B, m=None):
    """electric/magnetic Weyl in the orthonormal frame, normalized by H^2 (on-shell form), and
       W2 = C_abcd C^abcd / (48 H^4) = (E_ab E^ab - H_ab H^ab)/6."""
    m = m or matter(J, tau, prm, B)
    E, E2, EP = m['E'], m['E2'], m['EP']
    Sp, Sm, Sx = J['Sp'], J['Sm'], J['Sx']
    P1, P2, Q1, Q2, al1, la1, la2 = J['P1'], J['P2'], J['Q1'], J['Q2'], J['al1'], J['la1'], J['la2']
    wF = m['w'] * J['F1'] ** 2
    s3 = B.s3
    E11 = 2 * (Sm * Sm + Sx * Sx - Sp * Sp - Sp) - E2 / 3 * (EP * EP * Q1 * Q1 + wF + P1 * P1 - al1 * la1 + la2)
    E22 = -Sm * Sm - 2 * s3 * Sm * Sp + s3 * Sm + Sp * Sp + Sp - Sx * Sx + E2 * (
        2 * EP * EP * Q1 * Q1 / 3 + wF / 6 + P1 * P1 / 6 + P1 * al1 / 2 - P1 * la1 / 2 - P2 / 2 - al1 * la1 / 6 + la2 / 6)
    E33 = -Sm * Sm + 2 * s3 * Sm * Sp - s3 * Sm + Sp * Sp + Sp - Sx * Sx + E2 * (
        -EP * EP * Q1 * Q1 / 3 + wF / 6 + P1 * P1 / 6 - P1 * al1 / 2 + P1 * la1 / 2 + P2 / 2 - al1 * la1 / 6 + la2 / 6)
    E23 = -2 * s3 * Sp * Sx + s3 * Sx + E2 / 2 * EP * (-2 * P1 * Q1 + Q1 * al1 - Q1 * la1 - Q2)
    H11 = s3 * E * (Sm * EP * Q1 - Sx * P1)
    H22 = E / 2 * (-3 * s3 * Sm * EP * Q1 - 3 * Sp * EP * Q1 + s3 * Sx * P1 - s3 * Sx * la1 - 2 * s3 * J['Sx1'])
    H33 = E / 2 * (s3 * Sm * EP * Q1 + 3 * Sp * EP * Q1 + s3 * Sx * P1 + s3 * Sx * la1 + 2 * s3 * J['Sx1'])
    H23 = E * (s3 / 2 * Sm * la1 + 3 * Sp * P1 / 2 - s3 * Sx * EP * Q1 + s3 * J['Sm1'])
    EE = E11 * E11 + E22 * E22 + E33 * E33 + 2 * E23 * E23
    HH = H11 * H11 + H22 * H22 + H33 * H33 + 2 * H23 * H23
    return (EE - HH) / 6, EE, HH


# ----------------------------------------------------------------------------------------------
# 3. SymPy residual-0 proofs.  The 4D Riemann tensor of the T^2 metric is built from Christoffel symbols;
#    tau-derivatives of (al, la, P, Q, Phi) are replaced by the code's own first-order definitions
#    (rhs_point evaluated with the SymPy backend), tau-derivatives of (S+, S-, Sx, x) by symbols that are
#    finally replaced by the code's evolution right-hand sides (again rhs_point), d_tau Nn by a free symbol.
# ----------------------------------------------------------------------------------------------
TAU, TH = sp.symbols('tau theta', real=True)
FNAMES = ['Nn', 'al', 'la', 'P', 'Q', 'F', 'Sp', 'Sm', 'Sx', 'xx']
METRIC_F = ('al', 'la', 'P', 'Q', 'F')
SFIELDS = ('Sp', 'Sm', 'Sx', 'xx')
SYM_A, SYM_R, SYM_EP, SYM_T, SYM_W = sp.symbols('A Rr EP T W', positive=True)   # e^al, e^la, e^P, e^tau, e^{-c Phi}
SYM_V0, SYM_C, SYM_L4 = sp.symbols('V0 c L4', positive=True)
DNT = sp.Symbol('dNt')        # d Nn / d tau: free (it must drop out)
DS = dict(zip(SFIELDS, sp.symbols('dSp dSm dSx dxx')))
JS = {nm: sp.symbols('%s0 %s1 %s2' % (nm, nm, nm), real=True) for nm in FNAMES + ['C']}


class SPBD(SPB):
    """SymPy backend for the DBI proof: c_Phi enters as a function C(tau, theta) tied to the fields by
       C^2 (L4 e^{-2tau} + 6 x^2) = L4 e^{-2tau} + E^2 Phi_theta^2  (= the code's c_Phi)."""
    def __init__(self, Cf):
        self.Cphi = Cf


def sym_metric():
    FU = {nm: sp.Function(nm)(TAU, TH) for nm in FNAMES}
    N = FU['Nn'] * sp.exp(-TAU)
    X4 = [TAU, TH, sp.Symbol('x'), sp.Symbol('y')]
    g = sp.zeros(4, 4)
    g[0, 0] = -N ** 2; g[1, 1] = sp.exp(2 * FU['al'])
    g[2, 2] = sp.exp(FU['la'] + FU['P']); g[2, 3] = g[3, 2] = sp.exp(FU['la'] + FU['P']) * FU['Q']
    g[3, 3] = sp.exp(FU['la']) * (sp.exp(FU['P']) * FU['Q'] ** 2 + sp.exp(-FU['P']))
    gi = sp.simplify(g.inv())
    d = lambda e, i: sp.diff(e, X4[i]) if i < 2 else 0
    Gam = [[[sp.simplify(sum(gi[a, e] * (d(g[e, b], c) + d(g[e, c], b) - d(g[b, c], e)) for e in range(4)) / 2)
             for c in range(4)] for b in range(4)] for a in range(4)]
    Rm = {}                                          # R^a_{bcd}, c < d
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for e in range(c + 1, 4):
                    v = d(Gam[a][b][e], c) - d(Gam[a][b][c], e)
                    for k in range(4):
                        v += Gam[a][c][k] * Gam[k][b][e] - Gam[a][e][k] * Gam[k][b][c]
                    Rm[(a, b, c, e)] = v
    Ric = sp.zeros(4, 4)
    for b in range(4):
        for e in range(b, 4):
            v = 0
            for a in range(4):
                if a != e:
                    v += Rm[(a, b, a, e)] if a < e else -Rm[(a, b, e, a)]
            Ric[b, e] = Ric[e, b] = v
    Rs = sum(gi[a, b] * Ric[a, b] for a in range(4) for b in range(4))
    return dict(FU=FU, N=N, g=g, gi=gi, Rm=Rm, G=Ric - g * Rs / 2, d=d)


def sym_matter(S, kin, Cf=None):
    """T_ab = w d_a Phi d_b Phi + g_ab (P_K - V),  w = -2 P_X  (canonical w = 1; DBI w = 1/C, P_K = -L4 (C - 1))."""
    g, gi, FU, d = S['g'], S['gi'], S['FU'], S['d']
    F = FU['F']
    dF = [d(F, i) for i in range(4)]
    Xs = sum(gi[a, b] * dF[a] * dF[b] for a in range(4) for b in range(4))
    V = -SYM_V0 * sp.exp(-SYM_C * F)
    w, PK = (sp.Integer(1), -Xs / 2) if kin == 'canon' else (1 / Cf, -SYM_L4 * (Cf - 1))
    T = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            T[a, b] = w * dF[a] * dF[b] + g[a, b] * (PK - V)
    sqg = S['N'] * sp.exp(FU['al'] + FU['la'])
    eom = sum(d(sqg * w * sum(gi[a, b] * dF[b] for b in range(4)), a) for a in range(2)) / sqg \
        - SYM_C * SYM_V0 * sp.exp(-SYM_C * F)
    return T, eom, Xs


def _exp2sym(arg):
    base = {JS['al'][0]: SYM_A, JS['la'][0]: SYM_R, JS['P'][0]: SYM_EP, TAU: SYM_T}
    out = sp.Integer(1); rest = sp.Integer(0)
    for term in sp.Add.make_args(sp.expand(arg)):
        for v, s in base.items():
            if term.has(v):
                co = sp.expand(term / v)
                if not co.free_symbols:
                    out *= s ** co
                    break
        else:
            rest += term
    if rest != 0:
        out *= SYM_W if sp.expand(rest + SYM_C * JS['F'][0]) == 0 else sp.exp(rest)
    return out


def rat(e):
    """rationalize: exp(linear combination of al0, la0, P0, tau, -c F0) -> monomial in A, Rr, EP, T, W."""
    return e.replace(lambda z: isinstance(z, sp.exp), lambda z: _exp2sym(z.args[0]))


class SymProof:
    def __init__(self, S, kin):
        self.S, self.kin = S, kin
        FU = S['FU']
        self.prm = dict(c=SYM_C, V0=SYM_V0, kin=kin, L4=SYM_L4)
        self.Cf = sp.Function('C')(TAU, TH) if kin == 'dbi' else None
        self.B = SPBD(self.Cf) if kin == 'dbi' else SPB()
        Jf = {}
        for nm in FNAMES:
            Jf[nm] = FU[nm]; Jf[nm + '1'] = sp.diff(FU[nm], TH); Jf[nm + '2'] = sp.diff(FU[nm], TH, 2)
        self.Jf = Jf
        self.m = matter(Jf, TAU, self.prm, self.B)
        self.code = rhs_point(Jf, TAU, self.prm, self.B, self.m)
        self.lap = lapse_coeffs(Jf, TAU, self.prm, self.B, self.m)
        self.cons = constraints_point(Jf, TAU, self.prm, self.B, self.m)
        self.weyl = weyl_point(Jf, TAU, self.prm, self.B, self.m)
        if self.Cf is not None:
            C, Cs, dC = self.Cf, sp.Symbol('Cs'), sp.Symbol('dC')
            ell = SYM_L4 * sp.exp(-2 * TAU)
            self.rel = C ** 2 * (ell + 6 * FU['xx'] ** 2) - (ell + self.m['g'])
            relCs = self.rel.subs(C, Cs)
            self.Crule = {}
            for v in (TH, TAU):
                eq = sp.diff(relCs, v).subs(Cs, C) + sp.diff(relCs, Cs).subs(Cs, C) * dC
                self.Crule[v] = sp.solve(eq, dC)[0]
            r = sp.expand(rat(self.jet(self.rel)))
            C0 = JS['C'][0]
            self.C2val = sp.solve(r, C0 ** 2)[0] if r.has(C0 ** 2) else None
            self.C2val = sp.together(-r.coeff(C0, 0) / r.coeff(C0, 2))
        self.codeJ = {nm: sp.expand(rat(self.jet(self.tsub(self.code[nm])))) for nm in SFIELDS}

    def tsub(self, e):
        FU, code = self.S['FU'], self.code
        rep = {}
        for nm in METRIC_F:
            f = FU[nm]; e1 = code[nm]
            rep[sp.Derivative(f, (TAU, 2))] = sp.diff(e1, TAU)
            rep[sp.Derivative(f, TAU, TH)] = sp.diff(e1, TH)
            rep[sp.Derivative(f, TH, TAU)] = sp.diff(e1, TH)
            rep[sp.Derivative(f, TAU)] = e1
        e = e.subs(rep)
        if self.Cf is not None:
            for _ in range(3):
                e = e.subs({sp.Derivative(self.Cf, TH): self.Crule[TH], sp.Derivative(self.Cf, TAU): self.Crule[TAU]})
                e = e.subs(rep)
        e = e.subs({sp.Derivative(FU[nm], TAU): DS[nm] for nm in SFIELDS})
        return e.subs(sp.Derivative(FU['Nn'], TAU), DNT)

    def jet(self, e):
        FU = self.S['FU']
        rep = {}
        for nm in FNAMES:
            rep[sp.Derivative(FU[nm], (TH, 2))] = JS[nm][2]
            rep[sp.Derivative(FU[nm], TH)] = JS[nm][1]
        e = e.subs(rep).subs({FU[nm]: JS[nm][0] for nm in FNAMES})
        return e.subs(self.Cf, JS['C'][0]) if self.Cf is not None else e

    def full(self, e, extra=None):
        e = rat(self.jet(self.tsub(e)))
        e = e.subs({DS[nm]: self.codeJ[nm] for nm in SFIELDS})
        if extra:
            for k_, v in extra:
                e = e.subs(k_, v)
        return e

    def reduce(self, e):
        num = sp.expand(sp.numer(sp.together(sp.expand(e))))
        if self.Cf is None or num == 0:
            return [num]
        C0 = JS['C'][0]
        parts = sp.collect(num, C0, evaluate=False)
        A_, B_ = 0, 0
        for k_, co in parts.items():
            n = sp.degree(k_, C0) if k_ != 1 else 0
            if n % 2 == 0:
                A_ += co * self.C2val ** (n // 2)
            else:
                B_ += co * self.C2val ** ((n - 1) // 2)
        return [sp.expand(sp.numer(sp.together(A_))), sp.expand(sp.numer(sp.together(B_)))]

    def zero(self, e, extra=None):
        """(residual identically 0, number of surviving terms, d_tau Nn present before reduction)."""
        f = self.full(e, extra)
        nums = self.reduce(f)
        nt = sum(len(sp.Add.make_args(n)) for n in nums if n != 0)
        return (nt == 0, nt, bool(f.has(DNT)))


def _fmt(res):
    return ', '.join('%s=%s' % (k_, '0' if v[0] else 'NONZERO(%d terms)' % v[1]) for k_, v in res.items())


def weyl_square_tetrad(S, Pf):
    """C_abcd C^abcd from the rationalized-jet Riemann tensor in the orthonormal tetrad
       e0 = (1/N) d_tau, e1 = e^-al d_th, e2 = e^{-(la+P)/2} d_x, e3 = e^{(P-la)/2} (d_y - Q d_x)."""
    RmJ = {k_: rat(Pf.jet(Pf.tsub(v))) for k_, v in S['Rm'].items()}
    gJ = S['g'].applyfunc(lambda z: rat(Pf.jet(z)))
    Nn0, Q0 = JS['Nn'][0], JS['Q'][0]
    E = sp.zeros(4, 4)
    E[0, 0] = SYM_T / Nn0; E[1, 1] = 1 / SYM_A; E[2, 2] = 1 / sp.sqrt(SYM_R * SYM_EP)
    E[3, 2] = -Q0 * sp.sqrt(SYM_EP / SYM_R); E[3, 3] = sp.sqrt(SYM_EP / SYM_R)

    def Rlow(a, b, c, d):
        if c == d:
            return 0
        s = 1
        if c > d:
            c, d, s = d, c, -1
        return s * sum(gJ[a, e] * RmJ[(e, b, c, d)] for e in range(4))
    nz = {i: [k for k in range(4) if E[i, k] != 0] for i in range(4)}
    Rt = {}
    for (a, b, c, d) in itertools.product(range(4), repeat=4):
        if a >= b or c >= d or (a, b) > (c, d):
            continue
        Rt[(a, b, c, d)] = sum(E[a, m_] * E[b, n_] * E[c, p_] * E[d, q_] * Rlow(m_, n_, p_, q_)
                               for m_ in nz[a] for n_ in nz[b] for p_ in nz[c] for q_ in nz[d])
    eta = [-1, 1, 1, 1]

    def Rc(a, b, c, d):
        if a == b or c == d:
            return 0
        s = 1
        if a > b:
            a, b, s = b, a, -s
        if c > d:
            c, d, s = d, c, -s
        if (a, b) > (c, d):
            a, b, c, d = c, d, a, b
        return s * Rt[(a, b, c, d)]
    Ric = [[sum(eta[a] * Rc(a, b, a, d) for a in range(4)) for d in range(4)] for b in range(4)]
    Rs = sum(eta[b] * Ric[b][b] for b in range(4))
    et = lambda i, j: eta[i] if i == j else 0

    def Cc(a, b, c, d):
        v = Rc(a, b, c, d)
        v -= (et(a, c) * Ric[b][d] - et(a, d) * Ric[b][c] - et(b, c) * Ric[a][d] + et(b, d) * Ric[a][c]) / 2
        return v + Rs / 6 * (et(a, c) * et(b, d) - et(a, d) * et(b, c))
    pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    return sum(4 * eta[a] * eta[b] * eta[c] * eta[d] * Cc(a, b, c, d) ** 2 for (a, b) in pairs for (c, d) in pairs)


def part1_symbolic():
    t0 = time.time()
    S = sym_metric()
    log('  SymPy: Christoffel symbols / Riemann / Einstein tensor of the unpolarized T^2 metric (%.1f s)' % (time.time() - t0))
    out = {}
    for kin in ('canon', 'dbi'):
        Pf = SymProof(S, kin)
        T, eom, Xs = sym_matter(S, kin, Pf.Cf)
        E = S['G'] - T
        FU = S['FU']
        res = {}
        res['G_thth (S+ eq.)'] = Pf.zero(E[1, 1])
        gAB, giAB = S['g'][2:, 2:], S['gi'][2:, 2:]
        MAB = E[2:, 2:]
        trAB = sum(giAB[i, j] * MAB[j, i] for i in range(2) for j in range(2))
        TF = MAB - gAB * trAB / 2
        res['TF_xx (S-,Sx eqs.)'] = Pf.zero(TF[0, 0])
        res['TF_xy'] = Pf.zero(TF[0, 1])
        res['TF_yy'] = Pf.zero(TF[1, 1])
        res['scalar EOM (x eq.)'] = Pf.zero(eom)
        CH, CM, Mb, Omg = Pf.cons
        a2, a1, a0 = Pf.lap
        Lres = a2 * Pf.Jf['Nn2'] + a1 * Pf.Jf['Nn1'] + a0 * Pf.Jf['Nn'] - 3
        res['block trace + e^{2tau}(3C_H + 2L/Nn) (CMC lapse eq.)'] = Pf.zero(trAB + sp.exp(2 * TAU) * (3 * CH + 2 * Lres / FU['Nn']))
        res['G_tt - T_tt - 3Nn^2 C_H'] = Pf.zero(E[0, 0] - 3 * FU['Nn'] ** 2 * CH)
        res['G_tth - T_tth - Nn Mb (C_M = E Mb)'] = Pf.zero(E[0, 1] - FU['Nn'] * Mb)
        if kin == 'dbi':
            Xg = sp.Symbol('X')
            PK = -SYM_L4 * (sp.sqrt(1 + Xg / SYM_L4) - 1)
            cs2 = sp.diff(PK, Xg) / (sp.diff(PK, Xg) + 2 * Xg * sp.diff(PK, Xg, 2))
            ok = sp.simplify(cs2 - (1 + Xg / SYM_L4)) == 0
            res['c_Phi^2 = P_X/(P_X+2XP_XX) = 1+X/L4'] = (ok, 0 if ok else 1, False)
            res['C^2 - (1 + X/L4) (code Phi_tau)'] = Pf.zero(Pf.Cf ** 2 - (1 + Xs / SYM_L4))
        out[kin] = res
        log('  SymPy [%s] residuals: %s  (%.1f s)' % (kin, _fmt(res), time.time() - t0))
        dn = [k_ for k_, v in res.items() if v[2]]
        if dn:
            log('    d_tau Nn (free symbol) appears in %d unreduced expressions and cancels identically' % len(dn))
    # geometry: CMC trace, Omega_sigma, Omega_grad (canonical gradient energy), Weyl scalar W2
    Pf = SymProof(S, 'canon')
    FU, g, gi = S['FU'], S['g'], S['gi']
    h, hi = g[1:, 1:], gi[1:, 1:]
    Kij = -sp.Matrix(3, 3, lambda i, j: sp.diff(h[i, j], TAU)) / (2 * S['N'])
    Km = hi * Kij
    trK = Km.trace()
    res = {}
    res['K - 3e^tau (CMC)'] = Pf.zero(trK - 3 * sp.exp(TAU))
    res['sigma^2/(6H^2) - Sigma^2'] = Pf.zero(((Km * Km).trace() - trK ** 2 / 3) / (6 * sp.exp(2 * TAU))
                                             - (FU['Sp'] ** 2 + FU['Sm'] ** 2 + FU['Sx'] ** 2))
    d3 = lambda e, i: sp.diff(e, TH) if i == 0 else 0
    G3 = [[[sum(hi[a, e] * (d3(h[e, b], c) + d3(h[e, c], b) - d3(h[b, c], e)) for e in range(3)) / 2 for c in range(3)]
           for b in range(3)] for a in range(3)]
    R3 = 0
    for b in range(3):
        for c in range(3):
            v = 0
            for a in range(3):
                v += d3(G3[a][b][c], a) - d3(G3[a][b][a], c)
                for k in range(3):
                    v += G3[a][a][k] * G3[k][b][c] - G3[a][c][k] * G3[k][b][a]
            R3 += hi[b, c] * v
    CH, CM, Mb, Omg = Pf.cons
    res['(D Phi^2 - 3R)/(6H^2) - Omega_grad'] = Pf.zero((hi[0, 0] * sp.diff(FU['F'], TH) ** 2 - R3) / (6 * sp.exp(2 * TAU)) - Omg)
    t1 = time.time()
    C2 = weyl_square_tetrad(S, Pf)
    a2, a1, a0 = [rat(Pf.jet(x_)) for x_ in Pf.lap]
    Nn2_sol = sp.solve(a2 * JS['Nn'][2] + a1 * JS['Nn'][1] + a0 * JS['Nn'][0] - 3, JS['Nn'][2])[0]
    la2_sol = sp.solve(rat(Pf.jet(CH)), JS['la'][2])[0]
    e = C2 / (48 * SYM_T ** 4) - rat(Pf.jet(Pf.weyl[0]))
    e = e.subs({DS[nm]: Pf.codeJ[nm] for nm in SFIELDS}).subs(JS['Nn'][2], Nn2_sol).subs(JS['la'][2], la2_sol)
    num = sp.expand(sp.numer(sp.together(sp.expand(e))))
    res['C_abcd C^abcd/(48H^4) - W2 (on shell)'] = (num == 0, 0 if num == 0 else len(sp.Add.make_args(num)), bool(e.has(DNT)))
    out['geometry'] = res
    log('  SymPy [geometry] residuals: %s  (Weyl %.1f s)' % (_fmt(res), time.time() - t1))
    allzero = all(v[0] for blk in out.values() for v in blk.values())
    return out, allzero


# ----------------------------------------------------------------------------------------------
# 4. 40-digit pointwise check (mpmath, independent of SymPy).  Second-order Taylor jets in (tau, theta);
#    tau-derivatives come from the code kernel evaluated on jets; the 4-metric is differentiated numerically
#    (Christoffel symbols -> Riemann -> Einstein, Weyl, scalar equation).  d_tau Nn, d_tau^2 Nn, d_tau d_theta Nn
#    are random (they must drop out).
# ----------------------------------------------------------------------------------------------
class D2:
    """f + f_t dt + f_h dh + f_tt dt^2/2 + f_th dt dh + f_hh dh^2/2  (t = tau, h = theta), coefficients mpf."""
    __slots__ = ('c',)

    def __init__(self, c):
        self.c = c

    @staticmethod
    def const(v):
        z = mp.mpf(0)
        return D2([mp.mpf(v), z, z, z, z, z])

    def _o(self, o):
        return o if isinstance(o, D2) else D2.const(o)

    def __add__(self, o):
        o = self._o(o)
        return D2([a + b for a, b in zip(self.c, o.c)])
    __radd__ = __add__

    def __neg__(self):
        return D2([-a for a in self.c])

    def __sub__(self, o):
        return self + (-self._o(o))

    def __rsub__(self, o):
        return self._o(o) - self

    def __mul__(self, o):
        if not isinstance(o, D2):
            o = mp.mpf(o)
            return D2([a * o for a in self.c])
        f, g = self.c, o.c
        return D2([f[0] * g[0], f[1] * g[0] + f[0] * g[1], f[2] * g[0] + f[0] * g[2],
                   f[3] * g[0] + 2 * f[1] * g[1] + f[0] * g[3], f[4] * g[0] + f[1] * g[2] + f[2] * g[1] + f[0] * g[4],
                   f[5] * g[0] + 2 * f[2] * g[2] + f[0] * g[5]])
    __rmul__ = __mul__

    def apply(self, f0, f1, f2):
        c = self.c
        return D2([f0, f1 * c[1], f1 * c[2], f1 * c[3] + f2 * c[1] * c[1], f1 * c[4] + f2 * c[1] * c[2],
                   f1 * c[5] + f2 * c[2] * c[2]])

    def inv(self):
        r = 1 / self.c[0]
        return self.apply(r, -r * r, 2 * r * r * r)

    def __truediv__(self, o):
        return self * (1 / mp.mpf(o)) if not isinstance(o, D2) else self * o.inv()

    def __rtruediv__(self, o):
        return self.inv() * o

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        r = D2.const(1)
        for _ in range(n):
            r = r * self
        return r

    def d(self, i):
        """partial derivative (i = 0: tau, 1: theta), valid to first order."""
        c, z = self.c, mp.mpf(0)
        return D2([c[1], c[3], c[4], z, z, z]) if i == 0 else D2([c[2], c[4], c[5], z, z, z])


class MPJ:
    """mpmath backend that accepts D2 jets."""
    @staticmethod
    def exp(u):
        if isinstance(u, D2):
            e = mp.exp(u.c[0])
            return u.apply(e, e, e)
        return mp.exp(u)

    @staticmethod
    def sqrt(u):
        if isinstance(u, D2):
            s = mp.sqrt(u.c[0])
            return u.apply(s, 1 / (2 * s), -1 / (4 * s ** 3))
        return mp.sqrt(u)

    @property
    def s3(self):
        return mp.sqrt(3)

    @property
    def s6(self):
        return mp.sqrt(6)

    @property
    def s32(self):
        return mp.sqrt(mp.mpf(3) / 2)


def _curv(g, gi, nder):
    """numerical Christoffels (first-order jets) and Riemann R^a_{bcd} (values) of a metric given as D2 jets;
       coordinates 0..nder-1 carry derivatives (in the D2 slot order tau, theta), the rest are Killing directions."""
    n = len(g)
    dg = [[[g[b][c].d(a) if a < nder else None for c in range(n)] for b in range(n)] for a in range(n)]

    def dgv(a, b, c):
        return dg[a][b][c] if a < nder else D2.const(0)
    Gam = [[[sum((gi[a][e] * (dgv(b, e, c) + dgv(c, e, b) - dgv(e, b, c)) for e in range(n)), D2.const(0)) * mp.mpf(0.5)
             for c in range(n)] for b in range(n)] for a in range(n)]
    Rm = np.empty((n, n, n, n), dtype=object)
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    v = (Gam[a][b][d].d(c).c[0] if c < nder else 0) - (Gam[a][b][c].d(d).c[0] if d < nder else 0)
                    for e in range(n):
                        v += Gam[a][c][e].c[0] * Gam[e][b][d].c[0] - Gam[a][d][e].c[0] * Gam[e][b][c].c[0]
                    Rm[a, b, c, d] = v
    return Gam, Rm


def _theta_slot(g):
    """re-slot a D2 jet so that theta becomes coordinate 0 (for the 3-metric, which has no tau-derivatives)."""
    c, z = g.c, mp.mpf(0)
    return D2([c[0], c[2], z, c[5], z, z])


def mp_point(seed, kin, onshell, dps=60):
    """one generic point: returns dict of residuals (absolute, in units H^2 = e^{2 tau} where relevant)."""
    mp.mp.dps = dps
    rng = np.random.default_rng(seed)
    U = lambda a, b: mp.mpf(rng.uniform(a, b)) + mp.mpf(rng.uniform(-1, 1)) * mp.mpf(10) ** -20
    tau0 = U(0.3, 1.5)
    th = {nm: [U(-0.6, 0.6), U(-0.8, 0.8), U(-0.8, 0.8)] for nm in FNAMES}
    th['Nn'][0] = U(0.4, 0.9); th['al'][0] = U(-1.2, -0.4); th['Q'][1] = U(0.4, 0.9) * (1 if rng.random() < .5 else -1)
    th['F'][1] = U(0.3, 0.8); th['xx'][0] = U(0.4, 0.9)
    dNt, dNtt, dNth = U(-1, 1), U(-1, 1), U(-1, 1)
    prm = dict(c=mp.mpf(5) if seed % 2 else mp.mpf(4), V0=U(0.5, 2.0), kin=kin, L4=U(2.0, 6.0))
    Bm, Bj = MPB(), MPJ()
    J0 = {}
    for nm in FNAMES:
        J0[nm], J0[nm + '1'], J0[nm + '2'] = th[nm]
    if onshell:     # impose C_H = 0 (solve for la_thth) and the CMC lapse equation (solve for Nn_thth)
        J0['la2'] = mp.mpf(0)
        CH0 = constraints_point(J0, tau0, prm, Bm)[0]
        E2 = mp.exp(-2 * J0['al'] - 2 * tau0)
        J0['la2'] = th['la'][2] = CH0 * 12 / (4 * E2)
        a2, a1, a0 = lapse_coeffs(J0, tau0, prm, Bm)
        J0['Nn2'] = th['Nn'][2] = (3 - a1 * J0['Nn1'] - a0 * J0['Nn']) / a2
    z = mp.mpf(0)
    tauJ = D2([tau0, mp.mpf(1), z, z, z, z])
    # pass 1: theta-jets -> tau-derivatives of all fields and theta-derivatives of the metric-field rates
    J1 = {}
    for nm in FNAMES:
        a0_, a1_, a2_ = th[nm]
        J1[nm] = D2([a0_, z, a1_, z, z, a2_]); J1[nm + '1'] = D2([a1_, z, a2_, z, z, z]); J1[nm + '2'] = D2.const(a2_)
    o1 = rhs_point(J1, tauJ, prm, Bj)
    ft = {nm: o1[nm].c[0] for nm in METRIC_F + SFIELDS}
    fth = {nm: o1[nm].c[2] for nm in METRIC_F}
    # pass 2: tau-jets of the inputs -> second tau-derivatives of the metric fields
    J2 = {}
    for nm in METRIC_F:
        a0_, a1_, a2_ = th[nm]
        J2[nm] = D2([a0_, ft[nm], a1_, z, fth[nm], a2_]); J2[nm + '1'] = D2([a1_, fth[nm], a2_, z, z, z]); J2[nm + '2'] = D2.const(a2_)
    for nm in SFIELDS:
        a0_, a1_, a2_ = th[nm]
        J2[nm] = D2([a0_, ft[nm], a1_, z, z, z]); J2[nm + '1'] = D2([a1_, z, a2_, z, z, z]); J2[nm + '2'] = D2.const(a2_)
    Nj = D2([th['Nn'][0], dNt, th['Nn'][1], dNtt, dNth, th['Nn'][2]])
    J2['Nn'] = Nj; J2['Nn1'] = D2([th['Nn'][1], dNth, th['Nn'][2], z, z, z]); J2['Nn2'] = D2.const(th['Nn'][2])
    o2 = rhs_point(J2, tauJ, prm, Bj)
    Fj = {nm: D2([th[nm][0], ft[nm], th[nm][1], o2[nm].c[1], fth[nm], th[nm][2]]) for nm in METRIC_F}
    # 4-metric
    ex = Bj.exp
    N = Nj * ex(-tauJ)
    al, la, P, Q, F = Fj['al'], Fj['la'], Fj['P'], Fj['Q'], Fj['F']
    Z = D2.const(0)
    g = [[Z] * 4 for _ in range(4)]
    g[0][0] = -N * N; g[1][1] = ex(2 * al)
    g[2][2] = ex(la + P); g[2][3] = g[3][2] = ex(la + P) * Q; g[3][3] = ex(la) * (ex(P) * Q * Q + ex(-P))
    det = ex(2 * la)
    gi = [[Z] * 4 for _ in range(4)]
    gi[0][0] = -1 / (N * N); gi[1][1] = ex(-2 * al)
    gi[2][2] = g[3][3] / det; gi[3][3] = g[2][2] / det; gi[2][3] = gi[3][2] = -g[2][3] / det
    Gam, Rm = _curv(g, gi, 2)
    gv = np.array([[g[a][b].c[0] for b in range(4)] for a in range(4)], dtype=object)
    giv = np.array([[gi[a][b].c[0] for b in range(4)] for a in range(4)], dtype=object)
    Ric = np.array([[sum(Rm[a, b, a, d] for a in range(4)) for d in range(4)] for b in range(4)], dtype=object)
    Rs = sum(giv[a, b] * Ric[a, b] for a in range(4) for b in range(4))
    G = Ric - gv * Rs / 2
    # matter
    dF = [F.d(0), F.d(1), Z, Z]
    X = sum((gi[a][b] * dF[a] * dF[b] for a in range(2) for b in range(2)), Z)
    if kin == 'canon':
        w, PK = D2.const(1), X * mp.mpf(-0.5)
    else:
        Cc = Bj.sqrt(1 + X / prm['L4'])
        w, PK = 1 / Cc, -prm['L4'] * (Cc - 1)
    V = -prm['V0'] * ex(-prm['c'] * F)
    T = np.array([[w.c[0] * dF[a].c[0] * dF[b].c[0] + gv[a, b] * (PK.c[0] - V.c[0]) for b in range(4)] for a in range(4)],
                 dtype=object)
    Eab = G - T
    sqg = N * ex(al + la)
    Vec = [sqg * w * sum((gi[a][b] * dF[b] for b in range(2)), Z) for a in range(2)]
    eom = (Vec[0].d(0).c[0] + Vec[1].d(1).c[0]) / sqg.c[0] - prm['c'] * prm['V0'] * mp.exp(-prm['c'] * F.c[0])
    H2 = mp.exp(2 * tau0)
    res = {}
    res['G_thth'] = Eab[1, 1] / (H2 * gv[1, 1])
    gAB, giAB, MAB = gv[2:, 2:], giv[2:, 2:], Eab[2:, 2:]
    trAB = sum(giAB[i, j] * MAB[j, i] for i in range(2) for j in range(2))
    TF = MAB - gAB * trAB / 2
    res['TF_block'] = max(abs(TF[i, j] / (H2 * mp.sqrt(abs(gAB[i, i] * gAB[j, j])))) for i in range(2) for j in range(2))
    res['scalar_EOM'] = eom / H2
    CH, CM, Mb, Omg = constraints_point(J0, tau0, prm, Bm)
    a2, a1, a0 = lapse_coeffs(J0, tau0, prm, Bm)
    Lres = a2 * J0['Nn2'] + a1 * J0['Nn1'] + a0 * J0['Nn'] - 3
    res['block_trace_lapse'] = (trAB + H2 * (3 * CH + 2 * Lres / J0['Nn'])) / H2
    res['G_tt_minus_3Nn2CH'] = (Eab[0, 0] - 3 * J0['Nn'] ** 2 * CH) / J0['Nn'] ** 2
    res['G_tth_minus_NnMb'] = (Eab[0, 1] - J0['Nn'] * Mb) / (J0['Nn'] * mp.exp(J0['al'] + tau0))
    # extrinsic curvature, shear, gradient energy (3-curvature from the 3-metric's own Christoffel symbols)
    h = [[g[a][b] for b in range(1, 4)] for a in range(1, 4)]
    hi = [[gi[a][b] for b in range(1, 4)] for a in range(1, 4)]
    Kij = [[h[i][j].d(0) * (-1 / (2 * N.c[0])) for j in range(3)] for i in range(3)]
    Km = [[sum(hi[i][k].c[0] * Kij[k][j].c[0] for k in range(3)) for j in range(3)] for i in range(3)]
    trK = sum(Km[i][i] for i in range(3))
    KK = sum(Km[i][j] * Km[j][i] for i in range(3) for j in range(3))
    Sig2 = J0['Sp'] ** 2 + J0['Sm'] ** 2 + J0['Sx'] ** 2
    res['K_minus_3H'] = (trK - 3 * mp.exp(tau0)) / mp.exp(tau0)
    res['Sigma2'] = (KK - trK ** 2 / 3) / (6 * H2) - Sig2
    hs = [[_theta_slot(x) for x in r] for r in h]
    his = [[_theta_slot(x) for x in r] for r in hi]
    _, R3m = _curv(hs, his, 1)
    R3 = sum(his[b][d].c[0] * sum(R3m[a, b, a, d] for a in range(3)) for b in range(3) for d in range(3))
    grad = (giv[1, 1] * dF[1].c[0] ** 2 * (w.c[0] if kin == 'canon' else 1) - R3) / (6 * H2)
    res['Omega_grad'] = (grad - Omg) if kin == 'canon' else mp.mpf(0)
    if onshell:     # Weyl square from the numerical Riemann tensor vs the code's W2
        Rl = np.empty((4, 4, 4, 4), dtype=object)
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    for d in range(4):
                        Rl[a, b, c, d] = sum(gv[a, e] * Rm[e, b, c, d] for e in range(4))
        C = np.empty((4, 4, 4, 4), dtype=object)
        for a, b, c, d in itertools.product(range(4), repeat=4):
            C[a, b, c, d] = (Rl[a, b, c, d] - (gv[a, c] * Ric[b, d] - gv[a, d] * Ric[b, c] - gv[b, c] * Ric[a, d]
                                               + gv[b, d] * Ric[a, c]) / 2 + Rs / 6 * (gv[a, c] * gv[b, d] - gv[a, d] * gv[b, c]))
        Cu = C
        for ax in range(4):
            Cu = np.moveaxis(np.tensordot(giv, Cu, axes=([1], [ax])), 0, ax)
        C2 = sum(C[idx] * Cu[idx] for idx in itertools.product(range(4), repeat=4))
        W2 = weyl_point(J0, tau0, prm, Bm)[0]
        res['W2'] = (C2 / (48 * H2 * H2) - W2) / max(abs(W2), mp.mpf(1))
        res['W2_value'] = W2
    return res


def part1_mp40():
    out = {}
    worst = mp.mpf(0)
    for kin in ('canon', 'dbi'):
        for i, seed in enumerate([11, 12, 13, 14]):
            for onshell in (False, True):
                r = mp_point(seed + (100 if kin == 'dbi' else 0), kin, onshell)
                key = '%s.point%d.%s' % (kin, i + 1, 'onshell' if onshell else 'offshell')
                vals = {k_: float(abs(v)) for k_, v in r.items() if k_ != 'W2_value'}
                out[key] = vals
                if onshell:
                    out[key]['W2_value'] = float(r['W2_value'])
                worst = max(worst, max(abs(v) for k_, v in r.items() if k_ != 'W2_value'))
    return out, float(worst)


# ----------------------------------------------------------------------------------------------
# 5. PDE solver: 4th-order centred differences in theta (periodic), 6th-order Kreiss-Oliger dissipation
#    scaled by the local light speed Nn E, classical RK4 in tau with dtau = min(dtmax, cfl h / max(Nn E)),
#    and the CMC lapse from the periodic pentadiagonal system (LAPACK banded LU + rank-4 Woodbury for the
#    periodic corners) at every Runge-Kutta stage.  No constraint projection of any kind.
# ----------------------------------------------------------------------------------------------
FIELDS = ['al', 'la', 'P', 'Q', 'F', 'Sp', 'Sm', 'Sx', 'xx']
AL, LA, PP, QQ, FF, SP, SM, SX, XX = range(9)


class Solver:
    def __init__(self, N, prm, sigma_ko=0.05, cfl=0.4, dtmax=0.01):
        self.N, self.prm = N, prm
        self.h = 2 * np.pi / N
        self.th = self.h * np.arange(N)
        self.sig, self.cfl, self.dtmax = sigma_ko, cfl, dtmax
        self.i12h, self.i12h2 = 1 / (12 * self.h), 1 / (12 * self.h * self.h)
        self.nrhs = 0

    @staticmethod
    def pad(F):
        return np.concatenate([F[..., -3:], F, F[..., :3]], axis=-1)

    def d1(self, F):
        p = self.pad(F)
        return (p[..., 1:-5] - 8 * p[..., 2:-4] + 8 * p[..., 4:-2] - p[..., 5:-1]) * self.i12h

    def d2(self, F):
        p = self.pad(F)
        return (-p[..., 1:-5] + 16 * p[..., 2:-4] - 30 * p[..., 3:-3] + 16 * p[..., 4:-2] - p[..., 5:-1]) * self.i12h2

    def ko(self, F):
        p = self.pad(F)
        return (p[..., :-6] - 6 * p[..., 1:-5] + 15 * p[..., 2:-4] - 20 * p[..., 3:-3] + 15 * p[..., 4:-2]
                - 6 * p[..., 5:-1] + p[..., 6:])

    def lapse(self, a2, a1, a0):
        """solve a2 Nn'' + a1 Nn' + a0 Nn = 3 with the FD4 operators (periodic)."""
        N, i1, i2 = self.N, self.i12h, self.i12h2
        cm2 = -a2 * i2 + a1 * i1; cm1 = 16 * a2 * i2 - 8 * a1 * i1; c0 = -30 * a2 * i2 + a0
        cp1 = 16 * a2 * i2 + 8 * a1 * i1; cp2 = -a2 * i2 - a1 * i1
        ab = np.zeros((5, N))
        ab[0, 2:] = cp2[:-2]; ab[1, 1:] = cp1[:-1]; ab[2] = c0; ab[3, :-1] = cm1[1:]; ab[4, :-2] = cm2[2:]
        B = np.zeros((N, 5)); B[:, 0] = 3.0
        B[0, 1] = B[1, 2] = B[N - 2, 3] = B[N - 1, 4] = 1.0
        Y = solve_banded((2, 2), ab, B, check_finite=False)
        y, Z = Y[:, 0], Y[:, 1:]

        def vt(v):
            return np.array([cm2[0] * v[N - 2] + cm1[0] * v[N - 1], cm2[1] * v[N - 1], cp2[N - 2] * v[0],
                             cp1[N - 1] * v[0] + cp2[N - 1] * v[1]])
        return y - Z @ np.linalg.solve(np.eye(4) + vt(Z), vt(y))

    def fields(self, u, tau, full=False):
        J = dict(zip(FIELDS, u))
        D1 = self.d1(u)
        for k_, nm in enumerate(FIELDS):
            J[nm + '1'] = D1[k_]
        J['la2'], J['P2'], J['Q2'], J['F2'] = self.d2(u[[LA, PP, QQ, FF]])
        m = matter(J, tau, self.prm, NPB)
        a2, a1, a0 = lapse_coeffs(J, tau, self.prm, NPB, m)
        J['Nn'] = self.lapse(a2, a1, a0)
        J['Nn1'] = self.d1(J['Nn'])
        if full:
            J['Nn2'] = self.d2(J['Nn'])
            J['lapse_res'] = a2 * J['Nn2'] + a1 * J['Nn1'] + a0 * J['Nn'] - 3
        return J, m

    def rhs(self, u, tau):
        self.nrhs += 1
        J, m = self.fields(u, tau)
        out = rhs_point(J, tau, self.prm, NPB, m)
        du = np.array([out[nm] for nm in FIELDS])
        if self.sig > 0:
            du += (self.sig / (64 * self.h)) * (J['Nn'] * m['E']) * self.ko(u)
        return du, J, m

    def dt_of(self, J, m):
        return min(self.dtmax, self.cfl * self.h / float(np.max(J['Nn'] * m['E'])))

    def evolve(self, u, tau0, tau1, dsnap, diag_fn, stop_fn=None):
        """RK4 from tau0 to tau1 with snapshots every dsnap (diag_fn(u, tau) -> dict)."""
        tau = tau0
        snaps = [diag_fn(self, u, tau)]
        tnext = tau0 + dsnap
        k1, J, m = self.rhs(u, tau)
        status = 'ok'
        if not np.all(np.isfinite(J['Nn'])) or np.min(J['Nn']) <= 0:
            return u, tau, snaps, 'lapse failure at tau0'
        while tau < tau1 - 1e-12:
            dt = min(self.dt_of(J, m), tnext - tau)
            k2 = self.rhs(u + 0.5 * dt * k1, tau + 0.5 * dt)[0]
            k3 = self.rhs(u + 0.5 * dt * k2, tau + 0.5 * dt)[0]
            k4 = self.rhs(u + dt * k3, tau + dt)[0]
            u = u + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            tau += dt
            if not np.all(np.isfinite(u)):
                status = 'nonfinite at tau=%.3f' % tau
                break
            k1, J, m = self.rhs(u, tau)
            if not np.all(np.isfinite(J['Nn'])) or np.min(J['Nn']) <= 0:
                status = 'lapse failure at tau=%.3f' % tau
                break
            if tau >= tnext - 1e-12:
                snaps.append(diag_fn(self, u, tau))
                tnext = min(tnext + dsnap, tau1)
                if stop_fn is not None and stop_fn(snaps[-1]):
                    status = 'stopped at tau=%.3f' % tau
                    break
        return u, tau, snaps, status


# ----------------------------------------------------------------------------------------------
# 6. diagnostics and regime classification (volume weight sqrt(h) = e^{al + la})
# ----------------------------------------------------------------------------------------------
OM_SMOOTH, OM_KASNER = 1e-4, 0.3


def wmean(f, w):
    return float(np.sum(f * w) / np.sum(w))


def spike_shape(sol, f, i0):
    """height (f(i0) - median) and FWHM (theta units) of the peak of f nearest to grid index i0."""
    med = np.median(f)
    N = len(f)
    w = 15
    idx = (i0 + np.arange(-w, w + 1)) % N
    ip = idx[np.argmax(f[idx])]
    hgt = f[ip] - med
    if hgt <= 0:
        return float(hgt), 0.0, int(ip)
    half = med + hgt / 2
    lo = 0
    while lo < N // 2 and f[(ip - lo - 1) % N] >= half:
        lo += 1
    hi = 0
    while hi < N // 2 and f[(ip + hi + 1) % N] >= half:
        hi += 1
    # linear interpolation of the half-maximum crossings
    def frac(a, b):
        return (f[a] - half) / (f[a] - f[b]) if f[a] != f[b] else 0.0
    left = lo + frac((ip - lo) % N, (ip - lo - 1) % N)
    right = hi + frac((ip + hi) % N, (ip + hi + 1) % N)
    return float(hgt), float((left + right) * sol.h), int(ip)


def diag_full(sol, u, tau, apex=None):
    J, m = sol.fields(u, tau, full=True)
    prm = sol.prm
    CH, CM, Mb, Omg = constraints_point(J, tau, prm, NPB, m)
    W2 = weyl_point(J, tau, prm, NPB, m)[0]
    Sig2 = u[SP] ** 2 + u[SM] ** 2 + u[SX] ** 2
    w = np.exp(u[AL] + u[LA])
    i_max = int(np.argmax(Sig2))
    ia = i_max if apex is None else apex
    v = -S3 * u[SM] / (1 + u[SP])
    d = dict(tau=tau, max_Sig2=float(Sig2.max()), th_max=float(sol.th[i_max]), i_max=i_max,
             apex_Sig2=float(Sig2[ia]), avg_Sig2=wmean(Sig2, w),
             f_s=wmean((Sig2 < OM_SMOOTH).astype(float), w), f_K=wmean((Sig2 >= OM_KASNER).astype(float), w),
             max_Omg=float(np.max(Omg)), avg_Omg=wmean(Omg, w),
             CH_inf=float(np.max(np.abs(CH))), CH_2=float(np.sqrt(np.mean(CH ** 2))),
             CM_inf=float(np.max(np.abs(CM))), CM_2=float(np.sqrt(np.mean(CM ** 2))),
             lapse_res=float(np.max(np.abs(J['lapse_res']))),
             W2_apex=float(W2[ia]), W2_absmax=float(np.max(np.abs(W2))),
             Nn_min=float(J['Nn'].min()), Nn_max=float(J['Nn'].max()), E_max=float(m['E'].max()),
             x_apex=float(u[XX][ia]), x_min=float(u[XX].min()), x_max=float(u[XX].max()),
             y2_apex=float(m['y2'][ia]), y2_max=float(np.max(m['y2'])),
             v_apex=float(v[ia]), v_median=float(np.median(v)),
             ePQ1_max=float(np.max(np.abs(np.exp(u[PP]) * J['Q1']))), P_range=float(u[PP].max() - u[PP].min()),
             P_max=float(u[PP].max()), med_Sig2=float(np.median(Sig2)),
             cphi_min=float(np.min(m['cphi'])) if prm.get('kin') == 'dbi' else 1.0,
             XL4_max=float(np.max(1 - m['cphi'] ** 2)) if prm.get('kin') == 'dbi' else 0.0)
    hP, fwhm, ip = spike_shape(sol, u[PP], ia)
    d.update(P_spike_h=hP, P_spike_fwhm=fwhm)
    return d


def classify(d):
    """GS: max Omega_sigma < 1e-4 (apex included); SP: >= 95 % of the volume smooth but max >= 1e-4;
       KT: >= 50 % of the volume with Omega_sigma >= 0.3; PARTIAL otherwise."""
    if d['max_Sig2'] < OM_SMOOTH:
        return 'GS'
    if d['f_s'] >= 0.95:
        return 'SP'
    if d['f_K'] >= 0.5:
        return 'KT'
    return 'PARTIAL'


# ----------------------------------------------------------------------------------------------
# 7. constraint-consistent initial data at tau0 = 0 (|H| = 1), lambda = 0.
#    Momentum constraint: 2 D1(S+) = -sqrt3 (P' S- + e^P Q' Sx) - sqrt6 x Phi'  solved with the inverse FD4 symbol
#    (the same discrete operator that the diagnostics use; solvability = zero mean, enforced by a kappa P' shift
#    of S-).  Hamiltonian constraint: solved pointwise for the scalar kinetic variable x (canonical: closed form;
#    DBI: bisection).  Vacuum: solved pointwise for E (i.e. alpha).
# ----------------------------------------------------------------------------------------------
def solve_dx(sol, r):
    N, h = sol.N, sol.h
    k = np.fft.fftfreq(N, d=1.0 / N)
    sig = (8 * np.sin(k * h) - np.sin(2 * k * h)) / (6 * h)
    Rh = np.fft.fft(r)
    Sh = np.zeros_like(Rh)
    msk = np.abs(sig) > 1e-9 * np.max(np.abs(sig))
    Sh[msk] = Rh[msk] / (1j * sig[msk])
    return np.real(np.fft.ifft(Sh))


def rho_scalar(x2, g, y2, ell, kin):
    if kin == 'canon':
        return 3 * x2 + g / 2 - 3 * y2
    pp = 6 * x2
    c = np.sqrt((ell + g) / (ell + pp))
    return 6 * c * x2 + ell * (g - pp) / ((ell + pp) * (c + 1)) - 3 * y2


def x_from_H(target, g, y2, ell, kin):
    """x >= 0 with rho/3 = target."""
    if kin == 'canon':
        x2 = target - g / 6 + y2
        if np.min(x2) < 0:
            raise ValueError('Hamiltonian constraint has no real x (min x^2 = %g)' % np.min(x2))
        return np.sqrt(x2)
    lo = np.zeros_like(target); hi = np.maximum(target + y2 + 1.0, 1.0)
    while np.any(rho_scalar(hi, g, y2, ell, kin) / 3 < target):
        hi *= 2
    if np.any(rho_scalar(lo, g, y2, ell, kin) / 3 > target):
        raise ValueError('DBI Hamiltonian constraint: no x >= 0')
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        big = rho_scalar(mid, g, y2, ell, kin) / 3 > target
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
        if np.max(hi - lo) < 1e-17 * np.max(hi):
            break
    return np.sqrt(0.5 * (lo + hi))


def build_id(sol, P, Q, Sm, Sx, Sp_bg=0.0, g0=0.05, dPhi=None, shape_idx=None, E0=None, y2_override=None):
    """matter initial data (V0 = 3 so that y^2 = e^{-c Phi} at tau0 = 0).
       y^2 (homogeneous Phi): ekpyrotic-shape value (c^2/6 - 1)(1 - Sigma^2 - Omega_grad) at the worst pixel
       (max Sigma^2 + Omega_grad) or at shape_idx; Phi = Phi0 + dPhi otherwise."""
    prm = sol.prm
    c, kin = prm['c'], prm.get('kin', 'canon')
    N = sol.N
    P, Q, Sm, Sx = [np.array(a, dtype=float) * np.ones(N) for a in (P, Q, Sm, Sx)]
    dPhi = np.zeros(N) if dPhi is None else np.asarray(dPhi, dtype=float)
    P1, Q1, dF1 = sol.d1(P), sol.d1(Q), sol.d1(dPhi)
    raw = (P1 ** 2 + np.exp(2 * P) * Q1 ** 2) / 12 + dF1 ** 2 / 6
    if E0 is None:
        E0 = math.sqrt(g0 / raw.max()) if raw.max() > 1e-20 else 1.0     # homogeneous data: E0 = 1
    E2 = E0 ** 2
    al = np.full(N, -math.log(E0)); la = np.zeros(N)
    ell = prm.get('L4', 1.0)
    x = np.zeros(N); Sp = np.full(N, Sp_bg)
    Om_grav = E2 * (P1 ** 2 + np.exp(2 * P) * Q1 ** 2) / 12
    g = E2 * dF1 ** 2
    inhom = np.max(np.abs(dF1)) > 0
    omega = 0.5 if inhom else 1.0          # under-relaxation of the x <-> S+ coupling (only present when Phi' != 0)

    def momentum(Sm, Sx, x):
        r = -(S3 / 2) * (P1 * Sm + np.exp(P) * Q1 * Sx) - (S6 / 2) * x * dF1
        mr = r.mean()
        if abs(mr) > 1e-16:                # solvability (zero mean): kappa shift of S- along P' (or Sx along e^P Q')
            if np.mean(P1 ** 2) > 1e-12:
                Sm = Sm + mr / ((S3 / 2) * np.mean(P1 ** 2)) * P1
            else:
                Sx = Sx + mr / ((S3 / 2) * np.mean(np.exp(2 * P) * Q1 ** 2)) * np.exp(P) * Q1
            r = -(S3 / 2) * (P1 * Sm + np.exp(P) * Q1 * Sx) - (S6 / 2) * x * dF1
        return Sm, Sx, Sp_bg + solve_dx(sol, r - r.mean())

    def hamiltonian(Sp, Sm, Sx):
        Sig2 = Sp ** 2 + Sm ** 2 + Sx ** 2
        tot = Sig2 + Om_grav + g / 6
        if y2_override is not None:
            y2 = np.full(N, y2_override) * np.exp(-c * dPhi)
        else:
            ia = int(np.argmax(tot)) if shape_idx is None else shape_idx
            y2 = (c * c / 6 - 1) * (1 - tot[ia]) * np.exp(-c * (dPhi - dPhi[ia]))
        return x_from_H(1 - Sig2 - Om_grav, g, y2, ell, kin), y2

    dchg = 1.0
    for it in range(2000):
        Sm, Sx, Sp = momentum(Sm, Sx, x)
        x_new, y2 = hamiltonian(Sp, Sm, Sx)
        dchg = np.max(np.abs(x_new - x))
        x = x + omega * (x_new - x) if it > 0 else x_new
        if dchg < 1e-14 and it > 1:
            break
    Sm, Sx, Sp = momentum(Sm, Sx, x)           # final exact momentum solve with the converged x
    x_chk, y2 = hamiltonian(Sp, Sm, Sx)
    if np.max(np.abs(x_chk - x)) > 1e-12:
        raise ValueError('constraint iteration did not converge (|dx| = %.2e)' % np.max(np.abs(x_chk - x)))
    x = x_chk
    Sig2 = Sp ** 2 + Sm ** 2 + Sx ** 2
    Phi = -np.log(y2) / c          # V0 = 3, tau0 = 0:  y^2 = e^{-c Phi}
    u = np.array([al, la, P, Q, Phi, Sp, Sm, Sx, x])
    return u, dict(E0=E0, iters=it + 1, y2_apex=float(y2[int(np.argmax(Sig2 + Om_grav))]))


def id_vacuum_spike(sol, v0, Sig2_0, P0=0.0, p1=0.4, b=1.0, th_star=np.pi / 2):
    """vacuum (V0 = 0, Phi = x = 0): Q = b cos(theta - theta*) (Q' = 0 at theta*), P = P0 + p1 sin(theta - theta*)
       (P' != 0 where Q' = 0), S- homogeneous from the Gowdy velocity v0 at Sigma^2 = Sig2_0 (S+ from the momentum
       constraint, exact: S+ = S+bg - (sqrt3/2) S- P), alpha from the Hamiltonian constraint pointwise."""
    N, th = sol.N, sol.th
    P = P0 + p1 * np.sin(th - th_star); Q = b * np.cos(th - th_star)
    Spb, Smb = kasner_pair(v0, Sig2_0)
    Sm = np.full(N, Smb); Sx = np.zeros(N)
    Sp = Spb - (S3 / 2) * Smb * (P - P0)
    Sig2 = Sp ** 2 + Sm ** 2
    if Sig2.max() >= 1:
        raise ValueError('vacuum data: Sigma^2 >= 1')
    P1, Q1 = sol.d1(P), sol.d1(Q)
    E2 = 12 * (1 - Sig2) / (P1 ** 2 + np.exp(2 * P) * Q1 ** 2)
    al = -0.5 * np.log(E2)
    u = np.array([al, np.zeros(N), P, Q, np.zeros(N), Sp, Sm, Sx, np.zeros(N)])
    return u, dict(apex=int(np.argmin(np.abs(np.angle(np.exp(1j * (th - th_star)))))))


def kasner_pair(v, Sig2):
    """(S+, S-) with S+^2 + S-^2 = Sig2 and Gowdy velocity v = -sqrt3 S-/(1 + S+) (larger-S+ root);
       requires Sig2 >= v^2/(3 + v^2)."""
    a = 1 + v * v / 3; b = 2 * v * v / 3; cc = v * v / 3 - Sig2
    disc = b * b - 4 * a * cc
    if disc < 0:
        raise ValueError('infeasible (v=%.3f, Sigma^2=%.3f): needs Sigma^2 >= %.4f' % (v, Sig2, v * v / (3 + v * v)))
    Spv = (-b + math.sqrt(disc)) / (2 * a)
    return Spv, -v * (1 + Spv) / S3


def homog_rhs(tau, y, prm):
    J = {nm: y[k_] for k_, nm in enumerate(FIELDS)}
    for nm in FIELDS:
        J[nm + '1'] = 0.0
    J['la2'] = J['P2'] = J['Q2'] = J['F2'] = 0.0
    m = matter(J, tau, prm, NPB)
    a2, a1, a0 = lapse_coeffs(J, tau, prm, NPB, m)
    J['Nn'] = 3.0 / a0; J['Nn1'] = 0.0
    out = rhs_point(J, tau, prm, NPB, m)
    return np.array([out[nm] for nm in FIELDS])


# ----------------------------------------------------------------------------------------------
# 8. run driver
# ----------------------------------------------------------------------------------------------
def make_profiles(N, fam, seed, Om0, fQ, mmax=3, eps=0.3, c=4.0, th=None):
    """U1 multi-mode data: P, Q (positions) and S-, Sx (momenta) with seeded phases; background shear direction of
       the v = 1.5 Kasner point; returns (P, Q, Sm, Sx, Sp_bg) with unit amplitude (rescaled later)."""
    rng = np.random.default_rng(seed)
    th = 2 * np.pi * np.arange(N) / N if th is None else th
    modes = range(1, mmax + 1)
    ph = rng.uniform(0, 2 * np.pi, size=(4, mmax))
    am = rng.uniform(0.5, 1.0, size=(4, mmax))
    P = sum(am[0, i] / m_ * np.sin(m_ * th + ph[0, i]) for i, m_ in enumerate(modes)) * 0.6
    Qh = sum(am[1, i] / m_ * np.sin(m_ * th + ph[1, i]) for i, m_ in enumerate(modes))
    Smw = sum(am[2, i] * np.cos(m_ * th + ph[2, i]) for i, m_ in enumerate(modes))
    Sxw = sum(am[3, i] * np.cos(m_ * th + ph[3, i]) for i, m_ in enumerate(modes))
    # normalise: ||Q'|| = fQ ||P'|| (spectral derivative for the norm only), ||Sx_w|| = fQ ||S-_w||
    k = np.fft.fftfreq(N, d=1.0 / N)
    der = lambda f: np.real(np.fft.ifft(1j * k * np.fft.fft(f)))
    nP, nQ = np.linalg.norm(der(P)), np.linalg.norm(der(Qh))
    Q = fQ * Qh * nP / nQ
    Smw = Smw / np.std(Smw); Sxw = fQ * Sxw / np.std(Sxw)
    Spb, Smb = 0.1429, -0.9897           # v = 1.5 Kasner direction (unit length)
    Sm = Smb + eps * Smw
    Sx = eps * Sxw
    return P, Q, Sm, Sx, Spb


def u3_setup(sol, prm, cfg):
    """U3 data: unpolarized GW profiles (f_Q = 1) + inhomogeneous Phi (modes 1..3, amplitude dPhi); Phi-dot follows
       pointwise from the Hamiltonian constraint.  Sigma^2 is not quadratic in the GW amplitude here: the scalar
       momentum flux x Phi' sources S+ through the momentum constraint (a shear floor at zero GW amplitude).
       The potential amplitude is the ekpyrotic-shape value of the target state, modulated by e^{-c dPhi}, so pixels
       with dPhi < 0 sit above the attractor potential and pixels with dPhi > 0 below it (off-attractor strip)."""
    N, th = sol.N, sol.th
    P, Q, Sm, Sx, Spb = make_profiles(N, 'U3', cfg.get('seed', 3), cfg['Om0'], cfg.get('fQ', 1.0), mmax=cfg.get('mmax', 3))
    rng = np.random.default_rng(cfg.get('seed', 3) + 7)
    dPhi = cfg['dPhi'] * sum(np.cos(m_ * th + rng.uniform(0, 2 * np.pi)) / m_ for m_ in (1, 2, 3))
    y2o = (prm['c'] ** 2 / 6 - 1) * (1 - cfg['Om0'] - cfg.get('g0', 0.05))
    E0 = build_id(sol, P, Q, 0 * Sm, 0 * Sx, 0.0, g0=cfg.get('g0', 0.05), dPhi=dPhi, y2_override=y2o)[1]['E0']

    def fA(a):
        try:
            uu = build_id(sol, P, Q, a * Sm, a * Sx, a * Spb, E0=E0, dPhi=dPhi, y2_override=y2o)[0]
        except (ValueError, FloatingPointError):
            return None
        S2_ = uu[SP] ** 2 + uu[SM] ** 2 + uu[SX] ** 2
        if not np.all(np.isfinite(S2_)) or not np.all(np.isfinite(uu[XX])):
            return None
        return float(S2_.max()) - cfg['Om0']
    return P, Q, Sm, Sx, Spb, dPhi, y2o, E0, fA


def u3_floor(args):
    """shear floor max_theta Sigma^2 of U3 data at zero GW amplitude (None: no constraint-consistent data)."""
    c, Om0, dPhi, N = args
    prm = dict(c=float(c), V0=3.0, kin='canon', L4=1.0)
    sol = Solver(N, prm)
    try:
        f0 = u3_setup(sol, prm, dict(Om0=Om0, dPhi=dPhi, g0=G0))[-1](0.0)
    except (ValueError, FloatingPointError):
        return None
    return None if f0 is None else f0 + Om0


def u3_dphi_max(args):
    """largest dPhi with shear floor <= Om0 (bisection, 16 steps)."""
    c, Om0, N = args
    ok = lambda d: (lambda f: f is not None and f <= Om0)(u3_floor((c, Om0, d, N)))
    lo, hi = 0.0, 0.05
    while ok(hi):
        lo, hi = hi, 2 * hi
        if hi > 8:
            return dict(c=c, Om0=Om0, dphi_max=None, status='floor stays below target up to dPhi = 8')
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if ok(mid) else (lo, mid)
    return dict(c=c, Om0=Om0, dphi_max=lo, bracket=[lo, hi], floor_at_max=u3_floor((c, Om0, lo, N)), status='ok')


def run_case(cfg):
    """cfg keys: name, fam ('U1','U2','U3','POL','VAC','HOM'), N, c, kin, L4, tau_end, dsnap, cfl, dtmax, sigma_ko,
       and family parameters.  Returns a summary dict (and optionally saves final profiles)."""
    t0 = time.time()
    fam = cfg['fam']
    N = cfg.get('N', 512)
    prm = dict(c=float(cfg.get('c', 4.0)), V0=0.0 if fam == 'VAC' else 3.0, kin=cfg.get('kin', 'canon'),
               L4=float(cfg.get('L4', 1.0)))
    sol = Solver(N, prm, sigma_ko=cfg.get('sigma_ko', 0.05), cfl=cfg.get('cfl', 0.4), dtmax=cfg.get('dtmax', 0.01))
    th = sol.th
    apex = None
    try:
        if fam == 'VAC':
            u0, info = id_vacuum_spike(sol, cfg['v0'], cfg['Sig2_0'], p1=cfg.get('p1', 0.4), b=cfg.get('b', 1.0))
            apex = info['apex']
        elif fam in ('U1', 'POL'):
            fQ = 0.0 if fam == 'POL' else cfg['fQ']
            P, Q, Sm, Sx, Spb = make_profiles(N, fam, cfg.get('seed', 1), cfg['Om0'], fQ, mmax=cfg.get('mmax', 3),
                                              eps=cfg.get('eps', 0.3))
            a_t = 0.05     # scaling pass at small amplitude (Sigma^2 is exactly quadratic in the momentum amplitude)
            u1, info = build_id(sol, P, Q, a_t * Sm, a_t * Sx, a_t * Spb, g0=cfg.get('g0', 0.05))
            Sig2 = u1[SP] ** 2 + u1[SM] ** 2 + u1[SX] ** 2
            A = math.sqrt(cfg['Om0'] / Sig2.max())
            u0, info = build_id(sol, P, Q, A * u1[SM], A * u1[SX], A * a_t * Spb, E0=info['E0'])
            info['A'] = A * a_t
        elif fam == 'U2':
            Spb, Smb = kasner_pair(cfg['v'], cfg['Om_star'])
            ths = np.pi / 2
            Q = cfg.get('b', 1.0) * np.cos(th - ths)
            apex = int(np.argmin(np.abs(th - ths)))
            u0, info = build_id(sol, cfg.get('P0', 0.0), Q, Smb, 0.0, Spb, g0=cfg.get('g0', 0.05), shape_idx=apex)
        elif fam == 'U3':
            P, Q, Sm, Sx, Spb, dPhi, y2o, E0, fA = u3_setup(sol, prm, cfg)
            f0 = fA(0.0)
            if f0 is None or f0 > 0:
                raise ValueError('target Omega_sigma,0 = %.3f below the shear floor set by x Phi\' (momentum constraint)'
                                 % cfg['Om0'])
            a_lo, a_hi = 0.0, 0.05
            while True:
                fh = fA(a_hi)
                if fh is None:
                    raise ValueError('no constraint-consistent data reach Omega_sigma,0 = %.3f' % cfg['Om0'])
                if fh > 0:
                    break
                a_lo, a_hi = a_hi, a_hi * 1.5
            a_t = brentq(lambda a: fA(a), a_lo, a_hi, xtol=1e-13)
            u0, info = build_id(sol, P, Q, a_t * Sm, a_t * Sx, a_t * Spb, E0=E0, dPhi=dPhi, y2_override=y2o)
            info['A'] = a_t
            info['shear_floor'] = f0 + cfg['Om0']
        else:
            raise ValueError(fam)
    except ValueError as e:
        return dict(name=cfg['name'], cfg=cfg, status='infeasible: %s' % e)
    # off-attractor measure of the data: y^2 / y^2_shape, y^2_shape = (c^2/6 - 1)(1 - Sigma^2 - Omega_grav - E^2 Phi'^2/6)
    offattr = None
    if prm['V0'] > 0:
        E_ = np.exp(-u0[AL]); P1_, Q1_, F1_ = sol.d1(u0[PP]), sol.d1(u0[QQ]), sol.d1(u0[FF])
        tot_ = (u0[SP] ** 2 + u0[SM] ** 2 + u0[SX] ** 2 + E_ ** 2 * (P1_ ** 2 + np.exp(2 * u0[PP]) * Q1_ ** 2) / 12
                + E_ ** 2 * F1_ ** 2 / 6)
        rat = np.exp(-prm['c'] * u0[FF]) / np.maximum((prm['c'] ** 2 / 6 - 1) * (1 - tot_), 1e-300)
        offattr = dict(y2_ratio_min=float(rat.min()), y2_ratio_max=float(rat.max()),
                       frac_off2=float(np.mean(np.abs(np.log(rat)) > math.log(2))),
                       x_min=float(u0[XX].min()), x_max=float(u0[XX].max()), x_att=float(prm['c'] / S6),
                       dPhi_pp=float(u0[FF].max() - u0[FF].min()))
    # spike seeds of the data: zeros of Q_theta (sign changes) with Gowdy velocity v > 1
    Q1_0 = sol.d1(u0[QQ]); v_0 = -S3 * u0[SM] / (1 + u0[SP])
    zc = np.where(np.sign(Q1_0) != np.sign(np.roll(Q1_0, -1)))[0] if np.max(np.abs(Q1_0)) > 1e-12 else np.array([], int)
    seeds = [float(max(v_0[i], v_0[(i + 1) % N])) for i in zc]
    keep_t = sorted(set(cfg.get('keep', ())))
    prof = {}

    def diag_fn(s, uu, t):
        d = diag_full(s, uu, t, apex)
        for tk in keep_t:
            if abs(t - tk) < 1e-9:
                prof[tk] = (uu[SP] ** 2 + uu[SM] ** 2 + uu[SX] ** 2, np.exp(uu[AL] + uu[LA]))
        return d
    u, tau, snaps, status = sol.evolve(u0, 0.0, cfg.get('tau_end', 16.0), cfg.get('dsnap', 0.5), diag_fn)
    d0, d1 = snaps[0], snaps[-1]
    out = dict(name=cfg['name'], cfg=cfg, status=status, N=N, tau_end=tau, nrhs=sol.nrhs, wall_s=time.time() - t0,
               init=d0, final=d1, cls=classify(d1) if status == 'ok' else 'CRASH',
               offattr=offattr,
               E0=info.get('E0'), A=info.get('A'), shear_floor=info.get('shear_floor'),
               supp_max=d1['max_Sig2'] / d0['max_Sig2'], supp_avg=d1['avg_Sig2'] / max(d0['avg_Sig2'], 1e-300),
               supp100=bool(d1['max_Sig2'] <= 1e-2 * d0['max_Sig2']),
               CH_inf_max=max(s['CH_inf'] for s in snaps), CM_inf_max=max(s['CM_inf'] for s in snaps),
               CH_2_max=max(s['CH_2'] for s in snaps), CM_2_max=max(s['CM_2'] for s in snaps),
               n_seeds=len(seeds), n_seeds_v_gt1=int(sum(1 for s_ in seeds if s_ > 1)), v_max0=float(np.max(v_0)),
               series={k_: [s[k_] for s in snaps] for k_ in ('tau', 'max_Sig2', 'apex_Sig2', 'avg_Sig2', 'med_Sig2', 'f_s',
                                                           'f_K', 'CH_inf', 'CM_inf', 'CH_2', 'CM_2', 'W2_apex',
                                                           'W2_absmax', 'max_Omg', 'v_apex', 'v_median', 'P_spike_h',
                                                           'P_spike_fwhm', 'P_max', 'ePQ1_max', 'x_apex', 'y2_apex',
                                                           'cphi_min', 'XL4_max', 'Nn_max', 'E_max', 'th_max')})
    # classification at intermediate windows (snapshots every dsnap)
    tt = np.array(out['series']['tau'])
    out['cls_at'] = {}
    for tc in TAU_CLS:
        k_ = np.where(np.abs(tt - tc) < 1e-9)[0]
        if len(k_) and status == 'ok':
            k_ = k_[0]
            dd = {q: out['series'][q][k_] for q in ('max_Sig2', 'f_s', 'f_K')}
            out['cls_at']['%g' % tc] = classify(dd)
    # late-time logarithmic slopes d ln Omega_sigma / d ln|H| (last 4 units of tau)
    sel = tt >= tt[-1] - 4.0
    for key in ('max_Sig2', 'apex_Sig2', 'avg_Sig2', 'med_Sig2'):
        yv = np.log(np.maximum(np.array(out['series'][key])[sel], 1e-300))
        out['slope_' + key] = float(np.polyfit(tt[sel], yv, 1)[0]) if sel.sum() >= 3 else None
    # ultralocal (BKL) comparison: every pixel evolved without spatial gradients from the same data
    if cfg.get('ul') and status == 'ok' and keep_t:
        ul = ultralocal(u0, prm, keep_t)
        out['ul'] = {}
        for tk in keep_t:
            if tk not in prof:
                continue
            s_pde, w_pde = prof[tk]
            s_ul, w_ul = ul[tk]
            ok_ = (s_pde > 1e-14) | (s_ul > 1e-14)
            dex = np.log10(np.maximum(s_pde, 1e-300) / np.maximum(s_ul, 1e-300))
            iw = int(np.argmax(s_pde))
            dd = dict(max_Sig2=float(s_ul.max()), f_s=wmean((s_ul < OM_SMOOTH).astype(float), w_ul),
                      f_K=wmean((s_ul >= OM_KASNER).astype(float), w_ul))
            out['ul']['%g' % tk] = dict(ul_max=float(s_ul.max()), ul_f_s=dd['f_s'], ul_f_K=dd['f_K'], ul_cls=classify(dd),
                                        pde_max=float(s_pde.max()),
                                        dex_max=float(np.max(np.abs(dex[ok_]))) if ok_.any() else 0.0,
                                        dex_med=float(np.median(np.abs(dex[ok_]))) if ok_.any() else 0.0,
                                        dex_worst=float(dex[iw]), n_cmp=int(ok_.sum()))
    if cfg.get('save'):
        J, m = sol.fields(u, tau, full=True)
        CH, CM, Mb, Omg = constraints_point(J, tau, prm, NPB, m)
        np.savez_compressed(os.path.join(CACHE, 'final_%s.npz' % cfg['name']), u=u, th=th, tau=tau, Nn=J['Nn'],
                            Omg=Omg, y2=m['y2'], CH=CH, CM=CM, u0=u0, cphi=np.asarray(m['cphi']) * np.ones(N))
    return out


# ==============================================================================================
# 9. FP-1 / FP-2 bounce module: verbatim port of the M13 forward model (same constraint-exact reduced
#    equations with phi_c as the clock, same quadratic-action scan).  Source: 12_phase4b_fp2_audit/
#    M13_fp2_full_nonlinear_audit.py (sha256 53cdf2e1a0d46537c736d45c88af8a0f64f4b5f0e3f223a3590d171b81af8d5e), extracted by name with ast; only the
#    function `classify` was renamed `fp_classify`.  Validated against inputs/M13_results.json in Part 4.
# ==============================================================================================
class Jet:
    __slots__ = ('c',)

    def __init__(self, c):
        self.c = list(c)

    @property
    def n(self):
        return len(self.c)

    @staticmethod
    def const(v, n):
        z = v * 0
        return Jet([v] + [z] * (n - 1))

    def cut(self, n=None):
        return Jet(self.c[:-1] if n is None else self.c[:n])

    def _co(self, o):
        return o if isinstance(o, Jet) else Jet.const(o, self.n)

    def __add__(self, o):
        o = self._co(o); m = min(self.n, o.n)
        return Jet([self.c[i] + o.c[i] for i in range(m)])
    __radd__ = __add__

    def __neg__(self):
        return Jet([-x for x in self.c])

    def __sub__(self, o):
        o = self._co(o); m = min(self.n, o.n)
        return Jet([self.c[i] - o.c[i] for i in range(m)])

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet([x * o for x in self.c])
        m = min(self.n, o.n); a, b = self.c, o.c
        out = []
        for k in range(m):
            s = a[0] * b[k]
            for i in range(1, k + 1):
                s = s + a[i] * b[k - i]
            out.append(s)
        return Jet(out)
    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, Jet):
            return Jet([x / o for x in self.c])
        m = min(self.n, o.n); a, b = self.c, o.c
        out = []
        for k in range(m):
            s = a[k]
            for i in range(1, k + 1):
                s = s - b[i] * out[k - i]
            out.append(s / b[0])
        return Jet(out)

    def __rtruediv__(self, o):
        return self._co(o) / self

    def __pow__(self, p):
        if isinstance(p, (int, np.integer)) or (isinstance(p, float) and p == int(p)) or \
                (isinstance(p, sp.Integer)):
            p = int(p)
            if p == 0:
                return Jet.const(self.c[0] * 0 + 1, self.n)
            if p < 0:
                return 1 / (self ** (-p))
            r = None; b = self
            while p:
                if p & 1:
                    r = b if r is None else r * b
                p >>= 1
                if p:
                    b = b * b
            return r
        if p == 0.5:
            return jsqrt(self)
        return jexp(jlog(self) * p)

    def deriv(self):
        return Jet([self.c[k] * k for k in range(1, self.n)])


def _isnum(x):
    return isinstance(x, (np.ndarray, float, int, np.floating, np.complexfloating, complex))


def _fn(x, name):
    if _isnum(x):
        return getattr(np, name)(x)
    return getattr(mp, name)(x)


def jexp(x):
    if not isinstance(x, Jet):
        return _fn(x, 'exp')
    a = x.c; n = x.n
    y = [_fn(a[0], 'exp')]
    for k in range(1, n):
        s = a[1] * y[k - 1]
        for i in range(2, k + 1):
            s = s + a[i] * y[k - i] * i
        y.append(s / k)
    return Jet(y)


def jlog(x):
    if not isinstance(x, Jet):
        return _fn(x, 'log')
    a = x.c; n = x.n
    y = [_fn(a[0], 'log')]
    for k in range(1, n):
        s = a[k] * k
        for i in range(1, k):
            s = s - y[i] * a[k - i] * i
        y.append(s / (a[0] * k))
    return Jet(y)


def jsqrt(x):
    if not isinstance(x, Jet):
        return _fn(x, 'sqrt')
    a = x.c; n = x.n
    y = [_fn(a[0], 'sqrt')]
    for k in range(1, n):
        s = a[k]
        for i in range(1, k):
            s = s - y[i] * y[k - i]
        y.append(s / (2 * y[0]))
    return Jet(y)


def _sgn(v):
    if isinstance(v, np.ndarray):
        return np.where(np.real(v) >= 0, 1.0, -1.0)
    if isinstance(v, (float, int, np.floating)):
        return 1.0 if v >= 0 else -1.0
    if isinstance(v, (complex, np.complexfloating)):
        return 1.0 if v.real >= 0 else -1.0
    if isinstance(v, mp.mpc):
        return mp.mpf(1) if v.real >= 0 else mp.mpf(-1)
    return mp.mpf(1) if v >= 0 else mp.mpf(-1)


def jcosh(x):
    e = jexp(x); return (e + 1 / e) / 2


def jsinh(x):
    e = jexp(x); return (e - 1 / e) / 2


def jtanh(x):
    if not isinstance(x, Jet):
        if _isnum(x):
            return np.tanh(x)
        return mp.tanh(x)
    s = _sgn(x.c[0]); sx = Jet([s * c for c in x.c])
    e = jexp(-2 * sx)
    r = (1 - e) / (1 + e)
    return Jet([s * c for c in r.c])


def jsech(x):
    if not isinstance(x, Jet):
        if _isnum(x):
            return 1 / np.cosh(x)
        return mp.sech(x)
    s = _sgn(x.c[0]); sx = Jet([s * c for c in x.c])
    e = jexp(-sx)
    return 2 * e / (1 + e * e)


JET_MODULE = {'exp': jexp, 'log': jlog, 'sqrt': jsqrt, 'cosh': jcosh, 'sinh': jsinh, 'tanh': jtanh, 'sech': jsech}


def _mp_wrap(jf, name):
    # exact integers such as sqrt(2) must be evaluated by mpmath on the high-precision path
    return lambda x: jf(x) if isinstance(x, Jet) else getattr(mp, name)(x)


JET_MODULE_MP = {k_: _mp_wrap(v, k_) for k_, v in JET_MODULE.items()}


MODS_NP = [JET_MODULE, 'numpy']


MODS_MP = [JET_MODULE_MP, 'mpmath']


def asjet(x, like):
    return x if isinstance(x, Jet) else Jet.const(like.c[0] * 0 + x, like.n)


phi, F, X, lna = sp.symbols('phi F X lna', real=True)


r0, s0 = sp.symbols('r0 s0', real=True)


Hs, Xs, Fd, PD = sp.symbols('Hs Xs Fd PD', real=True)


MU0, H0S, V0S, CS = sp.symbols('mu0 h0 V0 c', positive=True)


def family(name, n=4):
    """closed-form covariant action of a family; returns P(phi_c, Phi, X), mu(phi_c), Mu = int mu dphi."""
    if name == 'fp1':
        L4, kap, lam = sp.symbols('L4 kap lam', positive=True)
        P = -L4 * (sp.sqrt(1 + X / L4) - 1) + sp.Rational(3, 5) * MU0 * H0S * sp.sech(phi) ** 5 + \
            V0S * sp.sech(CS * F) + kap / 2 * sp.sech(phi) ** 6 * (F - lam * phi) ** 2
        pars = (MU0, H0S, V0S, CS, L4, kap, lam)
        U = sp.sech(phi) ** 3 * (F - lam * phi); g = sp.Integer(0)
    elif name == 'fp2':
        c2, kap, lam, sg = sp.symbols('c2 kap lam sg', real=True)
        U = sp.sech(phi) ** n * (F - lam * phi)
        g = sg * sp.sqrt(2 * c2 * kap)
        P = -X / 2 + c2 * X ** 2 + g * X * U + sp.Rational(3, 5) * MU0 * H0S * sp.sech(phi) ** 5 + \
            V0S * sp.sech(CS * F) + kap / 2 * U ** 2
        pars = (MU0, H0S, V0S, CS, c2, kap, lam, sg)
    elif name == 'test':
        c2, kap, lam, gg, dd = sp.symbols('c2 kap lam g d', real=True)
        U = sp.sech(phi) ** n * (F - lam * phi)
        g = gg
        P = -X / 2 + c2 * X ** 2 + gg * X * U + dd * X ** 2 * sp.sech(phi) ** 2 + \
            sp.Rational(3, 5) * MU0 * H0S * sp.sech(phi) ** 5 + V0S * sp.sech(CS * F) + kap / 2 * U ** 2
        pars = (MU0, H0S, V0S, CS, c2, kap, lam, gg, dd)
    else:
        raise ValueError(name)
    mu = MU0 * sp.sech(phi) ** 4
    Mu = MU0 * (sp.tanh(phi) - sp.tanh(phi) ** 3 / 3)
    return dict(name=name, n=n, P=P, mu=mu, Mu=Mu, pars=pars, U=U, g=g)


def fluid_exprs():
    rho_f = r0 * sp.exp(-4 * lna) + s0 * sp.exp(-6 * lna)
    rpp_f = sp.Rational(4, 3) * r0 * sp.exp(-4 * lna) + 2 * s0 * sp.exp(-6 * lna)
    return rho_f, rpp_f


def reduced_exprs(fam):
    """closed-form solution of the two constraints C1: 3 mu H + P_phi = 0, C2: 3H^2 = 2 X P_X - P + rho_f."""
    P, mu = fam['P'], fam['mu']
    rho_f, rpp_f = fluid_exprs()
    if fam['name'] == 'fp1':
        Pphi = sp.diff(P, phi)
        Hexpr = -Pphi / (3 * mu)              # P_phi has no X dependence in FP-1
        L4 = fam['pars'][4]
        Vt = P.subs(X, 0)
        rho_kin = 3 * Hexpr ** 2 + Vt - rho_f
        rr = rho_kin / L4
        Xexpr = -L4 * rr * (2 + rr) / (1 + rr) ** 2   # cancellation-free DBI inversion
        disc = sp.Integer(1)
    else:
        U, g = fam['U'], fam['g']
        Pphi0 = sp.diff(P.subs(X, 0), phi)
        A = -Pphi0 / (3 * mu); B = -g * sp.diff(U, phi) / (3 * mu)
        c2 = fam['pars'][4]
        Vt = P.subs(X, 0)
        qa = 3 * c2 - 3 * B ** 2; qb = g * U - sp.Rational(1, 2) - 6 * A * B; qc = rho_f - Vt - 3 * A ** 2
        disc = qb ** 2 - 4 * qa * qc
        Xexpr = 2 * qc / (-qb + sp.sqrt(disc))        # branch continuously connected to X -> 0
        Hexpr = A + B * Xexpr
    return dict(H=Hexpr, X=Xexpr, rho_f=rho_f, rpp_f=rpp_f, disc=disc)


def phidot_exprs(fam):
    """phi_c-dot from d/dt of C1 (constraint consistency); Num/Dc with symbols Hs, Xs, Fd (= Phi-dot)."""
    P, mu = fam['P'], fam['mu']
    d = lambda *v: sp.diff(P, *v)
    PX, PXX, PF, PXF, PXp, Pp, Ppp, PpF = d(X), d(X, X), d(F), d(X, F), d(X, phi), d(phi), d(phi, phi), d(phi, F)
    _, rpp_f = fluid_exprs()
    cK = PX + 2 * X * PXX
    AF = -(PF + 2 * Fd * (PXF * Fd + 3 * Hs * PX)) / (2 * cK)
    BF = -Fd * PXp / cK
    Dc = 3 * sp.diff(mu, phi) * Hs + sp.Rational(3, 2) * mu ** 2 + Ppp - 2 * Fd * PXp * BF
    Num = 3 * mu * (X * PX + rpp_f / 2) - PpF * Fd + 2 * Fd * PXp * AF
    Hdot = -X * PX + mu * PD / 2 - rpp_f / 2
    sub = {X: Xs}
    return Num.subs(sub), Dc.subs(sub), Hdot.subs(sub), cK.subs(sub)


EPS = sp.Symbol('eps')


FZ, FZD, FAL, FPI, FPID, FD2Z, FD2P = sp.symbols('z zd al pi pid d2z d2p')


FGZZ, FGZP, FQP, FGPQ, FGQQ, FZPP, FGG = sp.symbols('gzz gzp Qp gpq gqq zpp gzzgpp')


AS, HSY = sp.symbols('a H', real=True)


NM = 5


MS = sp.symbols('M0:%d' % NM)


PS = {(i, j): sp.Symbol('p%d%d' % (i, j)) for i in range(5) for j in range(5) if i + j <= 4}


K2S = sp.Symbol('k2')


FIELD_SYMS = [FZ, FZD, FAL, FPI, FPID, FD2Z, FD2P, FGZZ, FGZP, FQP, FGPQ, FGQQ, FZPP, FGG]


def adm_expand():
    """Taylor expansion to 4th order in (zeta, alpha, psi, pi, y = 1 - N^-2) with generic atoms; returns L_n."""
    e = EPS
    ser = lambda ex: sp.series(ex, e, 0, 5).removeO()
    S = {FZ: e * FZ, FZD: e * FZD, FAL: e * FAL, FPI: e * FPI, FPID: e * FPID, FD2Z: e * FD2Z, FD2P: e * FD2P,
         FGZZ: e ** 2 * FGZZ, FGZP: e ** 2 * FGZP, FQP: e ** 2 * FQP, FGPQ: e ** 2 * FGPQ, FGQQ: e ** 2 * FGQQ,
         FZPP: e ** 3 * FZPP, FGG: e ** 4 * FGG}
    z, zd, al, pi, pid = [S[s] for s in (FZ, FZD, FAL, FPI, FPID)]
    E3 = ser(sp.exp(3 * z)); E1 = ser(sp.exp(z)); Em2 = ser(sp.exp(-2 * z))
    invN = ser(1 / (1 + al))
    q = Em2 / AS ** 2
    Lg = -AS * E1 * (1 + al) * (2 * S[FD2Z] + S[FGZZ]) + AS ** 3 * E3 * invN / 2 * (
        -6 * (HSY + zd) ** 2 + 4 * (HSY + zd) * q * (S[FD2P] + S[FGZP]) + q ** 2 * (S[FQP] - 4 * S[FZPP] + 2 * S[FGG]))
    Mser = sum(MS[i] * pi ** i / sp.factorial(i) for i in range(NM))
    mser = sum(MS[i + 1] * pi ** i / sp.factorial(i) for i in range(NM - 1))
    u = pid - q * S[FGPQ]
    w = (1 + al) ** 2 * q * S[FGQQ]
    sq = ser((1 + u) * sp.sqrt(1 - w / (1 + u) ** 2) - (1 + pid))
    Lc = 3 * AS ** 3 * E3 * (HSY + zd) * Mser - AS ** 3 * E3 * mser * sq
    y = ser(1 - 1 / (1 + al) ** 2)
    Pser = sum(PS[(i, j)] * pi ** i * y ** j / (sp.factorial(i) * sp.factorial(j)) for (i, j) in PS)
    Lp = (1 + al) * AS ** 3 * E3 * Pser
    L = sp.expand(Lg + Lc + Lp)
    return [sp.expand(L.coeff(e, n)) for n in range(5)]


def quad_kernels(L2):
    ps = sp.Symbol('psi')
    L2k = sp.expand(L2.subs({FD2Z: -K2S * FZ, FD2P: -K2S * ps, FGZZ: K2S * FZ * FZ, FGZP: K2S * FZ * ps,
                             FGPQ: K2S * ps * FPI, FGQQ: K2S * FPI * FPI, FQP: 0}))
    v = [FAL, ps, FPI]; s = [FZ, FZD]
    K = sp.Matrix(3, 3, lambda i, j: sp.diff(L2k, v[i], v[j]))
    J = sp.Matrix(3, 2, lambda i, j: sp.diff(L2k, v[i], s[j]))
    Q = sp.Matrix(2, 2, lambda i, j: sp.diff(L2k, s[i], s[j]))
    return K, J, Q, L2k


_SYM = {}


def symbolic():
    if _SYM:
        return _SYM
    t0 = time.time()
    cp = os.path.join(CACHE, 'adm_symbolic.pkl')
    if os.path.exists(cp):
        Ln, KJQ = pickle.load(open(cp, 'rb'))
    else:
        Ln = adm_expand()
        K, J, Q, _ = quad_kernels(Ln[2])
        KJQ = (K, J, Q)
        pickle.dump((Ln, KJQ), open(cp, 'wb'))
    allsyms = sorted(set().union(*[e.free_symbols for e in Ln] + [m.free_symbols for m in KJQ]), key=str)
    fnames = {str(s) for s in FIELD_SYMS}
    coefsyms = [s for s in allsyms if str(s) not in fnames and str(s) != 'k2']
    _SYM.update(Ln=Ln, KJQ=KJQ, COEFSYMS=coefsyms, t=time.time() - t0)
    for tag, mods in (('np', MODS_NP), ('mp', MODS_MP)):
        _SYM['fK_' + tag] = sp.lambdify(coefsyms + [K2S], KJQ[0].tolist(), modules=mods)
        _SYM['fJ_' + tag] = sp.lambdify(coefsyms + [K2S], KJQ[1].tolist(), modules=mods)
        _SYM['fQ_' + tag] = sp.lambdify(coefsyms + [K2S], KJQ[2].tolist(), modules=mods)
    return _SYM


FP1 = dict(mu0=1.5, h0=1 / 6, V0=1.0, c=5.0, L4=1.0, kap=200.0, lam=1 / 3)


FP2 = dict(mu0=1.5, h0=0.3184913418441052, V0=0.22264431744924584, c=5.0, c2=16.10116356503025,
           kap=9.31002391091917, lam=0.8381022894074874, sg=1.0)


FP1_STR = dict(mu0='1.5', h0='1/6', V0='1', c='5', L4='1', kap='200', lam='1/3')


PHI_I, PHI_F = -20.0, 12.0


def mpval(v):
    if isinstance(v, str) and '/' in v:
        a, b = v.split('/')
        return mp.mpf(a) / mp.mpf(b)
    return mp.mpf(repr(v)) if not isinstance(v, str) else mp.mpf(v)


class Model:
    def __init__(self, name, pv, n=4, label=None):
        self.name, self.n = name, n
        self.pv = dict(pv)
        self.label = label or name
        fam = family(name, n)
        self.fam = fam
        self.pars = fam['pars']
        self.pvals = [float(self.pv[str(p)]) for p in self.pars]
        self.r0 = 0.0; self.s0 = 0.0
        if name in ('fp1', 'fp2'):
            ex = reduced_exprs(fam)
            Num, Dc, Hd, cK = phidot_exprs(fam)
            a5 = (phi, F, lna, r0, s0) + tuple(self.pars)
            a8 = (phi, F, lna, r0, s0, Hs, Xs, Fd) + tuple(self.pars)
            a9 = a8 + (PD,)
            self.ex = ex
            self.f = {}
            for tag, mods in (('np', 'numpy'), ('jet', MODS_NP), ('mp', MODS_MP)):
                self.f[tag] = dict(H=sp.lambdify(a5, ex['H'], modules=mods), X=sp.lambdify(a5, ex['X'], modules=mods),
                                   disc=sp.lambdify(a5, ex['disc'], modules=mods),
                                   Num=sp.lambdify(a8, Num, modules=mods), Dc=sp.lambdify(a8, Dc, modules=mods),
                                   Hd=sp.lambdify(a9, Hd, modules=mods), cK=sp.lambdify(a8, cK, modules=mods))
        P = fam['P']
        a3 = (phi, F, X) + tuple(self.pars)
        self.dP = {'np': {}, 'mp': {}}
        for i in range(5):
            for j in range(5 - i):
                ex_ = sp.diff(P, *([phi] * i + [X] * j)) if i + j > 0 else P
                self.dP['np'][(i, j)] = sp.lambdify(a3, ex_, modules=MODS_NP)
                self.dP['mp'][(i, j)] = sp.lambdify(a3, ex_, modules=MODS_MP)
        self.dPF = {'np': {}, 'mp': {}}
        for key, ex_ in (('F', sp.diff(P, F)), ('FF', sp.diff(P, F, F)), ('pF', sp.diff(P, phi, F)), ('XF', sp.diff(P, X, F)),
                         ('X', sp.diff(P, X)), ('XX', sp.diff(P, X, X)), ('pp', sp.diff(P, phi, phi)), ('p', sp.diff(P, phi))):
            self.dPF['np'][key] = sp.lambdify(a3, ex_, modules=MODS_NP)
            self.dPF['mp'][key] = sp.lambdify(a3, ex_, modules=MODS_MP)
        self.fMu = {'np': sp.lambdify((phi,) + tuple(self.pars), fam['Mu'], modules=MODS_NP),
                    'mp': sp.lambdify((phi,) + tuple(self.pars), fam['Mu'], modules=MODS_MP)}
        self.fmu = {'np': sp.lambdify((phi,) + tuple(self.pars), fam['mu'], modules=MODS_NP),
                    'mp': sp.lambdify((phi,) + tuple(self.pars), fam['mu'], modules=MODS_MP)}
        self.fdmu = {'np': sp.lambdify((phi,) + tuple(self.pars), sp.diff(fam['mu'], phi), modules=MODS_NP),
                     'mp': sp.lambdify((phi,) + tuple(self.pars), sp.diff(fam['mu'], phi), modules=MODS_MP)}
        self.fU = sp.lambdify((phi, F) + tuple(self.pars), fam['U'], modules=MODS_NP)
        self.fUd = sp.lambdify((phi, F) + tuple(self.pars), [sp.diff(fam['U'], phi), sp.diff(fam['U'], F)], modules=MODS_NP)
        self._mpv = None

    def mp_pvals(self):
        src = FP1_STR if (self.name == 'fp1' and self.pv == FP1) else self.pv
        return [mpval(src[str(p)]) if isinstance(src[str(p)], str) else mp.mpf(repr(float(src[str(p)])))
                for p in self.pars]

    # ---- state on the constraint surface
    def state(self, ph, Fv, la, tag='np', pv=None, r0v=None, s0v=None):
        f = self.f[tag]; pv = self.pvals if pv is None else pv
        r0v = self.r0 if r0v is None else r0v; s0v = self.s0 if s0v is None else s0v
        H = f['H'](ph, Fv, la, r0v, s0v, *pv); Xv = f['X'](ph, Fv, la, r0v, s0v, *pv)
        if tag == 'np':
            Fdv = np.sqrt(-Xv)
        else:
            Fdv = jsqrt(-Xv) if isinstance(Xv, Jet) else mp.sqrt(-Xv)
        Nm = f['Num'](ph, Fv, la, r0v, s0v, H, Xv, Fdv, *pv)
        D = f['Dc'](ph, Fv, la, r0v, s0v, H, Xv, Fdv, *pv)
        pd = Nm / D
        return H, Xv, Fdv, pd, Nm, D

    def Hdot(self, ph, Fv, la, tag='np'):
        H, Xv, Fdv, pd, Nm, D = self.state(ph, Fv, la, tag)
        return self.f[tag]['Hd'](ph, Fv, la, self.r0, self.s0, H, Xv, Fdv, *self.pvals, pd)

    def rhs_phi(self, ph, y):
        Fv, t, la = y
        H, Xv, Fdv, pd, _, _ = self.state(ph, Fv, la)
        return [Fdv / pd, 1.0 / pd, H / pd]

    def run(self, x0, F0, x1=PHI_F, method='DOP853', rtol=1e-13, atol=1e-15, r0v=0.0, s0v=0.0, max_step=np.inf):
        self.r0, self.s0 = r0v, s0v
        ev_fold = lambda x, y: self.state(x, y[0], y[2])[5]
        ev_fold.terminal = True
        ev_cusp = lambda x, y: self.state(x, y[0], y[2])[4]
        ev_cusp.terminal = True
        ev_disc = lambda x, y: self.f['np']['disc'](x, y[0], y[2], self.r0, self.s0, *self.pvals)
        ev_disc.terminal = True
        with np.errstate(all='ignore'):
            sol = solve_ivp(self.rhs_phi, (x0, x1), [F0, 0.0, 0.0], method=method, rtol=rtol, atol=atol,
                            dense_output=True, events=[ev_fold, ev_cusp, ev_disc], max_step=max_step)
        return sol

    # ---- Taylor-mode jets of the t-ODE (phi_c, Phi, ln a)
    def rhs_t_jet(self, y, tag):
        ph, Fv, la = y
        pv = self.pvals if tag == 'np' else self._mpv
        H, Xv, Fdv, pd, _, _ = self.state(ph, Fv, la, 'jet' if tag == 'np' else 'mp', pv=pv)
        return [pd, Fdv, H]

    def state_jet(self, y0, K, tag='np'):
        if tag == 'mp' and self._mpv is None:
            self._mpv = self.mp_pvals()
        ys = [[v] for v in y0]
        for n in range(K):
            J = [Jet(c) for c in ys]
            f = self.rhs_t_jet(J, tag)
            for i in range(3):
                fi = f[i]
                cn = fi.c[n] if isinstance(fi, Jet) else (fi if n == 0 else 0 * y0[i])
                ys[i].append(cn / (n + 1))
        return [Jet(c) for c in ys]


def attractor_F(pv, x0):
    """ekpyrotic scaling attractor at phi_c = x0 (portal and cuscuton terms exponentially small)."""
    c = pv['c']; p = 2 / c ** 2
    eF0 = (c ** 2 - 6) / (pv['V0'] * c ** 4)
    F0 = np.log(eF0) / c
    return F0 - (2 / c) * np.log(p / (2 * pv['h0'])) + (2 / c) * x0


def atoms_from_jets(model, ph, Fv, la, K, tag='np', pv=None):
    """atom jets of order K (K+1 coefficients) from jets of (phi_c, Phi, ln a) of order >= K+5."""
    pv = (model.pvals if tag == 'np' else model.mp_pvals()) if pv is None else pv
    dP = model.dP[tag]
    f = [ph]
    for m in range(4):
        f.append(f[-1].deriv())
    Fdot = Fv.deriv(); Xj = -(Fdot * Fdot)
    cut = lambda j: Jet(j.c[:K + 1])
    A = {}
    A['a'] = cut(jexp(la))
    A['H'] = cut(la.deriv())
    Mj = model.fMu[tag](ph, *pv)
    for i in range(5):
        A['M%d' % i] = cut(Mj)
        Mj = Mj.deriv()
    phc, Fc, Xc = cut(ph), cut(Fv), cut(Xj)
    f1, f2, f3, f4 = [cut(f[m]) for m in range(1, 5)]
    bell = {(1, 1): f1, (2, 1): f2, (2, 2): f1 * f1, (3, 1): f3, (3, 2): 3 * f1 * f2, (3, 3): f1 * f1 * f1,
            (4, 1): f4, (4, 2): 4 * f1 * f3 + 3 * f2 * f2, (4, 3): 6 * f1 * f1 * f2, (4, 4): f1 * f1 * f1 * f1}
    mX = -Xc
    for i in range(5):
        for j in range(5 - i):
            pw = mX ** j if j > 0 else 1
            if i == 0:
                s = dP[(0, j)](phc, Fc, Xc, *pv) * pw
            else:
                s = None
                for k in range(1, i + 1):
                    term = dP[(k, j)](phc, Fc, Xc, *pv) * bell[(i, k)]
                    s = term if s is None else s + term
                s = s * pw
            A['p%d%d' % (i, j)] = asjet(s, phc)
    A['_phi'] = phc; A['_F'] = Fc; A['_X'] = Xc
    return A


def model_atoms(model, y0, K, tag='np'):
    ph, Fv, la = model.state_jet(y0, K + 5, tag)
    return atoms_from_jets(model, ph, Fv, la, K, tag)


def inv3(M):
    a, b, c = M[0]; d, e, f = M[1]; g, h, i = M[2]
    A = e * i - f * h; Bc = -(d * i - f * g); C = d * h - e * g
    D = -(b * i - c * h); E = a * i - c * g; Fc = -(a * h - b * g)
    G = b * f - c * e; Hh = -(a * f - c * d); I = a * e - b * d
    det = a * A + b * Bc + c * C
    return [[A, D, G], [Bc, E, Hh], [C, Fc, I]], det


def atomvals(A):
    return [A[str(s)] for s in symbolic()['COEFSYMS']]


def leg_data(A, k2, tag='np'):
    """constraint solutions per leg in the (zeta, zeta-dot) basis + G_S, F_S, E0, E1 (jets lose one order)."""
    S = symbolic()
    av = atomvals(A); like = A['a']
    k2j = Jet.const(like.c[0] * 0 + k2, like.n)
    Km = S['fK_' + tag](*av, k2j); Jm = S['fJ_' + tag](*av, k2j); Qm = S['fQ_' + tag](*av, k2j)
    Km = [[asjet(Km[i][j], like) for j in range(3)] for i in range(3)]
    Jm = [[asjet(Jm[i][j], like) for j in range(2)] for i in range(3)]
    Qm = [[asjet(Qm[i][j], like) for j in range(2)] for i in range(2)]
    adj, det = inv3(Km)
    zero = Jet.const(like.c[0] * 0, like.n)
    KiJ = [[sum((adj[i][j] * Jm[j][b] for j in range(3)), zero) / det for b in range(2)] for i in range(3)]
    c = {u: [-KiJ[i][0], -KiJ[i][1]] for i, u in enumerate(['al', 'ps', 'pi'])}
    Mr = [[None, None], [None, None]]
    for p in range(2):
        for q in range(2):
            s = Qm[p][q]
            for i in range(3):
                s = s - Jm[i][p] * KiJ[i][q]
            Mr[p][q] = s
    Acoef = Mr[1][1] * 0.5; Bcoef = Mr[0][1] * 0.5; Ccoef = Mr[0][0] * 0.5
    a = A['a']
    G = Acoef / (a * a * a)
    FK = (Bcoef.deriv() - Ccoef.cut()) / k2j.cut() / a.cut()
    Gs = G.cut()
    Hc = A['H'].cut(); Gd = G.deriv()
    E1 = 3 * Hc + Gd / Gs
    E0 = FK * k2j.cut() / (Gs * (a * a).cut())
    cpz, cpzd = c['pi']
    cpz_, cpzd_ = cpz.cut(), cpzd.cut()
    pidz = cpz.deriv() - cpzd_ * E0
    pidzd = cpz_ + cpzd.deriv() - cpzd_ * E1
    one = Jet.const(like.c[0] * 0 + 1, like.n - 1); zz = Jet.const(like.c[0] * 0, like.n - 1)
    vec = {'z': [one, zz], 'zd': [zz, one], 'al': [c['al'][0].cut(), c['al'][1].cut()],
           'ps': [c['ps'][0].cut(), c['ps'][1].cut()], 'pi': [cpz_, cpzd_], 'pid': [pidz, pidzd]}
    return dict(vec=vec, G=Gs, F=FK, E0=E0, E1=E1, det=det, Mred=Mr, K=Km, Kinv=(adj, det), A=Acoef, B=Bcoef, C=Ccoef)


class Background:
    def __init__(self, model, x0=PHI_I, F0=None, r0v=0.0, s0v=0.0, method='DOP853', rtol=1e-13, atol=1e-15,
                 nfine=200001, x1=PHI_F):
        self.model = model
        self.x0 = x0
        self.F0 = attractor_F(model.pv, x0) if F0 is None else F0
        self.r0, self.s0 = r0v, s0v
        t0 = time.time()
        self.sol = model.run(x0, self.F0, x1, method, rtol, atol, r0v, s0v)
        self.wall = time.time() - t0
        sol = self.sol
        self.event = None
        if sol.status == 1:
            for nm, ev in zip(('fold', 'cusp', 'disc'), sol.t_events):
                if len(ev):
                    self.event = nm
        self.ok_run = sol.status == 0
        self.ok = False
        if sol.status < 0 or len(sol.t) < 3:
            self.reason = 'integration failure: ' + str(sol.message)
            return
        self._activate()
        xs = np.linspace(x0, sol.t[-1], nfine)
        Y = sol.sol(xs)
        with np.errstate(all='ignore'):
            H, Xv, Fdv, pd, Nm, D = model.state(xs, Y[0], Y[2])
        self.xs, self.Y, self.H, self.pd, self.D, self.Nm = xs, Y, H, pd, D, Nm
        good = np.isfinite(H)
        ic = np.where((H[:-1] < 0) & (H[1:] >= 0) & good[:-1] & good[1:])[0]
        self.n_bounce = len(ic)
        if len(ic) == 0:
            self.reason = 'no bounce' + ('' if self.event is None else ' (%s before H = 0)' % self.event)
            return
        i = ic[0]
        fH = lambda x: model.state(x, *self.sol.sol(x)[[0, 2]])[0]
        self.xB = brentq(fH, xs[i], xs[i + 1], xtol=1e-15, rtol=1e-15)
        yB = sol.sol(self.xB)
        self.tB, self.lnaB, self.FB = yB[1], yB[2], yB[0]
        self.tt = Y[1] - self.tB
        self.trange = (self.tt[0], self.tt[-1])
        with np.errstate(all='ignore'):
            Hd = model.f['np']['Hd'](xs, Y[0], Y[2], self.r0, self.s0, H, Xv, Fdv, *model.pvals, pd)
        self.Hd = Hd
        win = np.abs(self.tt) <= 5
        jj = np.where(win[:-1] & (np.sign(Hd[:-1]) != np.sign(Hd[1:])))[0]
        fHd = lambda x: model.Hdot(x, *self.sol.sol(x)[[0, 2]])
        self.xHd0 = [brentq(fHd, xs[j], xs[j + 1], xtol=1e-15, rtol=1e-15) for j in jj]
        self.tHd0 = [self.sol.sol(x)[1] - self.tB for x in self.xHd0]
        w20 = np.abs(self.tt) <= 20
        self.min_pd = np.nanmin(pd[w20]); self.min_D = np.nanmin(D[w20])
        mu = model.fmu['np'](xs, *model.pvals)
        self.min_Dhat = np.nanmin((D / (1.5 * mu ** 2))[w20])
        self.max_pd = np.nanmax(pd[w20])
        self.covers = self.trange[0] <= -20 and self.trange[1] >= 20
        self.ok = self.covers and self.n_bounce == 1 and self.min_pd > 0 and self.min_D > 0
        self.reason = 'ok' if self.ok else ('window |t - t_B| <= 20 not reached' + ('' if self.event is None else ' (%s)' % self.event)
                                            if not self.covers else ('fold' if self.min_D <= 0 else ('cusp' if self.min_pd <= 0 else 'multiple bounces')))

    def _activate(self):
        self.model.r0, self.model.s0 = self.r0, self.s0

    def phis_at(self, tgrid):
        self._activate()
        phis = np.interp(tgrid, self.tt, self.xs)
        for _ in range(4):
            Yp = self.sol.sol(phis)
            pdv = self.model.state(phis, Yp[0], Yp[2])[3]
            phis = phis - (Yp[1] - self.tB - tgrid) * pdv
        Yp = self.sol.sol(phis)
        return phis, Yp

    def y0_at(self, tgrid):
        phis, Yp = self.phis_at(np.atleast_1d(np.asarray(tgrid, float)))
        return [phis, Yp[0], Yp[2] - self.lnaB]

    def atoms(self, tgrid, K):
        self._activate()
        return model_atoms(self.model, self.y0_at(tgrid), K)

    def atoms_mp(self, t, K, dps=50):
        """high-precision atoms at one instant: the double-precision state is taken as exact input."""
        self._activate()
        y0 = self.y0_at([t])
        with mp.workdps(dps):
            y = [mp.mpf(repr(float(v[0]))) for v in y0]
            self.model._mpv = None
            A = model_atoms(self.model, y, K, 'mp')
        return A

    def H_of_t(self, tgrid):
        phis, Yp = self.phis_at(np.atleast_1d(np.asarray(tgrid, float)))
        return self.model.state(phis, Yp[0], Yp[2])[0]


def _bcast(A, shape_t):
    out = {}
    for k_, j in A.items():
        out[k_] = Jet([np.asarray(c, float).reshape(-1, 1) if np.ndim(c) else np.full((shape_t, 1), float(c)) for c in j.c])
    return out


def s2_scan(bg, nt, nk, tmax=20.0, kmin=1e-4, kmax=1e2, chunk=None, top=0):
    """G_S, F_S, c_s^2 on the (t, k) specification grid, chunked; returns extrema and optional top-c_s^2 points."""
    tgrid = np.linspace(-tmax, tmax, nt); kgrid = np.geomspace(kmin, kmax, nk)
    chunk = chunk or max(50, int(4e5 // nk))
    out = dict(GS_min=np.inf, FS_min=np.inf, cs2_min=np.inf, cs2_max=-np.inf, omc_min=np.inf, n_super=0, n_ghost=0,
               n_grad=0, detK_min_abs=np.inf, nt=nt, nk=nk)
    tops = []
    for i0 in range(0, nt, chunk):
        tg = tgrid[i0:i0 + chunk]
        A = _bcast(bg.atoms(tg, 2), len(tg))
        LD = leg_data(A, kgrid[None, :] ** 2)
        G = LD['G'].c[0]; Fv = LD['F'].c[0]
        G = np.broadcast_to(G, (len(tg), nk)); Fv = np.broadcast_to(Fv, (len(tg), nk))
        cs2 = Fv / G
        omc = (G - Fv) / G
        out['GS_min'] = min(out['GS_min'], float(np.nanmin(G))); out['FS_min'] = min(out['FS_min'], float(np.nanmin(Fv)))
        out['cs2_min'] = min(out['cs2_min'], float(np.nanmin(cs2))); out['cs2_max'] = max(out['cs2_max'], float(np.nanmax(cs2)))
        out['omc_min'] = min(out['omc_min'], float(np.nanmin(omc)))
        out['n_super'] += int(np.sum(cs2 >= 1)); out['n_ghost'] += int(np.sum(~(G > 0))); out['n_grad'] += int(np.sum(~(Fv > 0)))
        out['detK_min_abs'] = min(out['detK_min_abs'], float(np.nanmin(np.abs(LD['det'].c[0] / kgrid[None, :] ** 4))))
        if top:
            flat = np.argsort(cs2, axis=None)[-top:]
            for f_ in flat:
                it_, ik_ = np.unravel_index(f_, cs2.shape)
                tops.append((float(cs2[it_, ik_]), float(tg[it_]), float(kgrid[ik_])))
            tops = sorted(tops)[-top:]
    out['healthy'] = bool(out['GS_min'] > 0 and out['FS_min'] > 0 and out['cs2_min'] > 0 and out['cs2_max'] < 1 and
                          out['n_super'] == 0 and out['n_ghost'] == 0 and out['n_grad'] == 0)
    if top:
        out['tops'] = tops
    return out


def cs2_mp_check(bg, tops, dps=50):
    """recompute 1 - c_s^2 at the top points with dps-digit arithmetic (cancellation-free difference)."""
    byt = {}
    for cs2, t, k in tops:
        byt.setdefault(t, []).append((k, cs2))
    worst = mp.inf; maxdiff = 0.0
    with mp.workdps(dps):
        for t, lst in byt.items():
            A = bg.atoms_mp(t, 2, dps)
            for k, cs2f in lst:
                LD = leg_data(A, mp.mpf(repr(k)) ** 2, 'mp')
                G = LD['G'].c[0]; Fv = LD['F'].c[0]
                omc = (G - Fv) / G
                worst = min(worst, omc)
                maxdiff = max(maxdiff, abs(float(omc) - (1 - cs2f)))
    return float(worst), maxdiff, len(tops), len(byt)


def basin_initial(model, xi, dF, Om_r, Om_s):
    F0 = attractor_F(model.pv, xi) + dF
    r0v = s0v = 0.0
    for _ in range(60):
        H = model.f['np']['H'](xi, F0, 0.0, r0v, s0v, *model.pvals)
        r0v, s0v = Om_r * 3 * H * H, Om_s * 3 * H * H
    return F0, r0v, s0v


def evaluate_point(model, x0=PHI_I, F0=None, r0v=0.0, s0v=0.0, grids=((801, 41),), mp_top=0, lam=False):
    """forward run + all quadratic-order criteria; returns a compact record."""
    rec = dict()
    try:
        bg = Background(model, x0=x0, F0=F0, r0v=r0v, s0v=s0v, nfine=40001)
    except Exception as e:
        return dict(ok=False, reason='integration exception: %s' % e)
    rec['event'] = bg.event
    if not bg.ok:
        rec.update(ok=False, reason=bg.reason)
        return rec
    rec.update(tB=bg.tB, xB=bg.xB, min_pd=bg.min_pd, max_pd=bg.max_pd, min_Dhat=bg.min_Dhat, tHd0=bg.tHd0)
    ok = True; reasons = []
    for (nt, nk) in grids:
        o = s2_scan(bg, nt, nk, top=max(mp_top, 1))
        rec['s2_%dx%d' % (nt, nk)] = {k_: v for k_, v in o.items() if k_ != 'tops'}
        if mp_top:
            w, md, n_, nt_ = cs2_mp_check(bg, o['tops'][-mp_top:])
            rec['s2_%dx%d' % (nt, nk)]['omc_50d'] = w
            if w <= 0:
                ok = False; reasons.append('superluminal (50 digits)')
        if not o['healthy']:
            ok = False
            if o['n_ghost'] or o['n_grad']:
                reasons.append('ghost/gradient')
            if o['n_super'] or o['cs2_max'] >= 1:
                reasons.append('superluminal')
            if o['cs2_min'] <= 0:
                reasons.append('negative cs2')
    if lam and ok:
        rec['lam3_1e15'] = quick_lambda3(bg)
    rec['ok'] = ok
    rec['reason'] = 'pass' if ok else '+'.join(sorted(set(reasons)))
    rec['bg'] = bg
    return rec


def fp_classify(rec):
    if rec.get('ok'):
        return 'pass'
    r = rec.get('reason', '')
    ev = rec.get('event')
    if ev == 'fold':
        return 'fold (D_c -> 0)'
    if ev == 'cusp':
        return 'cusp (phidot_c -> 0)'
    if ev == 'disc':
        return 'no real X (speed limit)'
    return r


def _strip(rec):
    return {k_: v for k_, v in rec.items() if k_ != 'bg'}


_MODELS = {}


def _model_cache(spec):
    key = json.dumps(spec, sort_keys=True)
    if key not in _MODELS:
        _MODELS[key] = Model(spec['name'], spec['pv'], spec.get('n', 4))
    return _MODELS[key]


def cphi2_at(model, bg, t=0.0):
    y0 = bg.y0_at([t])
    ph, Fv, la = y0[0][0], y0[1][0], y0[2][0]
    H, Xv, Fdv, pd, _, _ = model.state(ph, Fv, la + bg.lnaB)
    PX = model.dPF['np']['X'](ph, Fv, Xv, *model.pvals); PXX = model.dPF['np']['XX'](ph, Fv, Xv, *model.pvals)
    return float(PX / (PX + 2 * Xv * PXX)), float(Xv)


def plugin_bounce(model, xi, dF, Om_r, Om_s, method='DOP853'):
    F0, r0v, s0v = basin_initial(model, xi, dF, Om_r, Om_s)
    bg = Background(model, x0=xi, F0=F0, r0v=r0v, s0v=s0v, method=method, nfine=40001)
    out = dict(ok=bg.ok, reason=bg.reason)
    if not bg.ok:
        return out, bg
    tg = np.linspace(-20, 20, 801)
    phis, Yp = bg.phis_at(tg)
    bg._activate()
    H, Xv, Fdv, pd, Nm, D = model.state(phis, Yp[0], Yp[2])
    d = model.dPF['np']; pv = model.pvals
    rho_f = r0v * np.exp(-4 * Yp[2]) + s0v * np.exp(-6 * Yp[2])
    C2 = 3 * H ** 2 - (2 * Xv * d['X'](phis, Yp[0], Xv, *pv) - model.dP['np'][(0, 0)](phis, Yp[0], Xv, *pv)) - rho_f
    scale = np.abs(3 * H ** 2) + np.abs(2 * Xv * d['X'](phis, Yp[0], Xv, *pv)) + np.abs(model.dP['np'][(0, 0)](phis, Yp[0], Xv, *pv)) + rho_f
    out.update(friedmann=float(np.max(np.abs(C2) / scale)), pd_min=float(np.min(pd)), pd_max=float(np.max(pd)),
               dlna=float(Yp[2][-1] - Yp[2][0]), Om_s_B=float(s0v * math.exp(-6 * bg.lnaB) / max(1e-300, 3 * 1.0)),
               lnOm_s_supp=float(math.log(max(1e-300, s0v * math.exp(-6 * bg.lnaB))) - math.log(max(1e-300, s0v))) if s0v > 0 else None,
               min_Dhat=float(bg.min_Dhat), xB=float(bg.xB))
    return out, bg


# ==============================================================================================
# 10. ultralocal (BKL) comparison: every pixel evolved as a homogeneous cosmology from its own data
#     (spatial gradients dropped; x re-solved from the homogeneous Hamiltonian constraint).
# ==============================================================================================
def ultralocal(u0, prm, times, dt=0.005):
    u = np.array(u0, dtype=float)
    z = np.zeros(u.shape[1])
    kin = prm.get('kin', 'canon')
    # homogeneous constraint: rho_hom/3 = 1 - Sigma^2
    Sig2 = u[SP] ** 2 + u[SM] ** 2 + u[SX] ** 2
    y2 = prm['V0'] * np.exp(-prm['c'] * u[FF]) / 3
    u[XX] = x_from_H(1 - Sig2, z, y2, prm.get('L4', 1.0), kin)

    def f(u, tau):
        J = dict(zip(FIELDS, u))
        for nm in FIELDS:
            J[nm + '1'] = z
        J['la2'] = J['P2'] = J['Q2'] = J['F2'] = z
        m = matter(J, tau, prm, NPB)
        a0 = lapse_coeffs(J, tau, prm, NPB, m)[2]
        J['Nn'] = 3.0 / a0; J['Nn1'] = z
        out = rhs_point(J, tau, prm, NPB, m)
        return np.array([out[nm] for nm in FIELDS])
    out = {}
    tau = 0.0
    for tt in sorted(times):
        n = max(1, int(math.ceil((tt - tau) / dt)))
        h = (tt - tau) / n
        for _ in range(n):
            k1 = f(u, tau); k2 = f(u + h / 2 * k1, tau + h / 2); k3 = f(u + h / 2 * k2, tau + h / 2); k4 = f(u + h * k3, tau + h)
            u = u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            tau += h
        out[tt] = (u[SP] ** 2 + u[SM] ** 2 + u[SX] ** 2, np.exp(u[AL] + u[LA]))
    return out


# ==============================================================================================
# 11. 3+1D ultralocal Bianchi IX with the ekpyrotic scalar (Hubble-normalised, time d/dtau_H = |H|^-1 d/dt):
#     1 = x^2 - y^2 + Sigma^2 + K V_M(b),  V_M = (1/3)[e^{-8b+} - 4 e^{-2b+} cosh(2 sqrt3 b-) + 2 e^{4b+}(cosh(4 sqrt3 b-) - 1)],
#     Q = 3(x^2 + Sigma^2) + K V_M = d ln|H|/dtau_H,  x' = 3x + sqrt(3/2) c y^2 - xQ,  y2' = y2 (c sqrt6 x - 2Q),
#     Sigma' = (3 - Q) Sigma - (K/2) grad V_M,  b' = Sigma,  K' = K (2 - 2Q).
# ==============================================================================================
def VM(bp, bm):
    return (np.exp(-8 * bp) - 4 * np.exp(-2 * bp) * np.cosh(2 * S3 * bm) + 2 * np.exp(4 * bp) * (np.cosh(4 * S3 * bm) - 1)) / 3


def dVM(bp, bm):
    dp = (-8 * np.exp(-8 * bp) + 8 * np.exp(-2 * bp) * np.cosh(2 * S3 * bm) + 8 * np.exp(4 * bp) * (np.cosh(4 * S3 * bm) - 1)) / 3
    dm = 8 * S3 / 3 * (-np.exp(-2 * bp) * np.sinh(2 * S3 * bm) + np.exp(4 * bp) * np.sinh(4 * S3 * bm))
    return dp, dm


def bix_rhs(t, s, c):
    x, y2, Sp, Sm, bp, bm, K, lnH = s
    V = VM(bp, bm)
    Q = 3 * (x * x + Sp * Sp + Sm * Sm) + K * V
    dp, dm = dVM(bp, bm)
    return [3 * x + math.sqrt(1.5) * c * y2 - x * Q, y2 * (c * S6 * x - 2 * Q), (3 - Q) * Sp - K / 2 * dp, (3 - Q) * Sm - K / 2 * dm,
            Sp, Sm, K * (2 - 2 * Q), Q]


def bix_run(Om0, ang, bp0, bm0, c=5.0, Omc0=0.05, dlnH=16.0):
    V0_ = VM(bp0, bm0)
    K0 = Omc0 / abs(V0_)
    Sig = math.sqrt(Om0)
    Omc = K0 * V0_
    y2 = (c * c / 6 - 1) * (1 - Om0 - Omc)
    x2 = 1 - Om0 - Omc + y2
    if y2 <= 0 or x2 <= 0:
        return dict(ok=False, reason='infeasible')
    s0 = [math.sqrt(x2), y2, Sig * math.cos(ang), Sig * math.sin(ang), bp0, bm0, K0, 0.0]
    ev = lambda t, s, c: s[7] - dlnH
    ev.terminal = True
    sol = solve_ivp(bix_rhs, (0, 1e4), s0, args=(c,), method='DOP853', rtol=1e-11, atol=1e-14, events=ev, dense_output=True)
    sf = sol.y[:, -1]
    tt = np.linspace(0, sol.t[-1], 6001)
    Y = sol.sol(tt)
    Ow = Y[6] * VM(Y[4], Y[5])
    pk = np.where((Ow[1:-1] > Ow[:-2]) & (Ow[1:-1] >= Ow[2:]) & (Ow[1:-1] > 1e-3))[0]
    cons = np.abs(Y[0] ** 2 - Y[1] + Y[2] ** 2 + Y[3] ** 2 + Ow - 1)
    return dict(ok=bool(sol.status == 1), Sig2_end=float(sf[2] ** 2 + sf[3] ** 2), n_wall=int(len(pk)), cons_max=float(cons.max()),
                Om0=Om0, smoothed=bool(sf[2] ** 2 + sf[3] ** 2 < OM_SMOOTH), trapped=bool(sf[2] ** 2 + sf[3] ** 2 >= OM_KASNER))


# ==============================================================================================
# 12. pixel -> bounce map helpers (Part 4)
# ==============================================================================================
def fp_model(name):
    return Model(name, FP1 if name == 'fp1' else FP2)


def fp_exit_state(model, bg, s0v, r0v, t_exit=20.0):
    """shear and radiation fractions and ln a at t_B + t_exit."""
    phis, Yp = bg.phis_at(np.array([t_exit]))
    H = model.state(phis, Yp[0], Yp[2])[0]
    H = float(np.atleast_1d(H)[0]); la = float(Yp[2][0])
    Om_s = s0v * math.exp(-6 * la) / (3 * H * H)
    Om_r = r0v * math.exp(-4 * la) / (3 * H * H)
    return Om_s, Om_r, la, float(phis[0])


def fp_pixel(args):
    """evaluate one pixel (Om_s, Om_r, dF) on FP-1/FP-2; returns class, beta, Delta ln a between uniform-phi_c slices."""
    name, Om_s, Om_r, dF, phi_end, grids, tag = args
    m = _model_cache(dict(name=name, pv=FP1 if name == 'fp1' else FP2))
    out = dict(model=name, Om_s=Om_s, Om_r=Om_r, dF=dF, tag=tag)
    try:
        F0, r0v, s0v = basin_initial(m, PHI_I, dF, Om_r, Om_s)
        if not (np.isfinite(F0) and np.isfinite(r0v) and np.isfinite(s0v)):
            raise ValueError('no constraint-consistent start')
        rec = evaluate_point(m, x0=PHI_I, F0=F0, r0v=r0v, s0v=s0v, grids=grids)
    except Exception as e:
        out.update(ok=False, cls='no bounce data (%s)' % type(e).__name__)
        return out
    out['cls'] = fp_classify(rec)
    out['ok'] = bool(rec.get('ok'))
    bg = rec.get('bg')
    if bg is not None and getattr(bg, 'xB', None) is not None and rec.get('ok'):
        Oms_x, Omr_x, la_x, ph_x = fp_exit_state(m, bg, s0v, r0v)
        out.update(Om_s_exit=Oms_x, beta=math.sqrt(max(Oms_x, 0.0)), phi_exit=ph_x, min_Dhat=float(bg.min_Dhat),
                   min_pd=float(bg.min_pd), xB=float(bg.xB))
        if phi_end is not None:
            bg._activate()
            out['dlna'] = float(bg.sol.sol(phi_end)[2])
        s2 = rec.get('s2_%dx%d' % grids[0])
        if s2:
            out.update(cs2_max=s2['cs2_max'], cs2_min=s2['cs2_min'], GS_min=s2['GS_min'], FS_min=s2['FS_min'])
        out['cphi2_tB'] = cphi2_at(m, bg, 0.0)[0]
    return out


def pmap_fork(fn, items, nproc=4):
    import multiprocessing as mpc
    if nproc <= 1:
        return [fn(it) for it in items]
    with mpc.get_context('fork').Pool(nproc) as pool:
        return pool.map(fn, items, chunksize=1)


# ==============================================================================================
# 13. production settings and helpers shared by the Part runners
# ==============================================================================================
G0 = 0.02                 # initial max gradient-energy fraction Omega_grav,0 of every ekpyrotic family run
TAU_END = 20.0            # fiducial contraction window Delta ln|H| (= bounce entry of the FP modules)
TAU_CLS = (12.0, 16.0, 20.0)
TAU_WIN = (2.0, 4.0, 6.0, 8.0, 12.0, 16.0, 20.0)
NPROC = [4]
QUICK = [False]
REG_KEYS = ['p3.oh8.sup_max', 'p3.oh8.partial_lo', 'p3.oh8.partial_hi', 'p3.oh8.trapped_min', 'p3.oh8.c6_sup',
            'p3.oh8.c6_trapped', 'p3.oh8.ultralocal_dex', 'p3.oh8.grad_fail_eps', 'p3.oh8.grad_fail_factor',
            'm6.beta_bound', 'm6.sigH0_per_beta', 'nb.oh8.ekp.H7.slope_c', 'nb.oh8.ekp.H7.slope_s',
            'nb.oh8.mix.H7.Om_s', 'm12.plugin.stress_max.1e15']


def run_safe(cfg):
    try:
        return run_case(cfg)
    except Exception as e:          # report, never hide
        return dict(name=cfg['name'], cfg=cfg, status='exception: %s: %s' % (type(e).__name__, e))


def qN(N):
    return max(64, N // 4) if QUICK[0] else N


def qT(T):
    return min(T, 8.0) if QUICK[0] else T


def summ(r, series=False):
    """compact JSON summary of one PDE run."""
    cfg = r['cfg']
    s = dict(name=r['name'], status=r['status'])
    for k_ in ('fam', 'c', 'kin', 'Om0', 'Om_star', 'v', 'fQ', 'seed', 'dPhi', 'frac', 'g0', 'N', 'L4', 'q_dbi', 'tau_end', 'dtmax',
               'cfl'):
        if k_ in cfg:
            s[k_] = cfg[k_]
    if 'wall_s' not in r:
        s['cls'] = 'INFEASIBLE' if r['status'].startswith('infeasible') else 'ERROR'
        return s
    i, f = r['init'], r['final']
    ser = r['series']
    tt = np.array(ser['tau'])
    max_at = {}
    for T in TAU_WIN:
        k_ = np.where(np.abs(tt - T) < 1e-9)[0]
        if len(k_):
            max_at['%g' % T] = ser['max_Sig2'][k_[0]]
    s.update(cls=r['cls'], cls_at=r.get('cls_at', {}),
             sp_strong=bool(r['cls'] == 'SP' and (f['max_Sig2'] >= OM_KASNER or f['W2_absmax'] >= i['W2_absmax'])),
             sp_kasner=bool(r['cls'] == 'SP' and f['max_Sig2'] >= OM_KASNER),
             sp_curv=bool(r['cls'] == 'SP' and f['W2_absmax'] >= i['W2_absmax']),
             max0=i['max_Sig2'], avg0=i['avg_Sig2'], max_end=f['max_Sig2'], apex_end=f['apex_Sig2'], avg_end=f['avg_Sig2'],
             med_end=f['med_Sig2'], f_s=f['f_s'], f_K=f['f_K'], th_max_end=f['th_max'], max_at=max_at,
             supp_max=r['supp_max'], supp100=r['supp100'], slope_max=r['slope_max_Sig2'], slope_apex=r['slope_apex_Sig2'],
             slope_avg=r['slope_avg_Sig2'], slope_med=r['slope_med_Sig2'],
             CH_inf_0=i['CH_inf'], CM_inf_0=i['CM_inf'], CH_2_0=i['CH_2'], CM_2_0=i['CM_2'],
             CH_inf_max=r['CH_inf_max'], CM_inf_max=r['CM_inf_max'], CH_2_max=r['CH_2_max'], CM_2_max=r['CM_2_max'],
             CH_inf_end=f['CH_inf'], CM_inf_end=f['CM_inf'], lapse_res_end=f['lapse_res'],
             W2_apex_end=f['W2_apex'], W2_absmax_end=f['W2_absmax'], W2_absmax_0=i['W2_absmax'],
             P_spike_h_max=float(np.max(ser['P_spike_h'])), P_spike_h_end=f['P_spike_h'], P_spike_fwhm_end=f['P_spike_fwhm'],
             P_max_end=f['P_max'], x_apex_end=f['x_apex'], y2_apex_end=f['y2_apex'], x_min_end=f['x_min'],
             v_apex0=i['v_apex'], v_max0=r['v_max0'], n_seeds=r['n_seeds'], n_seeds_v_gt1=r['n_seeds_v_gt1'],
             Omg_max0=i['max_Omg'], E0=r['E0'], A=r['A'], shear_floor=r['shear_floor'], wall_s=r['wall_s'], nrhs=r['nrhs'],
             XL4_max_end=f['XL4_max'], cphi_min_end=f['cphi_min'], y2_0=i['y2_apex'], x_apex0=i['x_apex'])
    s['offattr'] = r.get('offattr')
    if 'ul' in r:
        s['ul'] = r['ul']
    if series:
        s['series'] = ser
    return s


def cfg_u1(c, fQ, Om0, seed=1, N=512, tau_end=TAU_END, **kw):
    fam = 'POL' if fQ == 0 else 'U1'
    d = dict(name='%s_c%g_f%g_O%.5f_s%d_N%d%s' % (fam, c, fQ, Om0, seed, N, kw.pop('tag', '')), fam=fam, c=float(c),
             fQ=float(fQ), Om0=float(Om0), seed=int(seed), N=qN(N), tau_end=qT(tau_end), g0=G0, keep=list(TAU_CLS), ul=True)
    d['keep'] = [t for t in d['keep'] if t <= d['tau_end']] or [d['tau_end']]
    d.update(kw)
    return d


def cfg_u2(c, v, Om_star, g0=None, N=512, tau_end=TAU_END, **kw):
    g0 = G0 if g0 is None else g0
    d = dict(name='U2_c%g_v%g_O%.5f_g%g_N%d%s' % (c, v, Om_star, g0, N, kw.pop('tag', '')), fam='U2', c=float(c), v=float(v),
             Om_star=float(Om_star), g0=float(g0), N=qN(N), tau_end=qT(tau_end), keep=list(TAU_CLS), ul=True)
    d['keep'] = [t for t in d['keep'] if t <= d['tau_end']] or [d['tau_end']]
    d.update(kw)
    return d


def cfg_u3(c, Om0, dPhi, seed=3, N=512, tau_end=TAU_END, **kw):
    d = dict(name='U3_c%g_O%.5f_d%g_s%d_N%d%s' % (c, Om0, dPhi, seed, N, kw.pop('tag', '')), fam='U3', c=float(c),
             Om0=float(Om0), dPhi=float(dPhi), fQ=1.0, seed=int(seed), g0=G0, N=qN(N), tau_end=qT(tau_end),
             keep=list(TAU_CLS), ul=True)
    d['keep'] = [t for t in d['keep'] if t <= d['tau_end']] or [d['tau_end']]
    d.update(kw)
    return d


def dbi_L4(c, q, tau_end):
    """L4 such that |X|/L4 = q at tau_end on the canonical ekpyrotic attractor (x^2 = c^2/6):
       |X|/L4 = 6x^2/(ell + 6x^2), ell = L4 e^{-2 tau}."""
    return c * c * (1 - q) / q * math.exp(2 * tau_end)


def with_dbi(cfg, q):
    d = dict(cfg)
    d.update(kin='dbi', q_dbi=float(q), L4=dbi_L4(d['c'], q, d['tau_end']), name=cfg['name'] + '_dbi%g' % q)
    return d


PRED = {
    'GS': lambda s: s.get('cls') == 'GS',
    'fs95': lambda s: s.get('cls') in ('GS', 'SP'),
    'notKT': lambda s: s.get('cls') in ('GS', 'SP', 'PARTIAL'),
}


def bisect_task(args):
    """bisection of the amplitude where PRED[pred] switches from True (low) to False (high)."""
    base, key, lo, hi, pred, niter = args
    ev = []
    for _ in range(niter):
        mid = 0.5 * (lo + hi)
        cfg = dict(base)
        cfg[key] = mid
        cfg['name'] = base['name'] + '_bis_%s_%.6f' % (pred, mid)
        cfg['ul'] = False
        s = summ(run_safe(cfg))
        ok = PRED[pred](s)
        ev.append(dict(val=mid, ok=bool(ok), cls=s.get('cls'), max_end=s.get('max_end'), f_s=s.get('f_s'), f_K=s.get('f_K')))
        if s.get('cls') in ('INFEASIBLE', 'ERROR', 'CRASH'):
            break
        if ok:
            lo = mid
        else:
            hi = mid
    return dict(lo=lo, hi=hi, thr=0.5 * (lo + hi), evals=ev)


def grid_bracket(rows, key, pred):
    """rows sorted by key: returns (lo, hi, status)."""
    rows = [r for r in rows if r.get('cls') not in ('INFEASIBLE', 'ERROR')]
    rows = sorted(rows, key=lambda r: r[key])
    if not rows:
        return None, None, 'no feasible runs'
    if not PRED[pred](rows[0]):
        return None, rows[0][key], 'below grid (first feasible point already fails)'
    for a_, b_ in zip(rows[:-1], rows[1:]):
        if PRED[pred](a_) and not PRED[pred](b_):
            return a_[key], b_[key], 'bracketed'
    return rows[-1][key], None, 'above grid (all feasible points pass)'


def interp_cross(xs, ys, y0, log=False):
    """first crossing of y0 by the piecewise-linear curve (x, y) (log10 in y if log)."""
    xs = np.asarray(xs, float); ys = np.asarray(ys, float)
    f = (np.log10(np.maximum(ys, 1e-300)) - math.log10(y0)) if log else (ys - y0)
    for i in range(len(xs) - 1):
        if f[i] <= 0 < f[i + 1] or f[i] >= 0 > f[i + 1]:
            if f[i] == f[i + 1]:
                return float(xs[i])
            return float(xs[i] + (xs[i + 1] - xs[i]) * (-f[i]) / (f[i + 1] - f[i]))
    return None


def conv_order(q):
    """q: values at N, 2N, 4N (, 8N): observed orders log2(|q_N - q_2N| / |q_2N - q_4N|)."""
    out = []
    for i in range(len(q) - 2):
        d1, d2 = abs(q[i] - q[i + 1]), abs(q[i + 1] - q[i + 2])
        out.append(float(math.log2(d1 / d2)) if d1 > 0 and d2 > 0 else None)
    return out


# ==============================================================================================
# 14. Part 1: SymPy residual-0 proofs, 40-digit check, benchmarks 1A / 1B / 1C
# ==============================================================================================
def bench_1A(args):
    c, dtmax = args
    prm = dict(c=c, V0=3.0, kin='canon', L4=1.0)
    sol = Solver(64, prm, sigma_ko=0.05, cfl=0.4, dtmax=dtmax)
    u0, info = build_id(sol, 0.3, 0.2, -0.55, 0.25, 0.3)
    d0 = diag_full(sol, u0, 0.0)
    t0 = time.time()
    T = qT(12.0)
    u, tau, snaps, st = sol.evolve(u0, 0.0, T, 1.0, lambda s, uu, t: diag_full(s, uu, t))
    wall = time.time() - t0
    r = solve_ivp(homog_rhs, (0, T), u0[:, 0], method='DOP853', rtol=1e-13, atol=1e-15, args=(prm,), dense_output=True)
    ref = r.y[:, -1]
    pde = u.mean(axis=1)
    rel = float(np.max(np.abs(pde - ref)) / np.max(np.abs(ref)))
    # Sigma^2 time series (PDE vs ODE) and late-time slope
    tt = np.array([s_['tau'] for s_ in snaps])
    S_pde = np.array([s_['max_Sig2'] for s_ in snaps])
    Y = r.sol(tt)
    S_ode = Y[SP] ** 2 + Y[SM] ** 2 + Y[SX] ** 2
    sel = tt >= tt[-1] - 4
    return dict(c=c, dtmax=dtmax, status=st, rel=rel, rel_field={nm: float(abs(pde[k_] - ref[k_]) / max(abs(ref[k_]), 1e-3))
                                                             for k_, nm in enumerate(FIELDS)},
                inhom=float(np.max(np.abs(u - u[:, :1]))), Sig2_0=d0['max_Sig2'], Sig2_end_pde=float(S_pde[-1]),
                Sig2_end_ode=float(S_ode[-1]), Sig2_series_maxrel=float(np.max(np.abs(S_pde / S_ode - 1))),
                slope_ode=float(np.polyfit(tt[sel], np.log(S_ode[sel]), 1)[0]), slope_attr=12 / c ** 2 - 2,
                CH0=d0['CH_inf'], CM0=d0['CM_inf'], CH_end=snaps[-1]['CH_inf'], CM_end=snaps[-1]['CM_inf'], wall_s=wall,
                nrhs=sol.nrhs, tau_end=T, x_end=float(pde[XX]), x_attr=c / S6)


def vac_analysis(r):
    """1C: spike location / velocity, bounce law away from the spike, Q_theta zero, P and e^P Q_theta spikes."""
    name = r['name']
    d = np.load(os.path.join(CACHE, 'final_%s.npz' % name))
    u, th, u0 = d['u'], d['th'], d['u0']
    N = len(th)
    sol = Solver(N, dict(c=4.0, V0=0.0, kin='canon', L4=1.0))
    v = -S3 * u[SM] / (1 + u[SP]); v0 = -S3 * u0[SM] / (1 + u0[SP])
    win = np.abs(th - np.pi / 2) < 0.6
    i_s = int(np.where(win)[0][np.argmax(v[win])])
    far = np.ones(N, bool)
    for ts in (th[i_s], 2 * np.pi - th[i_s]):
        far &= np.abs(np.angle(np.exp(1j * (th - ts)))) > 0.7
    b = far & (v0 > 1.05) & (v0 < 1.95)
    res_b = np.abs(v[b] - (2 - v0[b])) if b.any() else np.array([np.nan])
    Q1 = sol.d1(u[QQ])
    zc = np.where(np.sign(Q1) != np.sign(np.roll(Q1, -1)))[0]
    zth = [th[i] + sol.h * Q1[i] / (Q1[i] - Q1[(i + 1) % N]) for i in zc]
    dz = min(abs(float(np.angle(np.exp(1j * (z - th[i_s]))))) for z in zth) if zth else None
    ePQ1 = np.abs(np.exp(u[PP]) * Q1)
    near = np.abs(np.angle(np.exp(1j * (th - th[i_s])))) < 0.5
    hP, fwhm, ip = spike_shape(sol, u[PP], i_s)
    s = r['series']
    tt = np.array(s['tau'])
    cons_at = {}
    for T in (5.0, 10.0, 15.0):
        k_ = np.where(np.abs(tt - T) < 1e-9)[0]
        if len(k_):
            k_ = k_[0]
            cons_at['%g' % T] = dict(CH_2=s['CH_2'][k_], CM_2=s['CM_2'][k_], CH_inf=s['CH_inf'][k_], CM_inf=s['CM_inf'][k_])
    return dict(N=N, status=r['status'], wall_s=r['wall_s'], nrhs=r['nrhs'], th_spike=float(th[i_s]),
                v_spike=float(v[i_s]), v0_spike=float(v0[i_s]), v_far_max=float(v[far].max()), v_far_med=float(np.median(v[far])),
                v0_min=float(v0.min()), v0_max=float(v0.max()), n_bounce=int(b.sum()), bounce_res_max=float(np.max(res_b)),
                bounce_res_med=float(np.median(res_b)), P_spike_h=hP, P_spike_fwhm=fwhm, P_max=float(u[PP].max()),
                dist_Qzero=dz, ePQ1_near_max=float(ePQ1[near].max()), ePQ1_far_med=float(np.median(ePQ1[~near])),
                CH_inf_max=r['CH_inf_max'], CM_inf_max=r['CM_inf_max'], CH_2_max=r['CH_2_max'], CM_2_max=r['CM_2_max'],
                CH_inf_0=r['init']['CH_inf'], CM_inf_0=r['init']['CM_inf'], cons_at=cons_at,
                Omg_max_series=s['max_Omg'], P_h_series=s['P_spike_h'], fwhm_series=s['P_spike_fwhm'], tau_series=s['tau'],
                W2_absmax_end=r['final']['W2_absmax'], lapse_res_end=r['final']['lapse_res'])


def run_part1(a):
    prov = load_inputs()
    put('p1.provenance', prov)
    for k_ in REG_KEYS:
        put('ref.' + k_, reg(k_))
    put('p1.settings', dict(G0=G0, TAU_END=TAU_END, OM_SMOOTH=OM_SMOOTH, OM_KASNER=OM_KASNER, sigma_ko=0.05, cfl=0.4,
                            dtmax=0.01, quick=QUICK[0]))
    if QUICK[0]:
        log('Part 1.1/1.2 skipped in --quick mode (smoke test only)')
    else:
        part1_proofs()
    part1_benchmarks()


def part1_proofs():
    # ---- (1) SymPy residual-0 proofs
    log('Part 1.1: SymPy residual-0 proofs (unpolarized T^2 metric, canonical + DBI)')
    t0 = time.time()
    out, allzero = part1_symbolic()
    put('p1.sympy', {blk: {nm: dict(zero=bool(v[0]), nterms=int(v[1]), dNt_in_unreduced=bool(v[2])) for nm, v in res.items()}
                     for blk, res in out.items()})
    put('p1.sympy.allzero', bool(allzero))
    put('p1.sympy.n_identities', int(sum(len(r_) for r_ in out.values())))
    put('p1.sympy.wall_s', time.time() - t0)
    log('  SymPy: %d identities, all residuals 0: %s (%.0f s)' % (R['p1.sympy.n_identities'], allzero, time.time() - t0))
    save()
    # ---- (2) 40-digit pointwise check
    log('Part 1.2: 40-digit mpmath pointwise check (60 working digits, 4 generic points x {off-, on-shell} x {canon, DBI})')
    t0 = time.time()
    mpo, worst = part1_mp40()
    put('p1.mp40', mpo)
    put('p1.mp40.worst', worst)
    put('p1.mp40.pass', bool(worst < 1e-38))
    put('p1.mp40.n_points', len(mpo))
    put('p1.mp40.wall_s', time.time() - t0)
    log('  mp40: worst residual %.2e over %d point evaluations (pass < 1e-38: %s)' % (worst, len(mpo), worst < 1e-38))
    save()


def part1_benchmarks():
    # ---- (3) Benchmark 1A
    log('Part 1.3: Benchmark 1A (homogeneous limit, N = 64 PDE vs DOP853 rtol 1e-13)')
    res = pmap_fork(bench_1A, [(4.0, 1e-3), (5.0, 1e-3), (4.0, 5e-4), (5.0, 5e-4)], NPROC[0])
    for b_ in res:
        key = 'p1.1A.c%g.dt%g' % (b_['c'], b_['dtmax'])
        put(key, b_)
        log('  1A c=%g dtmax=%g: rel diff %.2e, inhom %.1e, Sigma^2 %.3f -> %.3e (ODE %.3e), slope %.4f (attractor %.4f), '
            'C_H %.1e -> %.1e (%.1f s)' % (b_['c'], b_['dtmax'], b_['rel'], b_['inhom'], b_['Sig2_0'], b_['Sig2_end_pde'],
                                         b_['Sig2_end_ode'], b_['slope_ode'], b_['slope_attr'], b_['CH0'], b_['CH_end'], b_['wall_s']))
    put('p1.1A.rel_max', max(R['p1.1A.c4.dt0.001']['rel'], R['p1.1A.c5.dt0.001']['rel']))
    put('p1.1A.pass', bool(R['p1.1A.rel_max'] < 1e-10))
    save()
    # ---- (4) Benchmark 1B: polarized (Q = 0), c = 4 amplitude scan
    log('Part 1.4: Benchmark 1B (polarized Q = 0, c = 4): dense amplitude scan, windows Delta tau = 2..20')
    om = np.round(np.linspace(0.05, 0.98, 8 if QUICK[0] else 32), 5)
    res = [summ(r_) for r_ in pmap_fork(run_safe, [cfg_u1(4.0, 0.0, o_, 1) for o_ in om], NPROC[0])]
    put('p1.1B.runs', res)
    ok = [s_ for s_ in res if s_['cls'] not in ('INFEASIBLE', 'ERROR')]
    xs = [s_['Om0'] for s_ in ok]
    thr = {}
    for T in TAU_WIN:
        ys = [s_['max_at'].get('%g' % T, np.nan) / s_['max0'] for s_ in ok]
        thr['supp100.T%g' % T] = interp_cross(xs, ys, 1e-2, log=True)
    thr['GS'] = interp_cross(xs, [s_['max_end'] for s_ in ok], OM_SMOOTH, log=True)
    thr['fs95'] = interp_cross(xs, [-s_['f_s'] for s_ in ok], -0.95)
    thr['KT'] = interp_cross(xs, [s_['f_K'] for s_ in ok], 0.5)
    # secondary reading of 'trapped': the worst pixel stays Kasner-like (max Omega_sigma(end) >= 0.3)
    thr['KT_worst'] = interp_cross(xs, [s_['max_end'] for s_ in ok], OM_KASNER, log=True)
    put('p1.1B.thr', thr)
    # class boundaries at each classification window (first amplitude whose class changes; midpoint of the bracket)
    cw = {}
    for T in TAU_CLS:
        cl = [(s_['Om0'], s_['cls_at'].get('%g' % T)) for s_ in ok if s_['cls_at'].get('%g' % T)]
        cl.sort()
        row = {}
        for nm, test in (('GS', lambda c_: c_ == 'GS'), ('fs95', lambda c_: c_ in ('GS', 'SP')),
                         ('notKT', lambda c_: c_ != 'KT')):
            b_ = None
            for (o1, c1), (o2, c2) in zip(cl[:-1], cl[1:]):
                if test(c1) and not test(c2):
                    b_ = 0.5 * (o1 + o2)
                    break
            row[nm] = b_
        row['counts'] = {c_: sum(1 for _, k_ in cl if k_ == c_) for c_ in ('GS', 'SP', 'PARTIAL', 'KT')}
        cw['T%g' % T] = row
    put('p1.1B.cls_windows', cw)
    # window at which the >= 100x suppression boundary equals the Phase 3 value 0.263
    Ts = [T for T in TAU_WIN if thr['supp100.T%g' % T] is not None]
    ws = [thr['supp100.T%g' % T] for T in Ts]
    put('p1.1B.window_match_sup', interp_cross(Ts, ws, reg('p3.oh8.sup_max')) if len(Ts) > 1 else None)
    put('p1.1B.counts', {c_: sum(1 for s_ in res if s_['cls'] == c_) for c_ in ('GS', 'SP', 'PARTIAL', 'KT', 'INFEASIBLE', 'CRASH')})
    kt = thr['KT']
    put('p1.1B.trapped_consistent', bool(kt is not None and abs(kt - reg('p3.oh8.trapped_min')) <= 0.03))
    put('p1.1B.cons_max', dict(CH_inf_0=max(s_['CH_inf_0'] for s_ in ok), CM_inf_0=max(s_['CM_inf_0'] for s_ in ok),
                               CH_inf=max(s_['CH_inf_max'] for s_ in ok), CM_inf=max(s_['CM_inf_max'] for s_ in ok)))
    log('  1B thresholds: %s; Phase 3: suppressed <= %.3f, trapped >= %.2f; window matching 0.263: %s' % (
        {k_: (None if v_ is None else round(v_, 4)) for k_, v_ in thr.items()}, reg('p3.oh8.sup_max'),
        reg('p3.oh8.trapped_min'), R['p1.1B.window_match_sup']))
    save()
    # ---- (5) Benchmark 1C: vacuum unpolarized spike
    log('Part 1.5: Benchmark 1C (vacuum, Q_theta(theta*) = 0, v0 = 1.5): N = 256..2048 + dtau/2 + Omega_grav,0 trend')
    Ns = (64, 128, 256) if QUICK[0] else (256, 512, 1024, 2048)
    T1C = qT(15.0)
    cf = [dict(name='VAC_N%d' % N, fam='VAC', N=N, v0=1.5, Sig2_0=0.99, p1=0.03, tau_end=T1C, dsnap=0.5, save=True) for N in Ns]
    Nh = Ns[-2]
    cf.append(dict(name='VAC_N%d_dt2' % Nh, fam='VAC', N=Nh, v0=1.5, Sig2_0=0.99, p1=0.03, tau_end=T1C, dsnap=0.5, save=True,
                   dtmax=0.005, cfl=0.2))
    for S0 in (0.95, 0.97, 0.98):
        cf.append(dict(name='VAC_trend_S%g' % S0, fam='VAC', N=Nh, v0=1.5, Sig2_0=S0, p1=0.03, tau_end=T1C, dsnap=0.5, save=True))
    res = pmap_fork(run_safe, cf, NPROC[0])
    va = {}
    for r_ in res:
        if 'wall_s' not in r_:
            va[r_['name']] = dict(status=r_['status'])
            continue
        va[r_['name']] = vac_analysis(r_)
        va[r_['name']]['Sig2_0'] = r_['cfg']['Sig2_0']
        va[r_['name']]['Omg_0'] = r_['init']['max_Omg']
    put('p1.1C', va)
    conv = {}
    seq = [va['VAC_N%d' % N] for N in Ns]
    for q in ('P_spike_h', 'P_spike_fwhm', 'v_spike', 'P_max', 'bounce_res_med'):
        conv[q] = dict(values=[x_[q] for x_ in seq], order=conv_order([x_[q] for x_ in seq]))
    for T in ('5', '10', '15'):
        for q in ('CH_2', 'CM_2'):
            vals = [x_['cons_at'].get(T, {}).get(q) for x_ in seq]
            if all(v_ is not None for v_ in vals):
                conv['%s@%s' % (q, T)] = dict(values=vals, order=[float(math.log2(vals[i] / vals[i + 1])) for i in range(len(vals) - 1)])
    put('p1.1C.conv', conv)
    hi = va['VAC_N%d' % Ns[-1]]
    dt2 = va.get('VAC_N%d_dt2' % Nh, {})
    put('p1.1C.dt_halving', dict(dP_h=abs(dt2.get('P_spike_h', np.nan) - va['VAC_N%d' % Nh]['P_spike_h']),
                                 dfwhm=abs(dt2.get('P_spike_fwhm', np.nan) - va['VAC_N%d' % Nh]['P_spike_fwhm']),
                                 dv=abs(dt2.get('v_spike', np.nan) - va['VAC_N%d' % Nh]['v_spike'])))
    spike_ok = all(va['VAC_N%d' % N].get('v_spike', 0) > 1 and va['VAC_N%d' % N].get('v_far_max', 9) < 1 for N in Ns)
    put('p1.1C.spike_formed', bool(spike_ok and hi['P_spike_h'] > 1.0))
    put('p1.1C.pass', bool(R['p1.1C.spike_formed'] and hi['bounce_res_med'] < 0.1))
    for nm_, x_ in va.items():
        if 'th_spike' in x_:
            log('  1C %s: theta_s %.4f v_s %.4f (v0 %.4f) far max v %.4f bounce |v-(2-v0)| med %.4f max %.4f; P spike h %.3f '
                'FWHM %.3f; |theta_s - Q_theta zero| %.4f; C_H max %.2e C_M max %.2e (%.1f s)' % (
                    nm_, x_['th_spike'], x_['v_spike'], x_['v0_spike'], x_['v_far_max'], x_['bounce_res_med'], x_['bounce_res_max'],
                    x_['P_spike_h'], x_['P_spike_fwhm'], x_['dist_Qzero'] if x_['dist_Qzero'] is not None else -1,
                    x_['CH_inf_max'], x_['CM_inf_max'], x_['wall_s']))
    save()


# ==============================================================================================
# 15. Part 2: U1 / U2 / U3 phase diagram, bisected regime boundaries, ultralocal comparison
# ==============================================================================================
OM_U1 = (0.05, 0.15, 0.3, 0.5, 0.7, 0.85, 0.9, 0.95, 0.98)
OM_U2 = (0.15, 0.3, 0.45, 0.6, 0.75, 0.85, 0.9, 0.95)


def slope_table(runs):
    """Median late-time slope d ln Sigma^2 / d tau (linear fit over the last 4 units of tau) per family, c, kinetic term and
    class group (GS / nonGS): apex pixel (U2: theta*, otherwise max Sigma^2) vs generic (median pixel); attractor 12/c^2 - 2."""
    grp = {}
    for s_ in runs:
        if s_.get('cls') not in ('GS', 'SP', 'PARTIAL', 'KT') or s_.get('slope_apex') is None or s_.get('slope_med') is None:
            continue
        key = '%s_c%g%s.%s' % (s_['fam'], s_['c'], ('_dbi%g' % s_['q_dbi']) if s_.get('kin') == 'dbi' else '',
                               'GS' if s_['cls'] == 'GS' else 'nonGS')
        grp.setdefault(key, (float(s_['c']), []))[1].append((s_['slope_apex'], s_['slope_med']))
    out = {}
    for k_, (c_, v_) in sorted(grp.items()):
        ap, ge = [x_[0] for x_ in v_], [x_[1] for x_ in v_]
        out[k_] = dict(n=len(v_), apex_med=float(np.median(ap)), generic_med=float(np.median(ge)),
                       apex_range=[float(min(ap)), float(max(ap))], generic_range=[float(min(ge)), float(max(ge))],
                       attractor=12.0 / c_ ** 2 - 2.0)
    return out


def run_part2(a):
    t0 = time.time()
    seeds = (1,) if QUICK[0] else (1, 2)
    oms = (0.3, 0.9, 0.98) if QUICK[0] else OM_U1
    cf = [cfg_u1(c, fQ, o_, s_) for c in (4.0, 5.0) for fQ in (0.0, 0.5, 1.0, 2.0) for o_ in oms for s_ in seeds]
    log('Part 2.1: U1 (incl. polarized f_Q = 0): %d runs, N = %d, Delta tau = %g' % (len(cf), qN(512), qT(TAU_END)))
    U1 = [summ(r_) for r_ in pmap_fork(run_safe, cf, NPROC[0])]
    put('p2.u1.runs', U1)
    save()
    oms2 = (0.6, 0.95) if QUICK[0] else OM_U2
    cf = [cfg_u2(c, v, o_) for c in (4.0, 5.0) for v in (1.2, 1.5, 1.8) for o_ in oms2]
    cf += [cfg_u2(c, 1.5, o_, g0=0.1) for c in (4.0, 5.0) for o_ in ((0.95,) if QUICK[0] else (0.6, 0.85, 0.95))]
    log('Part 2.2: U2 (pre-formed spike, Q_theta(theta*) = 0, v(theta*) > 1): %d configurations' % len(cf))
    U2 = [summ(r_) for r_ in pmap_fork(run_safe, cf, NPROC[0])]
    put('p2.u2.runs', U2)
    save()
    # U3: the scalar momentum flux x Phi' sources S+ through the momentum constraint, so Omega_sigma,0 >= floor(dPhi).
    # The nominal amplitudes are recorded with their floors; the evolved amplitudes are fractions of the limit dPhi_max.
    oms3 = (0.6,) if QUICK[0] else (0.3, 0.6, 0.9)
    nominal = (0.3,) if QUICK[0] else (0.1, 0.3, 0.6, 1.0)
    log('Part 2.3: U3 (inhomogeneous Phi, Phi-dot + unpolarized GW): momentum-constraint shear floor at the nominal '
        'dPhi = %s and the feasibility limit dPhi_max(c, Omega_sigma,0)' % (nominal,))
    fl_items = [(c, o_, dp, qN(512)) for c in (4.0, 5.0) for o_ in oms3 for dp in nominal]
    fls = pmap_fork(u3_floor, fl_items, NPROC[0])
    put('p2.u3.floor_nominal', [dict(c=it_[0], Om0=it_[1], dPhi=it_[2], floor=f_,
                                     feasible=bool(f_ is not None and f_ <= it_[1])) for it_, f_ in zip(fl_items, fls)])
    dm = pmap_fork(u3_dphi_max, [(c, o_, qN(512)) for c in (4.0, 5.0) for o_ in oms3], NPROC[0])
    put('p2.u3.dphi_max', dm)
    for it_, f_ in zip(fl_items, fls):
        log('  c = %g, Omega_sigma,0 = %.2f, dPhi = %.2f: shear floor %s' % (it_[0], it_[1], it_[2],
                                                                           'none (no data)' if f_ is None else '%.4f' % f_))
    for d_ in dm:
        log('  c = %g, Omega_sigma,0 = %.2f: dPhi_max = %s' % (d_['c'], d_['Om0'], d_.get('dphi_max')))
    fracs = (0.5, 0.9) if QUICK[0] else (0.25, 0.5, 0.75, 0.95)
    cf = [cfg_u3(d_['c'], d_['Om0'], round(fr * d_['dphi_max'], 6), tag='_fr%g' % fr, frac=fr)
          for d_ in dm if d_.get('dphi_max') for fr in fracs]
    log('  evolving %d U3 configurations (dPhi = %s x dPhi_max)' % (len(cf), fracs))
    U3 = [summ(r_) for r_ in pmap_fork(run_safe, cf, NPROC[0])]
    put('p2.u3.runs', U3)
    save()
    cf = [with_dbi(cfg_u1(5.0, 1.0, o_, 1), q) for o_ in ((0.9,) if QUICK[0] else (0.5, 0.85, 0.9, 0.95, 0.98)) for q in (0.1, 0.5)]
    cf += [with_dbi(cfg_u2(5.0, 1.5, o_), q) for o_ in ((0.95,) if QUICK[0] else (0.6, 0.85, 0.95)) for q in (0.1, 0.5)]
    log('Part 2.4: DBI (FP-1 kinetic term, c = 5) rows of the phase diagram: %d runs' % len(cf))
    DB = [summ(r_) for r_ in pmap_fork(run_safe, cf, NPROC[0])]
    put('p2.dbi.runs', DB)
    save()
    # ---- regime boundaries: grid brackets -> bisection
    fams = []
    for c in (4.0, 5.0):
        for fQ in (0.0, 1.0, 2.0):
            rows = [s_ for s_ in U1 if s_['c'] == c and s_['fQ'] == fQ and s_['seed'] == 1]
            fams.append(('%s_c%g_f%g' % ('POL' if fQ == 0 else 'U1', c, fQ), rows, 'Om0', cfg_u1(c, fQ, 0.5, 1, tag='_thr')))
        rows = [s_ for s_ in U2 if s_['c'] == c and s_['v'] == 1.5 and s_['g0'] == G0]
        fams.append(('U2_c%g_v1.5' % c, rows, 'Om_star', cfg_u2(c, 1.5, 0.5, tag='_thr')))
    tasks, meta = [], []
    for fname, rows, key, base in fams:
        for pred in ('GS', 'fs95', 'notKT'):
            lo, hi, st = grid_bracket(rows, key, pred)
            rec = dict(family=fname, pred=pred, key=key, grid_lo=lo, grid_hi=hi, status=st)
            if st == 'bracketed':
                tasks.append((base, key, lo, hi, pred, 4 if QUICK[0] else 9))
                meta.append(rec)
            else:
                put('p2.thr.%s.%s' % (fname, pred), dict(rec, thr=None))
    log('Part 2.5: bisection of %d regime boundaries' % len(tasks))
    outs = pmap_fork(bisect_task, tasks, NPROC[0])
    for rec, o_ in zip(meta, outs):
        put('p2.thr.%s.%s' % (rec['family'], rec['pred']), dict(rec, **o_))
        log('  %-14s %-6s: threshold %.4f (bracket %.4f-%.4f, %d evaluations)' % (rec['family'], rec['pred'], o_['thr'],
                                                                              o_['lo'], o_['hi'], len(o_['evals'])))
    # ---- polarized vs unpolarized comparison, counts, spike-punctured search, constraints, ultralocal agreement
    def thr_of(fn, pred):
        x_ = R.get('p2.thr.%s.%s' % (fn, pred), {})
        if x_.get('thr') is not None:
            return x_['thr'], 'bisected'
        if x_.get('status', '').startswith('above'):
            return x_.get('grid_lo'), 'lower bound (above grid)'
        if x_.get('status', '').startswith('below'):
            return x_.get('grid_hi'), 'upper bound (below grid)'
        return None, x_.get('status', 'n/a')
    cmp_ = {}
    for c in (4.0, 5.0):
        for pred in ('GS', 'fs95', 'notKT'):
            p0, s0_ = thr_of('POL_c%g_f0' % c, pred)
            row = dict(POL=p0, POL_status=s0_)
            for fQ in (1.0, 2.0):
                p1_, s1_ = thr_of('U1_c%g_f%g' % (c, fQ), pred)
                row['U1_f%g' % fQ] = p1_; row['U1_f%g_status' % fQ] = s1_
                row['d_f%g' % fQ] = (p1_ - p0) if (p1_ is not None and p0 is not None) else None
            p2_, s2_ = thr_of('U2_c%g_v1.5' % c, pred)
            row['U2'] = p2_; row['U2_status'] = s2_
            cmp_['c%g.%s' % (c, pred)] = row
    put('p2.cmp', cmp_)
    allr = U1 + U2 + U3 + DB
    ok = [s_ for s_ in allr if s_.get('cls') not in ('INFEASIBLE', 'ERROR')]
    cnt = {}
    for grp, rows in (('U1', [s_ for s_ in U1 if s_['fQ'] > 0]), ('POL', [s_ for s_ in U1 if s_['fQ'] == 0]), ('U2', U2), ('U3', U3),
                      ('DBI', DB)):
        for c in (4.0, 5.0):
            rr = [s_ for s_ in rows if s_.get('c') == c]
            if rr:
                cnt['%s.c%g' % (grp, c)] = {k_: sum(1 for s_ in rr if s_['cls'] == k_) for k_ in
                                            ('GS', 'SP', 'PARTIAL', 'KT', 'CRASH', 'INFEASIBLE', 'ERROR')}
    put('p2.counts', cnt)
    put('p2.n_runs_total', len(allr))
    put('p2.n_runs_evolved', len(ok))
    sp_runs = [s_['name'] for s_ in ok if s_['cls'] == 'SP']
    put('p2.sp_runs', sp_runs)
    put('p2.sp_strong_runs', [s_['name'] for s_ in ok if s_.get('sp_strong')])
    put('p2.sp_strong_runs_unpol', [s_['name'] for s_ in ok if s_.get('sp_strong') and s_.get('fam') != 'POL'])
    put('p2.cons', dict(CH_inf_0=max(s_['CH_inf_0'] for s_ in ok), CM_inf_0=max(s_['CM_inf_0'] for s_ in ok),
                        CH_inf_max=max(s_['CH_inf_max'] for s_ in ok), CM_inf_max=max(s_['CM_inf_max'] for s_ in ok),
                        CH_2_max=max(s_['CH_2_max'] for s_ in ok), CM_2_max=max(s_['CM_2_max'] for s_ in ok),
                        n_crash=sum(1 for s_ in ok if s_['cls'] == 'CRASH')))
    # ultralocal agreement (fiducial window): class agreement and dex statistics
    agree, n_ul, dex_gs = 0, 0, []
    for s_ in ok:
        u_ = s_.get('ul', {}).get('%g' % qT(TAU_END))
        if u_ is None:
            continue
        n_ul += 1
        agree += int(u_['ul_cls'] == s_['cls'])
        if s_['cls'] == 'GS':
            dex_gs.append(u_['dex_med'])
    put('p2.ul', dict(n=n_ul, class_agree=agree, dex_med_GS_median=float(np.median(dex_gs)) if dex_gs else None,
                      dex_med_GS_max=float(np.max(dex_gs)) if dex_gs else None))
    disagree = [(s_['name'], s_['cls'], s_['ul']['%g' % qT(TAU_END)]['ul_cls'], s_['max_end'],
                 s_['ul']['%g' % qT(TAU_END)]['ul_max']) for s_ in ok
                if s_.get('ul', {}).get('%g' % qT(TAU_END)) and s_['ul']['%g' % qT(TAU_END)]['ul_cls'] != s_['cls']]
    put('p2.ul_disagree', disagree)
    # spike (apex pixel) vs generic (median pixel) late-time slopes, separately for every family, c and class group
    # (pooling c = 4 with c = 5 would mix two attractor rates 12/c^2 - 2)
    put('p2.slopes', slope_table(allr))
    put('p2.wall_s', time.time() - t0)
    log('Part 2 done: %d runs (%d evolved), classes %s; SP runs %d (strong %d); max |C_H|_inf %.2e, |C_M|_inf %.2e; '
        'ultralocal class agreement %d/%d (%.0f s)' % (len(allr), len(ok), cnt, len(sp_runs), len(R['p2.sp_strong_runs']),
                                                     R['p2.cons']['CH_inf_max'], R['p2.cons']['CM_inf_max'], agree, n_ul,
                                                     time.time() - t0))
    save()


# ==============================================================================================
# 16. Part 3: 4-resolution convergence + dtau/2 for two decisive cases; DBI vs canonical (c = 5)
# ==============================================================================================
def pick_cases():
    """(A) near-critical globally smoothed unpolarized spike case; (B) a spike-punctured / partial / trapped case."""
    A = None
    for fn, mk in (('U2_c5_v1.5', lambda o_: cfg_u2(5.0, 1.5, o_)), ('U1_c5_f1', lambda o_: cfg_u1(5.0, 1.0, o_, 1)),
                   ('U2_c4_v1.5', lambda o_: cfg_u2(4.0, 1.5, o_)), ('U1_c4_f1', lambda o_: cfg_u1(4.0, 1.0, o_, 1))):
        t_ = R.get('p2.thr.%s.GS' % fn, {})
        if t_.get('lo') is not None and t_.get('thr') is not None:
            A = (fn, mk(t_['lo']))
            break
    B = None
    rows = [s_ for s_ in R['p2.u2.runs'] + R['p2.u1.runs'] if s_.get('cls') in ('SP', 'PARTIAL', 'KT') and s_.get('fam') != 'POL']
    # SP first; otherwise the c = 5 run with the sharpest structure (largest free-evolution |C_M|_inf: truncation-dominated)
    rows.sort(key=lambda s_: (s_['cls'] != 'SP', not s_.get('sp_strong'), s_['c'] != 5.0, -s_.get('CM_inf_max', 0)))
    if rows:
        s_ = rows[0]
        if s_['fam'] == 'U2':
            B = (s_['name'], cfg_u2(s_['c'], s_['v'], s_['Om_star'], g0=s_['g0']))
        else:
            B = (s_['name'], cfg_u1(s_['c'], s_['fQ'], s_['Om0'], s_['seed']))
    return A, B


def run_part3(a):
    t0 = time.time()
    A, B = pick_cases()
    put('p3.case_A', None if A is None else dict(source=A[0], cfg={k_: v_ for k_, v_ in A[1].items() if k_ != 'keep'}))
    put('p3.case_B', None if B is None else dict(source=B[0], cfg={k_: v_ for k_, v_ in B[1].items() if k_ != 'keep'}))
    Ns = (64, 128, 256) if QUICK[0] else (256, 512, 1024, 2048)
    cf = []
    for tag, case in (('A', A), ('B', B)):
        if case is None:
            continue
        for N in Ns:
            d = dict(case[1]); d.update(N=N, name='conv%s_N%d' % (tag, N), ul=False, dsnap=0.5)
            cf.append(d)
        for N in Ns[-2:]:
            d = dict(case[1]); d.update(N=N, name='conv%s_N%d_dt2' % (tag, N), ul=False, dsnap=0.5, dtmax=0.005, cfl=0.2)
            cf.append(d)
    log('Part 3.1: convergence audit, %d runs (cases A = %s, B = %s)' % (len(cf), A and A[0], B and B[0]))
    res = {r_['name']: r_ for r_ in pmap_fork(run_safe, cf, NPROC[0])}
    conv = {}
    for tag in ('A', 'B'):
        rr = [res.get('conv%s_N%d' % (tag, N)) for N in Ns]
        if any(r_ is None or 'wall_s' not in r_ for r_ in rr):
            continue
        out = dict(N=list(Ns), status=[r_['status'] for r_ in rr], cls=[r_['cls'] for r_ in rr], wall_s=[r_['wall_s'] for r_ in rr])
        for T in (2.0, 4.0, 8.0, qT(TAU_END)):
            blk = {}
            for q in ('P_max', 'P_spike_h', 'P_spike_fwhm', 'max_Sig2', 'apex_Sig2', 'W2_apex', 'CH_2', 'CM_2', 'CH_inf', 'CM_inf'):
                vals = []
                for r_ in rr:
                    tt = np.array(r_['series']['tau']); k_ = np.where(np.abs(tt - T) < 1e-9)[0]
                    vals.append(r_['series'][q][k_[0]] if len(k_) else None)
                if any(v_ is None for v_ in vals):
                    continue
                if q in ('CH_2', 'CM_2', 'CH_inf', 'CM_inf'):
                    order = [float(math.log2(vals[i] / vals[i + 1])) if vals[i + 1] > 0 else None for i in range(len(vals) - 1)]
                else:
                    order = conv_order(vals)
                blk[q] = dict(values=vals, order=order)
            out['T%g' % T] = blk
        # time-step halving at the two finest resolutions
        dtb = {}
        for N in Ns[-2:]:
            r1, r2 = res.get('conv%s_N%d' % (tag, N)), res.get('conv%s_N%d_dt2' % (tag, N))
            if r1 is None or r2 is None or 'wall_s' not in r2:
                continue
            f1, f2 = r1['final'], r2['final']
            dtb['N%d' % N] = {q: dict(dt=f1[q], dt2=f2[q], rel=abs(f1[q] - f2[q]) / max(abs(f1[q]), 1e-300))
                              for q in ('P_max', 'P_spike_h', 'P_spike_fwhm', 'max_Sig2', 'W2_apex', 'CH_2', 'CM_2')}
            for q in ('CH_2_max', 'CM_2_max', 'CH_inf_max', 'CM_inf_max'):
                dtb['N%d' % N][q] = dict(dt=r1[q], dt2=r2[q], rel=abs(r1[q] - r2[q]) / max(abs(r1[q]), 1e-300))
        out['dt_halving'] = dtb
        out['P_spike_h_max'] = [float(np.max(r_['series']['P_spike_h'])) for r_ in rr]
        out['CH_inf_max'] = [r_['CH_inf_max'] for r_ in rr]
        out['CM_inf_max'] = [r_['CM_inf_max'] for r_ in rr]
        out['CH_2_max'] = [r_['CH_2_max'] for r_ in rr]
        out['CM_2_max'] = [r_['CM_2_max'] for r_ in rr]
        conv[tag] = out
        log('  case %s: classes %s, max Sigma^2(end) %s, P spike h(T=4) %s, ||C_H||_2(end) %s' % (
            tag, out['cls'], ['%.3e' % r_['final']['max_Sig2'] for r_ in rr],
            ['%.4f' % x_ for x_ in out.get('T4', {}).get('P_spike_h', {}).get('values', [])],
            ['%.2e' % r_['final']['CH_2'] for r_ in rr]))
    put('p3.conv', conv)
    save()
    # ---- DBI vs canonical, c = 5, same data
    bases = []
    t_ = R.get('p2.thr.U2_c5_v1.5.GS', {})
    if t_.get('lo') is not None and t_.get('thr') is not None:
        bases.append(('U2_c5_nearcrit', cfg_u2(5.0, 1.5, t_['lo'])))
    bases.append(('U2_c5_0.95', cfg_u2(5.0, 1.5, 0.95)))
    t_ = R.get('p2.thr.U1_c5_f1.GS', {})
    if t_.get('lo') is not None and t_.get('thr') is not None:
        bases.append(('U1_c5_nearcrit', cfg_u1(5.0, 1.0, t_['lo'], 1)))
    bases.append(('U1_c5_0.98', cfg_u1(5.0, 1.0, 0.98, 1)))
    if QUICK[0]:
        bases = bases[:2]
    cf = []
    for bn, b_ in bases:
        d = dict(b_); d.update(name='dbiCMP_%s_can' % bn, ul=False); cf.append(d)
        for q in (0.01, 0.1, 0.5):
            d = with_dbi(b_, q); d.update(name='dbiCMP_%s_q%g' % (bn, q), ul=False); cf.append(d)
    log('Part 3.2: DBI vs canonical (c = 5), %d runs, |X|/L4 at the window end = 0.01, 0.1, 0.5' % len(cf))
    res = {r_['name']: summ(r_) for r_ in pmap_fork(run_safe, cf, NPROC[0])}
    dbi = {}
    for bn, b_ in bases:
        can = res.get('dbiCMP_%s_can' % bn)
        row = dict(can=can)
        for q in (0.01, 0.1, 0.5):
            s_ = res.get('dbiCMP_%s_q%g' % (bn, q))
            row['q%g' % q] = s_
            if can and s_ and can.get('max_end') and s_.get('max_end'):
                row['ratio_max_q%g' % q] = s_['max_end'] / can['max_end']
                row['ratio_avg_q%g' % q] = s_['avg_end'] / can['avg_end'] if can.get('avg_end') else None
        dbi[bn] = row
        log('  %s: canonical %s max %.3e; DBI q=0.5 %s max %.3e (ratio %.3f), c_Phi^2 min %.3f' % (
            bn, can and can.get('cls'), can and can.get('max_end') or np.nan, row['q0.5'] and row['q0.5'].get('cls'),
            row['q0.5'] and row['q0.5'].get('max_end') or np.nan, row.get('ratio_max_q0.5', np.nan),
            (row['q0.5'] and row['q0.5'].get('cphi_min_end') or np.nan) ** 2))
    put('p3.dbi', dbi)
    rat = [row.get('ratio_max_q0.5') for row in dbi.values() if row.get('ratio_max_q0.5') is not None]
    cls_change = [bn for bn, row in dbi.items() if row['can'] and row['q0.5'] and row['can'].get('cls') != row['q0.5'].get('cls')]
    if rat:
        lo_, hi_ = min(rat), max(rat)
        verdict = 'HELPS' if hi_ < 0.5 else ('HURTS' if lo_ > 2.0 else 'NO SIGNIFICANT DIFFERENCE')
        if cls_change:
            verdict += ' (class changes in: %s)' % ', '.join(cls_change)
    else:
        verdict = 'n/a'
    put('p3.dbi.verdict', verdict)
    put('p3.dbi.ratio_range_q0.5', [min(rat), max(rat)] if rat else None)
    put('p3.wall_s', time.time() - t0)
    log('Part 3 done: DBI verdict %s (%.0f s)' % (verdict, time.time() - t0))
    save()


# ==============================================================================================
# 17. Part 4: pixel -> FP-1 / FP-2 bounce map, survivability thresholds, delta ln a, Bianchi IX (c = 5)
# ==============================================================================================
FP_GRID = ((801, 41),)
Y2_ATT5 = 25.0 / 6 - 1


def fp_ok(args):
    """pass/fail of the FP bounce at entry (Om_s, Om_r, dF) (helper for bisections)."""
    name, Om_s, Om_r, dF = args
    o_ = fp_pixel((name, Om_s, Om_r, dF, None, FP_GRID, 'crit'))
    return o_


def fp_bisect(args):
    name, key, lo, hi, fixed, niter = args
    ev = []
    for _ in range(niter):
        mid = 0.5 * (lo + hi)
        p = dict(fixed); p[key] = mid
        if key == 'Om_s' and p.get('Om_r') == 'same':
            p['Om_r'] = mid
        o_ = fp_ok((name, p['Om_s'], p['Om_r'], p['dF']))
        ev.append(dict(val=mid, ok=bool(o_.get('ok')), cls=o_.get('cls')))
        if o_.get('ok'):
            lo = mid
        else:
            hi = mid
    return dict(lo=lo, hi=hi, thr=0.5 * (lo + hi), evals=ev)


def pixel_set(Sig2, N):
    iw = int(np.argmax(Sig2))
    idx = {iw}
    for k_ in (1, 2, 4, 8, 16):
        idx.add((iw + k_) % N); idx.add((iw - k_) % N)
    half = Sig2[iw] / 2      # half-maximum edges of the worst feature
    j = iw
    for _ in range(N // 2):
        j = (j + 1) % N
        if Sig2[j] < half:
            idx.add(j); break
    j = iw
    for _ in range(N // 2):
        j = (j - 1) % N
        if Sig2[j] < half:
            idx.add(j); break
    for j in range(0, N, max(1, N // 21)):
        idx.add(j)
    return iw, sorted(idx)


def map_case(case_name, npz, models, phi_end, dlna_ref, nproc):
    d = np.load(npz)
    u, Omg, y2 = d['u'], d['Omg'], d['y2']
    N = u.shape[1]
    Sig2 = u[SP] ** 2 + u[SM] ** 2 + u[SX] ** 2
    iw, pix = pixel_set(Sig2, N)
    items, meta = [], []
    for i in pix:
        dF = math.log(max(y2[i], 1e-300) / Y2_ATT5) / 5.0
        og = max(float(Omg[i]), 0.0)
        for m_ in models:
            for gm in ('rad', 'stiff'):
                if u[XX][i] <= 0:
                    meta.append(dict(i=i, model=m_, gmode=gm, unmappable=True))
                    continue
                Om_s = float(Sig2[i]) + (og if gm == 'stiff' else 0.0)
                Om_r = og if gm == 'rad' else 0.0
                items.append((m_, Om_s, Om_r, dF, phi_end[m_], FP_GRID, '%s:%d:%s' % (case_name, i, gm)))
                meta.append(dict(i=i, model=m_, gmode=gm, unmappable=False))
    outs = iter(pmap_fork(fp_pixel, items, nproc))
    recs = []
    for mt in meta:
        i = mt['i']
        rec = dict(i=i, theta=float(2 * np.pi * i / N), Sig2=float(Sig2[i]), Omg=float(Omg[i]), y2=float(y2[i]),
                   x=float(u[XX][i]), dF=math.log(max(y2[i], 1e-300) / Y2_ATT5) / 5.0, model=mt['model'], gmode=mt['gmode'],
                   worst=bool(i == iw))
        if mt['unmappable']:
            rec.update(ok=False, cls='unmappable (x <= 0: field rolling away from the attractor)')
        else:
            o_ = next(outs)
            rec.update({k_: o_.get(k_) for k_ in ('ok', 'cls', 'beta', 'Om_s_exit', 'min_Dhat', 'min_pd', 'xB', 'dlna', 'cs2_max',
                                                  'cs2_min', 'GS_min', 'FS_min', 'cphi2_tB')})
            if rec.get('dlna') is not None:
                rec['ddlna'] = rec['dlna'] - dlna_ref[mt['model']]
        recs.append(rec)
    summ_ = {}
    for m_ in models:
        for gm in ('rad', 'stiff'):
            rr = [r_ for r_ in recs if r_['model'] == m_ and r_['gmode'] == gm]
            w_ = [r_ for r_ in rr if r_['worst']]
            bet = [r_['beta'] for r_ in rr if r_.get('beta') is not None]
            dd = [abs(r_['ddlna']) for r_ in rr if r_.get('ddlna') is not None]
            summ_['%s.%s' % (m_, gm)] = dict(n=len(rr), n_pass=sum(1 for r_ in rr if r_['ok']),
                                             fails=sorted(set(r_['cls'] for r_ in rr if not r_['ok'])),
                                             worst_ok=bool(w_ and w_[0]['ok']), worst_cls=w_[0]['cls'] if w_ else None,
                                             beta_max=max(bet) if bet else None, beta_worst=w_[0].get('beta') if w_ else None,
                                             ddlna_max=max(dd) if dd else None,
                                             ddlna_worst=abs(w_[0]['ddlna']) if w_ and w_[0].get('ddlna') is not None else None,
                                             min_Dhat_min=min((r_['min_Dhat'] for r_ in rr if r_.get('min_Dhat') is not None), default=None),
                                             min_pd_min=min((r_['min_pd'] for r_ in rr if r_.get('min_pd') is not None), default=None),
                                             cs2_max=max((r_['cs2_max'] for r_ in rr if r_.get('cs2_max') is not None), default=None))
    return dict(N=N, i_worst=iw, n_pix=len(pix), Sig2_max=float(Sig2.max()), Sig2_median=float(np.median(Sig2)),
                Omg_max=float(Omg.max()), dF_min=float(min(math.log(max(v_, 1e-300) / Y2_ATT5) / 5 for v_ in y2)),
                dF_max=float(max(math.log(max(v_, 1e-300) / Y2_ATT5) / 5 for v_ in y2)), x_min=float(u[XX].min()),
                pixels=recs, summary=summ_)


def fine_one(it):
    """worst pixel on a fine quadratic-action grid (+ 50-digit 1 - c_s^2 at the top points)."""
    cn, m_, Om_s, dF, grid = it
    mm = _model_cache(dict(name=m_, pv=FP1 if m_ == 'fp1' else FP2))
    try:
        F0, r0v, s0v = basin_initial(mm, PHI_I, dF, 0.0, Om_s)
        rec = evaluate_point(mm, x0=PHI_I, F0=F0, r0v=r0v, s0v=s0v, grids=grid, mp_top=0 if QUICK[0] else 8)
    except Exception as e:
        return dict(case=cn, model=m_, ok=False, cls='exception %s' % e)
    o_ = _strip(rec)
    o_.update(case=cn, model=m_, cls=fp_classify(rec), Om_s=Om_s, dF=dF)
    return o_


def bounce_profile_ok(cfg, phi_end):
    """PDE run to the end of contraction, then FP-1 and FP-2 at the critical pixels (4 largest Sigma^2, smallest x,
       smallest and largest y^2): ok if every pixel crosses both bounces with both Omega_grad assignments (no fold, cusp,
       superluminality, ghost, gradient instability, unmappable x <= 0).  The CMB bound is not part of this test."""
    r_ = run_safe(dict(cfg, save=True, ul=False))
    if 'wall_s' not in r_ or r_['status'] != 'ok':
        return False, dict(cls=r_.get('cls', 'INFEASIBLE' if str(r_.get('status', '')).startswith('infeasible') else 'ERROR'),
                           status=r_.get('status'), fails=['no end-of-contraction profile'])
    d = np.load(os.path.join(CACHE, 'final_%s.npz' % cfg['name']))
    u, Omg, y2 = d['u'], d['Omg'], d['y2']
    Sig2 = u[SP] ** 2 + u[SM] ** 2 + u[SX] ** 2
    idx = list(np.argsort(Sig2)[-4:]) + [int(np.argmin(u[XX])), int(np.argmin(y2)), int(np.argmax(y2))]
    fails, nev = [], 0
    for i in sorted(set(int(j) for j in idx)):
        if u[XX][i] <= 0:
            fails.append(dict(i=i, Sig2=float(Sig2[i]), cls='unmappable (x <= 0)'))
            continue
        dF = math.log(max(y2[i], 1e-300) / Y2_ATT5) / 5.0
        og = max(float(Omg[i]), 0.0)
        for m_ in ('fp1', 'fp2'):
            for gm in ('rad', 'stiff'):
                o_ = fp_pixel((m_, float(Sig2[i]) + (og if gm == 'stiff' else 0.0), og if gm == 'rad' else 0.0, dF, phi_end[m_],
                               FP_GRID, 'onset'))
                nev += 1
                if not o_.get('ok'):
                    fails.append(dict(i=i, Sig2=float(Sig2[i]), dF=dF, model=m_, gmode=gm, cls=o_.get('cls')))
    return len(fails) == 0, dict(cls=r_['cls'], max_end=float(Sig2.max()), n_eval=nev, fails=fails[:6])


def bounce_onset_task(args):
    """smallest initial amplitude at which some critical pixel of the end-of-contraction profile fails the FP-1 or FP-2
       bounce (bisection between a passing lo and the largest feasible amplitude hi)."""
    base, key, lo, hi, niter, phi_end = args
    ev = []

    def test(val):
        cfg = dict(base); cfg[key] = val; cfg['name'] = base['name'] + '_onset_%.6f' % val
        ok, info = bounce_profile_ok(cfg, phi_end)
        ev.append(dict(val=val, ok=bool(ok), **info))
        return ok, info
    ok_hi, info_hi = test(hi)
    if ok_hi:
        return dict(lo=hi, hi=None, onset=None, evals=ev, status='no bounce failure up to the largest amplitude')
    if info_hi.get('cls') in ('INFEASIBLE', 'ERROR'):
        return dict(lo=None, hi=hi, onset=None, evals=ev, status='largest amplitude infeasible')
    ok_lo, _ = test(lo)
    if not ok_lo:
        return dict(lo=None, hi=lo, onset=lo, evals=ev, status='fails already at the lowest amplitude')
    for _ in range(niter):
        mid = 0.5 * (lo + hi)
        ok, info = test(mid)
        if ok:
            lo = mid
        else:
            hi = mid
    return dict(lo=lo, hi=hi, onset=0.5 * (lo + hi), evals=ev, status='bisected')


def crit_pde_task(args):
    """largest initial amplitude whose end-of-contraction profile satisfies max Sigma^2 <= Om_crit (bisection)."""
    base, key, lo, hi, Om_crit, niter, tag = args
    ev = []

    def test(val):
        cfg = dict(base); cfg[key] = val; cfg['name'] = base['name'] + '_crit%s_%.6f' % (tag, val); cfg['ul'] = False
        s = summ(run_safe(cfg))
        ok = s.get('max_end') is not None and s['max_end'] <= Om_crit and s.get('cls') not in ('CRASH', 'INFEASIBLE', 'ERROR')
        ev.append(dict(val=val, ok=bool(ok), max_end=s.get('max_end'), cls=s.get('cls')))
        return ok
    if not test(lo):
        return dict(lo=None, hi=lo, thr=None, evals=ev, Om_crit=Om_crit, status='below range (lowest amplitude fails)')
    if test(hi):
        return dict(lo=hi, hi=None, thr=hi, evals=ev, Om_crit=Om_crit, status='above range (highest amplitude passes)')
    for _ in range(niter):
        mid = 0.5 * (lo + hi)
        cfg = dict(base); cfg[key] = mid; cfg['name'] = base['name'] + '_crit%s_%.6f' % (tag, mid); cfg['ul'] = False
        s = summ(run_safe(cfg))
        ok = s.get('max_end') is not None and s['max_end'] <= Om_crit and s.get('cls') not in ('CRASH', 'INFEASIBLE', 'ERROR')
        ev.append(dict(val=mid, ok=bool(ok), max_end=s.get('max_end'), cls=s.get('cls')))
        if s.get('cls') in ('INFEASIBLE', 'ERROR'):
            hi = mid
            continue
        if ok:
            lo = mid
        else:
            hi = mid
    return dict(lo=lo, hi=hi, thr=0.5 * (lo + hi), evals=ev, Om_crit=Om_crit, status='bisected',
                n_infeasible=sum(1 for e_ in ev if e_['cls'] == 'INFEASIBLE'))


def bix_task(args):
    Om0, ang, bp, bm, c = args
    r_ = bix_run(Om0, ang, bp, bm, c=c, Omc0=G0, dlnH=qT(TAU_END))
    r_.update(ang=ang, bp0=bp, bm0=bm, VM0=float(VM(bp, bm)))
    return r_


def sympy_bix_walls():
    """SymPy residual-0 check of the wall normalization of Section 11.  (i) For h = A2 w1^2 + B2 w2^2 + C2 w3^2 with the
       explicit SU(2) one-forms w^a (coordinates theta, phi, psi), the 3-curvature computed from Christoffel symbols is
       R3 = -(A2^2 + B2^2 + C2^2 - 2A2B2 - 2B2C2 - 2C2A2)/(2 A2 B2 C2) for all (theta, psi) (residual reduced modulo
       sin^2 + cos^2 = 1).  (ii) With A2, B2, C2 = a^2 e^{2b+ +- 2sqrt3 b-}, a^2 e^{-4b+} this equals -(3/2) a^-2 V_M(b).
       (iii) sigma_ab sigma^ab / 2 = 3 (b+dot^2 + b-dot^2), i.e. Omega_sigma = b+'^2 + b-'^2 (' = d/dN) and b' = Sigma.
       In the P2-D1 normalization (beta = sqrt6 b) the walls read V_M(beta/sqrt6)."""
    th_, ph_, ps_ = sp.symbols('theta phi psi', real=True)
    A2, B2, C2 = sp.symbols('A2 B2 C2', positive=True)
    W = sp.Matrix([[sp.sin(ps_), -sp.cos(ps_) * sp.sin(th_), 0], [sp.cos(ps_), sp.sin(ps_) * sp.sin(th_), 0],
                   [0, sp.cos(th_), 1]])
    h = W.T * sp.diag(A2, B2, C2) * W
    Wi = sp.simplify(W.inv())
    hi = Wi * sp.diag(1 / A2, 1 / B2, 1 / C2) * Wi.T
    X3 = (th_, ph_, ps_)
    dh = [[[sp.diff(h[i, j], X3[k]) for k in range(3)] for j in range(3)] for i in range(3)]
    Gm = [[[sum(hi[i, l] * (dh[l][k][j] + dh[l][j][k] - dh[j][k][l]) for l in range(3)) / 2 for k in range(3)]
           for j in range(3)] for i in range(3)]
    R3 = 0
    for j in range(3):
        for k in range(3):
            v_ = 0
            for i in range(3):
                v_ += sp.diff(Gm[i][j][k], X3[i]) - sp.diff(Gm[i][j][i], X3[k])
                for l in range(3):
                    v_ += Gm[i][i][l] * Gm[l][j][k] - Gm[i][k][l] * Gm[l][j][i]
            R3 += hi[j, k] * v_
    milnor = -(A2 ** 2 + B2 ** 2 + C2 ** 2 - 2 * A2 * B2 - 2 * B2 * C2 - 2 * C2 * A2) / (2 * A2 * B2 * C2)
    Ss, Cs, ss, cs = sp.symbols('S C s c')
    e = (R3 - milnor).subs({sp.tan(th_): ss / cs, sp.tan(ps_): Ss / Cs})
    e = e.subs({sp.sin(ps_): Ss, sp.cos(ps_): Cs, sp.sin(th_): ss, sp.cos(th_): cs})
    num = sp.expand(sp.numer(sp.together(e)))
    r1 = sp.simplify(sp.reduced(num, [Ss ** 2 + Cs ** 2 - 1, ss ** 2 + cs ** 2 - 1], Ss, Cs, ss, cs)[1])
    bp, bm, a_ = sp.symbols('bp bm a', positive=True)
    s3 = sp.sqrt(3)
    sub = {A2: a_ ** 2 * sp.exp(2 * bp + 2 * s3 * bm), B2: a_ ** 2 * sp.exp(2 * bp - 2 * s3 * bm), C2: a_ ** 2 * sp.exp(-4 * bp)}
    VMs = (sp.exp(-8 * bp) - 4 * sp.exp(-2 * bp) * sp.cosh(2 * s3 * bm) + 2 * sp.exp(4 * bp) * (sp.cosh(4 * s3 * bm) - 1)) / 3
    r2 = sp.simplify(sp.expand((milnor.subs(sub) + sp.Rational(3, 2) * VMs / a_ ** 2).rewrite(sp.exp)))
    t_ = sp.Symbol('t')
    Bp, Bm_ = sp.Function('Bp')(t_), sp.Function('Bm')(t_)
    sig = sp.diff(sp.diag(Bp + s3 * Bm_, Bp - s3 * Bm_, -2 * Bp), t_)
    r3 = sp.simplify((sig * sig).trace() / 2 - 3 * (sp.diff(Bp, t_) ** 2 + sp.diff(Bm_, t_) ** 2))
    return dict(R3_minus_SU2_formula=str(r1), SU2_formula_plus_1p5_VM=str(r2), sigma2_residual=str(r3),
                all_zero=bool(r1 == 0 and r2 == 0 and r3 == 0))


def run_part4(a):
    t0 = time.time()
    nproc = NPROC[0]
    # ---- 4.0 validation of the M13 port
    log('Part 4.0: FP-1 / FP-2 module (M13 port) validation against inputs/M13_results.json')
    val = {}
    fid = {}
    for nm in ('fp2', 'fp1'):
        m_ = _model_cache(dict(name=nm, pv=FP1 if nm == 'fp1' else FP2))
        rec = evaluate_point(m_, grids=FP_GRID)
        bg = rec['bg']
        ref = 'p2.fid' if nm == 'fp2' else 'p2.fp1'
        val[nm] = dict(ok=bool(rec['ok']), xB=rec['xB'], xB_M13=M13R['%s.phiB' % ref], min_pd=rec['min_pd'],
                       min_pd_M13=M13R['%s.min_phidot' % ref], min_Dhat=rec['min_Dhat'],
                       s2={k_: rec['s2_801x41'][k_] for k_ in ('GS_min', 'FS_min', 'cs2_min', 'cs2_max')})
        if nm == 'fp2':
            val[nm]['min_Dhat_M13'] = M13R['p2.fid.min_Dhat']
            val[nm]['s2_M13'] = {k_: M13R['p2.s2.801x41'][k_] for k_ in ('GS_min', 'FS_min', 'cs2_min', 'cs2_max')}
            val[nm]['s2_reldiff_max'] = max(abs(val[nm]['s2'][k_] / val[nm]['s2_M13'][k_] - 1) for k_ in val[nm]['s2'])
            val[nm]['cphi2_tB'] = cphi2_at(m_, bg, 0.0)[0]; val[nm]['cphi2_tB_M13'] = M13R['p2.fid.cphi2_tB']
        val[nm]['xB_absdiff'] = abs(val[nm]['xB'] - val[nm]['xB_M13'])
        val[nm]['min_pd_reldiff'] = abs(val[nm]['min_pd'] / val[nm]['min_pd_M13'] - 1)
        fid[nm] = dict(phi_end=float(bg.phis_at(np.array([20.0]))[0][0]))
        fid[nm]['dlna_ref'] = float(bg.sol.sol(fid[nm]['phi_end'])[2])
        log('  %s: xB %.15f (M13 %.15f), min phidot %.6f (M13 %.6f), s2 %s' % (nm, val[nm]['xB'], val[nm]['xB_M13'], val[nm]['min_pd'],
                                                                              val[nm]['min_pd_M13'], val[nm]['s2']))
    put('p4.port', val)
    put('p4.port.pass', bool(all(v_['ok'] and v_['xB_absdiff'] < 1e-9 and v_['min_pd_reldiff'] < 1e-3 for v_ in val.values())
                             and val['fp2']['s2_reldiff_max'] < 1e-4))
    put('p4.fid', fid)
    phi_end = {nm: fid[nm]['phi_end'] for nm in fid}
    dlna_ref = {nm: fid[nm]['dlna_ref'] for nm in fid}
    save()
    # ---- 4.1 homogeneous entry thresholds (fold / cusp / superluminal) in Om_s and dF
    log('Part 4.1: homogeneous bounce-entry thresholds of FP-1 / FP-2 (shear, shear+radiation, field offset)')
    probes = []
    for nm in ('fp1', 'fp2'):
        for Om_s in (0.5, 0.9, 0.99, 0.999):
            probes.append((nm, Om_s, 0.0, 0.0))
        for Om_s in (0.25, 0.45, 0.495):
            probes.append((nm, Om_s, Om_s, 0.0))
        for dF in (-8.0, -6.0, -4.0, -2.0, -1.0, 1.0, 2.0, 3.0):
            probes.append((nm, 0.0, 0.0, dF))
        for dF in (-6.0, -4.0, -2.0, 0.0):
            probes.append((nm, 0.95, 0.0, dF))
    if QUICK[0]:
        probes = probes[::4] + [(nm, 0.95, 0.0, 0.0) for nm in ('fp1', 'fp2')]
    outs = pmap_fork(fp_ok, probes, nproc)
    pr = [dict(model=p[0], Om_s=p[1], Om_r=p[2], dF=p[3], ok=bool(o_.get('ok')), cls=o_.get('cls'), beta=o_.get('beta'))
          for p, o_ in zip(probes, outs)]
    put('p4.entry_probes', pr)
    # bisections where a probe fails
    tasks = []
    for nm in ('fp1', 'fp2'):
        sh = [p for p in pr if p['model'] == nm and p['Om_r'] == 0 and p['dF'] == 0 and p['Om_s'] > 0]
        bad = [p['Om_s'] for p in sh if not p['ok']]
        if bad:
            tasks.append((nm, 'Om_s', 0.0, min(bad), dict(Om_r=0.0, dF=0.0), 12))
        sr = [p for p in pr if p['model'] == nm and p['Om_r'] > 0]
        bad = [p['Om_s'] for p in sr if not p['ok']]
        if bad:
            tasks.append((nm, 'Om_s', 0.0, min(bad), dict(Om_r='same', dF=0.0), 12))
        dfl = [p for p in pr if p['model'] == nm and p['Om_s'] == 0 and p['dF'] < 0]
        bad = [p['dF'] for p in dfl if not p['ok']]
        if bad:
            tasks.append((nm, 'dF', 0.0, max(bad), dict(Om_s=0.0, Om_r=0.0), 12))
        dfh = [p for p in pr if p['model'] == nm and p['Om_s'] == 0 and p['dF'] > 0]
        bad = [p['dF'] for p in dfh if not p['ok']]
        if bad:
            tasks.append((nm, 'dF', 0.0, min(bad), dict(Om_s=0.0, Om_r=0.0), 12))
        dfs = [p for p in pr if p['model'] == nm and p['Om_s'] == 0.95 and p['dF'] < 0]
        bad = [p['dF'] for p in dfs if not p['ok']]
        if bad and any(p['ok'] for p in pr if p['model'] == nm and p['Om_s'] == 0.95 and p['dF'] == 0.0 and p['Om_r'] == 0.0):
            tasks.append((nm, 'dF', 0.0, max(bad), dict(Om_s=0.95, Om_r=0.0), 12))
    bo = pmap_fork(fp_bisect, tasks, nproc) if tasks else []
    put('p4.entry_thr', [dict(model=t_[0], key=t_[1], fixed={k_: str(v_) for k_, v_ in t_[4].items()}, **o_) for t_, o_ in zip(tasks, bo)])
    for t_, o_ in zip(tasks, bo):
        log('  %s: %s threshold %.5f (fixed %s)' % (t_[0], t_[1], o_['thr'], t_[4]))
    log('  entry probes: %d/%d pass; failures: %s' % (sum(p['ok'] for p in pr), len(pr),
                                                       [(p['model'], p['Om_s'], p['Om_r'], p['dF'], p['cls']) for p in pr if not p['ok']]))
    save()
    # ---- 4.2 beta(Om_s) and the CMB-critical entry shear
    log('Part 4.2: post-bounce anisotropy beta = Sigma(t_B + 20) vs entry shear; CMB-critical entry shear')
    oms = (1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 0.1, 0.3, 0.6, 0.9)
    items = [(nm, o_, 0.0, 0.0) for nm in ('fp1', 'fp2') for o_ in oms]
    outs = pmap_fork(fp_ok, items, nproc)
    bs = {}
    for (nm, o_, _, _), r_ in zip(items, outs):
        bs.setdefault(nm, []).append(dict(Om_s=o_, beta=r_.get('beta'), ok=bool(r_.get('ok')), Om_s_exit=r_.get('Om_s_exit')))
    bb = reg('m6.beta_bound')
    cmb = {}
    for nm in ('fp1', 'fp2'):
        lin = [x_ for x_ in bs[nm] if x_['Om_s'] <= 1e-4 and x_['beta']]
        k_ = float(np.median([x_['beta'] / math.sqrt(x_['Om_s']) for x_ in lin]))
        Oc = (bb / k_) ** 2
        chk = fp_ok((nm, Oc, 0.0, 0.0))
        cmb[nm] = dict(k=k_, k_spread=float(np.ptp([x_['beta'] / math.sqrt(x_['Om_s']) for x_ in lin]) / k_), Om_s_crit=Oc,
                       beta_at_crit=chk.get('beta'), beta_bound=bb, series=bs[nm])
        log('  %s: beta = %.4e sqrt(Om_s) (spread %.1e) -> CMB-critical entry shear Om_s = %.3e (check beta %.3e vs %.3e)' % (
            nm, k_, cmb[nm]['k_spread'], Oc, chk.get('beta') or np.nan, bb))
    put('p4.cmb', cmb)
    save()
    # ---- 4.3 end-of-contraction profiles (c = 5) -> pixel maps
    log('Part 4.3: end-of-contraction pixel profiles (c = 5) -> FP-1 / FP-2 bounce, >= 32 pixels per case')
    cases = [('GS', cfg_u1(5.0, 1.0, 0.9, 1))]
    t_ = R.get('p2.thr.U2_c5_v1.5.GS', {})
    if t_.get('lo') is not None and t_.get('thr') is not None:
        cases.append(('NC_U2', cfg_u2(5.0, 1.5, t_['lo'])))
    t_ = R.get('p2.thr.U1_c5_f1.GS', {})
    if t_.get('lo') is not None and t_.get('thr') is not None:
        cases.append(('NC_U1', cfg_u1(5.0, 1.0, t_['lo'], 1)))
    nonGS = [s_ for s_ in R['p2.u1.runs'] + R['p2.u2.runs'] if s_.get('c') == 5.0 and s_.get('cls') in ('SP', 'PARTIAL', 'KT')
             and s_.get('fam') != 'POL']
    nonGS.sort(key=lambda s_: (s_['cls'] != 'SP', not s_.get('sp_strong'), -s_.get('max0', 0)))
    if nonGS:
        s_ = nonGS[0]
        cases.append(('NONGS', cfg_u2(5.0, s_['v'], s_['Om_star'], g0=s_['g0']) if s_['fam'] == 'U2'
                      else cfg_u1(5.0, s_['fQ'], s_['Om0'], s_['seed'])))
    cases.append(('U2_0.95', cfg_u2(5.0, 1.5, 0.95)))
    if t_.get('lo') is not None and t_.get('thr') is not None:
        cases.append(('NC_U1_DBI', with_dbi(cfg_u1(5.0, 1.0, t_['lo'], 1), 0.5)))
    if QUICK[0]:
        cases = cases[:2]
    cf = []
    for cn, c_ in cases:
        d = dict(c_); d.update(name='pix_%s' % cn, save=True, ul=False); cf.append(d)
    runs = {r_['name']: r_ for r_ in pmap_fork(run_safe, cf, nproc)}
    pm = {}
    for cn, c_ in cases:
        r_ = runs.get('pix_%s' % cn)
        if r_ is None or 'wall_s' not in r_ or r_['status'] != 'ok':
            pm[cn] = dict(status=(r_ or {}).get('status', 'missing'))
            continue
        mc = map_case(cn, os.path.join(CACHE, 'final_pix_%s.npz' % cn), ('fp1', 'fp2'), phi_end, dlna_ref, nproc)
        mc.update(run=summ(r_), source={k_: v_ for k_, v_ in c_.items() if k_ != 'keep'})
        pm[cn] = mc
        log('  %s (%s): max Sigma^2 %.3e, %d pixels; %s' % (cn, r_['cls'], mc['Sig2_max'], mc['n_pix'],
                                                          {k_: (v_['n_pass'], v_['n'], v_['beta_max'], v_['fails'])
                                                           for k_, v_ in mc['summary'].items()}))
    put('p4.pixmap', pm)
    save()
    # ---- 4.4 worst pixel: fine (8001 x 121) quadratic-action scan + 50-digit 1 - c_s^2
    log('Part 4.4: worst pixel of each case on the 8001 x 121 grid with a 50-digit check of the top c_s^2 points')
    fine = {}
    grid = ((801, 41),) if QUICK[0] else ((8001, 121),)
    items = []
    for cn, mc in pm.items():
        if 'pixels' not in mc:
            continue
        for m_ in ('fp1', 'fp2'):
            w_ = [p for p in mc['pixels'] if p['worst'] and p['model'] == m_ and p['gmode'] == 'stiff']
            if w_ and w_[0]['x'] > 0:
                items.append((cn, m_, w_[0]['Sig2'] + max(w_[0]['Omg'], 0), w_[0]['dF'], grid))

    for o_ in pmap_fork(fine_one, items, nproc):
        fine['%s.%s' % (o_['case'], o_['model'])] = o_
        s2 = o_.get('s2_%dx%d' % grid[0], {})
        log('  %s %s: %s, c_s^2 in [%s, %s], 50-digit min(1 - c_s^2) %s' % (o_['case'], o_['model'], o_['cls'], s2.get('cs2_min'),
                                                                         s2.get('cs2_max'), s2.get('omc_50d')))
    put('p4.fine', fine)
    save()
    # ---- 4.5 maximum survivable initial amplitude (PDE initial Om_sigma -> bounce + CMB)
    log('Part 4.5: maximum survivable initial amplitude Omega_sigma^{crit,bounce} (PDE -> FP bounce + CMB)')
    fams = [('U2_c5_v1.5', cfg_u2(5.0, 1.5, 0.5, tag='_cb'), 'Om_star', 0.43, 0.99),
            ('U1_c5_f1', cfg_u1(5.0, 1.0, 0.5, 1, tag='_cb'), 'Om0', 0.05, 0.99),
            ('POL_c5_f0', cfg_u1(5.0, 0.0, 0.5, 1, tag='_cb'), 'Om0', 0.05, 0.99),
            ('U2_c5_v1.5_DBI', with_dbi(cfg_u2(5.0, 1.5, 0.5, tag='_cb'), 0.5), 'Om_star', 0.43, 0.99)]
    if QUICK[0]:
        fams = fams[:2]
    tasks = []
    for fn, base, key, lo, hi in fams:
        for nm in ('fp1', 'fp2'):
            tasks.append((base, key, lo, hi, cmb[nm]['Om_s_crit'], 4 if QUICK[0] else 10, nm))
    outs = pmap_fork(crit_pde_task, tasks, nproc)
    crit = {}
    k_ = 0
    for fn, base, key, lo, hi in fams:
        for nm in ('fp1', 'fp2'):
            crit['%s.%s' % (fn, nm)] = dict(outs[k_], family=fn, model=nm, key=key)
            k_ += 1
    # verify: map the worst pixel of the profile at the critical amplitude (lo) into the bounce
    ver = []
    for kk, cr in crit.items():
        if cr.get('lo') is None:
            continue
        base = [f_ for f_ in fams if f_[0] == cr['family']][0][1]
        d = dict(base); d[cr['key']] = cr['lo']; d.update(name='critver_%s' % kk.replace('.', '_'), save=True, ul=False)
        ver.append((kk, d))
    vr = {r_['name']: r_ for r_ in pmap_fork(run_safe, [v_[1] for v_ in ver], nproc)}
    for kk, d in ver:
        r_ = vr.get(d['name'])
        if r_ is None or 'wall_s' not in r_:
            continue
        mc = map_case(kk, os.path.join(CACHE, 'final_%s.npz' % d['name']), (crit[kk]['model'],), phi_end, dlna_ref, nproc)
        crit[kk]['verify'] = dict(max_end=r_['final']['max_Sig2'], cls=r_['cls'], summary=mc['summary'])
        log('  %s: Omega_sigma^{crit,bounce} = %.4f (bracket %.4f-%.4f; target max Sigma^2(end) <= %.2e); verification %s' % (
            kk, crit[kk]['thr'], crit[kk]['lo'], crit[kk]['hi'], crit[kk]['Om_crit'],
            {k2: (v2['n_pass'], v2['n'], v2['beta_max']) for k2, v2 in mc['summary'].items()}))
    put('p4.crit_bounce', crit)
    save()
    # ---- 4.7 onset amplitude of a local bounce failure (fold / cusp / superluminality): polarized vs unpolarized
    log('Part 4.7: onset of a local FP-1/FP-2 bounce failure (fold / cusp / superluminal / unmappable) vs initial amplitude, '
        'polarized vs unpolarized (c = 5)')
    ofams = []
    for fn, mk, key, hi in (('POL_c5_f0', lambda o_: cfg_u1(5.0, 0.0, o_, 1, tag='_on'), 'Om0', 0.98),
                            ('U1_c5_f1', lambda o_: cfg_u1(5.0, 1.0, o_, 1, tag='_on'), 'Om0', 0.98),
                            ('U2_c5_v1.5', lambda o_: cfg_u2(5.0, 1.5, o_, tag='_on'), 'Om_star', 0.95)):
        t_ = R.get('p2.thr.%s.GS' % fn, {})
        lo = t_.get('lo') if t_.get('lo') is not None else 0.5
        ofams.append((fn, mk(lo), key, lo, hi))
    if QUICK[0]:
        ofams = ofams[:2]
    outs = pmap_fork(bounce_onset_task, [(b_, k_, lo, hi, 3 if QUICK[0] else 7, phi_end) for _, b_, k_, lo, hi in ofams], nproc)
    onset = {}
    for (fn, _, key, lo, hi), o_ in zip(ofams, outs):
        onset[fn] = dict(o_, key=key, range=[lo, hi])
        log('  %s: %s, onset %s (bracket %s - %s); failing pixels at the first failure: %s' % (
            fn, o_['status'], o_['onset'], o_['lo'], o_['hi'],
            next(([(x_.get('model'), x_.get('gmode'), x_.get('cls')) for x_ in e_['fails']] for e_ in o_['evals'] if not e_['ok']), [])))
    put('p4.onset', onset)
    save()
    # ---- 4.6 Bianchi IX (3+1D ultralocal, c = 5) with the P2-D1 walls
    log('Part 4.6: 3+1D ultralocal Bianchi IX + c = 5 ekpyrosis, 200 initial conditions, walls V_M (P2-D1 normalization)')
    sw = sympy_bix_walls()
    put('p4.bix.sympy', sw)
    log('  SymPy: R3 - SU(2) formula = %s; formula + (3/2) a^-2 V_M(b) = %s; sigma^2/2 - 3(b+dot^2 + b-dot^2) = %s' % (
        sw['R3_minus_SU2_formula'], sw['SU2_formula_plus_1p5_VM'], sw['sigma2_residual']))
    rng = np.random.default_rng(2026)
    nb = 40 if QUICK[0] else 200
    ics = [(float(rng.uniform(0.3, 0.97)), float(rng.uniform(0, 2 * np.pi)), float(rng.uniform(-0.5, 0.5)),
            float(rng.uniform(-0.5, 0.5)), 5.0) for _ in range(nb)]
    bx = pmap_fork(bix_task, ics, nproc)
    put('p4.bix.runs', bx)
    okb = [b_ for b_ in bx if b_.get('ok')]
    bins = [(0.3, 0.5), (0.5, 0.7), (0.7, 0.85), (0.85, 0.9), (0.9, 0.95), (0.95, 0.97)]
    tab = []
    pde5 = [s_ for s_ in R['p2.u1.runs'] + R['p2.u2.runs'] if s_.get('c') == 5.0 and s_.get('cls') not in ('INFEASIBLE', 'ERROR')]
    for lo_, hi_ in bins:
        bb_ = [b_ for b_ in okb if lo_ <= b_['Om0'] < hi_]
        pp_ = [s_ for s_ in pde5 if lo_ <= s_['max0'] < hi_ + 1e-9]
        tab.append(dict(lo=lo_, hi=hi_, n_bix=len(bb_), bix_smoothed=sum(b_['smoothed'] for b_ in bb_),
                        bix_trapped=sum(b_['trapped'] for b_ in bb_), bix_walls_mean=float(np.mean([b_['n_wall'] for b_ in bb_])) if bb_ else None,
                        n_pde=len(pp_), pde_GS=sum(1 for s_ in pp_ if s_['cls'] == 'GS'),
                        pde_fs_mean=float(np.mean([s_['f_s'] for s_ in pp_])) if pp_ else None))
    put('p4.bix.table', tab)
    put('p4.bix.summary', dict(n=len(bx), n_ok=len(okb), smoothed=sum(b_['smoothed'] for b_ in okb),
                               trapped=sum(b_['trapped'] for b_ in okb), walls_max=max((b_['n_wall'] for b_ in okb), default=0),
                               walls_mean=float(np.mean([b_['n_wall'] for b_ in okb])) if okb else None,
                               cons_max=max((b_['cons_max'] for b_ in okb), default=None),
                               Sig2_end_max=max((b_['Sig2_end'] for b_ in okb), default=None),
                               infeasible=sum(1 for b_ in bx if b_.get('reason') == 'infeasible')))
    log('  Bianchi IX: %s' % R['p4.bix.summary'])
    put('p4.wall_s', time.time() - t0)
    log('Part 4 done (%.0f s)' % (time.time() - t0))
    save()


# ==============================================================================================
# 18. Part 5: head-to-head, OH-8 scorecard, verdict
# ==============================================================================================
def conv_loc_task(args):
    """Localisation of the constraint violation of a U1 / POL convergence case (the same initial data as run_case's U1 branch):
    dense snapshots (dsnap 0.25) record the grid point of max |C_M|, P, e^P Q_theta and Sigma^2 there, the theta of the largest
    Sigma^2 (apex), and the spectral tail (power in the top quarter of the resolved wavenumbers) of S_x, S_-, P and Q."""
    cfg, N = args
    prm = dict(c=float(cfg.get('c', 4.0)), V0=3.0, kin=cfg.get('kin', 'canon'), L4=float(cfg.get('L4', 1.0)))
    sol = Solver(N, prm, sigma_ko=cfg.get('sigma_ko', 0.05), cfl=cfg.get('cfl', 0.4), dtmax=cfg.get('dtmax', 0.01))
    fQ = 0.0 if cfg['fam'] == 'POL' else cfg['fQ']
    P, Q, Sm, Sx, Spb = make_profiles(N, cfg['fam'], cfg.get('seed', 1), cfg['Om0'], fQ, mmax=cfg.get('mmax', 3), eps=cfg.get('eps', 0.3))
    a_t = 0.05
    u1, info = build_id(sol, P, Q, a_t * Sm, a_t * Sx, a_t * Spb, g0=cfg.get('g0', 0.05))
    A = math.sqrt(cfg['Om0'] / (u1[SP] ** 2 + u1[SM] ** 2 + u1[SX] ** 2).max())
    u0, info = build_id(sol, P, Q, A * u1[SM], A * u1[SX], A * a_t * Spb, E0=info['E0'])
    rows = []

    def tail(fv):
        c_ = np.abs(np.fft.rfft(fv - fv.mean())) ** 2
        k_ = len(c_)
        return float(c_[3 * k_ // 4:].sum() / max(c_.sum(), 1e-300))

    def diag(s, u, t):
        d = diag_full(s, u, t, None)
        J, m = s.fields(u, t, full=True)
        CM = constraints_point(J, t, s.prm, NPB, m)[1]
        i = int(np.argmax(np.abs(CM)))
        Sg = u[SP] ** 2 + u[SM] ** 2 + u[SX] ** 2
        rows.append(dict(tau=float(t), CM_inf=d['CM_inf'], CH_inf=d['CH_inf'], th_CM=float(s.th[i]), th_apex=d['th_max'],
                         Sig2_at_CM=float(Sg[i]), P_at_CM=float(u[PP][i]), ePQ1_at_CM=float(np.exp(u[PP][i]) * J['Q1'][i]),
                         P_max=d['P_max'], max_Sig2=d['max_Sig2'], tail_Sx=tail(u[SX]), tail_Sm=tail(u[SM]), tail_P=tail(u[PP]),
                         tail_Q=tail(u[QQ])))
        return d
    u, tau, snaps, status = sol.evolve(u0, 0.0, cfg.get('tau_end', TAU_END), 0.25, diag)
    k = int(np.argmax([r_['CM_inf'] for r_ in rows]))
    on = next((r_['tau'] for r_ in rows if r_['tail_Sx'] > 1e-8), None)
    return dict(N=N, status=status, peak=rows[k], end=rows[-1], onset_tail_Sx_1e8=on,
                tail_Sx_max=max(r_['tail_Sx'] for r_ in rows), CM_inf_end=rows[-1]['CM_inf'],
                series={q: [r_[q] for r_ in rows[::4]] for q in ('tau', 'CM_inf', 'th_CM', 'Sig2_at_CM', 'P_at_CM', 'tail_Sx')})


def run_part5(a):
    load_merged()
    g = R.get
    sc = []
    # 5.0 localisation of the convergence-case constraint violation (the case whose max_t norms do not converge is analysed;
    # the same initial data as Part 3; dsnap 0.25 so the time maxima can exceed the dsnap 0.5 values of Part 3 slightly)
    loc = {}
    for tag in ('A', 'B'):
        cfgc = (g('p3.case_%s' % tag) or {}).get('cfg')
        Ns_ = ((g('p3.conv') or {}).get(tag) or {}).get('N') or []
        if cfgc and Ns_ and cfgc.get('fam') in ('U1', 'POL'):
            outs = pmap_fork(conv_loc_task, [(cfgc, int(N_)) for N_ in Ns_], NPROC[0])
            loc[tag] = {str(o_['N']): o_ for o_ in outs}
            log('Part 5.0: case %s constraint localisation: %s' % (tag, '; '.join(
                'N %s max|C_M| %.2e at tau %.2f theta %.3f (apex theta %.3f), Sigma^2 there at tau_end %.3f, S_x tail onset tau %s' % (
                    k_, o_['peak']['CM_inf'], o_['peak']['tau'], o_['peak']['th_CM'], o_['peak']['th_apex'], o_['end']['Sig2_at_CM'],
                    o_['onset_tail_Sx_1e8']) for k_, o_ in loc[tag].items())))
    put('p5.conv_loc', loc)

    def crit(name, ok, value, note=''):
        sc.append(dict(criterion=name, ok=bool(ok), value=value, note=note))
    crit('SymPy residual 0 (all identities, canonical + DBI + geometry + Weyl)', g('p1.sympy.allzero'), g('p1.sympy.n_identities'))
    crit('40-digit pointwise check < 1e-38', g('p1.mp40.pass'), g('p1.mp40.worst'))
    crit('Benchmark 1A homogeneous limit rel. diff < 1e-10', g('p1.1A.pass'), g('p1.1A.rel_max'))
    crit('Benchmark 1B polarized suppression boundary: Phase 3 value 0.263 reproduced at some window Delta tau in [2, 20]',
         g('p1.1B.window_match_sup') is not None, g('p1.1B.window_match_sup'), 'window-dependent (>= 100x suppression)')
    ktw = (g('p1.1B.thr') or {}).get('KT_worst')
    # second definition, reported beside the gate (the gate itself stays the volume definition f_K >= 0.5)
    put('p5.trapped_worst_consistent', bool(ktw is not None and abs(ktw - reg('p3.oh8.trapped_min')) <= 0.03))
    crit('Benchmark 1B polarized Kasner-trapped threshold (f_K >= 0.5) vs Phase 3 (|diff| <= 0.03)',
         g('p1.1B.trapped_consistent'), dict(KT=(g('p1.1B.thr') or {}).get('KT'), KT_worst=ktw),
         'Phase 3: %.2f; worst-pixel definition (max Omega_sigma >= 0.3): %s, |diff| <= 0.03: %s' % (
             reg('p3.oh8.trapped_min'), ('%.4f' % ktw) if ktw is not None else 'n/a', R['p5.trapped_worst_consistent']))
    crit('Benchmark 1C vacuum unpolarized spike (v* > 1 kept, v -> 2 - v elsewhere)', g('p1.1C.pass'), g('p1.1C.spike_formed'))
    cv = g('p3.conv') or {}
    FLOOR = 1e-10            # double-precision round-off floor of the discrete constraint norms
    co = []
    for tag in ('A', 'B'):
        for q in ('CH_2_max', 'CM_2_max', 'CH_inf_max', 'CM_inf_max'):
            v_ = (cv.get(tag) or {}).get(q) or []
            if len(v_) < 2:
                continue
            # floor: double-precision round-off or the RK4 time-step error (dtau vs dtau/2 at the finest resolutions)
            dtb = (cv.get(tag) or {}).get('dt_halving', {}) or {}
            tfl = max([abs(b_[q]['dt'] - b_[q]['dt2']) for b_ in dtb.values() if q in b_] or [0.0])
            fl_ = max(FLOOR, 2.0 * tfl)
            o_ = None                                    # order of the last resolution pair above the floor
            for i in range(len(v_) - 1):
                if v_[i + 1] > fl_ and v_[i] > 0:
                    o_ = float(math.log2(v_[i] / v_[i + 1]))
            at_floor = v_[-1] <= fl_
            co.append(dict(case=tag, q=q, values=v_, order=o_, floor=fl_, time_floor=tfl, at_floor=at_floor,
                           ok=bool(at_floor or (o_ is not None and o_ >= 3.0)),
                           status=('order %.2f, then floor %.1e reached' % (o_, fl_) if (at_floor and o_ is not None) else
                                   ('floor %.1e (round-off / time step) at every N' % fl_ if at_floor else
                                    ('order %.2f' % o_ if o_ is not None else 'n/a')))))
    put('p5.conv_orders', co)
    # what does converge in each case: class across N, the classification observable at the last snapshot, and the trend of
    # the time-maximum constraint norms (finest / coarsest)
    obs = {}
    for tag in ('A', 'B'):
        b_ = cv.get(tag) or {}
        if not b_.get('N'):
            continue
        Ts = sorted((k_ for k_ in b_ if k_.startswith('T') and isinstance(b_[k_], dict)), key=lambda k_: float(k_[1:]))
        ms = ((b_.get(Ts[-1]) or {}).get('max_Sig2') or {}).get('values') if Ts else None
        obs[tag] = dict(cls=b_.get('cls'), cls_stable_from_N512=len(set((b_.get('cls') or [])[1:])) == 1, T_last=Ts[-1] if Ts else None,
                        max_Sig2_last=ms,
                        max_Sig2_rel_finest=(abs(ms[-1] - ms[-2]) / abs(ms[-1])) if ms and len(ms) > 1 and ms[-1] else None,
                        **{'%s_trend' % q: (b_[q][-1] / b_[q][0]) if b_.get(q) and b_[q][0] else None
                           for q in ('CH_2_max', 'CM_2_max', 'CH_inf_max', 'CM_inf_max')})
    put('p5.conv_obs', obs)
    gate = [c_ for c_ in co if c_['q'] in ('CH_2_max', 'CM_2_max')]
    crit('4-resolution convergence of max_t ||H||_2, ||M||_2 (order >= 3 above the round-off / time-step floor)',
         bool(gate) and all(c_['ok'] for c_ in gate), [(c_['case'], c_['q'], c_['status']) for c_ in gate],
         '; '.join('case %s: class %s, max Sigma^2(%s) rel. diff N1024/N2048 %s, max_t |M|_inf finest/coarsest %s' % (
             t_, o_['cls'], o_['T_last'], ('%.1e' % o_['max_Sig2_rel_finest']) if o_['max_Sig2_rel_finest'] is not None else 'n/a',
             ('%.2g' % o_['CM_inf_max_trend']) if o_['CM_inf_max_trend'] is not None else 'n/a') for t_, o_ in obs.items()))
    cons = g('p2.cons') or {}
    crit('Initial data constraint-consistent (< 1e-11)', max(cons.get('CH_inf_0', 1), cons.get('CM_inf_0', 1)) < 1e-11,
         [cons.get('CH_inf_0'), cons.get('CM_inf_0')])
    crit('Free-evolution constraints monitored (no projection), max |H|_inf, |M|_inf', True,
         [cons.get('CH_inf_max'), cons.get('CM_inf_max')], 'reported, not a pass/fail gate')
    # constraint maxima split by class (the largest transients sit in the sharpest SP spikes at N = 512)
    cbc = {}
    for s_ in (g('p2.u1.runs') or []) + (g('p2.u2.runs') or []) + (g('p2.u3.runs') or []) + (g('p2.dbi.runs') or []):
        if s_.get('cls') in ('INFEASIBLE', 'ERROR', None):
            continue
        k_ = 'GS' if s_['cls'] == 'GS' else 'non-GS'
        d_ = cbc.setdefault(k_, dict(n=0, CH_inf_max=0.0, CM_inf_max=0.0, CH_2_max=0.0, CM_2_max=0.0, CH_inf_end=0.0, CM_inf_end=0.0,
                                     worst=None))
        d_['n'] += 1
        for q in ('CH_inf_max', 'CM_inf_max', 'CH_2_max', 'CM_2_max', 'CH_inf_end', 'CM_inf_end'):
            d_[q] = max(d_[q], s_[q])
        if d_['CM_inf_max'] == s_['CM_inf_max']:
            d_['worst'] = s_['name']
    put('p5.cons_by_class', cbc)
    cmpd = g('p2.cmp') or {}
    red = []
    for c in (4, 5):
        row = cmpd.get('c%d.GS' % c, {})
        for fQ in (1, 2):
            d_ = row.get('d_f%d' % fQ)
            if d_ is not None:
                red.append(d_)
    res_tol = 0.01
    reduced = bool(red) and min(red) < -res_tol
    crit('Unpolarized GS basin not reduced vs polarized (tolerance 0.01)', not reduced, red)
    sps = g('p2.sp_strong_runs_unpol') or []
    crit('No spec-literal spike-punctured unpolarized run (apex Omega_sigma >= 0.3 or curvature not suppressed)', len(sps) == 0,
         len(sps), 'weak SP (1e-4 <= max < 0.3, curvature suppressed): %d' % (len(g('p2.sp_runs') or []) - len(g('p2.sp_strong_runs') or [])))
    # Attribution of every SP / PARTIAL / KT run: the same initial profile evolved ultralocally (each pixel as Bianchi I,
    # no spatial gradients) at the fiducial window.  apex: worst pixel Kasner (>= OM_KASNER) in both -> 'ultralocal'
    # (homogeneous Kasner trapping of a low-scalar-fraction pixel); only in the PDE -> 'gradient-driven' (spikes / gradients
    # obstruct); only ultralocally -> 'gradient-assisted'.  bulk: class rank PDE vs ultralocal.
    rank = {'GS': 0, 'SP': 1, 'PARTIAL': 2, 'KT': 3}
    att = []
    for s_ in (g('p2.u1.runs') or []) + (g('p2.u2.runs') or []) + (g('p2.u3.runs') or []) + (g('p2.dbi.runs') or []):
        if s_.get('cls') not in ('SP', 'PARTIAL', 'KT'):
            continue
        u_ = (s_.get('ul') or {}).get('%g' % qT(TAU_END))
        if not u_:
            continue
        pk, uk = s_['max_end'] >= OM_KASNER, u_['ul_max'] >= OM_KASNER
        apex = ('ultralocal' if (pk and uk) or (not pk and not uk) else ('gradient-driven' if pk else 'gradient-assisted'))
        rp, ru = rank[s_['cls']], rank.get(u_['ul_cls'], 0)
        bulk = 'same class' if rp == ru else ('gradient-driven' if rp > ru else 'gradient-assisted')
        att.append(dict(name=s_['name'], fam=s_.get('fam'), c=s_.get('c'), cls=s_['cls'], sp_strong=bool(s_.get('sp_strong')),
                        max_end=s_['max_end'], f_s=s_.get('f_s'), f_K=s_.get('f_K'), ul_cls=u_['ul_cls'], ul_max=u_['ul_max'],
                        apex=apex, bulk=bulk))
    put('p5.sp_attr', att)
    unp_strong = [a_ for a_ in att if a_['sp_strong'] and a_['fam'] != 'POL']
    # first SP amplitude on the U1 grid (either seed): polarized f_Q = 0 vs unpolarized f_Q > 0, same seeds and grid
    sp_on = {}
    for c in (4.0, 5.0):
        for lab, sel in (('POL', lambda s_: s_['fQ'] == 0), ('U1', lambda s_: s_['fQ'] > 0)):
            om = [s_['Om0'] for s_ in (g('p2.u1.runs') or []) if s_.get('c') == c and sel(s_) and s_.get('sp_strong')]
            sp_on['c%g.%s' % (c, lab)] = min(om) if om else None
    put('p5.sp_summary', dict(n_sp_strong=len([a_ for a_ in att if a_['sp_strong']]), n_sp_strong_unpol=len(unp_strong),
                              n_sp_strong_pol=len([a_ for a_ in att if a_['sp_strong'] and a_['fam'] == 'POL']),
                              n_unpol_apex_ultralocal=sum(1 for a_ in unp_strong if a_['apex'] == 'ultralocal'),
                              n_unpol_apex_gradient=sum(1 for a_ in unp_strong if a_['apex'] == 'gradient-driven'),
                              n_bulk_gradient_driven=sum(1 for a_ in att if a_['bulk'] == 'gradient-driven'),
                              n_bulk_gradient_assisted=sum(1 for a_ in att if a_['bulk'] == 'gradient-assisted'),
                              first_sp_grid=sp_on))
    crit('Spike-punctured apex not caused by spikes / gradients (unpolarized SP apex also Kasner-trapped ultralocally)',
         all(a_['apex'] == 'ultralocal' for a_ in unp_strong),
         dict(ultralocal=R['p5.sp_summary']['n_unpol_apex_ultralocal'], gradient=R['p5.sp_summary']['n_unpol_apex_gradient']),
         'first SP amplitude on the U1 grid: %s' % sp_on)
    crit('DBI comparison (c = 5)', True, g('p3.dbi.verdict'), 'reported')
    pm = g('p4.pixmap') or {}
    # GS / near-critical profiles = every mapped profile except the deliberately non-GS one
    gs_cases = [k_ for k_ in pm if k_ != 'NONGS']
    mk_ = [(m_, gm_) for m_ in ('fp1', 'fp2') for gm_ in ('rad', 'stiff')]
    sm_ = {(k_, m_, gm_): pm[k_].get('summary', {}).get('%s.%s' % (m_, gm_), {}) for k_ in gs_cases for m_, gm_ in mk_}
    gs_ok = bool(gs_cases) and all(d_.get('n') is not None and d_.get('n_pass') == d_.get('n') for d_ in sm_.values())
    crit('FP-1 & FP-2: every pixel of the GS / near-critical profiles crosses the bounce', gs_ok,
         {k_: ', '.join('%s.%s %s/%s' % (m_, gm_, sm_[(k_, m_, gm_)].get('n_pass'), sm_[(k_, m_, gm_)].get('n')) for m_, gm_ in mk_)
          for k_ in gs_cases})
    worst = {k_: {m_: v_.get('summary', {}).get('%s.stiff' % m_, {}).get('worst_cls') for m_ in ('fp1', 'fp2')} for k_, v_ in pm.items()}
    crit('Worst spike pixel: no local fold / cusp / superluminality (all mapped cases)',
         all(c_ == 'pass' for w_ in worst.values() for c_ in w_.values() if c_ is not None), worst)
    bmax = {k_: max((v_.get('summary', {}).get('%s.stiff' % m_, {}).get('beta_max') or 0) for m_ in ('fp1', 'fp2')) for k_, v_ in pm.items()}
    crit('CMB |beta| < 4.5e-9 for the GS / near-critical profiles',
         all(bmax[k_] < reg('m6.beta_bound') for k_ in gs_cases), {k_: bmax[k_] for k_ in gs_cases},
         'non-GS reference profile: %s' % ', '.join('%s %.3e' % (k_, v_) for k_, v_ in bmax.items() if k_ not in gs_cases))
    # e-fold spread across the bounce: spike apex vs the smooth background of the same profile (median pixel), and the
    # largest pixel-to-pixel spread; compared with the curvature-perturbation scale 1e-5
    dd = {}
    for k_, v_ in pm.items():
        for m_ in ('fp1', 'fp2'):
            for gm in ('rad', 'stiff'):
                rr = [p_ for p_ in v_.get('pixels', []) if p_['model'] == m_ and p_['gmode'] == gm and p_.get('ddlna') is not None]
                if not rr:
                    continue
                vals = np.array([p_['ddlna'] for p_ in rr])
                med = float(np.median(vals))
                ap = [p_['ddlna'] for p_ in rr if p_['worst']]
                dd['%s.%s.%s' % (k_, m_, gm)] = dict(n=len(rr), median_vs_fiducial=med, apex_minus_median=(ap[0] - med) if ap else None,
                                                     spread_max=float(np.max(np.abs(vals - med))),
                                                     max_abs_vs_fiducial=float(np.max(np.abs(vals))))
    put('p5.ddlna', dd)
    gsk = [v_ for k_, v_ in dd.items() if k_.split('.')[0] in gs_cases]
    crit('Spike apex vs background e-folds |delta(Delta ln a)| < 1e-5 (GS / near-critical profiles)',
         bool(gsk) and all(abs(v_['apex_minus_median'] or 0) < 1e-5 and v_['spread_max'] < 1e-5 for v_ in gsk),
         dict(apex_max=max((abs(v_['apex_minus_median'] or 0) for v_ in gsk), default=None),
              spread_max=max((v_['spread_max'] for v_ in gsk), default=None)), 'curvature-perturbation scale 1e-5')
    crit('3+1D honesty: 1+1D + ultralocal Bianchi IX do not capture 3D twists or colliding spikes', True, None, 'stated')
    # verdict.  Local bounce failure over a wider amplitude range than polarized: onset amplitude of the first failing
    # critical pixel (Part 4.7), unpolarized vs polarized (no failure up to the largest amplitude counts as onset = hi).
    on = g('p4.onset') or {}

    def onset_val(d_):
        """(value, kind): 'onset' = bisected first failure; 'lower bound' = no failure up to the largest amplitude tested."""
        if not d_:
            return None, None
        if d_.get('onset') is not None:
            return d_['onset'], 'onset'
        if str(d_.get('status', '')).startswith('no bounce failure'):
            return d_['range'][1], 'lower bound'
        return None, None
    pol_on, pol_kind = onset_val(on.get('POL_c5_f0'))
    unp = {k_: onset_val(v_) for k_, v_ in on.items() if k_ != 'POL_c5_f0'}
    unp_on = {k_: v_[0] for k_, v_ in unp.items()}
    unp_kind = {k_: v_[1] for k_, v_ in unp.items()}
    # only a bisected unpolarized onset can show a wider failure range (a lower bound cannot); the polarized value may be
    # an onset or a lower bound (then the polarized onset is at least that amplitude)
    if pol_on is not None and any(k_ == 'onset' for k_ in unp_kind.values()):
        fold_wider = any(unp_kind[k_] == 'onset' and v_ < pol_on - res_tol for k_, v_ in unp_on.items())
        fold_src = 'onset bisection: polarized %.4f (%s) vs unpolarized %s' % (
            pol_on, pol_kind, ', '.join('%s %.4f (%s)' % (k_, v_, unp_kind[k_]) for k_, v_ in unp_on.items() if v_ is not None))
    elif pol_on is not None and unp_on:
        fold_wider = False
        fold_src = 'onset bisection: no unpolarized failure within the tested ranges (%s)' % unp_on
    else:
        fold_wider = not all(c_ == 'pass' for w_ in worst.values() for c_ in w_.values() if c_ is not None)
        fold_src = 'mapped profiles (no onset bisection available)'
    crit('Local bounce failure not over a wider amplitude range than polarized (onset of fold / cusp / superluminality)',
         not fold_wider, dict(POL=pol_on, **unp_on), fold_src)
    obstruction = reduced or len(sps) > 0 or fold_wider
    put('p5.flags', dict(reduced_basin=reduced, sp_strong_unpol=len(sps), fold_or_cusp=fold_wider, fold_source=fold_src,
                         onset_pol=pol_on, onset_pol_kind=pol_kind, onset_unpol=unp_on, onset_unpol_kind=unp_kind))
    put('p5.verdict', 'UNPOLARIZED SPIKE OBSTRUCTION / REDUCED BASIN' if obstruction else 'OH-8 1+1D UNPOLARIZED VERIFIED')
    put('p5.scorecard', sc)
    put('p5.n_criteria', len(sc))
    put('p5.n_pass', sum(1 for s_ in sc if s_['ok']))
    log('Part 5: scorecard %d/%d, verdict: %s' % (R['p5.n_pass'], R['p5.n_criteria'], R['p5.verdict']))
    save()


# ==============================================================================================
# 19. main
# ==============================================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--parts', default='1,2,3,4,5')
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--nproc', type=int, default=4)
    a = ap.parse_args()
    NPROC[0] = a.nproc
    QUICK[0] = a.quick
    load_inputs()
    log('M14 start: parts %s, nproc %d, quick %s' % (a.parts, a.nproc, a.quick))
    for p in [int(x_) for x_ in a.parts.split(',')]:
        PART_TAG[0] = 'part%d' % p
        MY_KEYS.clear()
        if p > 1:
            load_merged()
        {1: run_part1, 2: run_part2, 3: run_part3, 4: run_part4, 5: run_part5}[p](a)
        save()
    merge_results()
    log('M14 done: %d result keys in %s' % (len(R), os.path.relpath(JSON_PATH, HERE)))


if __name__ == '__main__':
    main()
