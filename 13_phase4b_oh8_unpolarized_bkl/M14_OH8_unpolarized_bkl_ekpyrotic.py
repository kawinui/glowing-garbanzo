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
RES = os.path.join(HERE, 'results')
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
    line = '[%8.1fs] %s' % (time.time() - T_START, msg)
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
             cphi_min=float(np.min(m['cphi'])) if prm.get('kin') == 'dbi' else 1.0)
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
            P, Q, Sm, Sx, Spb = make_profiles(N, fam, cfg.get('seed', 3), cfg['Om0'], cfg.get('fQ', 1.0), mmax=cfg.get('mmax', 3))
            rng = np.random.default_rng(cfg.get('seed', 3) + 7)
            dPhi = cfg['dPhi'] * sum(np.cos(m_ * th + rng.uniform(0, 2 * np.pi)) / m_ for m_ in (1, 2, 3))
            # Sigma^2 is not quadratic in the amplitude here: the scalar momentum flux x Phi' sources S+ through the
            # momentum constraint (a shear floor at zero GW amplitude).  Root-find the amplitude.
            # potential amplitude fixed at the ekpyrotic-shape value of the target state, modulated by e^{-c dPhi}
            y2o = (prm['c'] ** 2 / 6 - 1) * (1 - cfg['Om0'] - cfg.get('g0', 0.05))
            E0 = build_id(sol, P, Q, 0 * Sm, 0 * Sx, 0.0, g0=cfg.get('g0', 0.05), dPhi=dPhi, y2_override=y2o)[1]['E0']

            def fA(a):
                try:
                    uu = build_id(sol, P, Q, a * Sm, a * Sx, a * Spb, E0=E0, dPhi=dPhi, y2_override=y2o)[0]
                except ValueError:
                    return None
                return float((uu[SP] ** 2 + uu[SM] ** 2 + uu[SX] ** 2).max()) - cfg['Om0']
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
    diag_fn = lambda s, u, t: diag_full(s, u, t, apex)
    u, tau, snaps, status = sol.evolve(u0, 0.0, cfg.get('tau_end', 16.0), cfg.get('dsnap', 0.5), diag_fn)
    d0, d1 = snaps[0], snaps[-1]
    out = dict(name=cfg['name'], cfg=cfg, status=status, N=N, tau_end=tau, nrhs=sol.nrhs, wall_s=time.time() - t0,
               init=d0, final=d1, cls=classify(d1) if status == 'ok' else 'CRASH',
               E0=info.get('E0'), A=info.get('A'), shear_floor=info.get('shear_floor'),
               supp_max=d1['max_Sig2'] / d0['max_Sig2'], supp_avg=d1['avg_Sig2'] / max(d0['avg_Sig2'], 1e-300),
               supp100=bool(d1['max_Sig2'] <= 1e-2 * d0['max_Sig2']),
               CH_inf_max=max(s['CH_inf'] for s in snaps), CM_inf_max=max(s['CM_inf'] for s in snaps),
               CH_2_max=max(s['CH_2'] for s in snaps), CM_2_max=max(s['CM_2'] for s in snaps),
               series={k_: [s[k_] for s in snaps] for k_ in ('tau', 'max_Sig2', 'apex_Sig2', 'avg_Sig2', 'f_s', 'f_K',
                                                           'CH_inf', 'CM_inf', 'CH_2', 'CM_2', 'W2_apex', 'max_Omg',
                                                           'v_apex', 'v_median', 'P_spike_h', 'P_spike_fwhm',
                                                           'ePQ1_max', 'x_apex', 'cphi_min', 'Nn_max', 'E_max')})
    # late-time logarithmic slopes d ln Omega_sigma / d ln|H| (last 4 units of tau)
    tt = np.array(out['series']['tau'])
    sel = tt >= tt[-1] - 4.0
    for key in ('max_Sig2', 'apex_Sig2', 'avg_Sig2'):
        yv = np.log(np.maximum(np.array(out['series'][key])[sel], 1e-300))
        out['slope_' + key] = float(np.polyfit(tt[sel], yv, 1)[0]) if sel.sum() >= 3 else None
    if cfg.get('save'):
        J, m = sol.fields(u, tau, full=True)
        CH, CM, Mb, Omg = constraints_point(J, tau, prm, NPB, m)
        np.savez_compressed(os.path.join(CACHE, 'final_%s.npz' % cfg['name']), u=u, th=th, tau=tau, Nn=J['Nn'],
                            Omg=Omg, y2=m['y2'], CH=CH, CM=CM, u0=u0)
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
        out[tt] = u[SP] ** 2 + u[SM] ** 2 + u[SX] ** 2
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
