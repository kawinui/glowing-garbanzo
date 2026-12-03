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
