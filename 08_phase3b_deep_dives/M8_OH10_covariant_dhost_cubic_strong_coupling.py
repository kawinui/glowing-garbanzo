#!/usr/bin/env python3
"""
M8 — OH-10 Deep Dive: Sub-Planckian covariant DHOST class Ia, exact cubic action S3[zeta~], strong-coupling audit at the
gamma-crossing and ekpyrotic bounce matching (Phase 3B, Mission 3)
====================================================================================================================
Conventions (declared once, used everywhere):
  * signature (-,+,+,+);  X = g^{mu nu} phi_mu phi_nu (X < 0 for a timelike gradient);  phi_mu = d_mu phi, phi_{mu nu} = nabla_mu nabla_nu phi
  * covariant action  S = int d^4x sqrt(-g) [ P + Q box(phi) + f R + A1 phi_{mn}phi^{mn} + A2 (box phi)^2 + A3 box(phi) phi^m phi_{mn} phi^n
                                              + A4 phi^m phi_{mr} phi^{rn} phi_n + A5 (phi^m phi_{mn} phi^n)^2 ]
  * c_T = 1 (GW170817) => A1 = A2 = 0;  no GW decay => A3 = 0;  unitary-gauge degeneracy => A4 = 6 f_X^2/f, A5 = 0 (derived below)
  * unitary gauge phi = t/t_B; numerics in units t_B = 1 (H_B = 1/t_B = 1) and M = M_Pl,red = 1 for the CLASSICAL action;
    quantum statements (P_zeta, Lambda_sc) restore mu = M t_B = M/H_B, with E_B^4 = (3/4) M^2 H_B^2  (M7 convention, BG-4)
  * covariant functions as Taylor polynomials in y = X + 1 around the background X = -1:
        P = sum p_n(phi) y^n, Q = sum q_n(phi) y^n, f = 1/2 + sum_{n>=1} f_n(phi) y^n
Parts: 1 covariant -> ADM (SymPy + 40-digit pointwise check), degeneracy, EFT map, background reconstruction
       2 cubic action S3[zeta~] (multilinear Fourier engine, constraint solutions, on-shell reduction), 40-digit covariant
         finite-difference cross-check, exact Laurent audit at t_gamma (contour integrals), IBP-removability and free-function tuning
       3 strong-coupling scales Lambda_a(t), E_B window (H_B and T_b criteria), scalar perturbativity
       4 in-in bispectrum, ekpyrotic -> DHOST -> radiation matching (zeta~, h, chi transfers; Omega_GW with the M7 solver)
       5 observational scorecard (OBSERVATIONAL_BENCHMARKS_2026.md) and convergence
Usage: python M8_OH10_covariant_dhost_cubic_strong_coupling.py [--fast] [--workers N] [--resume]
"""
import argparse
import itertools
import json
import math
import pickle
import sys
import time
import warnings
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RES_DIR = HERE / "results"
CACHE = RES_DIR / "M8_cache"
T_START = time.time()
LOG = []
t = sp.Symbol("t", real=True)
I = sp.I


def V(msg):
    print(msg, flush=True)
    LOG.append(msg)


# =====================================================================================================================
# MULTILINEAR FOURIER ENGINE: fields = sum_a eps_a f_a(t) e^{i k_a.x}; keep each eps_a to first power
# =====================================================================================================================
class ML:
    slots = ()
    kvec = {}

    def __init__(self, c=None):
        self.c = {k: v for k, v in (c or {}).items() if v != 0}

    @classmethod
    def const(cls, x):
        return cls({frozenset(): sp.sympify(x)})

    @classmethod
    def field(cls, name):
        return cls({frozenset([a]): sp.Function(f"{name}{a}", real=True)(t) for a in cls.slots})

    def __add__(self, o):
        o = o if isinstance(o, ML) else ML.const(o)
        c = dict(self.c)
        for k, v in o.c.items():
            c[k] = c.get(k, 0) + v
        return ML(c)

    __radd__ = __add__

    def __neg__(self):
        return ML({k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-(o if isinstance(o, ML) else ML.const(o)))

    def __rsub__(self, o):
        return ML.const(o) - self

    def __mul__(self, o):
        if not isinstance(o, ML):
            o = sp.sympify(o)
            return ML({k: v * o for k, v in self.c.items()})
        c = {}
        for k1, v1 in self.c.items():
            for k2, v2 in o.c.items():
                if k1 & k2:
                    continue
                k = k1 | k2
                c[k] = c.get(k, 0) + v1 * v2
        return ML(c)

    __rmul__ = __mul__

    def dt(self):
        return ML({k: sp.diff(v, t) for k, v in self.c.items()})

    def dx(self, j):
        out = {}
        for k, v in self.c.items():
            if not k:
                continue
            kk = sum(ML.kvec[a][j] for a in k)
            if kk != 0:
                out[k] = I * kk * v
        return ML(out)

    def bg(self):
        return self.c.get(frozenset(), sp.Integer(0))

    def pert(self):
        return ML({k: v for k, v in self.c.items() if k})

    def apply(self, derivs):
        du = self.pert()
        out = ML.const(derivs[0])
        p = ML.const(1)
        for n in range(1, len(ML.slots) + 1):
            p = p * du
            out = out + p * (derivs[n] / sp.factorial(n))
        return out

    def exp(self):
        e0 = sp.exp(self.bg())
        return self.apply([e0] * (len(ML.slots) + 1))

    def powr(self, r):
        u0 = self.bg()
        return self.apply([sp.Mul(*[r - i for i in range(n)]) * u0**(r - n) for n in range(len(ML.slots) + 1)])


def setup(nslots, kvecs):
    ML.slots = tuple(range(1, nslots + 1))
    ML.kvec = kvecs


def poly_y(y, coeffs):
    out = ML()
    pw = ML.const(1)
    for c in coeffs:
        out = out + pw * c
        pw = pw * y
    return out


def unitary_lagrangian(coef, A4A5=None):
    """N sqrt(h) * L_unitary for DHOST with A1 = A2 = A3 = 0 (phi = t), from the 3+1 identities verified in check_covariant_reduction():
       box phi = -A K - V,  phi^m phi_{mr} phi^{rn} phi_n = A^4 Y - A^2 V^2,  (phi^m phi_{mn} phi^n)^2 = A^4 V^2,
       f R ~ f(R3 + K_ij K^ij - K^2) + 4 A V K f_X - 2 A K f_t + 4 A^2 f_X Y  (after the exact integration by parts),
       Q box phi ~ -Q A K + F K + A F_t,  F(t,A) = int_0^A Q(t,-s^2) ds;   A = 1/N, X = -A^2, V = n.dA, Y = a_i a^i, a_i = d_i ln N.
    A4A5 = None -> A4 = 6 f_X^2/f, A5 = 0 (class Ia); otherwise (A4 Taylor coeffs, A5 Taylor coeffs) generic."""
    a = coef["a"]
    H = sp.diff(a, t) / a
    al, ps, ze = ML.field("al"), ML.field("ps"), ML.field("ze")
    N = 1 + al
    Ninv = N.powr(-1)
    e2z = (ze * 2).exp()
    em2z = (ze * (-2)).exp()
    e3z = (ze * 3).exp()
    dps = [ps.dx(j) for j in range(3)]
    dze = [ze.dx(j) for j in range(3)]
    dzdp = sum((dze[j] * dps[j] for j in range(3)), ML())
    DN = [[ps.dx(i).dx(j) - dps[i] * dze[j] - dps[j] * dze[i] + (dzdp if i == j else ML()) for j in range(3)] for i in range(3)]
    hdot = e2z * (H + ze.dt()) * (2 * a**2)
    Kl = [[(Ninv * sp.Rational(1, 2)) * ((hdot if i == j else ML()) - DN[i][j] - DN[j][i]) for j in range(3)] for i in range(3)]
    hinv = em2z * a**(-2)
    Ku = [[hinv * Kl[i][j] for j in range(3)] for i in range(3)]
    K = Ku[0][0] + Ku[1][1] + Ku[2][2]
    KK = sum((Ku[i][j] * Ku[j][i] for i in range(3) for j in range(3)), ML())
    lap = sum((ze.dx(j).dx(j) for j in range(3)), ML())
    gz2 = sum((dze[j] * dze[j] for j in range(3)), ML())
    R3 = em2z * (lap * 4 + gz2 * 2) * (-a**(-2))
    A = Ninv
    Nsh = [hinv * dps[i] for i in range(3)]
    Vv = Ninv * (A.dt() - sum((Nsh[i] * A.dx(i) for i in range(3)), ML()))
    acc = [Ninv * al.dx(i) for i in range(3)]
    Y = hinv * sum((acc[i] * acc[i] for i in range(3)), ML())
    y = 1 - A * A
    P = poly_y(y, coef["p"])
    s, Aa = sp.symbols("s Aa")
    Fpoly = [sp.integrate((1 - s**2)**n, (s, 0, Aa)) for n in range(len(coef["q"]))]

    def polyA(coeffs):
        out = ML()
        for n, c in enumerate(coeffs):
            pl = sp.Poly(Fpoly[n], Aa)
            term = ML()
            for (deg,), cc in pl.terms():
                pw = ML.const(1)
                for _ in range(deg):
                    pw = pw * A
                term = term + pw * cc
            out = out + term * c
        return out
    Qf = poly_y(y, coef["q"])
    F = polyA(coef["q"])
    Ft = polyA([sp.diff(q, t) for q in coef["q"]])
    fc = [sp.Rational(1, 2)] + list(coef["f"][1:])
    f = poly_y(y, fc)
    fX = poly_y(y, [n * fc[n] for n in range(1, len(fc))])
    ft = poly_y(y, [sp.diff(c, t) for c in fc])
    if A4A5 is None:
        A4 = fX * fX * f.powr(-1) * 6
        A5V = ML()
    else:
        A4 = poly_y(y, A4A5[0])
        A5V = poly_y(y, A4A5[1]) * (A * A * A * A * Vv * Vv)
    calL = (P - Qf * A * K + F * K + A * Ft + f * (R3 + KK - K * K) - A * K * ft * 2 + A * Vv * K * fX * 4
            + A * A * fX * Y * 4 + A4 * (A * A * A * A * Y - A * A * Vv * Vv) + A5V)
    return N * e3z * a**3 * calL


def EL(Lag, X):
    return sp.expand(sp.diff(Lag, X) - sp.diff(sp.diff(Lag, sp.diff(X, t)), t) + sp.diff(sp.diff(Lag, sp.diff(X, t, 2)), t, 2))


def generic_coef(nq=4, nf=4, np_=4):
    a = sp.Function("a", positive=True)(t)
    return dict(a=a, p=[sp.Function(f"p{n}")(t) for n in range(np_)], q=[sp.Function(f"q{n}")(t) for n in range(nq)],
                f=[None] + [sp.Function(f"f{n}")(t) for n in range(1, nf)])


# =====================================================================================================================
# PART 1a — covariant -> unitary gauge: pointwise 40-digit check of every 3+1 identity and of the full Lagrangian
# =====================================================================================================================
def check_covariant_reduction():
    """Generic finite-amplitude metric (N, N_i = d_i psi, h_ij = a^2 e^{2 zeta} delta_ij) and generic covariant functions:
    compares sqrt(-g)[P + Q box phi + f R + A4 L4] (Christoffels/Riemann from exact sympy derivatives, mpmath 40 digits)
    with sqrt(-g) L_unitary + d_mu J^mu,  J^mu = sqrt(-g)[2 f (n^mu K - a^mu) - F n^mu]."""
    mp.mp.dps = 40
    x, y, z = sp.symbols("x y z", real=True)
    C4 = [t, x, y, z]
    amp = sp.Rational(3, 20)
    a = (1 + t**2)**sp.Rational(1, 4)
    N = 1 + amp * (sp.sin(x + sp.Rational(3, 10)) * sp.cos(2 * y) * sp.exp(-t**2) + sp.Rational(2, 5) * sp.cos(x - y) * t)
    psi = amp * (sp.cos(x) * sp.sin(y + sp.Rational(1, 5)) * (1 + t) + sp.Rational(1, 2) * sp.sin(2 * x + y) * sp.exp(-t))
    zeta = amp * (sp.sin(x) * sp.sin(y) * sp.cos(t) + sp.Rational(3, 10) * sp.cos(x + 2 * y) * t**2)
    hfac = a**2 * sp.exp(2 * zeta)
    Nl = [sp.diff(psi, x), sp.diff(psi, y), sp.Integer(0)]
    Nu = [Nl[i] / hfac for i in range(3)]
    g = sp.zeros(4, 4)
    g[0, 0] = -N**2 + sum(Nl[i] * Nu[i] for i in range(3))
    for i in range(3):
        g[0, i + 1] = g[i + 1, 0] = Nl[i]
        g[i + 1, i + 1] = hfac
    p_n = [sp.cos(t) / 3, sp.exp(-t**2) / 2, sp.Rational(1, 3) * sp.cos(t), sp.sin(t) / 5]
    q_n = [t / 7, sp.Rational(1, 5) / (1 + t**2), t / (3 + t**2), sp.exp(-t) / 9]
    f_n = [sp.Rational(1, 2), sp.Rational(3, 10) * sp.exp(-t**2), sp.Rational(1, 7) * sp.exp(-t**2 / 2), sp.cos(t) / 11]
    lam = lambda e: sp.lambdify(C4, e, "mpmath")
    gfun = [[lam(g[m, n]) for n in range(4)] for m in range(4)]
    dg = [[[lam(sp.diff(g[m, n], C4[l])) for l in range(4)] for n in range(4)] for m in range(4)]
    ddg = [[[[lam(sp.diff(g[m, n], C4[l], C4[s])) for s in range(4)] for l in range(4)] for n in range(4)] for m in range(4)]
    # ADM side (symbolic)
    X3 = [x, y, z]
    hd = [[g[i + 1, j + 1] for j in range(3)] for i in range(3)]
    hi = [[(1 / hfac if i == j else 0) for j in range(3)] for i in range(3)]
    Gam3 = [[[sum(hi[k][l] * (sp.diff(hd[l][i], X3[j]) + sp.diff(hd[l][j], X3[i]) - sp.diff(hd[i][j], X3[l])) for l in range(3)) / 2
              for j in range(3)] for i in range(3)] for k in range(3)]
    DNs = [[sp.diff(Nl[j], X3[i]) - sum(Gam3[k][i][j] * Nl[k] for k in range(3)) for j in range(3)] for i in range(3)]
    Kl = [[(sp.diff(hd[i][j], t) - DNs[i][j] - DNs[j][i]) / (2 * N) for j in range(3)] for i in range(3)]
    Ku = [[sum(hi[i][k] * Kl[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    K = sum(Ku[i][i] for i in range(3))
    KK = sum(Ku[i][j] * Ku[j][i] for i in range(3) for j in range(3))
    om = sp.log(a) + zeta
    R3 = -sp.exp(-2 * om) * (4 * sum(sp.diff(om, X3[i], 2) for i in range(3)) + 2 * sum(sp.diff(om, X3[i])**2 for i in range(3)))
    A = 1 / N
    accs = [sp.diff(sp.log(N), X3[i]) for i in range(3)]
    Ys = sum(accs[i]**2 for i in range(3)) / hfac
    Vs = (sp.diff(A, t) - sum(Nu[i] * sp.diff(A, X3[i]) for i in range(3))) / N
    sqrtg = N * hfac**sp.Rational(3, 2)
    nu = [1 / N] + [-Nu[i] / N for i in range(3)]
    au = [sp.Integer(0)] + [accs[i] / hfac for i in range(3)]
    div = lambda B: sum(sp.diff(sqrtg * B[m], C4[m]) for m in range(4)) / sqrtg
    Ya = 1 - A**2
    f = sum(f_n[n] * Ya**n for n in range(4)); fX = sum(n * f_n[n] * Ya**(n - 1) for n in range(1, 4))
    ft = sum(sp.diff(f_n[n], t) * Ya**n for n in range(4))
    s, Aa = sp.symbols("s Aa")
    Fpoly = sum(q_n[n] * sp.integrate((1 - s**2)**n, (s, 0, Aa)) for n in range(4))
    Fv = Fpoly.subs(Aa, A); Ftv = sp.diff(Fpoly, t).subs(Aa, A)
    Pv = sum(p_n[n] * Ya**n for n in range(4)); Qv = sum(q_n[n] * Ya**n for n in range(4))
    Lpost = sqrtg * (Pv - Qv * A * K + Fv * K + A * Ftv + f * (R3 + KK - K**2) - 2 * A * K * ft + 4 * A * Vs * K * fX
                     + 4 * A**2 * fX * Ys + 6 * fX**2 / f * (A**4 * Ys - A**2 * Vs**2))
    J = [sqrtg * (2 * f * (nu[m] * K - au[m]) - Fv * nu[m]) for m in range(4)]
    S = dict(K=lam(K), KK=lam(KK), R3=lam(R3), A=lam(A), V=lam(Vs), Y=lam(Ys), divnK=lam(div([nu[m] * K for m in range(4)])),
             diva=lam(div(au)), Lpost=lam(Lpost), divJ=lam(sum(sp.diff(J[m], C4[m]) for m in range(4))), sqrtg=lam(sqrtg),
             P=lam(Pv), Q=lam(Qv), f=lam(f), fX=lam(fX))
    rows = []
    for pt in ([mp.mpf("0.37"), mp.mpf("0.81"), mp.mpf("-0.44"), 0], [mp.mpf("-1.2"), mp.mpf("2.1"), mp.mpf("0.3"), 0],
               [mp.mpf("0.05"), mp.mpf("-0.7"), mp.mpf("1.9"), 0], [mp.mpf("-0.574"), mp.mpf("1.3"), mp.mpf("-2.2"), 0]):
        G = mp.matrix(4, 4)
        for m in range(4):
            for n in range(4):
                G[m, n] = gfun[m][n](*pt)
        Gi = G**-1
        Dd = [[[dg[m][n][l](*pt) for l in range(4)] for n in range(4)] for m in range(4)]
        DD = [[[[ddg[m][n][l][s_](*pt) for s_ in range(4)] for l in range(4)] for n in range(4)] for m in range(4)]
        low = [[[(Dd[s_][n][m] + Dd[s_][m][n] - Dd[m][n][s_]) / 2 for n in range(4)] for m in range(4)] for s_ in range(4)]
        Gam = [[[sum(Gi[l, s_] * low[s_][m][n] for s_ in range(4)) for n in range(4)] for m in range(4)] for l in range(4)]
        dGi = [[[-sum(Gi[l, a_] * Dd[a_][b_][r] * Gi[b_, s_] for a_ in range(4) for b_ in range(4)) for r in range(4)] for s_ in range(4)] for l in range(4)]
        dlow = [[[[(DD[s_][n][m][r] + DD[s_][m][n][r] - DD[m][n][s_][r]) / 2 for r in range(4)] for n in range(4)] for m in range(4)] for s_ in range(4)]
        dGam = [[[[sum(dGi[l][s_][r] * low[s_][m][n] + Gi[l, s_] * dlow[s_][m][n][r] for s_ in range(4)) for r in range(4)] for n in range(4)] for m in range(4)] for l in range(4)]
        R = 0
        for m in range(4):
            for n in range(4):
                Ric = 0
                for l in range(4):
                    Ric += dGam[l][m][n][l] - dGam[l][m][l][n]
                    for s_ in range(4):
                        Ric += Gam[l][l][s_] * Gam[s_][m][n] - Gam[l][n][s_] * Gam[s_][m][l]
                R += Gi[m, n] * Ric
        phimn = [[-Gam[0][m][n] for n in range(4)] for m in range(4)]
        box = sum(Gi[m, n] * phimn[m][n] for m in range(4) for n in range(4))
        v = [sum(Gi[m, 0] * phimn[m][n] for m in range(4)) for n in range(4)]
        vu = [sum(Gi[n, r] * v[r] for r in range(4)) for n in range(4)]
        L4 = sum(v[n] * vu[n] for n in range(4))
        L5 = sum(v[n] * Gi[n, 0] for n in range(4))**2
        ev = {k_: f_(*pt) for k_, f_ in S.items()}
        A_, K_, V_ = ev["A"], ev["K"], ev["V"]
        sq = mp.sqrt(-mp.det(G))
        Lcov = sq * (ev["P"] + ev["Q"] * box + ev["f"] * R + 6 * ev["fX"]**2 / ev["f"] * L4)
        row = dict(t=float(pt[0]), R_identity=abs(R - (ev["R3"] + ev["KK"] - K_**2 + 2 * ev["divnK"] - 2 * ev["diva"])),
                   box_identity=abs(box + A_ * K_ + V_), L4_identity=abs(L4 - (A_**4 * ev["Y"] - A_**2 * V_**2)),
                   L5_identity=abs(L5 - A_**4 * V_**2), X_identity=abs(Gi[0, 0] + A_**2), sqrtg=abs(sq - ev["sqrtg"]),
                   full_Lagrangian=abs(Lcov - ev["Lpost"] - ev["divJ"]), Lcov=Lcov)
        rows.append({k_: (float(v_) if k_ != "t" else v_) for k_, v_ in row.items()})
        worst = max(v_ for k_, v_ in row.items() if k_ not in ("t", "Lcov"))
        assert worst < 1e-30, row
    V("[M8-S1 VERIFIED] covariant -> unitary gauge (phi = t), generic finite-amplitude metric, mpmath 40 digits at 4 points:")
    V("   R = R3 + K_ijK^ij - K^2 + 2 nabla(n K) - 2 nabla.a ;  box phi = -A K - V ;  phi.phi_mr.phi^rn.phi_n = A^4 Y - A^2 V^2 ;")
    V("   (phi^m phi_mn phi^n)^2 = A^4 V^2 ;  X = -A^2 ;  sqrt(-g) L_cov = sqrt(-g) L_unitary + d_mu J^mu   (max residual "
      f"{max(max(v_ for k_, v_ in r.items() if k_ not in ('t', 'Lcov')) for r in rows):.1e})")
    return rows


# =====================================================================================================================
# PART 1b — degeneracy (unitary gauge) and tensor speed
# =====================================================================================================================
def derive_degeneracy():
    k = sp.Symbol("k", positive=True)
    setup(2, {1: (k, 0, 0), 2: (-k, 0, 0)})
    coef = generic_coef()
    a40, a41, a50 = sp.Function("a40")(t), sp.Function("a41")(t), sp.Function("a50")(t)
    L = unitary_lagrangian(coef, A4A5=([a40, a41], [a50]))
    L2 = sp.expand(L.c.get(frozenset([1, 2]), 0))
    al = [sp.Function(f"al{i}", real=True)(t) for i in (1, 2)]
    ze = [sp.Function(f"ze{i}", real=True)(t) for i in (1, 2)]
    ad = [sp.diff(v, t) for v in al]; zd = [sp.diff(v, t) for v in ze]
    Az = L2.coeff(zd[0]).coeff(zd[1]); Aa = L2.coeff(ad[0]).coeff(ad[1]); Bx = L2.coeff(zd[0]).coeff(ad[1])
    det = sp.factor(sp.simplify(Az * Aa - Bx**2))
    f1 = coef["f"][1]
    sol_D1 = sp.solve(det, a40)
    V(f"[M8-S1 VERIFIED] unitary-gauge kinetic matrix of (zeta_dot, N_dot): det = {det} ;  D1 (degeneracy): A4|_bg - A5|_bg = 12 f1^2 = 6 f_X^2/f")
    # tensor: K_ij K^ij coefficient f + A1 A^2 vs gradient coefficient f -> c_T^2 = f/(f - A1 X) (A1 = 0 here: c_T = 1 exactly)
    A1s, fs, Xs = sp.symbols("A1 f X")
    cT2 = fs / (fs - A1s * Xs)
    assert sp.simplify(cT2.subs(A1s, 0) - 1) == 0
    V("[M8-S1 VERIFIED] tensor sector: (f - A1 X)/4 hdot^2 - f/4 (dh)^2/a^2  => c_T^2 = f/(f - A1 X);  A1 = 0 => c_T = 1 for all t, X")
    return dict(det=str(det), D1=str(sol_D1))


# =====================================================================================================================
# PART 1c — background equations, quadratic action, EFT (LMNV) map with DHOST-Ia / GW170817 / no-decay relations
# =====================================================================================================================
def derive_quadratic():
    T0 = time.time()
    coef = generic_coef()
    a = coef["a"]; f1 = coef["f"][1]
    # background: k = 0 tadpoles
    setup(1, {1: (0, 0, 0)})
    Lb = unitary_lagrangian(coef)
    L1 = sp.expand(Lb.c.get(frozenset([1]), 0))
    EN = sp.simplify(EL(L1, sp.Function("al1", real=True)(t)) / a**3)
    Ez = sp.simplify(EL(L1, sp.Function("ze1", real=True)(t)) / a**3)
    V(f"[M8-S1] background (tadpoles): E_N = {EN} = 0 ;  E_zeta = {Ez} = 0")
    bgsol = sp.solve([EN, Ez], [coef["p"][0], coef["p"][1]], dict=True)[0]
    bgsub = {coef["q"][0]: 0}
    bgsub.update({kk: sp.simplify(v.subs(coef["q"][0], 0).doit()) for kk, v in bgsol.items()})
    V("   q0 enters only through d(q0)/dt together with p0 (q0(phi) box phi = -q0' X up to a total derivative) => q0 = 0 w.l.o.g.")
    # quadratic action, slots (k, -k)
    k = sp.Symbol("k", positive=True)
    setup(2, {1: (k, 0, 0), 2: (-k, 0, 0)})
    L = unitary_lagrangian(coef)
    L2 = sp.expand(L.c.get(frozenset([1, 2]), 0))
    F = {nm: [sp.Function(f"{nm}{i}", real=True)(t) for i in (1, 2)] for nm in ("al", "ps", "ze")}
    zt = [sp.Function(f"zt{i}", real=True)(t) for i in (1, 2)]
    b1 = sp.Symbol("b1")
    L2c = sp.expand(L2.subs({F["ze"][i]: zt[i] + b1 * F["al"][i] for i in range(2)}).doit())
    cc = sp.factor(L2c.coeff(sp.diff(F["al"][0], t)).coeff(sp.diff(F["al"][1], t)))
    b1sol = sp.solve(cc, b1)
    assert len(b1sol) == 1
    beta1 = b1sol[0]
    V(f"[M8-S1 VERIFIED] coefficient of N_dot^2 after zeta = zeta~ + b1 delta N: {cc}  => degenerate (perfect square), beta_1 = {beta1}")
    L2r = sp.expand(L2.subs({F["ze"][i]: zt[i] + beta1 * F["al"][i] for i in range(2)}).doit())    # time-dependent beta_1(t)
    Eps = EL(L2r, F["ps"][1]); Eal = EL(L2r, F["al"][1])
    assert not Eps.has(sp.diff(F["al"][0], t)) and not Eal.has(sp.diff(F["ps"][0], t)) and not Eal.has(sp.diff(F["al"][0], t))
    Th = sp.Function("Th")(t)
    alcoef = sp.solve(Eps, F["al"][0])[0] / sp.diff(zt[0], t)
    q1sol = sp.simplify(sp.solve(sp.Eq(1 / alcoef, Th), coef["q"][1])[0])
    V(f"[M8-S1 VERIFIED] momentum constraint: zeta~_dot = Theta~ delta N with Theta~ = H(1 + 2 f1) - q1  (=> q1 = {q1sol})")
    def bs(e):
        e = e.subs(bgsub).doit()
        return sp.expand(e.subs(coef["q"][1], q1sol).doit())
    Eps2, Eal2, L2b = bs(Eps), bs(Eal), bs(L2r)
    alsol = sp.solve(Eps2, F["al"][0])[0]
    pssol = sp.simplify(sp.solve(Eal2.subs(F["al"][0], alsol).doit(), F["ps"][0])[0])
    Lred = sp.expand(L2b.subs({F["al"][0]: sp.diff(zt[0], t) / Th, F["al"][1]: sp.diff(zt[1], t) / Th}).doit())
    Lred = sp.expand(Lred.subs({F["ps"][0]: pssol, F["ps"][1]: pssol.subs(zt[0], zt[1])}).doit())
    Ered = EL(Lred, zt[1]); z = zt[0]
    assert sp.simplify(Ered.coeff(sp.diff(z, t, 3))) == 0 and sp.simplify(Ered.coeff(sp.diff(z, t, 4))) == 0
    GS = sp.simplify(-Ered.coeff(sp.diff(z, t, 2)) / (2 * a**3))
    FS = sp.simplify(-Ered.subs({sp.diff(z, t, n): 0 for n in (1, 2, 3, 4)}).coeff(z) / (2 * a * k**2))
    assert not GS.has(k) and not FS.has(k)
    c1 = Ered.coeff(sp.diff(z, t)).subs({sp.diff(z, t, n): 0 for n in (2, 3, 4)})
    assert sp.simplify(c1 + 2 * sp.diff(a**3 * GS, t)) == 0
    Nn = 1 + 2 * f1
    assert sp.simplify(FS - (sp.diff(a * Nn / Th, t) / a - 1)) == 0
    V("[M8-S1 VERIFIED] zeta~ action  S2 = int a^3 [G_S zeta~_dot^2 - F_S (d zeta~)^2/a^2]  (no zeta~'''', no k^2 zeta~_dot^2, no mass term)")
    V(f"   F_S = (1/a) d/dt[a N/Theta~] - 1 with N = 1 + 2 f1 = 1 - beta_1 (residual 0);  G_S = {GS}")
    # EFT (LMNV) matching by equality of Euler-Lagrange operators
    Lmine = sp.expand(L2.subs(bgsub).doit())
    al, ps, ze = ML.field("al"), ML.field("ps"), ML.field("ze")
    H = sp.diff(a, t) / a
    N = 1 + al; Ninv = N.powr(-1)
    e2z = (ze * 2).exp(); em2z = (ze * (-2)).exp(); e3z = (ze * 3).exp()
    dps = [ps.dx(j) for j in range(3)]; dze = [ze.dx(j) for j in range(3)]
    dzdp = sum((dze[j] * dps[j] for j in range(3)), ML())
    DN = [[ps.dx(i).dx(j) - dps[i] * dze[j] - dps[j] * dze[i] + (dzdp if i == j else ML()) for j in range(3)] for i in range(3)]
    hdot = e2z * (H + ze.dt()) * (2 * a**2)
    Kl = [[(Ninv * sp.Rational(1, 2)) * ((hdot if i == j else ML()) - DN[i][j] - DN[j][i]) for j in range(3)] for i in range(3)]
    Ku = [[em2z * a**(-2) * Kl[i][j] for j in range(3)] for i in range(3)]
    lin = lambda m: ML({kk: v for kk, v in m.c.items() if len(kk) == 1})
    dKu = [[lin(Ku[i][j]) for j in range(3)] for i in range(3)]
    dK = dKu[0][0] + dKu[1][1] + dKu[2][2]
    dKK = sum((dKu[i][j] * dKu[j][i] for i in range(3) for j in range(3)), ML())
    lap = sum((ze.dx(j).dx(j) for j in range(3)), ML()); gz2 = sum((dze[j] * dze[j] for j in range(3)), ML())
    sqhR = e3z * em2z * (lap * 2 + gz2) * (-2 * a)
    R1 = lin(em2z * (lap * 4 + gz2 * 2) * (-a**(-2)))
    names = ["aK", "aB", "aL", "aT", "aH", "b1", "b2", "b3"]
    U = {n: sp.Function(n)(t) for n in names}
    twoR = ML({kk: v for kk, v in sqhR.c.items() if len(kk) == 2}) * (a**-3)
    Ltpl = (dKK - dK * dK * (1 + 2 * U["aL"] / 3) + twoR * (1 + U["aT"]) + al * al * (H**2 * U["aK"]) + dK * al * (4 * H * U["aB"])
            + R1 * al * (1 + U["aH"]) + dK * al.dt() * (4 * U["b1"]) + al.dt() * al.dt() * U["b2"]
            + sum((al.dx(j) * al.dx(j) for j in range(3)), ML()) * (U["b3"] / a**2)) * (a**3 / 2)
    Ltpl = sp.expand(Ltpl.c.get(frozenset([1, 2]), 0))
    eqs = []
    for nm in ("al", "ps", "ze"):
        d = sp.expand(EL(Lmine, F[nm][1]) - EL(Ltpl, F[nm][1]))
        for src in ("al", "ps", "ze"):
            for n in (4, 3, 2, 1, 0):
                dd = sp.diff(F[src][0], t, n) if n else F[src][0]
                c = d.coeff(dd); d = sp.expand(d - c * dd)
                if c != 0:
                    eqs += [sp.expand(kp) for kp in sp.Poly(sp.expand(c), k).all_coeffs() if kp != 0]
        assert d == 0
    sol = {}
    rem = list(eqs)
    for _ in range(8):
        new = []
        for e in rem:
            e2 = sp.expand(e.subs(sol).doit())
            if e2 == 0:
                continue
            unk = [U[n] for n in names if e2.has(U[n]) and U[n] not in sol]
            if len(unk) == 1 and not any(e2.has(sp.diff(unk[0], t, m)) for m in (1, 2, 3)):
                s_ = sp.solve(e2, unk[0])
                if s_:
                    sol[unk[0]] = sp.simplify(s_[0]); continue
            new.append(e2)
        rem = new
        if not rem:
            break
    assert all(sp.simplify(e.subs(sol).doit()) == 0 for e in rem)
    eft = {n: sp.simplify(sol[U[n]]) for n in names}
    rel = dict(alpha_L=eft["aL"], alpha_T=eft["aT"], alpha_H_plus_2beta1=sp.simplify(eft["aH"] + 2 * eft["b1"]),
               beta2_plus_6beta1sq=sp.simplify(eft["b2"] + 6 * eft["b1"]**2),
               beta3_relation=sp.simplify(eft["b3"] + 2 * eft["b1"] * (2 * (1 + eft["aH"]) + eft["b1"] * (1 + eft["aT"]))),
               beta1_matches_redefinition=sp.simplify(eft["b1"] - beta1))
    assert all(v == 0 for v in rel.values()), rel
    V("[M8-S1 VERIFIED] EFT map (LMNV quadratic action reproduced exactly, Euler-Lagrange operators identical):")
    for n in names:
        V(f"   {n} = {eft[n]}")
    V("   alpha_L = 0, alpha_T = 0 (GW170817), alpha_H + 2 beta_1 = 0 (no GW decay), beta_2 = -6 beta_1^2, beta_3 = -2 beta_1[2(1+alpha_H)+beta_1(1+alpha_T)]  (all residual 0)")
    # M2a's A_zeta formula with these alphas
    aB, aK, bb1 = eft["aB"], eft["aK"], eft["b1"]
    Th_m2a = sp.simplify(H * (1 + aB) - sp.diff(bb1, t))
    assert sp.simplify(Th_m2a - (H * (1 + 2 * f1) - coef["q"][1])) == 0
    Azeta = ((aK + 6 * aB**2) * H**2 - 6 / a**3 * sp.diff(a**3 * aB * H * bb1, t)) / Th**2
    chk = sp.simplify((Azeta - 2 * GS).subs(coef["q"][1], q1sol).subs(bgsub).doit())
    assert chk == 0, chk
    V("[M8-S1 VERIFIED] M2a formulas recovered from the covariant action: Theta~ = H(1+alpha_B) - beta1_dot and "
      "A_zeta = [(alpha_K+6alpha_B^2)H^2 - (6/a^3)(a^3 alpha_B H beta1)']/Theta~^2 = 2 G_S (residual 0)")
    V(f"   [derivation time {time.time()-T0:.1f}s]")
    return dict(GS=GS, FS=FS, q1sol=q1sol, pssol=pssol, bgsub=bgsub, beta1=beta1, Lred=Lred, eft=eft, EN=EN, Ez=Ez, coef=coef)


# =====================================================================================================================
# PART 1d — explicit covariant functions for the M2a bounce; full nonlinear background check (incl. phi-EOM)
# =====================================================================================================================
TS = sp.Symbol("t", real=True)


def m2a_closed_forms(Q, extra=None):
    """M2a: a = (1+t^2)^{1/4}, Theta~ = H + e^{-4t^2/9}/4, G_S = F_S = (2t^2+1)/(t^2+1);  N = 2 t Theta~ (exact: a(1+F_S) = d/dt[2 t a])."""
    s = TS
    a = (1 + s**2)**sp.Rational(1, 4)
    H = sp.diff(a, s) / a
    Th = H + sp.exp(-4 * s**2 / 9) / 4
    GSt = (2 * s**2 + 1) / (1 + s**2)
    Nn = 2 * s * Th
    f1 = (Nn - 1) / 2
    cf = dict(a=a, H=H, Th=Th, GS=GSt, N=Nn, f1=f1, f2=sp.Integer(0), f3=sp.Integer(0), q2=sp.Integer(0), q3=sp.Integer(0), p3=sp.Integer(0))
    if extra:
        cf.update(extra)
    return cf


def covariant_from_closed(Q, cf):
    """p0, p1, p2, q1 (q0 = 0) from the background equations, Theta~ and G_S."""
    coef = Q["coef"]
    s = TS
    rep = {coef["a"]: cf["a"], coef["f"][1]: cf["f1"], coef["f"][2]: cf["f2"], coef["f"][3]: cf["f3"],
           coef["q"][2]: cf["q2"], coef["q"][3]: cf["q3"], coef["p"][3]: cf["p3"], sp.Function("Th")(t): cf["Th"]}
    def cl(e):
        return e.subs(rep).doit().subs(t, s)
    q1 = sp.simplify(cl(Q["q1sol"]))
    p0 = sp.simplify(cl(Q["bgsub"][coef["p"][0]]))
    p1 = sp.simplify(cl(Q["bgsub"][coef["p"][1]].subs(coef["q"][1], Q["q1sol"])))
    P2 = sp.Symbol("P2")
    GSe = cl(Q["GS"].subs(coef["p"][2], P2))
    cP = sp.diff(GSe, P2)
    assert sp.simplify(sp.diff(cP, P2)) == 0
    p2 = (cf["GS"] - GSe.subs(P2, 0)) / cP          # linear, kept unsimplified (no exp(+8 t^2) cancellations)
    return dict(p0=p0, p1=p1, p2=p2, p3=cf["p3"], q0=sp.Integer(0), q1=q1, q2=cf["q2"], q3=cf["q3"], f1=cf["f1"], f2=cf["f2"], f3=cf["f3"])


def background_check(cov, cf, label):
    """minisuperspace Lagrangian of the COVARIANT theory with N(t), a(t), phi(t) free; Euler-Lagrange equations evaluated on
    N = 1, phi = t, a = a(t) at 40 digits (Friedmann, Raychaudhuri/a-equation and the phi-EOM)."""
    mp.mp.dps = 40
    x = sp.Symbol("x", real=True)
    N = sp.Function("N", positive=True)(t); a = sp.Function("a", positive=True)(t); ph = sp.Function("phi")(t)
    at = lambda e: e.subs(TS, x).subs(x, ph)
    A = sp.diff(ph, t) / N
    Y = 1 - A**2
    pn = [cov["p0"], cov["p1"], cov["p2"], cov["p3"]]; qn = [cov["q0"], cov["q1"], cov["q2"], cov["q3"]]
    fn = [sp.Rational(1, 2), cov["f1"], cov["f2"], cov["f3"]]
    P = sum(at(pn[n]) * Y**n for n in range(4)); Qv = sum(at(qn[n]) * Y**n for n in range(4))
    s, Aa = sp.symbols("s Aa")
    Fx = sum(qn[n].subs(TS, x) * sp.integrate((1 - s**2)**n, (s, 0, Aa)) for n in range(4))
    F = Fx.subs(x, ph).subs(Aa, A); Fphi = sp.diff(Fx, x).subs(x, ph).subs(Aa, A)
    yy = sp.Symbol("yy")
    fy = sum(fn[n].subs(TS, x) * yy**n for n in range(4)) if True else None
    f = fy.subs(x, ph).subs(yy, Y); fX = sp.diff(fy, yy).subs(x, ph).subs(yy, Y); fphi = sp.diff(fy, x).subs(x, ph).subs(yy, Y)
    H = sp.diff(a, t) / a
    K = 3 * H / N; KK = 3 * (H / N)**2
    Vv = sp.diff(A, t) / N
    L = N * a**3 * (P - Qv * A * K + F * K + A * Fphi + f * (KK - K**2) - 2 * A * K * fphi + 4 * A * Vv * K * fX - 6 * fX**2 / f * A**2 * Vv**2)
    out = {}
    for nm, q in (("Friedmann (N)", N), ("a-equation", a), ("phi-EOM", ph)):
        E = (sp.diff(L, q) - sp.diff(sp.diff(L, sp.diff(q, t)), t) + sp.diff(sp.diff(L, sp.diff(q, t, 2)), t, 2))
        E = E.subs({ph: t, N: 1}).doit().subs(a, cf["a"].subs(TS, t)).doit()
        fE = sp.lambdify(t, E, "mpmath")
        vals = [abs(fE(mp.mpf(tv))) for tv in ("-7.3", "-2.1", "-0.5742", "-0.3", "0", "0.4", "1.7", "6.2")]
        out[nm] = float(max(vals))
        assert out[nm] < 1e-30, (nm, out[nm])
    V(f"[M8-S1 VERIFIED] {label}: covariant minisuperspace equations on (N=1, phi=t, a(t)) at 40 digits, 8 times incl. t=0 and t_gamma: "
      + ", ".join(f"{k_} {v_:.1e}" for k_, v_ in out.items()))
    return out


def covariant_table(cov, cf, tgam):
    """values of the covariant coefficient functions; asymptotics |t| -> infinity (GR recovery)."""
    mp.mp.dps = 30
    rows = []
    fl = {k_: sp.lambdify(TS, v_, "mpmath") for k_, v_ in cov.items()}
    A4 = 6 * cov["f1"]**2 / sp.Rational(1, 2)
    fA4 = sp.lambdify(TS, A4, "mpmath")
    for tv in (-10, -3, float(tgam), -0.3, 0, 0.3, 1, 3, 10):
        r = dict(t=tv)
        for k_ in ("p0", "p1", "p2", "q1", "f1"):
            r[k_] = float(fl[k_](mp.mpf(tv)))
        r["A4"] = float(fA4(mp.mpf(tv)))
        rows.append(r)
    asym = {}
    for k_ in ("p0", "p1", "p2", "q1", "f1"):
        e = cov[k_]
        lead_p = sp.limit(e * TS**2, TS, sp.oo); lead_m = sp.limit(e * TS**2, TS, -sp.oo)
        asym[k_] = dict(t2_times_value_plus=str(sp.nsimplify(lead_p)), t2_times_value_minus=str(sp.nsimplify(lead_m)))
    return rows, asym


# =====================================================================================================================
# PART 2a — exact cubic action S3[zeta~]: multilinear expansion on a closed triangle, linear constraint solutions,
#           on-shell reduction (zeta~'' from the linear EOM), classification by leg pattern; code generation
# =====================================================================================================================
BG_NAMES = ["a", "Th", "GS", "f1", "f2", "f3", "q2", "q3", "p3"]


def derive_cubic(Q):
    T0 = time.time()
    coef = Q["coef"]; a = coef["a"]; fn = coef["f"]; pn = coef["p"]; qn = coef["q"]
    H = sp.diff(a, t) / a
    k1, k2c, k2s = sp.symbols("k1 k2c k2s", real=True)
    kv = {1: (k1, 0, 0), 2: (k2c, k2s, 0), 3: (-k1 - k2c, -k2s, 0)}
    setup(3, kv)
    L = unitary_lagrangian(coef)
    L3 = L.c.get(frozenset([1, 2, 3]), 0)
    Th = sp.Function("Th")(t); GS = sp.Function("GS")(t)
    q1sol = H * (1 + 2 * fn[1]) - Th
    L3 = sp.expand(sp.expand(L3.subs(Q["bgsub"]).doit()).subs(qn[1], q1sol).doit())
    zt = {a_: sp.Function(f"zt{a_}", real=True)(t) for a_ in (1, 2, 3)}
    ksq = {a_: sum(c**2 for c in kv[a_]) for a_ in (1, 2, 3)}
    ztq, kq = sp.Function("zt1", real=True)(t), sp.Symbol("k", positive=True)
    Xi = sp.simplify(sp.expand(Q["pssol"] * kq**2).coeff(sp.diff(ztq, t)))
    Zc = sp.simplify(sp.expand(Q["pssol"]).coeff(ztq))
    assert sp.simplify(Zc + (1 + 2 * fn[1]) / Th) == 0
    assert sp.simplify(Xi + a**2 * Q["GS"]) == 0
    V("[M8-S2 VERIFIED] linear constraint solutions: delta N = zeta~'/Theta~,  psi = -(N/Theta~) zeta~ - a^2 G_S d^{-2} zeta~'  (residual 0)")
    b1 = Q["beta1"]
    sub = {}
    for a_ in (1, 2, 3):
        alv = sp.diff(zt[a_], t) / Th
        sub[sp.Function(f"al{a_}", real=True)(t)] = alv
        sub[sp.Function(f"ze{a_}", real=True)(t)] = zt[a_] + b1 * alv
        sub[sp.Function(f"ps{a_}", real=True)(t)] = Zc * zt[a_] + Xi * sp.diff(zt[a_], t) / ksq[a_]
    L3s = sp.expand(L3.subs(sub).doit())
    p2sol = sp.solve(sp.Eq(Q["GS"], GS), pn[2])[0]
    L3g = sp.expand(L3s.subs(pn[2], p2sol).doit())
    V(f"[M8-S2] cubic Lagrangian on a closed triangle with the linear constraint solutions: {len(sp.Add.make_args(L3g))} terms "
      f"(delta N = zeta~'/Theta~, zeta = zeta~ + beta1 delta N, psi = -(N/Theta~) zeta~ + Xi zeta~'/k^2)  [{time.time()-T0:.0f}s]")
    FSexpr = sp.diff(a * (1 + 2 * fn[1]) / Th, t) / a - 1
    rep = {}
    for a_ in (1, 2, 3):
        zdd = -(3 * H + sp.diff(GS, t) / GS) * sp.diff(zt[a_], t) - (FSexpr / GS) * ksq[a_] / a**2 * zt[a_]
        rep[sp.diff(zt[a_], t, 3)] = sp.diff(zdd, t).subs(sp.diff(zt[a_], t, 2), zdd)
        rep[sp.diff(zt[a_], t, 2)] = zdd
    L3r = L3g
    for kk in sorted(rep.keys(), key=lambda d: -d.derivative_count):
        L3r = L3r.subs(kk, rep[kk])
    L3r = sp.expand(L3r)
    coefs = {}
    for term in sp.Add.make_args(L3r):
        pat, c = [], term
        for a_ in (1, 2, 3):
            d1 = sp.diff(zt[a_], t)
            if term.has(d1):
                pat.append(1); c = c / d1
            else:
                assert term.has(zt[a_]); pat.append(0); c = c / zt[a_]
        c = sp.expand(c)
        assert not any(c.has(zt[a_]) for a_ in (1, 2, 3))
        coefs[tuple(pat)] = coefs.get(tuple(pat), 0) + c
    V(f"[M8-S2] on-shell cubic vertex (zeta~'' eliminated with the linear EOM = field redefinition): "
      f"{ {p: len(sp.Add.make_args(c)) for p, c in sorted(coefs.items())} } terms per leg pattern  [{time.time()-T0:.0f}s]")
    # code generation (pure arithmetic in background derivatives -> works for mpmath and numpy)
    funcs = {n: sp.Function(n)(t) for n in BG_NAMES}; funcs["a"] = a
    maxd = 4
    xmap = {}
    for n, F_ in funcs.items():
        for d in range(maxd, -1, -1):
            xmap[sp.diff(F_, t, d) if d else F_] = sp.Symbol(f"{n}_{d}")
    def symbolize(e):
        return e.xreplace(xmap)          # top-down: Derivative(f(t), t) is replaced before f(t)
    CACHE.mkdir(parents=True, exist_ok=True)
    lines = ["# auto-generated by M8_OH10 (on-shell cubic vertex, leg patterns)", "def vertex(B, k1, k2c, k2s):",
             "    " + "; ".join(f"{n}_{d} = B['{n}_{d}']" for n in BG_NAMES for d in range(maxd + 1)), "    out = {}"]
    for pat, c in coefs.items():
        cs = symbolize(c)
        assert not cs.has(t)
        lines.append(f"    out[{pat}] = {sp.pycode(cs, fully_qualified_modules=False)}")
    lines.append("    return out")
    # unreduced vertex for the covariant finite-difference test (legs carry zeta~, zeta~', zeta~'')
    zmap = {}
    for a_ in (1, 2, 3):
        for d in (2, 1, 0):
            zmap[sp.diff(zt[a_], t, d) if d else zt[a_]] = sp.Symbol(f"Z{a_}_{d}")
    Lu = symbolize(L3g.xreplace(zmap))
    lines += ["def vertex_unreduced(B, Zl, k1, k2c, k2s):",
              "    " + "; ".join(f"{n}_{d} = B['{n}_{d}']" for n in BG_NAMES for d in range(maxd + 1)),
              "    " + "; ".join(f"Z{a_}_{d} = Zl[{a_ - 1}][{d}]" for a_ in (1, 2, 3) for d in range(3)),
              f"    return {sp.pycode(Lu, fully_qualified_modules=False)}"]
    (CACHE / "M8_vertex_gen.py").write_text("\n".join(lines) + "\n")
    V(f"[M8-S2] vertex code generated ({sum(len(l) for l in lines)/1e3:.0f} kB)  [{time.time()-T0:.0f}s]")
    return dict(Xi=Xi, Zc=Zc, npat={str(p): len(sp.Add.make_args(c)) for p, c in coefs.items()}, nterms_unreduced=len(sp.Add.make_args(L3g)))


def load_vertex():
    sys.path.insert(0, str(CACHE))
    import importlib
    if "M8_vertex_gen" in sys.modules:
        return importlib.reload(sys.modules["M8_vertex_gen"])
    return importlib.import_module("M8_vertex_gen")


# =====================================================================================================================
# PART 2b — independent nonlinear cross-check: covariant action at 40 digits on the perturbed metric, finite differences in eps
# =====================================================================================================================
_FD = {}


def _fd_point(job):
    tv, wt, e_ = job
    gf, dg, ddg, cov_l, Ns = _FD["gf"], _FD["dg"], _FD["ddg"], _FD["cov"], _FD["Ns"]
    mp.mp.dps = 50
    tot = 0
    for i in range(Ns):
        for j in range(Ns):
            args = [tv, 2 * mp.pi * i / Ns, 2 * mp.pi * j / Ns, 0, e_]
            G = mp.matrix(4, 4)
            for m in range(4):
                for n in range(4):
                    G[m, n] = gf[m][n](*args)
            Gi = G**-1
            Dd = [[[dg[m][n][l](*args) for l in range(4)] for n in range(4)] for m in range(4)]
            DD = [[[[ddg[m][n][l][s](*args) for s in range(4)] for l in range(4)] for n in range(4)] for m in range(4)]
            low = [[[(Dd[s][n][m] + Dd[s][m][n] - Dd[m][n][s]) / 2 for n in range(4)] for m in range(4)] for s in range(4)]
            Gam = [[[sum(Gi[l, s] * low[s][m][n] for s in range(4)) for n in range(4)] for m in range(4)] for l in range(4)]
            dGi = [[[-sum(Gi[l, a_] * Dd[a_][b_][r] * Gi[b_, s] for a_ in range(4) for b_ in range(4)) for r in range(4)] for s in range(4)] for l in range(4)]
            dlow = [[[[(DD[s][n][m][r] + DD[s][m][n][r] - DD[m][n][s][r]) / 2 for r in range(4)] for n in range(4)] for m in range(4)] for s in range(4)]
            dGam = [[[[sum(dGi[l][s][r] * low[s][m][n] + Gi[l, s] * dlow[s][m][n][r] for s in range(4)) for r in range(4)] for n in range(4)] for m in range(4)] for l in range(4)]
            R = 0
            for m in range(4):
                for n in range(4):
                    Ric = 0
                    for l in range(4):
                        Ric += dGam[l][m][n][l] - dGam[l][m][l][n]
                        for s in range(4):
                            Ric += Gam[l][l][s] * Gam[s][m][n] - Gam[l][n][s] * Gam[s][m][l]
                    R += Gi[m, n] * Ric
            phimn = [[-Gam[0][m][n] for n in range(4)] for m in range(4)]
            box = sum(Gi[m, n] * phimn[m][n] for m in range(4) for n in range(4))
            v = [sum(Gi[m, 0] * phimn[m][n] for m in range(4)) for n in range(4)]
            vu = [sum(Gi[n, r] * v[r] for r in range(4)) for n in range(4)]
            L4 = sum(v[n] * vu[n] for n in range(4))
            Y = Gi[0, 0] + 1
            P = sum(cov_l["p"][n](tv) * Y**n for n in range(4)); Qv = sum(cov_l["q"][n](tv) * Y**n for n in range(4))
            fv = sum(cov_l["f"][n](tv) * Y**n for n in range(4)); fX = sum(n * cov_l["f"][n](tv) * Y**(n - 1) for n in range(1, 4))
            tot += mp.sqrt(-mp.det(G)) * (P + Qv * box + fv * R + 6 * fX**2 / fv * L4)
    return wt * tot / Ns**2


def fd_crosscheck(Q, C3, cov, cf, tc, sig, workers, h=mp.mpf("1e-6"), Ns=4, deg=4, panels=8, half=6):
    """Ns = 4: the 4x4 spatial grid averages every trigonometric polynomial of degree <= 3 exactly (all cubic products of the three
    modes); time: composite Gauss-Legendre (panels x 24 nodes on [t_c - half sigma, t_c + half sigma]) so that the total time
    derivatives separating the covariant Lagrangian from the IBP-reduced vertex integrate to zero."""
    mp.mp.dps = 50
    T0 = time.time()
    x, y, z, eps = sp.symbols("x y z epsilon", real=True)
    C4 = [t, x, y, z]
    cl = lambda e: e.subs(TS, t)
    a = cl(cf["a"]); Th = cl(cf["Th"]); f1 = cl(cf["f1"])
    coef = Q["coef"]
    rep = {coef["a"]: a, coef["f"][1]: f1, coef["f"][2]: cl(cf["f2"]), coef["f"][3]: cl(cf["f3"]), coef["q"][2]: cl(cf["q2"]),
           coef["q"][3]: cl(cf["q3"]), coef["p"][3]: cl(cf["p3"]), sp.Function("Th")(t): Th, coef["p"][2]: cl(cov["p2"])}
    Xi = -a**2 * cl(cf["GS"])                     # = C3["Xi"] on the background (verified symbolically in derive_cubic)
    Zc = -(1 + 2 * f1) / Th
    beta1 = -2 * f1
    g = sp.exp(-(t - tc)**2 / sig**2)
    modes = [(1, 0), (0, 1), (-1, -1)]
    cosk = [sp.cos(m[0] * x + m[1] * y) for m in modes]
    ksq = [m[0]**2 + m[1]**2 for m in modes]
    zt = g * sum(cosk); ztd = sp.diff(g, t) * sum(cosk)
    al = eps * ztd / Th
    ze = eps * (zt + beta1 * ztd / Th)
    ps = eps * (Zc * zt + Xi * sp.diff(g, t) * sum(c / q for c, q in zip(cosk, ksq)))
    N = 1 + al; hfac = a**2 * sp.exp(2 * ze)
    Nl = [sp.diff(ps, x), sp.diff(ps, y), sp.Integer(0)]
    gm = sp.zeros(4, 4)
    gm[0, 0] = -N**2 + sum(Nl[i]**2 for i in range(3)) / hfac
    for i in range(3):
        gm[0, i + 1] = gm[i + 1, 0] = Nl[i]
        gm[i + 1, i + 1] = hfac
    args = C4 + [eps]
    lam = lambda e: sp.lambdify(args, e, "mpmath")
    _FD.update(gf=[[lam(gm[m, n]) for n in range(4)] for m in range(4)],
               dg=[[[lam(sp.diff(gm[m, n], C4[l])) for l in range(4)] for n in range(4)] for m in range(4)],
               ddg=[[[[lam(sp.diff(gm[m, n], C4[l], C4[s])) for s in range(4)] for l in range(4)] for n in range(4)] for m in range(4)],
               cov=dict(p=[sp.lambdify(TS, cov[k_], "mpmath") for k_ in ("p0", "p1", "p2", "p3")],
                        q=[sp.lambdify(TS, cov[k_], "mpmath") for k_ in ("q0", "q1", "q2", "q3")],
                        f=[sp.lambdify(TS, e, "mpmath") for e in (sp.Rational(1, 2), cov["f1"], cov["f2"], cov["f3"])]), Ns=Ns)
    from mpmath.calculus.quadrature import GaussLegendre
    nd = GaussLegendre(mp.mp).calc_nodes(deg, mp.mp.prec)
    edges = [tc - half * sig + 2 * half * sig * mp.mpf(i) / panels for i in range(panels + 1)]
    tn, wn = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        tn += [(lo + hi) / 2 + (hi - lo) / 2 * xx for xx, ww in nd]
        wn += [(hi - lo) / 2 * ww for xx, ww in nd]
    S = {}
    import multiprocessing as mpc
    with mpc.get_context("fork").Pool(workers) as pool:
        for m in (-2, -1, 0, 1, 2):
            S[m] = sum(pool.map(_fd_point, [(tv, wv, m * h) for tv, wv in zip(tn, wn)]))
    So1, So2 = (S[1] - S[-1]) / 2, (S[2] - S[-2]) / 2
    Se1, Se2 = (S[1] + S[-1]) / 2 - S[0], (S[2] + S[-2]) / 2 - S[0]
    S1c = (8 * So1 - So2) / (6 * h); S3c = (So2 - 2 * So1) / (6 * h**3); S2c = (16 * Se1 - Se2) / (12 * h**2)
    # formula side: S2 from (G_S, F_S) closed forms, S3 from the generated (unreduced) vertex
    VG = load_vertex()
    bgf = {f"{n}_{d}": sp.lambdify(TS, sp.diff(cf[n] if n != "GS" else cf["GS"], TS, d), "mpmath") for n in BG_NAMES for d in range(5)}
    gl = [sp.lambdify(t, sp.diff(g, t, d), "mpmath") for d in range(3)]
    FS = sp.lambdify(TS, sp.diff(cf["a"] * cf["N"] / cf["Th"], TS) / cf["a"] - 1, "mpmath")
    s2 = 0; s3 = 0
    for tv, wv in zip(tn, wn):
        B = {k_: f_(tv) for k_, f_ in bgf.items()}
        av = B["a_0"]; gv = [gl[d](tv) for d in range(3)]
        s2 += wv * sum(av**3 * (B["GS_0"] * gv[1]**2 - FS(tv) * q * gv[0]**2 / av**2) for q in ksq) / 2
        s3 += wv * VG.vertex_unreduced(B, [gv, gv, gv], 1, 0, 1) / 4
    out = dict(tc=float(tc), sig=float(sig), S1_cov=float(S1c), S2_cov=mp.nstr(S2c, 25), S2_formula=mp.nstr(s2, 25), S2_rel=float(abs(S2c / s2 - 1)),
               S3_cov=mp.nstr(S3c, 25), S3_formula=mp.nstr(s3, 25), S3_rel=float(abs(S3c / s3 - 1)), h=float(h), Ns=Ns, nodes=len(tn),
               wall_s=time.time() - T0)
    V(f"[M8-S2] covariant FD cross-check window t_c={float(tc)}, sigma={float(sig)}: S1 = {float(S1c):.1e} (tadpole); "
      f"S2 cov/formula - 1 = {out['S2_rel']:.1e}; S3 cov/formula - 1 = {out['S3_rel']:.1e}  [{out['wall_s']:.0f}s]")
    return out


# =====================================================================================================================
# PART 2c — exact Laurent audit at the gamma-crossing: pole orders (|dt| = 1e-6, 1e-9, 1e-12 at 40 digits), principal parts
#           (Cauchy contour), removability by total derivatives, and tuning with the free cubic-order covariant functions
# =====================================================================================================================
PATS = list(itertools.product((0, 1), repeat=3))
SHAPES_MP = {"equilateral": ("1", "-0.5", "0.8660254037844386467637231707529361834714"), "flattened": ("1", "-0.5", "0.05"),
             "folded": ("1", "1", "0"), "scalene": ("0.7", "0.4", "1.3"), "scalene-2": ("1.1", "-0.9", "0.6")}


def bg_derivs(cf, module="mpmath", extra=None):
    d = {}
    for n in BG_NAMES:
        e = cf[n]
        for k_ in range(5):
            d[f"{n}_{k_}"] = sp.lambdify(TS, sp.diff(e, TS, k_), module)
    return d


def gamma_crossing(cf):
    mp.mp.dps = 50
    fTh = sp.lambdify(TS, cf["Th"], "mpmath")
    return mp.findroot(fTh, mp.mpf("-0.574"))


def laurent_audit(cf, tg, mods=None):
    """mods: optional dict name -> callable(tv) returning list of 5 derivatives to ADD to the background function (tuning)."""
    mp.mp.dps = 50
    VG = load_vertex()
    bgd = bg_derivs(cf)
    def B_at(tv):
        B = {k_: f_(tv) for k_, f_ in bgd.items()}
        if mods:
            for nm, fn_ in mods.items():
                dv = fn_(tv)
                for k_ in range(5):
                    B[f"{nm}_{k_}"] += dv[k_]
        return B
    shapes = {k_: tuple(mp.mpf(v) for v in s) for k_, s in SHAPES_MP.items()}
    res = dict(t_gamma=mp.nstr(tg, 30), local_slopes={}, principal={}, values={})
    for nm, kk in shapes.items():
        sl = {}
        for side in (+1, -1):
            vals = []
            for dv in ("1e-6", "1e-9", "1e-12"):
                v = VG.vertex(B_at(tg + side * mp.mpf(dv)), *kk)
                vals.append({p: abs(v[p]) for p in PATS})
            for p in PATS:
                o1 = mp.log(vals[1][p] / vals[0][p]) / mp.log(mp.mpf("1e-3"))
                o2 = mp.log(vals[2][p] / vals[1][p]) / mp.log(mp.mpf("1e-3"))
                sl.setdefault(str(p), []).append([float(-o1), float(-o2)])
                if nm == "equilateral":
                    res["values"].setdefault(str(p), {})[f"{'+' if side > 0 else '-'}"] = [mp.nstr(vals[i][p], 8) for i in range(3)]
        res["local_slopes"][nm] = sl
    # principal parts via contour
    r, Np, mmax = mp.mpf("0.08"), 96, 5
    pts = [r * mp.expjpi(2 * mp.mpf(k_) / Np) for k_ in range(Np)]
    cache = {}
    for nm, kk in shapes.items():
        vals = [VG.vertex(B_at(tg + d), *kk) for d in pts]
        cache[nm] = (vals, pts)
        res["principal"][nm] = {str(p): [mp.nstr(mp.re(sum(v[p] * d**s for v, d in zip(vals, pts)) / Np), 10) for s in range(1, mmax + 1)]
                                for p in PATS}
    res["_cache"] = cache
    return res


def ibp_removability(cf, tg, cache, mmax=4):
    """least-squares cancellation of all principal parts by total derivatives d/dt[b_p(t) M_p] (b_p = sum_j beta_{p,j} dt^{-j}),
    with zeta~'' -> -(3H + G_S'/G_S) zeta~' - (F_S/G_S)(k^2/a^2) zeta~."""
    mp.mp.dps = 50
    bgd = bg_derivs(cf)
    Gam = lambda tv: 3 * bgd["a_1"](tv) / bgd["a_0"](tv) + bgd["GS_1"](tv) / bgd["GS_0"](tv)
    FSf = sp.lambdify(TS, sp.diff(cf["a"] * cf["N"] / cf["Th"], TS) / cf["a"] - 1, "mpmath")
    out = {}
    for nm, (vals, pts) in cache.items():
        kk = tuple(mp.mpf(v) for v in SHAPES_MP[nm])
        ksq = [kk[0]**2, kk[1]**2 + kk[2]**2, (kk[0] + kk[1])**2 + kk[2]**2]
        Np = len(pts)
        lau = lambda fvals, j: sum(v * d**(-j) for v, d in zip(fvals, pts)) / Np
        Gv = [Gam(tg + d) for d in pts]
        Ov = [[FSf(tg + d) / bgd["GS_0"](tg + d) * q / bgd["a_0"](tg + d)**2 for d in pts] for q in ksq]
        G = {j: lau(Gv, j) for j in range(0, mmax + 3)}
        O = [{j: lau(o, j) for j in range(0, mmax + 3)} for o in Ov]
        C = {p: {s: lau([v[p] for v in vals], -s) for s in range(1, mmax + 2)} for p in PATS}
        unk = [(p, j) for p in PATS for j in range(1, mmax + 1)]
        idx = {u: i for i, u in enumerate(unk)}
        rows, rhs = [], []
        for P in PATS:
            for s in range(1, mmax + 2):
                row = [mp.mpc(0)] * len(unk)
                j = s - 1
                if 1 <= j <= mmax:
                    row[idx[(P, j)]] -= j
                for a_ in range(3):
                    if P[a_] == 1 and 1 <= s <= mmax:
                        q = list(P); q[a_] = 0
                        row[idx[(tuple(q), s)]] += 1
                nd = sum(P)
                for j in range(1, mmax + 1):
                    if j - s >= 0:
                        row[idx[(P, j)]] -= nd * G[j - s]
                        for a_ in range(3):
                            if P[a_] == 0:
                                q = list(P); q[a_] = 1
                                row[idx[(tuple(q), j)]] -= O[a_][j - s]
                rows.append(row); rhs.append(C[P][s])
        A = mp.matrix(rows); bv = mp.matrix(rhs)
        sol = mp.lu_solve(A.T * A + mp.eye(len(unk)) * mp.mpf(10)**-80, A.T * bv)
        resid = A * sol - bv
        scale = max(abs(x) for x in rhs)
        out[nm] = dict(relative_residual=float(max(abs(x) for x in resid) / scale), principal_scale=float(scale))
    return out


# =====================================================================================================================
# PART 3 — strong-coupling scales: c_p(t; lambda k) = sum_d c_{p,d}(t) lambda^d  => operator (p, d) with n = #dots + d derivatives;
#          canonical zeta_c = sqrt(2 G_S) M zeta~;  coupling g_{p,d} = |c_{p,d}|/6 a^{d-3}/((2G_S)^{3/2} mu)  (units H_B = 1);
#          Lambda_{p,d} = g^{-1/(n-1)} (n >= 2);  partial-wave (2->2, |a_0| <= 1/2) version: Lambda_pw = (16 pi)^{1/(2(n-1))} Lambda
# =====================================================================================================================
DPOW = (-4, -2, 0, 2, 4, 6)
LAMS = (0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0)
SHAPES_F = {"equilateral": (1.0, -0.5, math.sqrt(3) / 2), "flattened": (1.0, -0.5, 0.0866), "folded": (1.0, 1.0, 1e-3),
            "scalene": (1.0, -0.3, 0.8), "squeezed": (1.0, -1.0, 0.05)}


def shape_sides(kk):
    """|k1|, |k2|, |k3| of the closed triangle k1 = (k1, 0), k2 = (k2c, k2s), k3 = -k1 - k2."""
    k1, k2c, k2s = (float(x) for x in kk)
    return [abs(k1), math.hypot(k2c, k2s), math.hypot(k1 + k2c, k2s)]


def operator_couplings(cf, tgrid, tg, mods=None, near=0.03, bgprov=None, vfun=None):
    """returns for every operator (p, d): n and g(t)*mu = |c_{p,d}|/6 a^{d-3}/(2G_S)^{3/2}, maximised over shapes.
    numpy (float64) away from t_gamma; mpmath 40 digits within |t - t_gamma| < near."""
    VG = load_vertex()
    vf = vfun or (lambda B, kk, t: VG.vertex(B, *kk))
    if bgprov is None:
        bgn = bg_derivs(cf, "numpy"); bgm = bg_derivs(cf, "mpmath")
    else:
        bgn, bgm = bgprov
    tg_f = float(tg)
    T = np.asarray(tgrid, float)
    far = np.abs(T - tg_f) >= near
    A = np.array([[l**d for d in DPOW] for l in LAMS])
    Ainv = np.linalg.pinv(A)
    out = {}
    fitres = 0.0
    def accumulate(idx, cvals, a_, G_):
        nonlocal fitres
        for p in PATS:
            M_ = np.array([cvals[i][p] for i in range(len(LAMS))])       # [lambda, t]
            sol = Ainv @ M_
            fitres = max(fitres, float(np.max(np.abs(A @ sol - M_)) / (np.max(np.abs(M_)) + 1e-300)))
            for di, d in enumerate(DPOW):
                n = sum(p) + d
                g = np.abs(sol[di]) / 6 * a_**(d - 3) / (2 * G_)**1.5
                key = (p, d)
                if key not in out:
                    out[key] = dict(n=n, g=np.zeros_like(T))
                out[key]["g"][idx] = np.maximum(out[key]["g"][idx], g)
    for nm, kk in SHAPES_F.items():
        if far.any():
            Tf = T[far]
            B = {k_: f_(Tf) * np.ones_like(Tf) for k_, f_ in bgn.items()}
            if mods:
                for mn, fn_ in mods.items():
                    dv = fn_(Tf)
                    for k_ in range(5):
                        B[f"{mn}_{k_}"] = B[f"{mn}_{k_}"] + dv[k_]
            cvals = [vf(B, (l * kk[0], l * kk[1], l * kk[2]), Tf) for l in LAMS]
            cvals = [{p: np.real(np.asarray(c[p], dtype=complex)) * np.ones_like(Tf) for p in PATS} for c in cvals]
            accumulate(np.where(far)[0], cvals, B["a_0"], B["GS_0"])
        for i in np.where(~far)[0]:
            mp.mp.dps = 40
            tv = mp.mpf(T[i])
            B = {k_: f_(tv) for k_, f_ in bgm.items()}
            if mods:
                for mn, fn_ in mods.items():
                    dv = fn_(tv)
                    for k_ in range(5):
                        B[f"{mn}_{k_}"] += dv[k_]
            cvals = [vf(B, (mp.mpf(l * kk[0]), mp.mpf(l * kk[1]), mp.mpf(l * kk[2])), tv) for l in LAMS]
            cvals = [{p: np.array([float(mp.re(c[p]))]) for p in PATS} for c in cvals]
            accumulate(np.array([i]), cvals, np.array([float(B["a_0"])]), np.array([float(B["GS_0"])]))
    return out, fitres


def lambda_sc(ops, mu, pw=False):
    """Lambda_sc(t)/H_B = min over operators with n >= 2; also report n <= 1 couplings (dimensionless / relevant)."""
    lam = None; arg = None
    low = 0.0
    for key, o in ops.items():
        n, g = o["n"], o["g"] / mu
        if n >= 2:
            L = np.where(g > 0, g**(-1.0 / (n - 1)), np.inf)
            if pw:
                L = L * (16 * math.pi)**(1.0 / (2 * (n - 1)))
            if lam is None:
                lam = L.copy(); arg = np.full(L.shape, str(key), dtype=object)
            else:
                better = L < lam
                lam = np.where(better, L, lam); arg = np.where(better, str(key), arg)
        else:
            low = max(low, float(np.max(g)))
    return lam, arg, low


def mu_of_EB(EB):
    """E_B^4 = (3/4) M^2 H_B^2  =>  mu = M/H_B = (sqrt3/2)(M/E_B)^2"""
    return math.sqrt(3) / 2 * (M_GEV / EB)**2


M_GEV = 1.220890e19 / math.sqrt(8 * math.pi)
G_STAR = 106.75


# =====================================================================================================================
# PART 4a — conversion C2 (Phase 3 M2a): sudden-decay f_NL from the nonlinear delta-N condition (SymPy)
# =====================================================================================================================
def derive_c2_fnl():
    """(1 - Om) e^{4(z_r - z)} + Om e^{3(z_chi - z)} = 1 on the decay surface, z_r = 0 (radiation from the adiabatic sector
    is unperturbed on CMB scales in the entropic scenario), e^{3 z_chi} = rho_chi(x)/rho_chi_bar = (1 + s)^2 (s = dchi/chi).
    Solve z = z1 + z2 to second order in s; zeta_chi,1 = 2s/3; local form zeta = zeta_1 + (3/5) f_NL zeta_1^2 => f_NL = (5/3) z2/z1^2
    (same convention as the in-in B = (6/5) f_NL (P1 P2 + perms))."""
    Om, s, e = sp.symbols("Omega s epsilon", positive=True)
    z1, z2 = sp.symbols("z1 z2")
    z = e * z1 + e**2 * z2
    zc = sp.log((1 + e * s)**2) / 3
    eq = sp.series((1 - Om) * sp.exp(-4 * z) + Om * sp.exp(3 * (zc - z)) - 1, e, 0, 3).removeO()
    s1 = sp.solve(eq.coeff(e, 1), z1)[0]
    s2 = sp.solve(eq.coeff(e, 2).subs(z1, s1), z2)[0]
    r = sp.Symbol("r", positive=True)
    rdef = 3 * Om / (4 - Om)
    assert sp.simplify(s1 - rdef * 2 * s / 3) == 0
    fnl = sp.simplify(sp.Rational(5, 3) * s2 / s1**2)
    Omr = sp.solve(sp.Eq(r, rdef), Om)[0]
    fnl_r = sp.simplify(fnl.subs(Om, Omr))
    target = sp.Rational(5, 4) / r - sp.Rational(5, 3) - 5 * r / 6
    assert sp.simplify(fnl_r - target) == 0
    V(f"[M8-S4 VERIFIED] conversion C2 (sudden decay, delta-N to 2nd order): f_NL^local = {sp.simplify(target)}  (r = 3 Om/(4 - Om));"
      f" r -> 1: {target.subs(r, 1)} ;  Planck 2-sigma (|f + 0.9| <= 10.2) needs r >= {float(sp.nsolve(target - 9.3, r, 0.1)):.4f}")
    return dict(fnl_r=str(target), fnl_r1=float(target.subs(r, 1)), r_min_2sigma=float(sp.nsolve(target - 9.3, r, 0.1)))


# =====================================================================================================================
# PART 4b — smooth ekpyrotic (c = 4, w = 13/3) -> DHOST Ia bounce -> radiation background
# =====================================================================================================================
EKP = dict(t_c=-4.0, t_s=1.0)


def ekp_closed_forms(t_c=EKP["t_c"], t_s=EKP["t_s"]):
    """H = t s(t)/(2(1+t^2)), s = 5/8 + (3/8) tanh((t - t_c)/t_s): s -> 1/4 (a ~ (-t)^{1/8}, w = 13/3) for t << t_c, s -> 1 (radiation).
    W = a N/Theta~ = 2 t a/s  (=> F_S = W'/a - 1 = 2/s - 1 + t^2/(1+t^2) - 2 t s'/s^2, closed form); G_S = F_S (c_s = 1);
    Theta~ = H + e^{-4 t^2/9}/4;  N = 2 t Theta~/s; a(t) = exp int_0^t H (numerical, exact asymptotic continuation)."""
    s_ = sp.Rational(5, 8) + sp.Rational(3, 8) * sp.tanh((TS - sp.nsimplify(t_c)) / sp.nsimplify(t_s))
    H = TS * s_ / (2 * (1 + TS**2))
    Th = H + sp.exp(-4 * TS**2 / 9) / 4
    FS = 2 / s_ - 1 + TS**2 / (1 + TS**2) - 2 * TS * sp.diff(s_, TS) / s_**2
    Nn = 2 * TS * Th / s_
    return dict(H=H, s=s_, Th=Th, GS=FS, FS=FS, N=Nn, f1=(Nn - 1) / 2, f2=sp.Integer(0), f3=sp.Integer(0), q2=sp.Integer(0),
                q3=sp.Integer(0), p3=sp.Integer(0))


class EkpBackground:
    """numerical a(t) for the ekpyrotic->DHOST background (float64 spline for |t| <= T1, exact asymptotics beyond)."""

    def __init__(self, cf, T1=60.0, n=24001):
        from scipy.interpolate import CubicSpline
        from scipy.integrate import solve_ivp
        self.Hf = sp.lambdify(TS, cf["H"], "numpy")
        self.Hd = [sp.lambdify(TS, sp.diff(cf["H"], TS, k_), "numpy") for k_ in range(5)]
        tt = np.linspace(-T1, T1, n)
        sol = solve_ivp(lambda x, A: [float(self.Hf(x))], (0.0, T1), [0.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
        solm = solve_ivp(lambda x, A: [float(self.Hf(x))], (0.0, -T1), [0.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
        A = np.array([sol.sol(x)[0] if x >= 0 else solm.sol(x)[0] for x in tt])
        self.spl = CubicSpline(tt, A)
        self.T1 = T1
        self.Ap, self.Am = float(sol.sol(T1)[0]), float(solm.sol(-T1)[0])
        # asymptotic s = 1 (t > T1), s = 1/4 (t < -T1) up to e^{-2|t - t_c|/t_s} < 1e-40
        self.H2a4 = 0.25 * math.exp(4 * self.Ap) / (1 + T1**2)     # lim_{t->inf} H^2 a^4 (radiation, s = 1)
        self.Hmp = sp.lambdify(TS, cf["H"], "mpmath")
        self.Hdmp = [sp.lambdify(TS, sp.diff(cf["H"], TS, k_), "mpmath") for k_ in range(5)]

    def a_mp(self, x):
        """40-digit a(t) = exp int_0^t H (Gauss-Legendre quadrature)"""
        return mp.exp(mp.quad(self.Hmp, [0, x]))

    def aH(self, x):
        return float(self.a(x)), float(self.Hf(x))

    def state(self, x):
        """M7 interface: a, [H, Hdot, Hddot, Hdddot, H4]"""
        return float(self.a(x)), [float(self.Hd[k_](x)) for k_ in range(4)] + [0.0]

    def A(self, x):
        x = np.asarray(x, float)
        out = np.where(np.abs(x) <= self.T1, self.spl(np.clip(x, -self.T1, self.T1)), 0.0)
        out = np.where(x > self.T1, self.Ap + 0.25 * np.log((1 + x**2) / (1 + self.T1**2)), out)
        out = np.where(x < -self.T1, self.Am + (1 / 16) * np.log((1 + x**2) / (1 + self.T1**2)), out)
        return out

    def a(self, x):
        return np.exp(self.A(x))

    def a_derivs(self, x):
        """a, a', a'', a''', a'''' from a and H derivatives (exact relations)."""
        a = self.a(x)
        H = [np.asarray(self.Hd[k_](x), float) * np.ones_like(np.asarray(x, float)) for k_ in range(4)]
        a1 = a * H[0]
        a2 = a * (H[1] + H[0]**2)
        a3 = a * (H[2] + 3 * H[0] * H[1] + H[0]**3)
        a4 = a * (H[3] + 4 * H[0] * H[2] + 3 * H[1]**2 + 6 * H[0]**2 * H[1] + H[0]**4)
        return [a, a1, a2, a3, a4]


# =====================================================================================================================
# PART 4c — linear transfers through the bounce: zeta~ (super-horizon, Wronskian), tensor h, entropic spectator chi
# =====================================================================================================================
def make_bgfun(cf, ekp=None):
    """float callables a(t), H(t), G_S(t), F_S(t) for either the closed-form M2a background or the numerical ekpyrotic one."""
    if ekp is None:
        af = sp.lambdify(TS, cf["a"], "numpy"); Hf = sp.lambdify(TS, sp.diff(cf["a"], TS) / cf["a"], "numpy")
    else:
        af = ekp.a; Hf = ekp.Hf
    Gf = sp.lambdify(TS, cf["GS"], "numpy")
    if "FS" in cf:
        Ff = sp.lambdify(TS, cf["FS"], "numpy")
    else:
        Ff = sp.lambdify(TS, sp.diff(cf["a"] * cf["N"] / cf["Th"], TS) / cf["a"] - 1, "numpy")
    return dict(a=lambda x: float(af(x)), H=lambda x: float(Hf(x)), G=lambda x: float(Gf(x)), F=lambda x: float(Ff(x)))


def zeta_transfer(bgf, k, t0=-20.0, t1=20.0, method="DOP853", rtol=1e-12, atol=1e-13):
    """two real solutions (constant mode zeta=1, pi=0 and pi=1) from t0 to t1:  zeta' = pi/(a^3 G), pi' = -a F k^2 zeta;
    Wronskian zeta_1 pi_2 - zeta_2 pi_1 conserved; T_k = zeta(t1)/zeta(t0) for the initially constant mode."""
    from scipy.integrate import solve_ivp
    a, G, F = bgf["a"], bgf["G"], bgf["F"]
    def rhs(x, y):
        aa = a(x)
        return [y[1] / (aa**3 * G(x)), -aa * F(x) * k * k * y[0], y[3] / (aa**3 * G(x)), -aa * F(x) * k * k * y[2]]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = solve_ivp(rhs, (t0, t1), [1.0, 0.0, 0.0, 1.0], method=method, rtol=rtol, atol=atol, dense_output=False)
    W = s.y[0] * s.y[3] - s.y[2] * s.y[1]
    return dict(k=k, T=float(s.y[0, -1]), wronskian_maxdev=float(np.max(np.abs(W - 1))), nsteps=int(s.t.size))


def chi_spectrum(bgf, ks, kappa, t_off=-6.0, w_off=0.5, t_i=None, t_mid=-5.0, t_end=20.0, method="DOP853", rtol=1e-11, atol=1e-14):
    """spectator chi with m^2(t) = -kappa/t^2 * (1 - tanh((t - t_off)/w))/2 (tachyonic during ekpyrosis, off before the bounce);
    Bunch-Davies WKB start at t_i; spectrum P(k) = k^3 |dchi|^2 at t_mid (before bounce) and t_end (after); tilt from a fit."""
    from scipy.integrate import solve_ivp
    a, H = bgf["a"], bgf["H"]
    m2 = lambda x: -kappa / max(x * x, t_off * t_off) * (1 - math.tanh((x - t_off) / w_off)) / 2   # exact -kappa/t^2 for t <= t_off; regular at t = 0
    out = {"t_mid": [], "t_end": [], "wronskian": []}
    t_i_arg = t_i
    for k in ks:
        # Bunch-Davies start deep inside the horizon for EVERY mode: t_i(k) = -2e4/k  =>  k/(aH) ~ 1e4 (leading-order WKB error
        # (nu^2 - 1/4)/(k tau)^2 ~ 1e-8; a common t_i would leave the low-k end at k/aH ~ 50 and bias the tilt by ~5e-3)
        t_i = t_i_arg if t_i_arg is not None else -2.0e4 / k
        aa = a(t_i)
        w = k / aa
        # adiabatic vacuum (leading WKB): dchi = e^{-i int w}/(a sqrt(2 k)) in conformal variables -> cosmic time
        c0 = 1 / (aa * math.sqrt(2 * k)); cd = c0 * (-1j * w - H(t_i))
        def rhs(x, y):
            ax = a(x); hx = H(x)
            acc = -3 * hx * np.array([y[2], y[3]]) - (k * k / ax**2 + m2(x)) * np.array([y[0], y[1]])
            return [y[2], y[3], acc[0], acc[1]]
        y0 = [c0.real if isinstance(c0, complex) else c0, 0.0, cd.real, cd.imag]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = solve_ivp(rhs, (t_i, t_end), y0, method=method, rtol=rtol, atol=atol, dense_output=True)
        for lab, tq in (("t_mid", t_mid), ("t_end", t_end)):
            y = s.sol(tq)
            out[lab].append(k**3 * (y[0]**2 + y[1]**2))
        y = s.sol(t_end)
        W = a(t_end)**3 * (y[0] * y[3] - y[1] * y[2]) * 2 * k / (a(t_i)**3 * (c0 * (cd.imag) * 2 * k)) if False else a(t_end)**3 * 2 * (y[1] * y[2] - y[0] * y[3])
        out["wronskian"].append(abs(W - 1.0))
    lk = np.log(ks)
    ns_mid = 1 + np.polyfit(lk, np.log(out["t_mid"]), 1)[0]
    ns_end = 1 + np.polyfit(lk, np.log(out["t_end"]), 1)[0]
    return dict(ns_before=float(ns_mid), ns_after=float(ns_end), wronskian_maxdev=float(max(out["wronskian"])),
                P_ratio=[float(e / m) for e, m in zip(out["t_end"], out["t_mid"])])


# =====================================================================================================================
# I/O
# =====================================================================================================================
def to_json(o):
    if isinstance(o, dict):
        return {str(k): to_json(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_json(v) for v in o]
    if isinstance(o, np.ndarray):
        return to_json(o.tolist())
    if isinstance(o, (mp.mpf,)):
        return float(o)
    if isinstance(o, (mp.mpc,)):
        return [float(o.real), float(o.imag)]
    if isinstance(o, complex):
        return [o.real, o.imag]
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return v if math.isfinite(v) else str(v)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, sp.Basic):
        return str(o)
    return o


def save(res):
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / "M8_results.json").write_text(json.dumps(to_json(res), indent=1))
    (RES_DIR / "M8_log.txt").write_text("\n".join(LOG) + "\n")


# =====================================================================================================================
# PART 2d — can the free cubic-order covariant data (P_XXX, Q_XX, Q_XXX, f_XX, f_XXX at t_gamma) + total derivatives remove the poles?
# =====================================================================================================================
_TU = {}


def _tune_job(args):
    mp.mp.dps = 50
    sname, mod, idx = args
    VG, bgd, tg, pts, shapes = _TU["VG"], _TU["bgd"], _TU["tg"], _TU["pts"], _TU["shapes"]
    tv = tg + pts[idx]
    B = {k_: f_(tv) for k_, f_ in bgd.items()}
    if mod:
        nm, m = mod
        d = tv - tg
        for k_ in range(5):
            if k_ <= m:
                B[f"{nm}_{k_}"] += mp.factorial(m) / mp.factorial(m - k_) * d**(m - k_)
    return VG.vertex(B, *shapes[sname])


def principal_parts_scan(cf, tg, workers, mods, NP=48, R="0.08", MMAX=4, shape_names=None, cache_file=None, bgd=None):
    """Cauchy-contour principal parts (coefficients of dt^-1 .. dt^-(MMAX+1)) of every leg pattern of the on-shell vertex at t_gamma,
    for the base background and for each modification mod = (function name, m) that adds (t - t_gamma)^m to that function."""
    mp.mp.dps = 50
    if cache_file is not None and Path(cache_file).exists():
        return pickle.loads(Path(cache_file).read_bytes())
    VG = load_vertex()
    bgd = bgd or bg_derivs(cf)
    pts = [mp.mpf(R) * mp.expjpi(2 * mp.mpf(k_) / NP) for k_ in range(NP)]
    shape_names = shape_names or ["equilateral", "flattened", "folded", "scalene"]
    shapes = {k_: tuple(mp.mpf(v) for v in SHAPES_MP[k_]) for k_ in shape_names}
    _TU.update(VG=VG, bgd=bgd, tg=tg, pts=pts, shapes=shapes)
    jobs = [(s, mod, i) for s in shapes for mod in mods for i in range(NP)]
    import multiprocessing as mpc
    with mpc.get_context("fork").Pool(workers) as pool:
        res = pool.map(_tune_job, jobs, chunksize=8)
    PP = {}
    it = iter(res)
    for s in shapes:
        for mod in mods:
            vals = [next(it) for _ in range(NP)]
            PP[(s, mod)] = {P: [sum(v[P] * d**q for v, d in zip(vals, pts)) / NP for q in range(1, MMAX + 2)] for P in PATS}
    out = dict(PP=PP, pts=pts, shapes=shapes, NP=NP, R=R, MMAX=MMAX)
    if cache_file is not None:
        Path(cache_file).write_bytes(pickle.dumps(out))
    return out


def fs_expr(cf):
    return cf["FS"] if "FS" in cf else sp.diff(cf["a"] * cf["N"] / cf["Th"], TS) / cf["a"] - 1


def ibp_matrix(cf, tg, pts, kk, MMAX, bgd):
    """linear map  {b_{P,j}} (total derivatives d/dt[b_P(t) legs_P], b_P = sum_j b_{P,j} dt^-j, reduced on-shell) -> principal parts."""
    Gam = lambda tv: 3 * bgd["a_1"](tv) / bgd["a_0"](tv) + bgd["GS_1"](tv) / bgd["GS_0"](tv)
    FSf = sp.lambdify(TS, fs_expr(cf), "mpmath")
    NP = len(pts)
    lau = lambda fv, j: sum(v * d**(-j) for v, d in zip(fv, pts)) / NP
    ksq = [kk[0]**2, kk[1]**2 + kk[2]**2, (kk[0] + kk[1])**2 + kk[2]**2]
    G = {j: lau([Gam(tg + d) for d in pts], j) for j in range(0, MMAX + 3)}
    O = [{j: lau([FSf(tg + d) / bgd["GS_0"](tg + d) * q / bgd["a_0"](tg + d)**2 for d in pts], j) for j in range(0, MMAX + 3)} for q in ksq]
    unk = [(P, j) for P in PATS for j in range(1, MMAX + 1)]
    rows = {}
    for P in PATS:
        for si in range(1, MMAX + 2):
            r = {}
            j = si - 1
            if 1 <= j <= MMAX:
                r[(P, j)] = r.get((P, j), 0) - j
            for a_ in range(3):
                if P[a_] == 1 and 1 <= si <= MMAX:
                    q = list(P); q[a_] = 0; q = tuple(q)
                    r[(q, si)] = r.get((q, si), 0) + 1
            nd = sum(P)
            for j in range(1, MMAX + 1):
                if j - si >= 0:
                    r[(P, j)] = r.get((P, j), 0) - nd * G[j - si]
                    for a_ in range(3):
                        if P[a_] == 0:
                            q = list(P); q[a_] = 1; q = tuple(q)
                            r[(q, j)] = r.get((q, j), 0) - O[a_][j - si]
            rows[(P, si)] = r
    return unk, rows


def lstsq_mp(A, b, iters=4):
    """rank-revealing least squares: numpy SVD solve + iterative refinement with residuals in mpmath (50 digits).
    Returns (relative max residual, solution, numerical rank)."""
    An = np.array([[complex(x) for x in row] for row in A]); bn = np.array([complex(x) for x in b])
    cs = np.linalg.norm(An, axis=0); cs[cs == 0] = 1.0
    As = An / cs
    x = np.zeros(An.shape[1], dtype=complex)
    xm = [mp.mpc(0)] * An.shape[1]
    rank = int(np.linalg.matrix_rank(As, tol=1e-10 * np.linalg.norm(As, 2)))
    for _ in range(iters):
        r = [b[i] - sum(A[i][j] * xm[j] for j in range(len(xm)) if A[i][j] != 0) for i in range(len(b))]
        rn = np.array([complex(v) for v in r])
        dx, *_ = np.linalg.lstsq(As, rn, rcond=1e-10)
        dx = dx / cs
        xm = [xm[j] + mp.mpc(dx[j]) for j in range(len(xm))]
    r = [b[i] - sum(A[i][j] * xm[j] for j in range(len(xm)) if A[i][j] != 0) for i in range(len(b))]
    bmax = max(abs(v) for v in b)
    return float(max(abs(v) for v in r) / bmax), xm, rank


def tuning_audit(cf, tg, workers, NP=48, R="0.08", MMAX=4, MORD=4, free=("p3", "q3", "f3", "q2", "f2"), shape_names=None, cache_file=None):
    """Can the free covariant functions (Taylor data of P_XXX, Q_XXX, f_XXX, Q_XX, f_XX at t_gamma; P_XX is fixed by G_S)
    together with total derivatives cancel ALL t_gamma principal parts of the on-shell cubic vertex?  The vertex is affine in these
    functions, so the linear least-squares problem is exact (no linearisation error)."""
    T0 = time.time()
    mods = [None] + [(nm, m) for nm in free for m in range(MORD)]
    S = principal_parts_scan(cf, tg, workers, mods, NP=NP, R=R, MMAX=MMAX, shape_names=shape_names, cache_file=cache_file)
    PP, pts, shapes = S["PP"], S["pts"], S["shapes"]
    bgd = bg_derivs(cf)
    DM = {s: ibp_matrix(cf, tg, pts, kk, MMAX, bgd) for s, kk in shapes.items()}
    # affinity check: the principal parts of mod (nm, m) minus base must be independent of the base (verified by doubling one mod)
    def solve(use, snames):
        xs = [(nm, m) for nm in use for m in range(MORD)]
        cols = [("x", x) for x in xs] + [("b", s, u) for s in snames for u in DM[s][0]]
        ci = {c: i for i, c in enumerate(cols)}
        A, b = [], []
        for s in snames:
            base = PP[(s, None)]
            for P in PATS:
                for si in range(1, MMAX + 2):
                    row = [mp.mpc(0)] * len(cols)
                    for x in xs:
                        row[ci[("x", x)]] += PP[(s, x)][P][si - 1] - base[P][si - 1]
                    for u, cv in DM[s][1][(P, si)].items():
                        row[ci[("b", s, u)]] -= cv
                    A.append(row); b.append(-base[P][si - 1])
        res, sol, rank = lstsq_mp(A, b)
        return res, {x: sol[ci[("x", x)]] for x in xs}, rank, len(cols), len(b)
    out = {}
    seq = [[]] + [list(free[:i + 1]) for i in range(len(free))]
    def out_col_norm(PP, x, MMAX):
        return float(max(abs(PP[("equilateral", x)][P][q] - PP[("equilateral", None)][P][q]) for P in PATS for q in range(MMAX + 1)))
    for use in seq:
        r1, _, rk1, nc1, nr1 = solve(use, ["equilateral"])
        ra, xa, rka, nca, nra = solve(use, list(shapes))
        key = ",".join(use) or "none"
        out[key] = dict(residual_equilateral=r1, residual_all_shapes=ra, rank_equilateral=[rk1, nc1, nr1], rank_all=[rka, nca, nra],
                        taylor_data={f"{k_[0]}^({k_[1]})(t_gamma)": mp.nstr(mp.re(v) * mp.factorial(k_[1]), 40) for k_, v in xa.items()
                                     if out_col_norm(PP, k_, MMAX) > 1e-30})
        V(f"   free cubic data {use or '(none: minimal model)'}: best residual of the t_gamma principal parts after optimal IBP: "
          f"equilateral {r1:.2e} (rank {rk1}/{nc1} unknowns, {nr1} eqs), all {len(shapes)} shapes jointly {ra:.2e} (rank {rka}/{nca}, {nra} eqs)")
    # which principal parts do the cubic data move at all?  column norms of the Jacobian
    out["_jacobian_column_norms"] = {f"{nm}^({m})": float(max(abs(PP[("equilateral", (nm, m))][P][q] - PP[("equilateral", None)][P][q])
                                                              for P in PATS for q in range(MMAX + 1))) for nm in free for m in range(MORD)}
    out["_wall_s"] = time.time() - T0
    return out


def tune_p3(cf, tg, workers, bgd=None, NP=48, R="0.08", MMAX=4, cache_file=None):
    """the three exact conditions on P_XXX(phi, X = -1) at the gamma-crossing (p3, p3', p3'' at t_gamma) that cancel every t_gamma pole of
    the on-shell cubic vertex modulo total derivatives, jointly for four triangle shapes (p3 enters only as 48 a^3 p3/Theta~^3 zeta~'^3)."""
    mods = [None, ("p3", 0), ("p3", 1), ("p3", 2)]
    S = principal_parts_scan(cf, tg, workers, mods, NP=NP, R=R, MMAX=MMAX, cache_file=cache_file, bgd=bgd)
    PP, pts, shapes = S["PP"], S["pts"], S["shapes"]
    bgd = bgd or bg_derivs(cf)
    DM = {s_: ibp_matrix(cf, tg, pts, kk, MMAX, bgd) for s_, kk in shapes.items()}
    xs = mods[1:]
    cols = [("x", x) for x in xs] + [("b", s_, u) for s_ in shapes for u in DM[s_][0]]
    ci = {c: i for i, c in enumerate(cols)}
    A, b = [], []
    for s_ in shapes:
        base = PP[(s_, None)]
        for P in PATS:
            for si in range(1, MMAX + 2):
                row = [mp.mpc(0)] * len(cols)
                for x in xs:
                    row[ci[("x", x)]] += PP[(s_, x)][P][si - 1] - base[P][si - 1]
                for u, cv in DM[s_][1][(P, si)].items():
                    row[ci[("b", s_, u)]] -= cv
                A.append(row); b.append(-base[P][si - 1])
    res, sol, rank = lstsq_mp(A, b)
    c = [mp.re(sol[ci[("x", x)]]) for x in xs]           # coefficients of (t - t_gamma)^m, m = 0, 1, 2
    return dict(residual=res, rank=[rank, len(cols), len(b)], coeffs=c,
                taylor={f"p3^({m})(t_gamma)": mp.nstr(c[m] * mp.factorial(m), 40) for m in range(3)})


def tuned_p3_expr(coeffs, tg, sigma=mp.mpf("0.5")):
    """P_XXX(phi) = [c0 + c1 (phi - phi_g) + c2 (phi - phi_g)^2] exp(-((phi - phi_g)/sigma)^6): Taylor data at phi_g exact through order 5,
    localised (GR recovery: P_XXX -> 0 for |t| >> sigma)."""
    d = TS - sp.Float(mp.nstr(tg, 50), 50)
    c = [sp.Float(mp.nstr(x, 50), 50) for x in coeffs]
    return (c[0] + c[1] * d + c[2] * d**2) * sp.exp(-(d / sp.Float(mp.nstr(sigma, 30), 30))**6)


_RV = {}


def _rv_job(args):
    key, i = args
    mp.mp.dps = 50
    tv = _RV["tg"] + _RV["pts"][i]
    return _RV["VG"].vertex({k_: f_(tv) for k_, f_ in _RV["bgm"].items()}, *(mp.mpf(x) for x in key))


class RegVertex:
    """IBP-regularised on-shell vertex  V_reg = V - D[b w]:  b_P(t) = sum_{j=1..MMAX} b_{P,j} (t - t_g)^{-j} solves
    principal(V) = principal(D[b]) at t_gamma (exists iff the poles are removable; residual returned), w = exp(-((t - t_g)/sigma_b)^6)
    (w - 1 = O(dt^6): the principal part of D[b w] equals that of D[b]).  D[F_P legs_P] = d/dt(F_P legs_P) on-shell:
    zeta~ -> zeta~', zeta~'' -> -Gamma zeta~' - Omega_a zeta~,  Gamma = 3H + G_S'/G_S, Omega_a = F_S k_a^2/(G_S a^2).
    Total derivatives do not change the equations of motion; V_reg is the regular representative of the same cubic dynamics."""

    def __init__(self, cf, tg, bgd_mp=None, NP=48, R="0.08", MMAX=4, sigma_b=0.3):
        self.VG = load_vertex(); self.cf = cf; self.tg = tg; self.tgf = float(tg)
        self.bgm = bgd_mp or bg_derivs(cf)
        self.NP, self.MMAX, self.sig = NP, MMAX, sigma_b
        self.pts = [mp.mpf(R) * mp.expjpi(2 * mp.mpf(k_) / NP) for k_ in range(NP)]
        self.FSm = sp.lambdify(TS, fs_expr(cf), "mpmath")
        self.FSn = sp.lambdify(TS, fs_expr(cf), "numpy")
        self.cache = {}
        self.residuals = {}

    def precompute(self, kks, workers):
        """contour evaluations for many triangles in parallel (fork pool), then the IBP solves."""
        keys = [tuple(float(x) for x in kk) for kk in kks]
        keys = [k_ for k_ in dict.fromkeys(keys) if k_ not in self.cache]
        if not keys:
            return
        _RV.update(VG=self.VG, bgm=self.bgm, tg=self.tg, pts=self.pts)
        import multiprocessing as mpc
        with mpc.get_context("fork").Pool(workers) as pool:
            res = pool.map(_rv_job, [(k_, i) for k_ in keys for i in range(self.NP)], chunksize=4)
        it = iter(res)
        for k_ in keys:
            self.coeffs(k_, vals=[next(it) for _ in range(self.NP)])

    def coeffs(self, kk, vals=None):
        key = tuple(float(x) for x in kk)
        if key in self.cache:
            return self.cache[key]
        mp.mp.dps = 50
        kkm = tuple(mp.mpf(x) for x in key)
        if vals is None:
            vals = [self.VG.vertex({k_: f_(self.tg + d) for k_, f_ in self.bgm.items()}, *kkm) for d in self.pts]
        PPv = {P: [sum(v[P] * d**q for v, d in zip(vals, self.pts)) / self.NP for q in range(1, self.MMAX + 2)] for P in PATS}
        unk, rows = ibp_matrix(self.cf, self.tg, self.pts, kkm, self.MMAX, self.bgm)
        ci = {u: i for i, u in enumerate(unk)}
        A, b = [], []
        for P in PATS:
            for si in range(1, self.MMAX + 2):
                row = [mp.mpc(0)] * len(unk)
                for u, cv in rows[(P, si)].items():
                    row[ci[u]] += cv
                A.append(row); b.append(PPv[P][si - 1])
        res, sol, rank = lstsq_mp(A, b)
        bc = {u: mp.re(sol[i]) for u, i in ci.items()}
        self.cache[key] = bc
        self.residuals[key] = res
        return bc

    def __call__(self, B, kk, t):
        """B: background-derivative dict (numpy arrays or mpmath scalars) at times t; kk = (k1, k2c, k2s)."""
        v = self.VG.vertex(B, *kk)
        bc = self.coeffs(kk)
        is_mp = isinstance(t, (mp.mpf, mp.mpc))
        if is_mp:
            d = t - self.tg; ex = mp.exp; FS = self.FSm(t); sig = mp.mpf(self.sig)
            bcv = bc
        else:
            d = np.asarray(t, float) - self.tgf; ex = np.exp; FS = self.FSn(np.asarray(t, float)); sig = self.sig
            bcv = {u: float(x) for u, x in bc.items()}
        w = ex(-(d / sig)**6); wd = -6 * d**5 / sig**6 * w
        k1, k2c, k2s = kk
        ksq = [k1**2, k2c**2 + k2s**2, (k1 + k2c)**2 + k2s**2]
        Gam = 3 * B["a_1"] / B["a_0"] + B["GS_1"] / B["GS_0"]
        Om = [FS * q / (B["GS_0"] * B["a_0"]**2) for q in ksq]
        out = {P: v[P] for P in PATS}
        for P in PATS:
            F = sum(bcv[(P, j)] * d**(-j) for j in range(1, self.MMAX + 1)) * w
            Fd = sum(-j * bcv[(P, j)] * d**(-j - 1) for j in range(1, self.MMAX + 1)) * w + sum(bcv[(P, j)] * d**(-j) for j in range(1, self.MMAX + 1)) * wd
            out[P] = out[P] - (Fd - sum(P) * Gam * F)
            for a_ in range(3):
                q = list(P)
                if P[a_] == 0:
                    q[a_] = 1; out[tuple(q)] = out[tuple(q)] - F
                else:
                    q[a_] = 0; out[tuple(q)] = out[tuple(q)] + Om[a_] * F
        return out


def regular_vertex_check(rv, kk, deltas=("1e-3", "1e-6", "1e-9")):
    """|V_reg| at t_gamma +- delta (must stay bounded: local slope -> 0) for the IBP-regularised vertex."""
    mp.mp.dps = 50
    out = {}
    for side in (1, -1):
        for dv in deltas:
            tv = rv.tg + side * mp.mpf(dv)
            B = {k_: f_(tv) for k_, f_ in rv.bgm.items()}
            v = rv(B, tuple(mp.mpf(x) for x in kk), tv)
            out[f"{'+' if side > 0 else '-'}{dv}"] = {str(P): float(abs(v[P])) for P in PATS}
    return out


def ward_identity_check(cf, times=(-5, -2, -1, 0.3, 1, 3, 8), h="1e-5"):
    """shift symmetry / separate universe: zeta~ = const is an exact solution (spatial dilation), so the homogeneous (k -> 0) source of the
    UNREDUCED cubic Lagrangian must vanish:  3 c_0 - d/dt c_1 + d^2/dt^2 c_2 = 0  (c_i = coefficient with one leg zeta~^(i), others zeta~)."""
    mp.mp.dps = 40
    VG = load_vertex(); bgm = bg_derivs(cf)
    kk = [mp.mpf(1), mp.mpf(-0.5), mp.sqrt(3) / 2]
    e = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    def coefs(tv):
        B = {k_: f_(tv) for k_, f_ in bgm.items()}
        def Vk(l1, l2, l3):
            v1 = VG.vertex_unreduced(B, [l1, l2, l3], *[mp.mpf("1e-8") * x for x in kk])
            v2 = VG.vertex_unreduced(B, [l1, l2, l3], *[mp.mpf("2e-8") * x for x in kk])
            return mp.re((4 * v1 - v2) / 3)
        return (Vk(e[0], e[0], e[0]), Vk(e[1], e[0], e[0]) + Vk(e[0], e[1], e[0]) + Vk(e[0], e[0], e[1]),
                Vk(e[2], e[0], e[0]) + Vk(e[0], e[2], e[0]) + Vk(e[0], e[0], e[2]))
    rows = []
    hh = mp.mpf(h)
    for tv in times:
        tv = mp.mpf(tv)
        C = [coefs(tv + j * hh) for j in (-1, 0, 1)]
        d1 = (C[2][1] - C[0][1]) / (2 * hh)
        d2 = (C[2][2] - 2 * C[1][2] + C[0][2]) / hh**2
        src = 3 * C[1][0] - d1 + d2
        scale = max(abs(3 * C[1][0]), abs(d1), abs(d2))
        rows.append(dict(t=float(tv), three_c0=float(3 * C[1][0]), dc1=float(d1), d2c2=float(d2), source=float(src), rel=float(abs(src) / scale)))
    V("[M8-S2 VERIFIED] Ward identity (zeta~ = const exact solution) on the unreduced cubic action: max |3c0 - c1' + c2''|/max(terms) = "
      f"{max(r['rel'] for r in rows):.1e} (finite-difference h = {h})")
    assert max(r["rel"] for r in rows) < 1e-6
    return rows


# =====================================================================================================================
# PART 3b — strong-coupling scans, E_B window, thermal criterion, scalar perturbativity
# =====================================================================================================================
EB_LIST = [1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1.09e18]


def strong_coupling_scan(cf, tg, tgrid, label, mods=None, bgprov=None, EBs=None, vfun=None):
    T0 = time.time()
    ops, fitres = operator_couplings(cf, tgrid, tg, mods=mods, bgprov=bgprov, vfun=vfun)
    out = dict(label=label, fit_residual=fitres, t=list(map(float, tgrid)), EB={})
    near = np.abs(np.asarray(tgrid) - float(tg))
    for EB in (EBs or EB_LIST):
        mu = mu_of_EB(EB)
        lam, arg, low = lambda_sc(ops, mu)
        lam_pw, _, _ = lambda_sc(ops, mu, pw=True)
        i0 = int(np.argmin(np.abs(np.asarray(tgrid))))
        imin = int(np.argmin(lam))
        EBo = math.sqrt(math.sqrt(3) / 2 * mu)                       # E_B / H_B
        Tb = (30 / (math.pi**2 * G_STAR))**0.25 * EBo                # T_b / H_B (thermal plasma with rho = E_B^4)
        win = np.asarray(tgrid)[lam < 10]
        out["EB"][f"{EB:.3g}"] = dict(mu=mu, E_B_over_H_B=EBo, T_b_over_H_B=Tb, min_Lambda_over_HB=float(lam[imin]), t_at_min=float(tgrid[imin]),
                                      operator_at_min=str(arg[imin]), Lambda_over_HB_t0=float(lam[i0]),
                                      Lambda_over_HB_tgamma_grid=float(lam[int(np.argmin(near))]),
                                      min_Lambda_pw=float(np.min(lam_pw)), low_n_max_coupling=low,
                                      window_Lambda_lt_10HB=[float(win.min()), float(win.max())] if win.size else None,
                                      min_Lambda_over_Tb=float(lam[imin] / Tb), Lambda_over_Tb_t0=float(lam[i0] / Tb),
                                      criterion1_pass=bool(lam[imin] >= 10), criterion2_pass=bool(lam[imin] > Tb),
                                      lam_t=[float(x) for x in lam[::max(1, len(tgrid) // 400)]])
    out["operators"] = {str(k_): dict(n=v["n"], g_max=float(np.max(v["g"])), g_t0=float(v["g"][int(np.argmin(np.abs(np.asarray(tgrid))))]))
                        for k_, v in ops.items() if np.max(v["g"]) > 1e-12}
    out["wall_s"] = time.time() - T0
    r = out["EB"]["1e+16"]
    V(f"[M8-S3] {label}: E_B = 1e16 GeV (mu = {r['mu']:.3e}): min_t Lambda_sc/H_B = {r['min_Lambda_over_HB']:.3e} at t = {r['t_at_min']:+.4f} "
      f"({r['operator_at_min']}); Lambda/H_B(t=0) = {r['Lambda_over_HB_t0']:.3e}; T_b/H_B = {r['T_b_over_H_B']:.3e}  [{out['wall_s']:.0f}s]")
    return out


def scalar_power(cf, ks, t_i=-60.0, t_e=10.0, method="DOP853", rtol=1e-11, atol=1e-14):
    """vacuum zeta~ modes (mu = 1 normalisation): v = z zeta, z = a sqrt(2 G_S); start deep in the contracting radiation-like phase with
    zeta = e^{-ik tau}/(sqrt(2k) z) (z''/z -> 0); P_hat(k) = mu^2 P_zeta = k^3 |zeta_k(t_e)|^2/(2 pi^2); Wronskian check."""
    from scipy.integrate import solve_ivp
    bgf = make_bgfun(cf)
    a, G, F = bgf["a"], bgf["G"], bgf["F"]
    out = []
    for k in ks:
        aa = a(t_i); z = aa * math.sqrt(2 * G(t_i))
        u0 = 1 / (math.sqrt(2 * k) * z)
        ud = u0 * (-1j * k / aa - bgf["H"](t_i))
        pi0 = aa**3 * G(t_i) * ud
        def rhs(x, y):
            ax = a(x)
            return [y[2] / (ax**3 * G(x)), y[3] / (ax**3 * G(x)), -ax * F(x) * k * k * y[0], -ax * F(x) * k * k * y[1]]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = solve_ivp(rhs, (t_i, t_e), [u0, 0.0, pi0.real, pi0.imag], method=method, rtol=rtol, atol=atol)
        y = s.y[:, -1]
        W = 2 * (y[1] * y[2] - y[0] * y[3]) * 2      # i(z pi* - z* pi) normalisation: 2 Im -> expect 1 (pi = a^3 G zeta_dot, action int a^3 G zeta_dot^2)
        out.append(dict(k=k, P_hat=k**3 * (y[0]**2 + y[1]**2) / (2 * math.pi**2), wronskian=W))
    return out


# =====================================================================================================================
# MAIN
# =====================================================================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--skip-fd", action="store_true", help="skip the (slow) covariant finite-difference cross-check")
    args = ap.parse_args()
    res = {}
    RES_DIR.mkdir(exist_ok=True); CACHE.mkdir(parents=True, exist_ok=True)
    if args.resume and (RES_DIR / "M8_results.json").exists():
        res = json.loads((RES_DIR / "M8_results.json").read_text())
        if (RES_DIR / "M8_log.txt").exists():
            LOG.extend((RES_DIR / "M8_log.txt").read_text().splitlines())
        V(f"\n[resume] sections present: {sorted(res.keys())}")
    V(f"M8 OH-10 deep dive — started {time.strftime('%Y-%m-%d %H:%M:%S')} (fast={args.fast}, workers={args.workers})")
    res["conventions"] = dict(signature="(-,+,+,+)", X="g^{mu nu} phi_mu phi_nu", gauge="unitary phi = t/t_B", units="t_B = 1, M_Pl,red = 1 (classical)",
                              mu="M/H_B = (sqrt3/2)(M/E_B)^2", M_GeV=M_GEV)
    # ---------------- Part 1
    V("\n=== PART 1: covariant DHOST Ia -> ADM, degeneracy, EFT map, background ===")
    if "part1" not in res:
        rows = check_covariant_reduction()
        deg = derive_degeneracy()
        res["part1"] = dict(covariant_identity_rows=rows, degeneracy=deg)
    qpath = CACHE / "Q.pkl"
    if qpath.exists() and args.resume:
        Q = pickle.loads(qpath.read_bytes())
    else:
        Q = derive_quadratic()
        qpath.write_bytes(pickle.dumps(Q))
    res["part1"]["eft"] = {k_: str(v) for k_, v in Q["eft"].items()}
    res["part1"]["G_S"] = str(Q["GS"]); res["part1"]["F_S"] = str(Q["FS"]); res["part1"]["background_eqs"] = dict(E_N=str(Q["EN"]), E_zeta=str(Q["Ez"]))
    cf = m2a_closed_forms(Q)
    cov = covariant_from_closed(Q, cf)
    tg = gamma_crossing(cf)
    res["part1"]["t_gamma"] = mp.nstr(tg, 30)
    res["part1"]["covariant_functions"] = {k_: str(v) for k_, v in cov.items()}
    res["part1"]["background_residuals"] = background_check(cov, cf, "M2a bounce (minimal cubic data)")
    rows, asym = covariant_table(cov, cf, tg)
    res["part1"]["covariant_table"] = rows; res["part1"]["asymptotics_t2_times"] = asym
    save(res)
    # ---------------- Part 2
    V("\n=== PART 2: exact cubic action S3[zeta~], covariant cross-check, Laurent audit at t_gamma ===")
    if not (CACHE / "M8_vertex_gen.py").exists() or not args.resume or "part2" not in res:
        C3 = derive_cubic(Q)
        (CACHE / "C3.pkl").write_bytes(pickle.dumps(C3))
        res["part2"] = dict(cubic=dict(npat=C3["npat"], nterms_unreduced=C3["nterms_unreduced"], Xi=str(C3["Xi"]), Zc=str(C3["Zc"])))
        save(res)
    C3 = pickle.loads((CACHE / "C3.pkl").read_bytes())
    if "fd" not in res["part2"] and not args.skip_fd:
        fd = [fd_crosscheck(Q, C3, cov, cf, mp.mpf("1.5"), mp.mpf("0.15"), args.workers)]
        if not args.fast:
            fd.append(fd_crosscheck(Q, C3, cov, cf, mp.mpf("0.2"), mp.mpf("0.08"), args.workers))
        res["part2"]["fd"] = fd
        save(res)
    if "laurent_minimal" not in res["part2"]:
        La = laurent_audit(cf, tg)
        cache = La.pop("_cache")
        res["part2"]["laurent_minimal"] = La
        res["part2"]["ibp_minimal"] = ibp_removability(cf, tg, cache)
        save(res)
    V("[M8-S2] minimal model: local pole orders (equilateral, d = 1e-6..1e-12): " +
      ", ".join(f"{p}: {np.mean([x[1] for x in v]):.2f}" for p, v in res["part2"]["laurent_minimal"]["local_slopes"]["equilateral"].items()))
    V("[M8-S2] minimal model, optimal IBP residual of the principal parts: " +
      ", ".join(f"{k_} {v['relative_residual']:.1e}" for k_, v in res["part2"]["ibp_minimal"].items()))
    if "ward" not in res["part2"]:
        res["part2"]["ward"] = ward_identity_check(cf)
        save(res)
    if "tuning" not in res["part2"]:
        V("[M8-S2] free-function tuning at t_gamma (principal parts of the vertex are affine in the cubic-order covariant data; exact least squares"
          " with all total derivatives, jointly over shapes):")
        res["part2"]["tuning"] = tuning_audit(cf, tg, args.workers, cache_file=CACHE / "PP_cubic.pkl")
        save(res)
    tp = tune_p3(cf, tg, args.workers, cache_file=CACHE / "PP_p3_m2a.pkl")
    sigma_p3 = mp.mpf("0.5")
    res["part2"]["p3_conditions"] = dict(residual=tp["residual"], rank=tp["rank"], taylor=tp["taylor"], sigma=float(sigma_p3),
                                         form="P_XXX(phi) = [c0 + c1 (phi - phi_g) + c2 (phi - phi_g)^2] exp(-((phi - phi_g)/sigma)^6)")
    V(f"[M8-S2 VERIFIED] exact gamma-crossing conditions (P_XXX only; Q_XX = Q_XXX = f_XX = f_XXX = 0): " +
      ", ".join(f"{k_} = {v}" for k_, v in tp["taylor"].items()) + f"  (joint residual {tp['residual']:.1e}, rank {tp['rank']})")
    assert tp["residual"] < 1e-40
    cft = m2a_closed_forms(Q, extra={"p3": tuned_p3_expr(tp["coeffs"], tg, sigma_p3)})
    covt = covariant_from_closed(Q, cft)
    res["part2"]["tuned_background_residuals"] = background_check(covt, cft, "M2a + tuned P_XXX")
    if "laurent_tuned" not in res["part2"]:
        Lt = laurent_audit(cft, tg)
        cache_t = Lt.pop("_cache")
        res["part2"]["laurent_tuned"] = dict(local_slopes=Lt["local_slopes"])
        res["part2"]["ibp_tuned"] = ibp_removability(cft, tg, cache_t)
        save(res)
    V("[M8-S2 VERIFIED] tuned model: optimal-IBP residual of all t_gamma principal parts (incl. the shape 'scalene-2' NOT used in the tuning): " +
      ", ".join(f"{k_} {v['relative_residual']:.1e}" for k_, v in res["part2"]["ibp_tuned"].items()))
    assert max(v["relative_residual"] for v in res["part2"]["ibp_tuned"].values()) < 1e-40
    rv = RegVertex(cft, tg)
    if "regular_vertex" not in res["part2"] or "part3" not in res or "part4" not in res:
        rv.precompute([tuple(l * x for x in SHAPES_F[sh]) for sh in SHAPES_F for l in LAMS] +
                      [tuple(x for x in SHAPES_F[sh]) for sh in SHAPES_F], args.workers)
        res["part2"]["regular_vertex"] = {sh: regular_vertex_check(rv, SHAPES_F[sh], deltas=("1e-3", "1e-4", "1e-5", "1e-6")) for sh in ("equilateral", "squeezed")}
        res["part2"]["regular_vertex_ibp_residual_max"] = max(rv.residuals.values())
        save(res)
    V(f"[M8-S2] IBP-regularised vertex V_reg = V - D[b w]: max IBP residual = {res['part2']['regular_vertex_ibp_residual_max']:.1e}; "
      f"max_P |V_reg| at t_gamma +- 1e-3 .. 1e-6 (equilateral): " +
      ", ".join(f"{k_}: {max(v.values()):.4e}" for k_, v in res["part2"]["regular_vertex"]["equilateral"].items()))
    # ---------------- Part 3
    V("\n=== PART 3: strong-coupling scales Lambda_a(t), E_B window ===")
    near_pts = np.array([1e-4, 1e-3, 3e-3, 1e-2, 2e-2])
    tgrid = np.unique(np.concatenate([np.linspace(-10, 10, 801 if args.fast else 2001),
                                      float(tg) + np.concatenate([-near_pts, near_pts, -np.geomspace(0.03, 0.3, 12), np.geomspace(0.03, 0.3, 12)])]))
    tgrid2 = np.unique(np.concatenate([np.linspace(-10, 10, 1601 if args.fast else 4001),
                                       float(tg) + np.concatenate([-near_pts * 1.5, near_pts * 1.5, -np.geomspace(0.03, 0.3, 24), np.geomspace(0.03, 0.3, 24)])]))
    if "part3" not in res:
        sc = strong_coupling_scan(cf, tg, tgrid, "M2a minimal cubic data")
        sc2 = strong_coupling_scan(cf, tg, tgrid2, "M2a minimal (2x grid)")
        st = strong_coupling_scan(cft, tg, tgrid, "M2a + tuned P_XXX (IBP-regularised vertex)", vfun=rv)
        st2 = strong_coupling_scan(cft, tg, tgrid2, "M2a + tuned P_XXX (2x grid)", vfun=rv)
        def far(d):
            tt = np.asarray(d["t"])[::max(1, len(d["t"]) // 400)]
            return min(x for x, t_ in zip(d["EB"]["1e+16"]["lam_t"], tt) if abs(t_ - float(tg)) > 0.3)
        pk = scalar_power(cf, [0.25, 0.5, 1.0, 2.0, 4.0])
        res["part3"] = dict(minimal=sc, tuned=st,
                            minimal_2x=dict(EB={k_: dict(min_Lambda_over_HB=v["min_Lambda_over_HB"]) for k_, v in sc2["EB"].items()}),
                            tuned_2x=dict(EB={k_: dict(min_Lambda_over_HB=v["min_Lambda_over_HB"], t_at_min=v["t_at_min"]) for k_, v in st2["EB"].items()}),
                            min_far_from_tgamma=far(sc), scalar_power=pk)
        save(res)
    # ---------------- Part 4
    V("\n=== PART 4: in-in diagnostics, conversion C2, ekpyrotic -> DHOST -> radiation matching ===")
    P4 = res.setdefault("part4", {})
    if True:                                    # every Part-4 subsection is resumable on its own
        P4["c2"] = derive_c2_fnl()
        if "inin_minimal" not in P4:
            # (a) minimal model: in-in f_NL at k ~ k_B with |t - t_gamma| > delta excised -> divergence law f_NL = C delta^{-p}
            dl = (1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4)
            mi = {}
            for sh in ("equilateral", "squeezed", "folded"):
                r = inin_bispectrum(cf, tg, 1.0, shape=sh, deltas=dl)
                r["C_leading"] = r["fNL_vs_delta"]["0.0001"] * 1e-4**(-r["divergence_exponent"])
                mi[sh] = r
            r2 = inin_bispectrum(cf, tg, 1.0, deltas=dl, res=2)
            rR = inin_bispectrum(cf, tg, 1.0, deltas=dl, method="Radau")
            rd = inin_bispectrum(cf, tg, 1.0, deltas=dl, damp=0.02)
            mi["convergence"] = dict(res2_rel=abs(r2["fNL_vs_delta"]["0.0001"] / mi["equilateral"]["fNL_vs_delta"]["0.0001"] - 1),
                                     radau_rel=abs(rR["fNL_vs_delta"]["0.0001"] / mi["equilateral"]["fNL_vs_delta"]["0.0001"] - 1),
                                     damp_abs_shift_delta01=abs(rd["fNL_vs_delta"]["0.1"] - mi["equilateral"]["fNL_vs_delta"]["0.1"]))
            # classical super-horizon modes (CMB-like kappa = k/k_B): coefficient of the delta^{-3} divergence vs kappa
            cm = {}
            for kap in (1e-1, 3e-2, 1e-2):
                r = inin_bispectrum(cf, tg, kap, ic="superhorizon", t_i=-20.0, deltas=(1e-2, 3e-3, 1e-3, 3e-4, 1e-4), amp=1e3)
                cm[f"{kap:g}"] = dict(fNL_vs_delta=r["fNL_vs_delta"], divergence_exponent=r["divergence_exponent"],
                                      C_leading=(r["fNL_vs_delta"]["0.0001"] - r["fNL_vs_delta"]["0.01"]) / (1e-4**-3 - 1e-2**-3))
            kv = np.array([1e-1, 3e-2, 1e-2]); Cv = np.abs([cm[f"{k_:g}"]["C_leading"] for k_ in kv])
            mi["superhorizon"] = dict(by_kappa=cm, C_kappa_power=float(np.polyfit(np.log(kv[1:]), np.log(Cv[1:]), 1)[0]))
            P4["inin_minimal"] = mi
            V("[M8-S4] minimal model, in-in f_NL(k ~ k_B) with |t - t_gamma| > delta: " +
              ", ".join(f"{sh}: f_NL = {v['C_leading']:+.4e} (t_B/delta)^{-v['divergence_exponent']:.4f}" for sh, v in mi.items() if sh in ("equilateral", "squeezed", "folded")) +
              f"; 2x quadrature {mi['convergence']['res2_rel']:.1e}, Radau {mi['convergence']['radau_rel']:.1e}; super-horizon C(kappa) ~ kappa^{mi['superhorizon']['C_kappa_power']:.2f}")
        if "inin_tuned" not in P4:
            # (b) tuned model: regular vertex, integrated through t_gamma
            tu = {}
            for sh in ("equilateral", "squeezed", "folded"):
                r1 = inin_bispectrum_reg(cft, tg, rv, 1.0, shape=sh)
                r2 = inin_bispectrum_reg(cft, tg, rv, 1.0, shape=sh, res=2)
                rR = inin_bispectrum_reg(cft, tg, rv, 1.0, shape=sh, method="Radau") if sh == "equilateral" else dict(fNL=float("nan"))
                tu[sh] = dict(fNL=r1["fNL"], fNL_res2=r2["fNL"], fNL_Radau=rR["fNL"], wronskian=r1["wronskian_max"], sides=r1["sides"])
            P4["inin_tuned"] = tu
            V("[M8-S4] tuned model, in-in f_NL(k ~ k_B, t_e = 10 t_B) through t_gamma (regular vertex): " +
              ", ".join(f"{sh}: {v['fNL']:+.5e} (2x {v['fNL_res2']:+.5e}, Radau {v['fNL_Radau']:+.5e})" for sh, v in tu.items()))
        # ekpyrotic -> DHOST -> radiation
        cfe = ekp_closed_forms()
        ekp = EkpBackground(cfe)
        bgfe = make_bgfun(cfe, ekp)
        tt = np.linspace(-60, 60, 24001)
        Gv = sp.lambdify(TS, cfe["GS"], "numpy")(tt)
        tge = mp.findroot(sp.lambdify(TS, cfe["Th"], "mpmath"), mp.mpf("-0.574"))
        Nfun = sp.lambdify(TS, cfe["N"], "numpy")
        P4["ekp_background"] = dict(t_c=EKP["t_c"], t_s=EKP["t_s"], min_GS=float(Gv.min()), min_FS=float(Gv.min()), cs2=1.0, t_gamma=mp.nstr(tge, 20),
                                    N_at_tgamma=float(Nfun(float(tge))), H2a4_late=ekp.H2a4,
                                    w_early=float(-1 - 2 * float(sp.lambdify(TS, sp.diff(cfe["H"], TS), "numpy")(-5e4)) / (3 * float(ekp.Hf(-5e4))**2)),
                                    w_late=float(-1 - 2 * float(sp.lambdify(TS, sp.diff(cfe["H"], TS), "numpy")(5e4)) / (3 * float(ekp.Hf(5e4))**2)))
        assert Gv.min() > 0
        V(f"[M8-S4] ekpyrotic -> DHOST -> radiation: w(early) = {P4['ekp_background']['w_early']:.4f}, w(late) = {P4['ekp_background']['w_late']:.4f}, "
          f"min G_S = min F_S = {Gv.min():.4f} > 0, c_s^2 = c_T^2 = 1, t_gamma = {float(tge):.6f}")
        if "ekp_strong_coupling" not in P4:
            prov = bg_derivs_ekp(cfe, ekp)
            tpe = tune_p3(cfe, tge, args.workers, bgd=prov[1], cache_file=CACHE / "PP_p3_ekp.pkl")
            cfe_t = dict(cfe, p3=tuned_p3_expr(tpe["coeffs"], tge, sigma_p3))
            prov_t = bg_derivs_ekp(cfe_t, ekp)
            rve = RegVertex(cfe_t, tge, bgd_mp=prov_t[1])
            rve.precompute([tuple(l * x for x in SHAPES_F[sh]) for sh in SHAPES_F for l in LAMS], args.workers)
            P4["ekp_p3_conditions"] = dict(residual=tpe["residual"], taylor=tpe["taylor"], rv_ibp_residual_max=max(rve.residuals.values()))
            V(f"[M8-S4] ekpyrotic background: gamma-crossing conditions " + ", ".join(f"{k_} = {v[:14]}" for k_, v in tpe["taylor"].items()) +
              f" (residual {tpe['residual']:.1e}); regular-vertex IBP residual {max(rve.residuals.values()):.1e}")
            tgr = np.unique(np.concatenate([np.linspace(-10, 10, 801), float(tge) + np.concatenate([-near_pts, near_pts, -np.geomspace(0.03, 0.3, 10), np.geomspace(0.03, 0.3, 10)])]))
            P4["ekp_strong_coupling"] = strong_coupling_scan(cfe_t, tge, tgr, "ekpyrotic->DHOST + tuned P_XXX (E_B scan)", bgprov=prov_t, vfun=rve)
        if "zeta_transfer" not in P4:
            P4["zeta_transfer"] = {}
            for k in (1e-3, 1e-2, 1e-1):
                rD = zeta_transfer(bgfe, k); rR = zeta_transfer(bgfe, k, method="Radau")
                P4["zeta_transfer"][f"{k:g}"] = dict(T_DOP853=rD["T"], T_Radau=rR["T"], wronskian=rD["wronskian_maxdev"], T_minus_1=rD["T"] - 1)
            V("[M8-S4] zeta~ transfer through ekpyrosis + bounce (t = -20 -> +20): " +
              ", ".join(f"k={k}: T-1 = {v['T_minus_1']:+.2e} (Radau {v['T_Radau'] - 1:+.2e}, W {v['wronskian']:.1e})" for k, v in P4["zeta_transfer"].items()))
        if "chi" not in P4:
            ns_t = 0.9743
            nu = 1.5 - (ns_t - 1) / 2
            kappa = (49 / 64) * (nu**2 - 0.25 + 6 / 49)
            ks = np.geomspace(3e-5, 3e-4, 7)                  # k/(aH) <= 0.015 at the tachyonic switch-off (t = -6 t_B)
            chD = chi_spectrum(bgfe, ks, kappa); chR = chi_spectrum(bgfe, ks, kappa, method="Radau")
            P4["chi"] = dict(kappa=kappa, ns_target=ns_t, ns_before=chD["ns_before"], ns_after=chD["ns_after"], ns_after_Radau=chR["ns_after"],
                             wronskian=chD["wronskian_maxdev"], P_ratio=chD["P_ratio"])
            V(f"[M8-S4] entropic chi (kappa = {kappa:.4f} for n_s = {ns_t}): n_s before bounce {chD['ns_before']:.5f}, after {chD['ns_after']:.5f} "
              f"(Radau {chR['ns_after']:.5f}); Wronskian {chD['wronskian_maxdev']:.1e}")
        if "tensor" not in P4:
            # tensors: Omega_GW^exact on the ekpyrotic -> DHOST background (M7 solver); M2a background = M7 BG-4
            xs = np.geomspace(1e-3, 20, 24 if args.fast else 60)
            ten = tensor_spectrum(ekp, xs)
            ns_ = np.array([r["n"] for r in ten])
            I3 = float(np.trapezoid(xs**4 * ns_, np.log(xs)))
            T = {}
            for EB in (1e14, 1e15, 1e16, 1e17, 1e18):
                mu = mu_of_EB(EB)
                Ob = I3 / (3 * math.pi**2 * mu**2 * ekp.H2a4)
                T[f"{EB:.0e}"] = dict(mu=mu, Omega_b=Ob, OmGW_h2=OR0H2 * G_DIL * Ob)
            P4["tensor"] = T
            P4["tensor_spectrum"] = dict(k=xs.tolist(), n=ns_.tolist(), I3=I3, wronskian_rel_max=float(max(r["wronskian"] for r in ten)))
            V(f"[M8-S4] tensors on ekpyrotic->DHOST: I3 = int k^3 n dk = {I3:.4e}; Omega_GW h^2 = " +
              ", ".join(f"{k_}: {v['OmGW_h2']:.2e}" for k_, v in T.items()))
        res["part4"] = P4
        save(res)
    # ---------------- Part 5
    V("\n=== PART 5: observational scorecard ===")
    res["part5"] = dict(scorecard=scorecard(res), eb_window_tuned=eb_window(res, "tuned"), eb_window_minimal=eb_window(res, "minimal"))
    res["part5"]["E_B_max_crit1"] = eb_crossing(res["part5"]["eb_window_tuned"])
    # robust upper edge: Lambda_sc in the regular region |t - t_gamma| > 0.3 (identical for every completion whose cubic tuning is
    # localised inside |t - t_gamma| < 0.3; minimal-model scan, sub-sampled grid)
    scm = res["part3"]["minimal"]
    tt = np.asarray(scm["t"])[::max(1, len(scm["t"]) // 400)]
    farw = {}
    for k_, v in scm["EB"].items():
        lam = np.asarray(v["lam_t"]); msk = np.abs(tt[:len(lam)] - float(tg)) > 0.3
        i = int(np.argmin(np.where(msk, lam, np.inf)))
        farw[k_] = dict(min_Lambda_over_HB=float(lam[i]), t_at_min=float(tt[i]), operator_at_min="(regular region)")
    res["part5"]["far_region"] = farw
    res["part5"]["E_B_max_far"] = eb_crossing(farw)
    # the criterion of the mission (Lambda_sc >> H_B at t = 0 and t_gamma) applies to the bounce region |t| <= 2 t_B; outside it the
    # relevant comparison is with the local expansion rate: Lambda_sc(t) / |H(t)|  (H in units of H_B = 1/t_B)
    def region_stats(scan, Hfun, label):
        tt_ = np.asarray(scan["t"])[::max(1, len(scan["t"]) // 400)]
        out = {}
        for k_, v in scan["EB"].items():
            lam = np.asarray(v["lam_t"]); t_ = tt_[:len(lam)]
            inb = np.abs(t_) <= 2.0
            ib = int(np.argmin(np.where(inb, lam, np.inf)))
            Hl = np.abs(np.array([Hfun(x) for x in t_]))
            ratio = np.where(inb, np.inf, lam / np.maximum(Hl, 1e-300))
            io = int(np.argmin(ratio))
            out[k_] = dict(min_Lambda_over_HB=float(lam[ib]), t_at_min=float(t_[ib]), operator_at_min=f"(bounce region, {label})",
                           min_Lambda_over_localH_outside=float(ratio[io]), t_localH=float(t_[io]))
        return out
    Hm2a = lambda x: x / (2 * (1 + x * x))
    res["part5"]["bounce_region_tuned"] = region_stats(res["part3"]["tuned"], Hm2a, "M2a tuned")
    res["part5"]["E_B_max_bounce_region"] = eb_crossing(res["part5"]["bounce_region_tuned"])
    if "ekp_strong_coupling" in res.get("part4", {}):
        ekpH = sp.lambdify(TS, ekp_closed_forms()["H"], "math")
        res["part5"]["bounce_region_ekp"] = region_stats(res["part4"]["ekp_strong_coupling"], ekpH, "ekpyrotic tuned")
        res["part5"]["E_B_max_bounce_region_ekp"] = eb_crossing(res["part5"]["bounce_region_ekp"])
    V(f"[M8-S5] bounce region |t| <= 2 t_B: E_B,max = {res['part5']['E_B_max_bounce_region'].get('E_B_max')} GeV (M2a tuned), "
      f"{res['part5'].get('E_B_max_bounce_region_ekp', {}).get('E_B_max')} GeV (ekpyrotic tuned); outside: min Lambda_sc/|H(t)| at E_B = 1e16 = "
      f"{res['part5']['bounce_region_tuned']['1e+16']['min_Lambda_over_localH_outside']:.3e} (M2a), "
      f"{res['part5'].get('bounce_region_ekp', {}).get('1e+16', {}).get('min_Lambda_over_localH_outside', float('nan')):.3e} (ekpyrotic)")
    if "ekp_strong_coupling" in res.get("part4", {}):
        res["part5"]["E_B_max_crit1_ekp"] = eb_crossing({k_: dict(min_Lambda_over_HB=v["min_Lambda_over_HB"], operator_at_min=v["operator_at_min"],
                                                                  t_at_min=v["t_at_min"]) for k_, v in res["part4"]["ekp_strong_coupling"]["EB"].items()})
    V(f"[M8-S5] tuned model: E_B,max (min_t Lambda_sc >= 10 H_B) = {res['part5']['E_B_max_crit1'].get('E_B_max')} GeV; ekpyrotic background: "
      f"{res['part5'].get('E_B_max_crit1_ekp', {}).get('E_B_max')} GeV")
    for k_, w in res["part5"]["eb_window_tuned"].items():
        V(f"  [E_B window, tuned] E_B = {k_} GeV: min Lambda_sc/H_B = {w['min_Lambda_over_HB']:.3e} ({'PASS' if w['crit1'] else 'FAIL'} >= 10), "
          f"T_b/Lambda = {w['T_b_over_Lambda']:.3e}, T_rh,max = {w['T_rh_max_GeV']:.3e} GeV")
    for r in res["part5"]["scorecard"]:
        V(f"  {r['category']:10s} {r['quantity']:48s} pred {r['prediction']!s:>12.12} -> {r['status']}")
    res["wall_total_s"] = time.time() - T_START
    save(res)
    return res, Q, cf, cov, tg



def bg_derivs_ekp(cfe, ekp):
    """background-derivative providers for the vertex on the ekpyrotic background: (numpy, mpmath) dicts of callables."""
    num, mpd = {}, {}
    for n in BG_NAMES:
        if n == "a":
            continue
        for k_ in range(5):
            num[f"{n}_{k_}"] = sp.lambdify(TS, sp.diff(cfe[n], TS, k_), "numpy")
            mpd[f"{n}_{k_}"] = sp.lambdify(TS, sp.diff(cfe[n], TS, k_), "mpmath")
    for k_ in range(5):
        num[f"a_{k_}"] = (lambda x, k_=k_: ekp.a_derivs(x)[k_])
    def a_mp_k(x, k_):
        a = ekp.a_mp(x)
        H = [ekp.Hdmp[j](x) for j in range(4)]
        return [a, a * H[0], a * (H[1] + H[0]**2), a * (H[2] + 3 * H[0] * H[1] + H[0]**3),
                a * (H[3] + 4 * H[0] * H[2] + 3 * H[1]**2 + 6 * H[0]**2 * H[1] + H[0]**4)][k_]
    for k_ in range(5):
        mpd[f"a_{k_}"] = (lambda x, k_=k_: a_mp_k(x, k_))
    return num, mpd


def load_m7():
    import importlib.util as ilu
    spec = ilu.spec_from_file_location("m7mod", str(HERE / "M7_OH9_nonlinear_gw_bounce_backreaction.py"))
    mod = ilu.module_from_spec(spec); sys.modules["m7mod"] = mod; spec.loader.exec_module(mod)
    return mod


class M2aTensorBG:
    """M7 interface for the closed-form M2a background (a = (1+t^2)^{1/4}, t_B = 1)."""
    t_scale = 0.5

    def __init__(self):
        self._a = sp.lambdify(TS, (1 + TS**2)**sp.Rational(1, 4), "math")
        H = TS / (2 * (1 + TS**2))
        self._Hd = [sp.lambdify(TS, sp.diff(H, TS, k_), "math") for k_ in range(4)]

    def aH(self, x):
        return self._a(x), self._Hd[0](x)

    def state(self, x):
        return self._a(x), [f(x) for f in self._Hd] + [0.0]


def tensor_spectrum(bg, xs, workers=1):
    """|beta_k|^2 of tensor modes (c_T = 1, G_T = F_T = M^2/... constant in DHOST Ia with A1 = 0) with the M7 solver (DOP853, WKB-4 matching)."""
    M7 = load_m7()
    bg.t_scale = getattr(bg, "t_scale", 0.5)
    out = []
    for k in xs:
        r = M7.solve_mode(bg, float(k))
        out.append(dict(k=float(k), n=r["n"], wronskian=r["wronskian_err"] / (1 + 2 * r["n"])))
    return out


def bounce_cubic_superhorizon(cf, tg, kappa=1e-2, deltas=(1e-1, 3e-2, 1e-2, 3e-3, 1e-3), t0=-20.0, t1=20.0, shape="equilateral"):
    """S3 evaluated on the classical super-horizon solutions (zeta~ = 1 at t0, pi = 0) for momenta kappa * shape, with the
    gamma-crossing excised (|t - t_gamma| > delta): measures whether the bounce contribution to f_NL on large scales is finite.
    Returns I(delta) / kappa^2 (the leading k^2 coefficient) for each delta and the fitted divergence exponent."""
    from scipy.integrate import solve_ivp
    VG = load_vertex()
    bgf = make_bgfun(cf)
    bgn = bg_derivs(cf, "numpy")
    kk = tuple(kappa * np.array(SHAPES_F[shape]))
    ksq = [kk[0]**2, kk[1]**2 + kk[2]**2, (kk[0] + kk[1])**2 + kk[2]**2]
    sols = []
    for q in ksq:
        kq = math.sqrt(q)
        def rhs(x, y, kq=kq):
            aa = bgf["a"](x)
            return [y[1] / (aa**3 * bgf["G"](x)), -aa * bgf["F"](x) * kq * kq * y[0]]
        sols.append(solve_ivp(rhs, (t0, t1), [1.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True))
    out = {}
    tgf = float(tg)
    for d in deltas:
        tot = 0.0
        for lo, hi in ((t0, tgf - d), (tgf + d, t1)):
            u = np.linspace(0, 1, 4001)
            # cluster nodes towards t_gamma: x = lo + (hi - lo) * (1 - (1-u)^4) on the left segment, symmetric on the right
            x = lo + (hi - lo) * (1 - (1 - u)**4) if hi <= tgf else lo + (hi - lo) * u**4
            B = {k_: f_(x) * np.ones_like(x) for k_, f_ in bgn.items()}
            v = VG.vertex(B, *kk)
            legs = [(s.sol(x)[0], s.sol(x)[1] / (bgf_a := np.array([bgf["a"](xx)**3 * bgf["G"](xx) for xx in x]))) for s in sols]
            integrand = np.zeros_like(x)
            for p in PATS:
                term = np.real(np.asarray(v[p], dtype=complex)) * np.ones_like(x)
                for a_ in range(3):
                    term = term * (legs[a_][1] if p[a_] else legs[a_][0])
                integrand += term
            tot += float(np.trapezoid(integrand, x))
        out[f"{d:g}"] = tot / kappa**2
    ds = np.array(deltas); Is = np.abs(np.array([out[f"{d:g}"] for d in deltas]))
    slope = float(np.polyfit(np.log(ds[-3:]), np.log(Is[-3:]), 1)[0])
    return dict(I_over_k2=out, divergence_exponent=slope)


def mode_functions(bgf, k, t_i, t_e, ic="vacuum", method="DOP853", rtol=1e-12, atol=1e-14, amp=1.0):
    """complex zeta~ mode function u_k(t) of S2 = int a^3 [G_S zeta~_dot^2 - F_S k^2 zeta~^2/a^2] (mu = 1 units) with dense output.
    ic = 'vacuum': u = e^{-ik tau}/(sqrt(2k) z), z = a sqrt(2 G_S), at t_i in the sub-horizon contracting phase;
    ic = 'superhorizon': u = amp, pi_c = 2 a^3 G_S u_dot = -i/(2 amp) (canonical Wronskian u pi_c* - u* pi_c = i); a large amp
    = a classical (highly occupied) super-horizon perturbation, for which f_NL -> its classical, amp-independent limit."""
    from scipy.integrate import solve_ivp
    a, G, F, H = bgf["a"], bgf["G"], bgf["F"], bgf["H"]
    aa = a(t_i)
    if ic == "vacuum":
        z = aa * math.sqrt(2 * G(t_i))
        u0 = 1 / (math.sqrt(2 * k) * z)
        ud = u0 * (-1j * k / aa - H(t_i))
    else:
        u0 = amp + 0j
        ud = -0.5j / (2 * aa**3 * G(t_i) * amp)
    pi0 = aa**3 * G(t_i) * ud
    def rhs(x, y):
        ax = a(x); g3 = ax**3 * G(x); fk = ax * F(x) * k * k
        return [y[2] / g3, y[3] / g3, -fk * y[0], -fk * y[1]]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = solve_ivp(rhs, (t_i, t_e), [u0.real, u0.imag, pi0.real, pi0.imag], method=method, rtol=rtol, atol=atol, dense_output=True)
    y = s.y
    wr = np.max(np.abs(2 * 2 * (y[1] * y[2] - y[0] * y[3]) - 1))     # 2 a^3 G (u u_dot* - u* u_dot) / i - 1 along the solution
    def u(x):
        v = s.sol(x)
        return v[0] + 1j * v[1]
    def ud_(x):
        v = s.sol(x)
        g3 = np.array([a(xx)**3 * G(xx) for xx in np.atleast_1d(x)])
        return (v[2] + 1j * v[3]) / g3
    return dict(u=u, ud=ud_, ue=complex(y[0, -1] + 1j * y[1, -1]), wronskian=float(wr), nfev=int(s.nfev))


def _gl_nodes(lo, hi, n_panels, order=16, log_to=None):
    """composite Gauss-Legendre nodes on [lo, hi]; with log_to = t_gamma the panels are geometric in |t - t_gamma|."""
    xg, wg = np.polynomial.legendre.leggauss(order)
    if log_to is None:
        edges = np.linspace(lo, hi, n_panels + 1)
        X, W = [], []
        for a_, b_ in zip(edges[:-1], edges[1:]):
            X.append((a_ + b_) / 2 + (b_ - a_) / 2 * xg); W.append((b_ - a_) / 2 * wg)
        return np.concatenate(X), np.concatenate(W)
    # geometric panels in s = ln|t - t_gamma|
    d_lo, d_hi = sorted((abs(lo - log_to), abs(hi - log_to)))
    sgn = 1.0 if lo >= log_to else -1.0
    edges = np.linspace(math.log(d_lo), math.log(d_hi), n_panels + 1)
    X, W = [], []
    for a_, b_ in zip(edges[:-1], edges[1:]):
        sv = (a_ + b_) / 2 + (b_ - a_) / 2 * xg
        X.append(log_to + sgn * np.exp(sv)); W.append((b_ - a_) / 2 * wg * np.exp(sv))
    return np.concatenate(X), np.concatenate(W)


def inin_bispectrum(cf, tg, kappa, shape="equilateral", deltas=(1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4), ic="vacuum",
                    t_i=-60.0, t_e=10.0, method="DOP853", res=1, damp=0.05, amp=1.0):
    """tree-level in-in bispectrum of zeta~ from the exact on-shell cubic vertex (mu = 1 units; f_NL is mu-independent at tree level):
        B = -2 Im[ prod_a u_a(t_e) int dt vertex(t; u_a^*, u_a_dot^*) ],   f_NL = (5/6) B / (P1 P2 + P2 P3 + P3 P1),  P = |u(t_e)|^2,
    with the gamma-crossing excised (|t - t_gamma| > delta).  The early-time end uses an i-epsilon damping exp(-damp (t_i' - t)^2)
    below t_i' = t_i/2 (checked by varying damp).  res = 2 doubles every quadrature panel count."""
    VG = load_vertex()
    bgf = make_bgfun(cf)
    bgn = bg_derivs(cf, "numpy")
    kk = tuple(kappa * np.array(SHAPES_F[shape]))
    ks = shape_sides(kk)
    modes = [mode_functions(bgf, kq, t_i, t_e, ic=ic, method=method, amp=amp) for kq in ks]
    ue = np.array([m["ue"] for m in modes])
    P = np.abs(ue)**2
    norm = P[0] * P[1] + P[1] * P[2] + P[2] * P[0]
    tgf = float(tg)
    def integral(lo, hi, n_panels, log_to=None):
        x, w = _gl_nodes(lo, hi, n_panels * res, log_to=log_to)
        B = {k_: f_(x) * np.ones_like(x) for k_, f_ in bgn.items()}
        v = VG.vertex(B, *kk)
        legs = [(np.conj(m["u"](x)), np.conj(m["ud"](x))) for m in modes]
        integrand = np.zeros_like(x, dtype=complex)
        for p in PATS:
            term = np.asarray(v[p], dtype=complex) * np.ones_like(x)
            for a_ in range(3):
                term = term * (legs[a_][1] if p[a_] else legs[a_][0])
            integrand += term
        t_d = t_i / 2
        integrand *= np.where(x < t_d, np.exp(-damp * (x - t_d)**2), 1.0)
        return complex(np.sum(w * integrand))
    far = integral(t_i, tgf - 0.5, 120) + integral(tgf + 0.5, t_e, 120)
    out = {}
    for d in deltas:
        near = integral(tgf - 0.5, tgf - d, 40, log_to=tgf) + integral(tgf + d, tgf + 0.5, 40, log_to=tgf)
        Bv = -2 * (np.prod(ue) * (far + near)).imag
        out[f"{d:g}"] = float(5 / 6 * Bv / norm)
    ds = np.array(deltas); fs = np.abs(np.array([out[f"{d:g}"] for d in deltas]))
    slope = float(np.polyfit(np.log(ds[-3:]), np.log(fs[-3:]), 1)[0])
    return dict(kappa=kappa, shape=shape, sides=ks, ic=ic, fNL_vs_delta=out, divergence_exponent=slope,
                wronskian_max=max(m["wronskian"] for m in modes), P_hat=[float(k**3 * Pk / (2 * math.pi**2)) for k, Pk in zip(ks, P)])


def inin_bispectrum_reg(cf, tg, rv, kappa, shape="equilateral", ic="vacuum", t_i=-60.0, t_e=10.0, method="DOP853", res=1, damp=0.05,
                        amp=1.0, near=0.05):
    """tree-level in-in f_NL with the IBP-regularised vertex of a tuned model, integrated straight through t_gamma (no excision):
    |t - t_gamma| < near in mpmath (50 digits), elsewhere numpy; res = 2 doubles every panel count (convergence)."""
    bgf = make_bgfun(cf)
    bgn = bg_derivs(cf, "numpy")
    kk = tuple(float(x) for x in kappa * np.array(SHAPES_F[shape]))
    ks = shape_sides(kk)
    modes = [mode_functions(bgf, kq, t_i, t_e, ic=ic, method=method, amp=amp) for kq in ks]
    ue = np.array([m["ue"] for m in modes])
    P = np.abs(ue)**2
    norm = P[0] * P[1] + P[1] * P[2] + P[2] * P[0]
    tgf = float(tg)
    t_d = t_i / 2
    def integrand_np(x):
        B = {k_: f_(x) * np.ones_like(x) for k_, f_ in bgn.items()}
        v = rv(B, kk, x)
        legs = [(np.conj(m["u"](x)), np.conj(m["ud"](x))) for m in modes]
        out = np.zeros_like(x, dtype=complex)
        for p in PATS:
            term = np.asarray(v[p], dtype=complex) * np.ones_like(x)
            for a_ in range(3):
                term = term * (legs[a_][1] if p[a_] else legs[a_][0])
            out += term
        return out * np.where(x < t_d, np.exp(-damp * (x - t_d)**2), 1.0)
    tot = 0j
    for lo, hi, npn in ((t_i, tgf - 0.5, 120), (tgf - 0.5, tgf - near, 24), (tgf + near, tgf + 0.5, 24), (tgf + 0.5, t_e, 120)):
        x, w = _gl_nodes(lo, hi, npn * res)
        tot += complex(np.sum(w * integrand_np(x)))
    x, w = _gl_nodes(tgf - near, tgf + near, 4 * res)
    mp.mp.dps = 50
    kkm = tuple(mp.mpf(z) for z in kk)
    for xv, wv in zip(x, w):
        tv = rv.tg + mp.mpf(xv - tgf)
        B = {k_: f_(tv) for k_, f_ in rv.bgm.items()}
        v = rv(B, kkm, tv)
        legs = [(np.conj(m["u"](np.array([xv]))[0]), np.conj(m["ud"](np.array([xv]))[0])) for m in modes]
        val = 0j
        for p in PATS:
            term = complex(v[p])
            for a_ in range(3):
                term *= legs[a_][1] if p[a_] else legs[a_][0]
            val += term
        tot += wv * val
    Bv = -2 * (np.prod(ue) * tot).imag
    return dict(kappa=kappa, shape=shape, sides=ks, ic=ic, fNL=float(5 / 6 * Bv / norm), wronskian_max=max(m["wronskian"] for m in modes),
                method=method, res=res)


# =====================================================================================================================
# PART 5 — observational scorecard (OBSERVATIONAL_BENCHMARKS_2026.md)
# =====================================================================================================================
OBS = dict(cT=(-3e-15, 7e-16), ppn_gamma=(2.1e-5, 2.3e-5), ppn_beta=(-4.1e-5, 7.8e-5), wep=(-1.5e-15, math.hypot(2.3e-15, 1.5e-15)),
           ns_planck=(0.9649, 0.0042), ns_pact=(0.9743, 0.0034), as_planck=(-0.0045, 0.0067), as_pact=(0.0062, 0.0052),
           fnl_loc=(-0.9, 5.1), fnl_eq=(-26.0, 47.0), r_bk18=0.036, r_comb=0.035, OmGW_bbn=5.6e-6 * 0.22, Neff_planck=(2.99, 0.17),
           Neff_pact=(2.86, 0.13), Neff_SM=3.044, T_EW=159.5, v_PTA=6.89e13)
OR0H2, G_DIL, GEV_S = 4.181e-5, (G_STAR / 3.363) * (3.909 / G_STAR)**(4.0 / 3.0), 6.582119569e-25
T0_GEV, GEV_HZ = 2.7255 * 8.617333262e-14, 1.0 / 6.582119569e-25      # CMB temperature today [GeV]; 1 GeV = 1.519e24 s^-1


def zscore(pred, obs):
    return (pred - obs[0]) / obs[1]


def status(z):
    return "PASS" if abs(z) < 2 else ("TENSION" if abs(z) < 3 else "FALSIFIED")


def eb_window(res, key="tuned"):
    """per E_B: strong-coupling criteria for the tuned model, the required reheating ceiling T_rh < Lambda_sc and the M7 BBN ceiling."""
    sc = res["part3"][key]["EB"]
    out = {}
    for k_, v in sc.items():
        EB = float(k_)
        HB_GeV = M_GEV / v["mu"]
        Lmin_GeV = v["min_Lambda_over_HB"] * HB_GeV
        Tb_GeV = v["T_b_over_H_B"] * HB_GeV
        Trh = min(Tb_GeV, Lmin_GeV)
        # bounce-scale frequency today f_B = a_B H_B/(2 pi a_0): radiation from the bounce on (T_rh = T_b), or an intermediate phase with
        # equation of state w_int between the bounce (rho = E_B^4) and reheating at T_rh (rho_rh = pi^2 g_* T_rh^4/30)
        gfac = (3.909 / G_STAR)**(1 / 3) * T0_GEV
        rho_ratio = (math.pi**2 * G_STAR / 30) * Trh**4 / EB**4
        f_rad = HB_GeV * gfac / Tb_GeV * GEV_HZ / (2 * math.pi)
        f_mat = HB_GeV * gfac / Trh * rho_ratio**(1 / 3) * GEV_HZ / (2 * math.pi)
        out[k_] = dict(E_B=EB, H_B_GeV=HB_GeV, mu=v["mu"], min_Lambda_over_HB=v["min_Lambda_over_HB"], t_at_min=v["t_at_min"],
                       operator_at_min=v["operator_at_min"], Lambda_over_HB_t0=v["Lambda_over_HB_t0"], Lambda_over_HB_tgamma=v["Lambda_over_HB_tgamma_grid"],
                       Lambda_min_GeV=Lmin_GeV, T_b_GeV=Tb_GeV, T_b_over_Lambda=Tb_GeV / Lmin_GeV, crit1=v["criterion1_pass"], crit2=v["criterion2_pass"],
                       T_rh_max_GeV=Trh, BBN_M7=EB <= 1.09e18, f_B_Hz_rad=f_rad, f_B_Hz_matter_int=f_mat,
                       OmGW_dilution_matter_int=min(1.0, rho_ratio)**(1 / 3))   # Omega_GW ~ a^-1 during w = 0
    return out


def eb_crossing(win, target=10.0):
    """largest E_B with min_t Lambda_sc/H_B >= target: log-log interpolation between the two neighbouring scanned E_B (exact when the same
    operator and time dominate at both ends, reported)."""
    ks = sorted(win, key=lambda k_: float(k_))
    for a_, b_ in zip(ks[:-1], ks[1:]):
        la, lb = win[a_]["min_Lambda_over_HB"], win[b_]["min_Lambda_over_HB"]
        if la >= target > lb:
            ea, eb = float(a_), float(b_)
            x = math.log(ea) + (math.log(target) - math.log(la)) * (math.log(eb) - math.log(ea)) / (math.log(lb) - math.log(la))
            return dict(E_B_max=math.exp(x), bracket=[ea, eb], Lambda_bracket=[la, lb],
                        operators=[win[a_]["operator_at_min"], win[b_]["operator_at_min"]], t=[win[a_]["t_at_min"], win[b_]["t_at_min"]])
    return dict(E_B_max=None)


def scorecard(res, EBs=(1e14, 1e15, 1e16, 1e17, 1e18)):
    rows = []
    def add(cat, quantity, pred, obs, z, st, note=""):
        rows.append(dict(category=cat, quantity=quantity, prediction=pred, observation=obs, z=z, status=st, note=note))
    add("GW170817", "c_T - 1", 0.0, "(-3e-15, +7e-16)", None, "PASS", "A1 = A2 = 0 => c_T^2 = f/(f - A1 X) = 1 identically (all t, all X)")
    add("GW170817", "alpha_H + 2 beta_1 (GW decay)", 0.0, "= 0 required", None, "PASS", "A3 = 0 (derived EFT map, residual 0)")
    p4 = res.get("part4", {})
    tens = p4.get("tensor", {})
    win = eb_window(res) if "part3" in res and "tuned" in res["part3"] else {}
    winm = eb_window(res, "minimal") if "part3" in res else {}
    for EB in EBs:
        mu = mu_of_EB(EB)
        tB_s = GEV_S / (M_GEV / mu)
        x0 = 13.8e9 * 3.156e7 / tB_s
        b1_today = 1 / (1 + x0**2)
        add("PPN/WEP", f"|beta_1(t_0)| (E_B={EB:.0e})", b1_today, "gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15", None,
            "PASS" if b1_today < 1e-20 else "CHECK", "M2a DHOST functions decay as (t_B/t)^2 (P_XXX tuning term ~ exp(-(t/0.5 t_B)^6)); upper bound on any PPN/WEP deviation")
        k_ = f"{EB:.3g}"
        if k_ in winm:
            w = winm[k_]
            add("strong coupling", f"minimal: min_t Lambda_sc/H_B (E_B={EB:.0e})", w["min_Lambda_over_HB"], ">= 10 (t = 0 and t_gamma)", None,
                "FALSIFIED", f"genuine t_gamma poles: Lambda_sc -> 0 as |t - t_gamma| -> 0 (grid minimum at t = {w['t_at_min']:+.5f})")
        if k_ in win:
            w = win[k_]
            add("strong coupling", f"tuned P_XXX: min_t Lambda_sc/H_B (E_B={EB:.0e})", w["min_Lambda_over_HB"], ">= 10", None,
                "PASS" if w["crit1"] else "FALSIFIED", f"at t = {w['t_at_min']:+.4f} ({w['operator_at_min']}); Lambda(t=0)/H_B = {w['Lambda_over_HB_t0']:.3g}, "
                f"Lambda(t_gamma)/H_B = {w['Lambda_over_HB_tgamma']:.3g}")
            add("strong coupling", f"tuned: T_b/Lambda_sc (E_B={EB:.0e})", w["T_b_over_Lambda"], "< 1 (else reheat after bounce)", None,
                "PASS" if w["crit2"] else "CONDITIONAL", f"T_b = {w['T_b_GeV']:.2e} GeV, Lambda_min = {w['Lambda_min_GeV']:.2e} GeV; T_rh <= {w['T_rh_max_GeV']:.2e} GeV")
            Trh = w["T_rh_max_GeV"]
            add("KZ/non-identical", f"T_rh,max/T_c(EW) (E_B={EB:.0e})", Trh / OBS["T_EW"], ">> 4", None, "PASS" if Trh / OBS["T_EW"] > 40 else "TENSION",
                f"T_rh,max/(4 v_PTA,max) = {Trh / (4 * OBS['v_PTA']):.2e} (high-scale PT with v <= 6.89e13 GeV restored iff > 1)")
        Om = tens.get(f"{EB:.0e}", {}).get("OmGW_h2")
        if Om is not None:
            dN = Om / 5.6e-6
            Ne = OBS["Neff_SM"] + dN
            zP, zA = zscore(Ne, OBS["Neff_planck"]), zscore(Ne, OBS["Neff_pact"])
            add("BBN/N_eff", f"Omega_GW h^2 exact (E_B={EB:.0e})", Om, "<= 1.232e-6", None, "PASS" if Om <= OBS["OmGW_bbn"] else "FALSIFIED",
                f"dN_eff = {dN:.2e}; z(Planck) = {zP:+.2f}, z(P-ACT) = {zA:+.2f} (SM 3.044 itself gives +1.42 vs P-ACT)")
    ch = p4.get("chi", {})
    if ch:
        ns = ch["ns_after"]
        add("CMB", "n_s (entropic chi, after the DHOST bounce) vs P-ACT-LB", ns, "0.9743+-0.0034", zscore(ns, OBS["ns_pact"]),
            status(zscore(ns, OBS["ns_pact"])), f"kappa fitted to P-ACT-LB before the bounce ({ch['ns_before']:.5f}); bounce shifts n_s by {ns - ch['ns_before']:+.1e}")
        add("CMB", "n_s vs Planck 2018", ns, "0.9649+-0.0042", zscore(ns, OBS["ns_planck"]), status(zscore(ns, OBS["ns_planck"])),
            "same prediction; the two data sets differ by 1.7 sigma")
        add("CMB", "alpha_s", 0.0, "+0.0062+-0.0052 (P-ACT-LB)", zscore(0.0, OBS["as_pact"]), status(zscore(0.0, OBS["as_pact"])),
            "power-law ekpyrotic tachyonic mass => scale-free tilt")
    c2 = p4.get("c2", {})
    mi = p4.get("inin_minimal", {})
    if c2:
        f = c2["fnl_r1"]
        add("CMB", "f_NL^local (C2, r_dec -> 1)", f, "-0.9+-5.1", zscore(f, OBS["fnl_loc"]), status(zscore(f, OBS["fnl_loc"])),
            f"bounce part on CMB scales: |C(kappa)| ~ kappa^{mi.get('superhorizon', {}).get('C_kappa_power', float('nan')):.1f} (Ward identity verified), "
            "kappa = k_CMB/k_B ~ e^-50 => negligible if finite (tuned); formally divergent coefficient in the minimal model")
        add("CMB", "f_NL^equil", 0.0, "-26+-47", zscore(0.0, OBS["fnl_eq"]), status(zscore(0.0, OBS["fnl_eq"])),
            "chi -> -chi symmetric ekpyrotic potential; bounce part kappa^4-suppressed")
    add("CMB", "r_0.05", 0.0, "< 0.036 (BK18)", None, "PASS", "blue tensor spectrum of the contracting phase (n_T ~ 2): r ~ (k_*/k_B)^2 ~ 0")
    return rows

if __name__ == "__main__":
    main()
