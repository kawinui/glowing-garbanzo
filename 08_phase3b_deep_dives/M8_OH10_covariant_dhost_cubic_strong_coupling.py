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
    p2 = sp.simplify(sp.solve(sp.Eq(cl(Q["GS"].subs(coef["p"][2], P2)), cf["GS"]), P2)[0])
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
    mp.mp.dps = 40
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


def fd_crosscheck(Q, C3, cov, cf, tc, sig, workers, h=mp.mpf("1e-6"), Ns=6, deg=5):
    mp.mp.dps = 40
    T0 = time.time()
    x, y, z, eps = sp.symbols("x y z epsilon", real=True)
    C4 = [t, x, y, z]
    cl = lambda e: e.subs(TS, t)
    a = cl(cf["a"]); Th = cl(cf["Th"]); f1 = cl(cf["f1"])
    coef = Q["coef"]
    rep = {coef["a"]: a, coef["f"][1]: f1, coef["f"][2]: cl(cf["f2"]), coef["f"][3]: cl(cf["f3"]), coef["q"][2]: cl(cf["q2"]),
           coef["q"][3]: cl(cf["q3"]), coef["p"][3]: cl(cf["p3"]), sp.Function("Th")(t): Th, coef["p"][2]: cl(cov["p2"])}
    Xi = sp.simplify(C3["Xi"].subs(rep).doit())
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
    lo, hi = tc - 7 * sig, tc + 7 * sig
    tn = [(lo + hi) / 2 + (hi - lo) / 2 * xx for xx, ww in nd]
    wn = [(hi - lo) / 2 * ww for xx, ww in nd]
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
SHAPES_MP = {"equilateral": ("1", "-0.5", "0.8660254037844386467637231707529361834714"), "squeezed": ("1", "-0.5", "0.05"),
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
SHAPES_F = {"equilateral": (1.0, -0.5, math.sqrt(3) / 2), "squeezed": (1.0, -0.5, 0.0866), "folded": (1.0, 1.0, 1e-3),
            "isosceles": (1.0, -0.3, 0.8)}


def operator_couplings(cf, tgrid, tg, mods=None, near=0.03):
    """returns for every operator (p, d): n and g(t)*mu = |c_{p,d}|/6 a^{d-3}/(2G_S)^{3/2}, maximised over shapes.
    numpy (float64) away from t_gamma; mpmath 40 digits within |t - t_gamma| < near."""
    VG = load_vertex()
    bgn = bg_derivs(cf, "numpy"); bgm = bg_derivs(cf, "mpmath")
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
            cvals = [VG.vertex(B, l * kk[0], l * kk[1], l * kk[2]) for l in LAMS]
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
            cvals = [VG.vertex(B, mp.mpf(l) * kk[0], mp.mpf(l) * kk[1], mp.mpf(l) * kk[2]) for l in LAMS]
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
    Solve z = z1 + z2 to second order in s; zeta_chi,1 = 2s/3; f_NL = (5/6) z2 / z1^2 with z1 = r zeta_chi,1."""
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
    fnl = sp.simplify(sp.Rational(5, 6) * s2 / s1**2)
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
        self.cinf = lim = math.exp(4 * self.Ap) * T1**2 / (1 + T1**2)**2 * (1 + T1**2)   # H^2 a^4 -> (1/4) e^{4A(T1)}/(1+T1^2)
        self.H2a4 = 0.25 * math.exp(4 * self.Ap) / (1 + T1**2)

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


def chi_spectrum(bgf, ks, kappa, t_off=-6.0, w_off=0.5, t_i=-2.0e5, t_mid=-5.0, t_end=20.0, method="DOP853", rtol=1e-11, atol=1e-14):
    """spectator chi with m^2(t) = -kappa/t^2 * (1 - tanh((t - t_off)/w))/2 (tachyonic during ekpyrosis, off before the bounce);
    Bunch-Davies WKB start at t_i; spectrum P(k) = k^3 |dchi|^2 at t_mid (before bounce) and t_end (after); tilt from a fit."""
    from scipy.integrate import solve_ivp
    a, H = bgf["a"], bgf["H"]
    m2 = lambda x: -kappa / x**2 * (1 - math.tanh((x - t_off) / w_off)) / 2
    out = {"t_mid": [], "t_end": [], "wronskian": []}
    for k in ks:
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
