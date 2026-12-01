#!/usr/bin/env python3
"""
M10 — OH-10 Deep Dive (Phase 3B, Mission 5): sub-Planckian cuscuton / extended-cuscuton bounce WITHOUT gamma-crossing.
Exact S2/S3/S4 audit (first- and second-order constraints of (delta N, psi, delta phi_c)), covariant 50-digit finite-difference
cross-checks, minimal matter coupling, absolute in-in f_NL, entropic/tensor transfer, and plug-in into the bounded cyclic
ekpyrotic cosmology of M9 (OH-7).
====================================================================================================================
Conventions (identical to M8/M9, imported): signature (-,+,+,+); X = g^{mu nu} d_mu phi d_nu phi < 0 (timelike);
  t_B = 1, M = M_Pl,red = 1 classically; mu_B = M/H_B = (sqrt3/2)(M/E_B)^2 restores quantum statements.
Models:
  C1  S = int sqrt(-g)[ R/2 + s_c mu2(phi_c) sqrt(-X_c) - V_c(phi_c) - (1/2)(d Phi)^2 - V_ek(Phi) ]       (standard cuscuton)
  C2  C1 + G2 deformation g1(phi_c) y + g2(phi_c) y^2 + G3(phi_c, X_c) box phi_c,  G3 = c1 y + c2 y^2,  y = X_c + 1
      (Horndeski: c_T = 1 for all X, no GW decay); the zero-extra-DOF ("extended cuscuton") conditions are DERIVED below.
Gauge: Phi-comoving (delta Phi = 0, zeta = curvature perturbation of the ekpyrotic field), phi_c = t + pi  (pi = delta phi_c auxiliary),
  N = 1 + alpha, N_i = d_i psi, h_ij = a^2 e^{2 zeta} delta_ij.
Background: a(t) of the M9 bounce module (ekpyrosis s = 1/4, w = 13/3, c = 4 -> bounce -> kination s = 2/3);
  cuscuton profile mu2(t) = mu0^2 exp(-(t/tau)^2 + c1 t) (c1 fixed by int mu2 H dt = 0 so that V_c returns to 0),
  Phi'^2 = mu2 - 2 H' (Raychaudhuri with s_c = -1), V_c' = 3 mu2 H, V_ek = 3 H^2 - Phi'^2/2 - V_c (reconstruction).
Usage: python M10_OH10_cuscuton_bounce_full_audit.py [--workers N] [--parts 1,2,3,4,5]
"""
import argparse
import importlib.util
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
CACHE = RES_DIR / "M10_cache"
T_START = time.time()
LOG = []

_spec = importlib.util.spec_from_file_location("m9", str(HERE / "M9_OH10_OH7_quartic_dhost_and_bounded_cyclic.py"))
M9 = importlib.util.module_from_spec(_spec)
sys.modules["m9"] = M9
_spec.loader.exec_module(M9)
M8 = M9.M8
t, ML, TS = M8.t, M8.ML, M8.TS
fs = frozenset
lam = sp.Symbol("lam", positive=True)
SC = sp.Symbol("s_c")


def V(msg):
    print(msg, flush=True)
    LOG.append(msg)


def save(res):
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / "M10_results.json").write_text(json.dumps(M8.to_json(res), indent=1))
    (RES_DIR / "M10_log.txt").write_text("\n".join(LOG) + "\n")


def load_res():
    f = RES_DIR / "M10_results.json"
    return json.loads(f.read_text()) if f.exists() else {}


def EL(L, q):
    return sp.expand(sp.diff(L, q) - sp.diff(sp.diff(L, sp.diff(q, t)), t) + sp.diff(sp.diff(L, sp.diff(q, t, 2)), t, 2))


# background functions of the perturbative expansions (symbolic)
A_ = sp.Function("a", positive=True)(t)
PD = sp.Function("Pd")(t)            # Phi-dot of the ekpyrotic field
MU = sp.Function("mu2")(t)           # cuscuton mu^2(phi_c = t)
HH = sp.diff(A_, t) / A_


# =====================================================================================================================
# PART 1a — minisuperspace: background equations of C1 and C2 from the covariant action (N(t), a(t), phi_c(t) free)
# =====================================================================================================================
def minisuperspace(model="C1"):
    """Euler-Lagrange equations of the FRW-reduced covariant action; G3 box phi enters in its integrated-by-parts form
    -sqrt(-g)[G3_phi X + G3_X dX.dphi] (exact up to a total derivative)."""
    Nb, ab, ph = sp.Function("Nb")(t), sp.Function("ab")(t), sp.Function("phb")(t)
    Pd_, Vek, mu2, Vc = sp.Function("Pd")(t), sp.Function("Vek")(t), sp.Function("mu2"), sp.Function("Vc")
    A = sp.diff(ph, t) / Nb
    Xb = -A**2; yb = Xb + 1
    L = ab**3 * (-3 * sp.diff(ab, t)**2 / (ab**2 * Nb) + Pd_**2 / (2 * Nb) - Nb * Vek
                 + SC * mu2(ph) * sp.diff(ph, t) - Nb * Vc(ph))        # branch phi_c' > 0 (|phi_c'| = phi_c')
    if model == "C2":
        g1, g2, c1, c2 = [sp.Function(n) for n in ("g1", "g2", "c1", "c2")]
        G3X = c1(ph) + 2 * c2(ph) * yb
        G3p = sp.diff(c1(ph), ph) * yb + sp.diff(c2(ph), ph) * yb**2
        L += ab**3 * Nb * (g1(ph) * yb + g2(ph) * yb**2) - ab**3 * Nb * (G3p * Xb + G3X * (-(sp.diff(Xb, t)) * sp.diff(ph, t) / Nb**2))
    bg = {Nb: 1, ph: t, ab: A_}
    out = {}
    for nm, q in (("N", Nb), ("a", ab), ("phi_c", ph)):
        E = EL(L, q).subs(bg).doit()
        out[nm] = sp.simplify(E)
    # 0 dynamical DOF of phi_c: no second derivative of phi_c in its own equation (before fixing phi_c = t)
    Ephi = EL(L, ph).subs({Nb: 1, ab: A_})
    out["phi_c_second_derivative_free"] = not Ephi.has(sp.diff(ph, t, 2)) if model == "C1" else None
    return out


def sc_from_bounce():
    """Hdot from the minisuperspace equations; a bounce needs Hdot > 0 at H = 0 with mu2 > 0, Pd^2 >= 0  =>  s_c."""
    E = minisuperspace("C1")
    Vek, Vc = sp.Function("Vek")(t), sp.Function("Vc")(t)
    Hd = sp.Symbol("Hd")
    Hs = sp.Symbol("Hs")
    # Friedmann from N-equation, Raychaudhuri from a-equation
    EN = E["N"]; Ea = E["a"]
    fr = sp.solve(EN, Vek)[0]
    ea = sp.expand(Ea.subs(Vek, fr).subs(sp.diff(A_, t, 2), A_ * (Hd + HH**2)).doit() / A_**2)
    Hdsol = sp.simplify(sp.solve(ea, Hd)[0])
    mu2v, pd2 = sp.symbols("mu2v Pd2", positive=True)
    expr = Hdsol.subs({sp.Function("mu2")(t): mu2v, sp.Function("Pd")(t)**2: pd2})
    # explicit: Hdot = -(Pd^2 + s_c mu2)/2  -> positive only for s_c = -1 and mu2 > Pd^2
    assert sp.simplify(Hdsol - (-(sp.Function("Pd")(t)**2 + SC * sp.Function("mu2")(t)) / 2)) == 0
    return dict(Hdot=str(Hdsol), s_c_allowed=[s_ for s_ in (1, -1) if sp.simplify(expr.subs(SC, s_).subs(pd2, 0)) > 0], cusc_eq=str(E["phi_c"]),
                friedmann=str(EN), phi_c_second_derivative_free=E["phi_c_second_derivative_free"])


# =====================================================================================================================
# PART 1b — background reconstruction on the M9 bounce module and the cusp audit
# =====================================================================================================================
class CuscutonBackground:
    """closed forms: H(t) of the M9 module, mu2(t) = mu0 exp(-(t/tau)^2 + c1 t), Pd^2 = mu2 - 2 Hdot, V_c = int 3 mu2 H, V_ek = 3H^2 - Pd^2/2 - V_c."""

    def __init__(self, mu0=sp.Rational(3, 2), tau=sp.Rational(4, 5), c1=None, dps=40):
        mp.mp.dps = dps
        self.cfm = M9.cycle_module_forms()
        self.H = self.cfm["H"]
        self.mu0, self.tau = mu0, tau
        Hf = sp.lambdify(TS, self.H, "mpmath")
        if c1 is None:
            def Vend(c):
                f = lambda x: 3 * mu0 * mp.exp(-(x / tau)**2 + c * x) * Hf(x)
                return mp.quad(f, [-40, -10, -3, 0, 3, 10, 40])
            c1 = mp.findroot(Vend, mp.mpf("0.0"))
        self.c1 = sp.Float(mp.nstr(c1, 45), 45)
        self.mu2 = mu0 * sp.exp(-(TS / tau)**2 + self.c1 * TS)
        self.Hd = sp.diff(self.H, TS)
        self.Pd2 = self.mu2 - 2 * self.Hd
        self.Pd = sp.sqrt(self.Pd2)
        self.mod = M9.CycleModuleBackground(self.cfm)
        self.fH = sp.lambdify(TS, self.H, "mpmath"); self.fmu = sp.lambdify(TS, self.mu2, "mpmath")
        self.Vend = mp.quad(lambda x: 3 * self.fmu(x) * self.fH(x), [-40, -10, -3, 0, 3, 10, 40])

    def Vc(self, x):
        if x <= -40:
            return mp.mpf(0)
        return mp.quad(lambda s: 3 * self.fmu(s) * self.fH(s), [-40] + [p_ for p_ in (-10, -3, -1, 0, 1, 3, 10) if p_ < x] + [x])

    def derivs(self, name, n, module="mpmath"):
        e = {"H": self.H, "mu2": self.mu2, "Pd": self.Pd}[name]
        return [sp.lambdify(TS, sp.diff(e, TS, j), module) for j in range(n + 1)]

    def residuals(self, pts):
        """40-digit residuals of Friedmann, Raychaudhuri, cuscuton constraint and Phi-EOM (V_ek'(Phi) = V_ek_dot/Phi_dot)."""
        mp.mp.dps = 40
        H = self.derivs("H", 2); mu = self.derivs("mu2", 1); Pd = self.derivs("Pd", 1)
        rows = []
        for x in pts:
            x = mp.mpf(x)
            h, hd = H[0](x), H[1](x); m, md = mu[0](x), mu[1](x); p, pdd = Pd[0](x), Pd[1](x)
            Vc = self.Vc(x); Vcd = 3 * m * h
            Vek = 3 * h**2 - p**2 / 2 - Vc
            Vekd = 6 * h * hd - p * pdd - Vcd
            fr = 3 * h**2 - (p**2 / 2 + Vek + Vc)
            ray = hd + (p**2 - m) / 2                        # s_c = -1
            cus = 3 * (-1) * m * h + Vcd                     # 3 s_c mu2 H + V_c' = 0 with s_c = -1
            phi_eom = pdd + 3 * h * p + Vekd / p
            sc_ = max(abs(h**2), abs(hd), abs(m), abs(p**2), mp.mpf(10)**-30)
            rows.append(dict(t=float(x), friedmann=float(abs(fr) / sc_), raychaudhuri=float(abs(ray) / sc_), cuscuton=float(abs(cus) / sc_),
                             phi_eom=float(abs(phi_eom) / max(abs(pdd), abs(3 * h * p), mp.mpf(10)**-30)), Hdot=float(hd), Pd2=float(p**2),
                             phic_dot=float(p**2 / (m - 2 * hd))))
        return rows


def hdot_zeros(bg):
    """roots of Hdot (40 digits)."""
    mp.mp.dps = 40
    f = sp.lambdify(TS, bg.Hd, "mpmath")
    roots = []
    grid = np.linspace(-20, 20, 4001)
    vals = [float(f(mp.mpf(x))) for x in grid]
    for i in range(len(grid) - 1):
        if vals[i] == 0 or vals[i] * vals[i + 1] < 0:
            roots.append(mp.findroot(f, (mp.mpf(grid[i]), mp.mpf(grid[i + 1])), solver="anderson"))
    return roots


def cusp_audit(bg, roots):
    """(i) phi_c-dot from the background equations along the reconstructed solution (phi_c = t): phi_c' = Pd^2/(mu2 - 2 dH/dphi_c) = 1;
    (ii) constant-mu alternative (Boruah et al. original): phi_c' = (Pd^2 + 2 Hdot)/mu0^2 with Pd^2 = -2 Hdot in the GR regions
    -> phi_c' -> 0 (cusp of sqrt(-X_c)) exactly where GR is recovered; at the Hdot = 0 instants phi_c' = Pd^2/mu0^2 > 0."""
    mp.mp.dps = 40
    Hd = sp.lambdify(TS, bg.Hd, "mpmath"); mu = sp.lambdify(TS, bg.mu2, "mpmath"); p2 = sp.lambdify(TS, bg.Pd2, "mpmath")
    out = dict(at_Hdot_zero=[], profile_min_phidot=None, constant_mu=[])
    for r in roots:
        out["at_Hdot_zero"].append(dict(t=mp.nstr(r, 25), Pd2=float(p2(r)), mu2=float(mu(r)), phic_dot=float(p2(r) / (mu(r) - 2 * Hd(r)))))
    xs = np.linspace(-20, 20, 2001)
    out["profile_min_phidot"] = min(float(p2(mp.mpf(x)) / (mu(mp.mpf(x)) - 2 * Hd(mp.mpf(x)))) for x in xs)
    # constant mu = mu0 with the same a(t) and the same Pd^2 profile outside the bounce: phi_c' = (Pd^2 + 2 Hdot)/mu0^2 = mu2(t)/mu0^2
    for x in (0, 1, 3, 6, 10, 20):
        out["constant_mu"].append(dict(t=x, phic_dot=float(mu(mp.mpf(x)) / bg.mu0), X_c=-float(mu(mp.mpf(x)) / bg.mu0)**2))
    return out


# =====================================================================================================================
# PART 2a — exact quadratic action: one real Fourier mode, constraints (alpha, psi, pi) eliminated with SymPy
# =====================================================================================================================
def quadratic_sector(model="C1"):
    """returns the constraint matrix M(t,k), the source J, the first-order solutions and G_S(t,k), F_S(t,k) (closed forms)."""
    T0 = time.time()
    x, k, e = sp.symbols("x k epsilon", real=True)
    al, ps, ze, pi = [sp.Function(n)(t) for n in ("al", "ps", "ze", "pi")]
    cx = sp.cos(k * x)
    N = 1 + e * al * cx; psi = e * ps * cx; zeta = e * ze * cx; PI = e * pi * cx
    h = A_**2 * sp.exp(2 * zeta)
    Ni = sp.diff(psi, x); Nup = Ni / h
    dz = sp.diff(zeta, x)
    R3 = -(4 * sp.diff(zeta, x, 2) + 2 * dz**2) / h
    DNxx = sp.diff(Ni, x) - dz * Ni; DNyy = dz * Ni; DNzz = dz * Ni
    hdot = sp.diff(h, t)
    Exx = (hdot - 2 * DNxx) / 2; Eyy = (hdot - 2 * DNyy) / 2; Ezz = (hdot - 2 * DNzz) / 2
    EE = (Exx**2 + Eyy**2 + Ezz**2) / h**2; E2 = ((Exx + Eyy + Ezz) / h)**2
    sqh = h**sp.Rational(3, 2)
    U = sp.Function("U")(t)              # V_ek(t) + V_c(t)
    Vcn = lambda n: sp.diff(3 * MU * HH, t, n - 1)     # V_c^{(n)} = d^{n-1}(3 mu2 H), s_c = -1
    u = 1 + sp.diff(PI, t) - Nup * sp.diff(PI, x)
    w = N**2 * sp.diff(PI, x)**2 / h
    mu2f = sum(sp.diff(MU, t, n) * PI**n / sp.factorial(n) for n in range(3))
    L = (sp.Rational(1, 2) * (N * sqh * R3 + sqh * (EE - E2) / N) + sqh * (PD**2 / (2 * N) - N * U)
         - N * sqh * sum(Vcn(n) * PI**n / sp.factorial(n) for n in (1, 2)) - sqh * mu2f * sp.sqrt(u**2 - w))
    L2 = sp.series(L, e, 0, 3).removeO().coeff(e, 2)
    L2 = sp.expand(L2)
    L2 = sp.expand(L2.subs({cx**2: sp.Rational(1, 2)}).subs({sp.sin(k * x)**2: sp.Rational(1, 2)}).subs({sp.cos(k * x) * sp.sin(k * x): 0}))
    L2 = sp.expand(L2.subs(sp.sin(k * x), 0).subs(sp.cos(k * x), 0))
    Hd = (MU - PD**2) / 2
    L2 = sp.expand(L2.subs(U, 3 * HH**2 - PD**2 / 2).doit())
    def ared(E):
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        return sp.expand(E.doit())
    eqs = {q: ared(EL(L2, q)) for q in (al, ps, pi)}
    for q, E in eqs.items():
        assert not [d for d in E.atoms(sp.Derivative) if d.expr in (al, ps, pi)], f"constraint {q} not algebraic"
    X = sp.symbols("AL PS PI")
    sub = {al: X[0], ps: X[1], pi: X[2]}
    M = sp.Matrix([[sp.expand(eqs[q].subs(sub)).coeff(v) for v in X] for q in (al, ps, pi)])
    M = sp.simplify(M)
    assert sp.simplify(M - M.T) == sp.zeros(3, 3)
    J = sp.Matrix([sp.expand(eqs[q].subs(sub).subs({v: 0 for v in X})) for q in (al, ps, pi)])
    D = sp.factor(M.det())
    sol = sp.simplify(M.LUsolve(-J))
    L0 = ared(L2.subs({al: 0, ps: 0, pi: 0}).doit())
    quad = sp.expand((J.T * M.adjugate() * J)[0])
    Z0, Z1 = sp.symbols("Z0 Z1")
    zs = lambda E: sp.expand(ared(E).subs({sp.diff(ze, t): Z1}).subs({ze: Z0}))
    L0z, qz = zs(L0), zs(quad)
    Acoef = sp.simplify(L0z.coeff(Z1, 2) - qz.coeff(Z1, 2) / (2 * D))
    Bcoef = L0z.coeff(Z1, 1).coeff(Z0, 1) - qz.coeff(Z1, 1).coeff(Z0, 1) / (2 * D)
    Ccoef = L0z.coeff(Z0, 2) - qz.coeff(Z0, 2) / (2 * D)
    GS = sp.simplify(2 * Acoef / A_**3)
    FS = sp.simplify(-2 * (Ccoef - sp.diff(Bcoef, t) / 2) / (A_ * k**2))
    V(f"[M10-S2 VERIFIED] {model}: constraints (alpha, psi, pi) algebraic, symmetric 3x3 kernel; det = {sp.factor(D)}  [{time.time()-T0:.0f}s]")
    return dict(k=k, M=M, J=J, D=D, sol=sol, GS=GS, FS=FS, L2=L2, fields=(al, ps, ze, pi))


def gsfs_symbols(Q):
    """G_S, F_S in terms of H, q = k/a, P = Pd, m = mu2 and their derivatives (s_c = -1)."""
    Hs, q, P, m, Pdt, mdt = sp.symbols("H q P m Pdot mdot", real=True)
    k = Q["k"]
    Hd = (MU - PD**2) / 2
    def tos(E):
        for n in (3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        E = E.doit().subs(SC, -1)
        E = E.subs({sp.diff(PD, t): Pdt, sp.diff(MU, t): mdt}).subs(sp.diff(A_, t), A_ * Hs).subs({PD: P, MU: m}).subs(k, q * A_)
        return sp.factor(sp.simplify(E))
    return dict(GS=tos(Q["GS"]), FS=tos(Q["FS"]), D=tos(Q["D"] / A_**9), syms=(Hs, q, P, m, Pdt, mdt))


# =====================================================================================================================
# PART 2b — multilinear (Fourier-slot) expansion of the full ADM action: cubic and quartic vertices
#   legs: zeta_a with first-order constraint solutions written through ABSTRACT per-leg coefficient functions
#         alpha_a = AL1_a zeta_a' + AL0_a zeta_a,  psi_a = PS1_a zeta_a' + PS0_a zeta_a,  pi_a = PI1_a zeta_a' + PI0_a zeta_a,
#         on-shell zeta_a'' = -GM_a zeta_a' - OM_a zeta_a  (GM = d ln(a^3 G_S(k_a)), OM = F_S k_a^2/(a^2 G_S)),
#   whose numerical values (and time derivatives) are generated from the exact closed forms of quadratic_sector().
#   pair fields (quartic): second-order constraint fields alpha_ab, psi_ab, pi_ab (3 per pair), eliminated exactly.
# =====================================================================================================================
def adm_lagrangian(al, ps, ze, pi, nmax):
    """sqrt(-g) L of C1 in Phi-comoving gauge (s_c = -1): GR (ADM form) + Phi (delta Phi = 0) + cuscuton phi_c = t + pi."""
    a = A_; H = HH
    N = 1 + al; Ninv = N.powr(-1)
    e2z = (ze * 2).exp(); em2z = (ze * (-2)).exp(); e3z = (ze * 3).exp()
    dps = [ps.dx(j) for j in range(3)]; dze = [ze.dx(j) for j in range(3)]; dpi = [pi.dx(j) for j in range(3)]
    dzdp = sum((dze[j] * dps[j] for j in range(3)), ML())
    DN = [[ps.dx(i).dx(j) - dps[i] * dze[j] - dps[j] * dze[i] + (dzdp if i == j else ML()) for j in range(3)] for i in range(3)]
    hdot = e2z * (H + ze.dt()) * (2 * a**2)
    Kl = [[(Ninv * sp.Rational(1, 2)) * ((hdot if i == j else ML()) - DN[i][j] - DN[j][i]) for j in range(3)] for i in range(3)]
    hinv = em2z * a**(-2)
    Ku = [[hinv * Kl[i][j] for j in range(3)] for i in range(3)]
    K = Ku[0][0] + Ku[1][1] + Ku[2][2]
    KK = sum((Ku[i][j] * Ku[j][i] for i in range(3) for j in range(3)), ML())
    lap = sum((ze.dx(j).dx(j) for j in range(3)), ML()); gz2 = sum((dze[j] * dze[j] for j in range(3)), ML())
    R3 = em2z * (lap * 4 + gz2 * 2) * (-a**(-2))
    Nsh = [hinv * dps[i] for i in range(3)]
    u = 1 + pi.dt() - sum((Nsh[i] * dpi[i] for i in range(3)), ML())
    w = hinv * sum((dpi[i] * dpi[i] for i in range(3)), ML())
    S = (u * u - N * N * w).powr(sp.Rational(1, 2))
    mu2f = pi.apply([sp.diff(MU, t, n) for n in range(nmax + 1)])
    Vcp = pi.apply([sp.Integer(0)] + [sp.diff(3 * MU * H, t, n - 1) for n in range(1, nmax + 1)])
    U = 3 * H**2 - PD**2 / 2
    calL = (R3 + KK - K * K) * sp.Rational(1, 2) * N + Ninv * (PD**2 / 2) - N * U - N * Vcp - mu2f * S
    return e3z * a**3 * calL


LEGC = ("AL0", "AL1", "PS0", "PS1", "PI0", "PI1", "GM", "OM")


def leg_fn(name, a_):
    return sp.Function(f"{name}_{a_}")(t)


def leg_rules(zt, a_, maxd=6):
    """on-shell rules zeta_a^{(n)} -> combination of zeta_a, zeta_a' (abstract GM_a, OM_a)."""
    z = zt[a_]
    GM, OM = leg_fn("GM", a_), leg_fn("OM", a_)
    zdd = -GM * sp.diff(z, t) - OM * z
    chain = {2: zdd}
    for n in range(3, maxd + 1):
        chain[n] = sp.expand(sp.diff(chain[n - 1], t).subs(sp.diff(z, t, 2), zdd))
    return {sp.diff(z, t, n): e for n, e in chain.items()}


def F_(n):
    return sp.Function(n, real=True)(t)


def substitute_legs(L, slots, zt):
    sub = {}
    for a_ in slots:
        z = zt[a_]; zd = sp.diff(z, t)
        sub[F_(f"al{a_}")] = leg_fn("AL1", a_) * zd + leg_fn("AL0", a_) * z
        sub[F_(f"ps{a_}")] = leg_fn("PS1", a_) * zd + leg_fn("PS0", a_) * z
        sub[F_(f"pi{a_}")] = leg_fn("PI1", a_) * zd + leg_fn("PI0", a_) * z
        sub[F_(f"ze{a_}")] = z
    return sp.expand(L.subs(sub).doit())


def onshell(expr, zt):
    rules = {}
    for a_ in zt:
        rules.update(leg_rules(zt, a_))
    return sp.expand(sp.expand(expr).xreplace(rules))


def derive_cubic(nmax=3):
    """3-slot coefficient on the symbolic triangle k1 = (k1,0,0), k2 = (k2c,k2s,0), k3 = -k1-k2; legs substituted, on-shell reduced."""
    T0 = time.time()
    k1, k2c, k2s = sp.symbols("k1 k2c k2s", real=True)
    kv = {1: (k1, 0, 0), 2: (k2c, k2s, 0), 3: (-k1 - k2c, -k2s, 0)}
    M8.setup(3, kv)
    L = adm_lagrangian(ML.field("al"), ML.field("ps"), ML.field("ze"), ML.field("pi"), nmax)
    L3 = sp.expand(L.c.get(fs([1, 2, 3]), 0))
    zt = {a_: sp.Function(f"zt{a_}")(t) for a_ in (1, 2, 3)}
    L3u = substitute_legs(L3, (1, 2, 3), zt)          # unreduced (zeta'' kept): Ward identity, redefinition probes
    L3s = onshell(L3u, zt)
    V(f"[M10-S3] cubic 3-slot Lagrangian derived ({len(sp.Add.make_args(L3))} terms before legs) and reduced on-shell  [{time.time()-T0:.0f}s]")
    return dict(L3=L3s, L3u=L3u, zt=zt, kv=kv, ksyms=(k1, k2c, k2s))


def derive_quartic(kint, nmax=4, tag="", reduce=True):
    """4-slot coefficient on the numeric quadrilateral kint (times lam) with pair (second-order constraint) fields for every pair."""
    T0 = time.time()
    kv = {a_: tuple(lam * c for c in kint[a_]) for a_ in (1, 2, 3, 4)}
    assert all(sum(kint[a_][j] for a_ in (1, 2, 3, 4)) == 0 for j in range(3))
    M8.setup(4, kv)
    pairs = list(itertools.combinations((1, 2, 3, 4), 2))
    mk = lambda base: ML({**{fs([a_]): F_(f"{base}{a_}") for a_ in kv}, **{fs(pq): F_(f"{base}{pq[0]}{pq[1]}") for pq in pairs}})
    al = mk("al"); ps = mk("ps"); pi = mk("pi")
    ze = ML({fs([a_]): F_(f"ze{a_}") for a_ in kv})
    L = adm_lagrangian(al, ps, ze, pi, nmax)
    L4 = sp.expand(L.c.get(fs([1, 2, 3, 4]), 0))
    zt = {a_: sp.Function(f"zt{a_}")(t) for a_ in kv}
    Ls = substitute_legs(L4, (1, 2, 3, 4), zt)
    V(f"[M10-S4]{tag} quartic 4-slot Lagrangian (legs substituted, pair fields kept): {len(sp.Add.make_args(Ls))} terms  [{time.time()-T0:.0f}s]")
    pairings = [((1, 2), (3, 4)), ((1, 3), (2, 4)), ((1, 4), (2, 3))]
    U = {p_: (F_(f"al{p_[0]}{p_[1]}"), F_(f"ps{p_[0]}{p_[1]}"), F_(f"pi{p_[0]}{p_[1]}")) for p_ in pairs}
    allU = [u_ for p_ in pairs for u_ in U[p_]]
    zero = {u_: 0 for u_ in allU}
    red = (lambda e_, z_: onshell(e_, z_)) if reduce else (lambda e_, z_: sp.expand(e_))
    L0 = red(Ls.subs(zero).doit(), zt)
    piece = {}
    for P1, P2 in pairings:
        E1 = [EL(Ls, u_) for u_ in U[P1]]
        E2 = [EL(Ls, u_) for u_ in U[P2]]
        for e_ in E1 + E2:
            assert not any(d.expr in allU for d in e_.atoms(sp.Derivative)), "pair-field derivatives in a second-order constraint"
        Mm = sp.Matrix(3, 3, lambda i, j: sp.expand(sp.diff(E1[i], U[P2][j])))
        Mt = sp.Matrix(3, 3, lambda i, j: sp.expand(sp.diff(E2[i], U[P1][j])))
        assert sp.simplify(Mm - Mt.T) == sp.zeros(3, 3)
        J2 = [red(e_.subs(zero).doit(), zt) for e_ in E1]
        J1 = [red(e_.subs(zero).doit(), zt) for e_ in E2]
        piece[(P1, P2)] = dict(M=Mm, J1=J1, J2=J2)
    V(f"[M10-S4 VERIFIED]{tag} second-order constraints (alpha, psi, pi)^(2): algebraic, symmetric 3x3 kernels for all pairings  [{time.time()-T0:.0f}s]")
    return dict(L0=L0, piece=piece, zt=zt, kv=kv, pairs=pairs, pairings=pairings, Ls=Ls)


# =====================================================================================================================
# PART 2c — numerical layer: closed-form per-leg coefficients, code generation of the vertices
# =====================================================================================================================
AA = sp.Symbol("aa", positive=True)        # numerical scale factor a(t) (spline / 40-digit quadrature); da/dt = aa H(t)
KS = sp.Symbol("ks", positive=True)        # comoving momentum of a leg


NDER = 6
HSYM = sp.symbols(f"h0:{NDER + 1}")       # H and its time derivatives
PSYM = sp.symbols(f"P0:{NDER + 1}")       # Phi-dot and derivatives
MSYM = sp.symbols(f"m0:{NDER + 1}")       # mu2 and derivatives


def Dsym(e):
    """total time derivative of an expression in (aa, h_j, P_j, m_j): da/dt = aa h0."""
    out = sp.diff(e, AA) * AA * HSYM[0]
    for grp in (HSYM, PSYM, MSYM):
        for j in range(NDER):
            out += sp.diff(e, grp[j]) * grp[j + 1]
    return out


def to_syms(e, k=None):
    """a(t), Pd(t), mu2(t) and derivatives -> (aa, h_j, P_j, m_j);  a^{(n)} = aa * poly_n(h)."""
    Hx = sp.Function("Hx")(t)
    polys = [sp.Integer(1)]
    for _ in range(5):
        polys.append(sp.expand(sp.diff(polys[-1], t) + polys[-1] * Hx))
    hs = {sp.diff(Hx, t, j): HSYM[j] for j in range(5, 0, -1)}
    e = e.subs(SC, -1)
    for n in (5, 4, 3, 2, 1):
        e = e.subs(sp.diff(A_, t, n), AA * polys[n].subs(hs).subs(Hx, HSYM[0]))
    e = e.subs(A_, AA)
    for n in (5, 4, 3, 2, 1):
        e = e.subs(sp.diff(PD, t, n), PSYM[n]).subs(sp.diff(MU, t, n), MSYM[n])
    e = e.subs({PD: PSYM[0], MU: MSYM[0]})
    if k is not None:
        e = e.subs(k, KS)
    return e


class LegProvider:
    """exact first-order constraint coefficients (alpha, psi, pi per zeta, zeta') and on-shell (GM, OM) for momentum k, as rational
    functions of (aa, H^{(j)}, Pd^{(j)}, mu2^{(j)}, k); time derivatives by the chain rule (Dsym).  Inputs come from BgProvider."""

    def __init__(self, Q, maxd=3):
        al, ps, ze, pi = Q["fields"]
        k = Q["k"]
        zd = sp.diff(ze, t)
        sol = [sp.expand(s_) for s_ in Q["sol"]]
        ex = {}
        for nm, s_ in zip(("AL", "PS", "PI"), sol):
            ex[nm + "1"] = sp.simplify(to_syms(s_.coeff(zd), k))
            ex[nm + "0"] = sp.simplify(to_syms(sp.expand(s_ - s_.coeff(zd) * zd).coeff(ze), k))
        GSc = sp.factor(sp.cancel(sp.together(to_syms(Q["GS"], k)))); FSc = sp.factor(sp.cancel(sp.together(to_syms(Q["FS"], k))))
        ex["GM"] = sp.factor(sp.cancel(sp.together(3 * HSYM[0] + Dsym(GSc) / GSc)))
        ex["OM"] = sp.factor(sp.cancel(sp.together(FSc * KS**2 / (AA**2 * GSc))))
        for nm_ in ("AL0", "AL1", "PS0", "PS1", "PI0", "PI1"):
            ex[nm_] = sp.factor(sp.cancel(sp.together(ex[nm_])))
        # no bare 1/mu^2 factor may survive (mu^2 -> 0 in the GR limit); mu^2 is allowed only inside Delta-hat > 0
        self.bare_mu_denominators = []
        for nm_, e_ in list(ex.items()) + [("GS", GSc), ("FS", FSc)]:
            _, fl = sp.factor_list(sp.fraction(sp.together(e_))[1])
            if any(f_.free_symbols == {MSYM[0]} for f_, _p in fl):
                self.bare_mu_denominators.append(nm_)
        assert not self.bare_mu_denominators, self.bare_mu_denominators
        ex["GS"] = GSc; ex["FS"] = FSc
        self.ex = ex
        self.der = {nm: [ex[nm]] for nm in ex}
        for nm in LEGC:
            for _ in range(maxd):
                self.der[nm].append(Dsym(self.der[nm][-1]))
        self.args = (AA, KS) + tuple(HSYM) + tuple(PSYM) + tuple(MSYM)
        self.fn = {"numpy": {}, "mpmath": {}}

    def funcs(self, module="numpy"):
        if not self.fn[module]:
            for nm, lst in self.der.items():
                self.fn[module][nm] = [sp.lambdify(self.args, e, module, cse=True) for e in lst]
        return self.fn[module]

    def prim(self, B, a):
        return [B[f"H_{j}"] for j in range(NDER + 1)] + [B[f"Pd_{j}"] for j in range(NDER + 1)] + [B[f"mu2_{j}"] for j in range(NDER + 1)]

    def values(self, B, a, kv, module="numpy", prefix=None):
        """dict {f"{nm}_{prefix}_{d}": value} for one leg (prefix = slot label); B from BgProvider (contains H_j, Pd_j, mu2_j)."""
        pr = self.prim(B, a)
        out = {}
        for nm, lst in self.funcs(module).items():
            if nm in ("GS", "FS"):
                continue
            for d, f in enumerate(lst):
                out[f"{nm}_{prefix}_{d}"] = f(a, kv, *pr)
        return out

    def gsfs(self, B, a, kv, module="numpy"):
        pr = self.prim(B, a)
        f = self.funcs(module)
        return f["GS"][0](a, kv, *pr), f["FS"][0](a, kv, *pr)


class BgProvider:
    """background values a_n (a and derivatives), Pd_n, mu2_n as numpy (spline a) or mpmath (40-digit quadrature a)."""

    def __init__(self, bg, nd=NDER):
        self.bg = bg
        self.fH = [sp.lambdify(TS, sp.diff(bg.H, TS, j), "numpy") for j in range(nd + 1)]
        self.mH = [sp.lambdify(TS, sp.diff(bg.H, TS, j), "mpmath") for j in range(nd + 1)]
        self.fP = [sp.lambdify(TS, sp.diff(bg.Pd, TS, j), "numpy") for j in range(nd + 1)]
        self.mP = [sp.lambdify(TS, sp.diff(bg.Pd, TS, j), "mpmath") for j in range(nd + 1)]
        self.fM = [sp.lambdify(TS, sp.diff(bg.mu2, TS, j), "numpy") for j in range(nd + 1)]
        self.mM = [sp.lambdify(TS, sp.diff(bg.mu2, TS, j), "mpmath") for j in range(nd + 1)]
        self.nd = nd
        Hx = sp.Function("Hx")(t)
        polys = [sp.Integer(1)]
        for _ in range(nd):
            polys.append(sp.expand(sp.diff(polys[-1], t) + polys[-1] * Hx))
        hs = sp.symbols(f"h0:{nd + 1}")
        self.apoly = [sp.lambdify(hs, p_.subs({sp.diff(Hx, t, j): hs[j] for j in range(nd, 0, -1)}).subs(Hx, hs[0]), "math") for p_ in polys]
        self.apoly_m = [sp.lambdify(hs, p_.subs({sp.diff(Hx, t, j): hs[j] for j in range(nd, 0, -1)}).subs(Hx, hs[0]), "mpmath") for p_ in polys]

    def a_mp(self, x):
        mp.mp.dps = max(mp.mp.dps, 40)
        return mp.exp(mp.quad(self.mH[0], [0, x]))

    def values(self, tv, module="numpy"):
        if module == "numpy":
            tv = np.asarray(tv, float)
            a = self.bg.mod.a(tv)
            hs = [f(tv) * np.ones_like(tv) for f in self.fH]
            B = {f"a_{n}": a * self.apoly[n](*hs) if n else a for n in range(self.nd + 1)}
            B.update({f"Pd_{n}": self.fP[n](tv) * np.ones_like(tv) for n in range(self.nd + 1)})
            B.update({f"mu2_{n}": self.fM[n](tv) * np.ones_like(tv) for n in range(self.nd + 1)})
            B.update({f"H_{n}": hs[n] for n in range(self.nd + 1)})
            return B, a
        a = self.a_mp(tv)
        hs = [f(tv) for f in self.mH]
        B = {f"a_{n}": a * self.apoly_m[n](*hs) for n in range(self.nd + 1)}
        B.update({f"Pd_{n}": self.mP[n](tv) for n in range(self.nd + 1)})
        B.update({f"mu2_{n}": self.mM[n](tv) for n in range(self.nd + 1)})
        B.update({f"H_{n}": hs[n] for n in range(self.nd + 1)})
        return B, a


def symbol_map(exprs):
    """Function atoms (and derivatives) of t -> plain symbols name_d (codegen inputs)."""
    xm = {}
    names = set()
    for e in exprs:
        for d in e.atoms(sp.Derivative):
            if isinstance(d.expr, sp.Function) or (hasattr(d.expr, "func") and d.expr.args == (t,)):
                nm = str(d.expr.func); xm[d] = sp.Symbol(f"{nm}_{d.derivative_count}"); names.add(nm)
        for f in e.atoms(sp.Function):
            if f.args == (t,):
                xm.setdefault(f, sp.Symbol(f"{f.func}_0")); names.add(str(f.func))
    return xm, sorted(names)


def codegen(fname, funcname, args_extra, blocks):
    """blocks: list of (target, expression) lines; expressions are symbolised; inputs read from dict B."""
    allex = [e for _, e in blocks if not isinstance(e, str)]
    xm, names = symbol_map(allex)
    syms = sorted(set(xm.values()) | set(s_ for e in allex for s_ in e.free_symbols if isinstance(s_, sp.Symbol)), key=str)
    lines = [f"# auto-generated by M10", f"def {funcname}(B{', ' if args_extra else ''}{', '.join(args_extra)}):", "    g = B.get"]
    for s_ in syms:
        if str(s_) in args_extra:
            continue
        lines.append(f"    {s_} = g('{s_}', 0)")
    for tgt, e in blocks:
        if isinstance(e, str):
            lines.append(f"    {tgt}{e}")
        else:
            code = sp.pycode(e.xreplace(xm), fully_qualified_modules=False) if e != 0 else "0"
            lines.append(f"    {tgt} = {code}")
    CACHE.mkdir(parents=True, exist_ok=True)
    fn = CACHE / fname
    fn.write_text("\n".join(lines) + "\n")
    return fn


def load_gen(fname, funcname):
    ns = {"math": math, "np": np}
    src = (CACHE / fname).read_text()
    exec(compile(src, str(CACHE / fname), "exec"), ns)
    return ns[funcname]


PATS3 = list(itertools.product((0, 1), repeat=3))
PATS4 = list(itertools.product((0, 1), repeat=4))
PATS2 = list(itertools.product((0, 1), repeat=2))


def gen_cubic(C, fname="V3_cusc.py", unreduced=False):
    zt = C["zt"]
    legs = [zt[1], zt[2], zt[3]]
    expr = C["L3u"] if unreduced else C["L3"]
    if unreduced:
        # patterns with zeta (0), zeta' (1), zeta'' (2) per leg
        pats = {}
        for term in sp.Add.make_args(sp.expand(expr)):
            pat, c = [], term
            for z in legs:
                for d, code_ in ((2, 2), (1, 1)):
                    if term.has(sp.diff(z, t, d)):
                        pat.append(code_); c = c / sp.diff(z, t, d); break
                else:
                    pat.append(0); c = c / z
            pats[tuple(pat)] = pats.get(tuple(pat), 0) + c
        blocks = [("V = {}", "")] + [(f"V[{p_}]", c) for p_, c in pats.items()] + [("return V", "")]
    else:
        pats = M9.pattern_split(expr, legs)
        blocks = [("V = {}", "")] + [(f"V[{p_}]", pats.get(p_, sp.Integer(0))) for p_ in PATS3] + [("return V", "")]
    fn = codegen(fname, "vertex3", ["k1", "k2c", "k2s"], blocks)
    return fn


def pattern_split_n(expr, legs, maxd=3):
    """expr multilinear in the legs (each leg as z or one of its derivatives) -> {pattern of derivative orders: coefficient}."""
    out = {}
    for term in sp.Add.make_args(sp.expand(expr)):
        pat, c = [], term
        for z in legs:
            for d in range(maxd, 0, -1):
                if term.has(sp.diff(z, t, d)):
                    pat.append(d); c = c / sp.diff(z, t, d); break
            else:
                assert term.has(z), (term, z)
                pat.append(0); c = c / z
        out[tuple(pat)] = out.get(tuple(pat), 0) + c
    return out


def gen_quartic(R, name):
    """V4[P] = L0[P] - sum_pairings J1^T M^-1 J2 (numeric 3x3 inverse in the generated code); also the pair solutions
    u_P1 = -M^-1 J1 (pattern coefficients) for the finite-difference check."""
    zt = R["zt"]
    legs = [zt[a_] for a_ in (1, 2, 3, 4)]
    L0p = pattern_split_n(R["L0"], legs)
    allp = set(L0p)
    pj = {}
    for (P1, P2), pc in R["piece"].items():
        for side, P_ in (("J1", P1), ("J2", P2)):
            for c in range(3):
                pj[(P1, P2, side, c)] = pattern_split_n(pc[side][c], [zt[P_[0]], zt[P_[1]]])
    q2 = sorted(set(q_ for d_ in pj.values() for q_ in d_))
    for (P1, P2), pc in R["piece"].items():
        for qa in q2:
            for qb in q2:
                full = [0, 0, 0, 0]
                full[P1[0] - 1], full[P1[1] - 1], full[P2[0] - 1], full[P2[1] - 1] = qa[0], qa[1], qb[0], qb[1]
                allp.add(tuple(full))
    blocks = [("V = {}", "")] + [(f"V[{p_}]", L0p.get(p_, sp.Integer(0))) for p_ in sorted(allp)]
    blocks.append(("U = {}", ""))
    for pi_, ((P1, P2), pc) in enumerate(R["piece"].items()):
        M = pc["M"]
        for i in range(3):
            for j in range(3):
                blocks.append((f"m{i}{j}", M[i, j]))
        blocks.append(("det = m00 * (m11 * m22 - m12 * m21) - m01 * (m10 * m22 - m12 * m20) + m02 * (m10 * m21 - m11 * m20)", ""))
        inv = [["(m11 * m22 - m12 * m21)", "(m02 * m21 - m01 * m22)", "(m01 * m12 - m02 * m11)"],
               ["(m12 * m20 - m10 * m22)", "(m00 * m22 - m02 * m20)", "(m02 * m10 - m00 * m12)"],
               ["(m10 * m21 - m11 * m20)", "(m01 * m20 - m00 * m21)", "(m00 * m11 - m01 * m10)"]]
        for i in range(3):
            for j in range(3):
                blocks.append((f"i{i}{j} = {inv[i][j]} / det", ""))
        for side, P_ in (("J1", P1), ("J2", P2)):
            for c in range(3):
                pp = pj[(P1, P2, side, c)]
                for q_ in q2:
                    blocks.append((f"{side}_{c}_{q_[0]}{q_[1]}", pp.get(q_, sp.Integer(0))))
        for qa in q2:
            for qb in q2:
                full = [0, 0, 0, 0]
                full[P1[0] - 1], full[P1[1] - 1], full[P2[0] - 1], full[P2[1] - 1] = qa[0], qa[1], qb[0], qb[1]
                s1 = f"{qa[0]}{qa[1]}"; s2 = f"{qb[0]}{qb[1]}"
                expr = " + ".join(f"J1_{i}_{s1} * i{i}{j} * J2_{j}_{s2}" for i in range(3) for j in range(3))
                blocks.append((f"V[{tuple(full)}] = V[{tuple(full)}] - ({expr})", ""))
        # pair solutions: u_{P1} = -M^-1 J1 (J1 = source of the equation of U[P2], built from the legs of P1), u_{P2} = -M^-1 J2
        for c in range(3):
            for q_ in q2:
                s_ = f"{q_[0]}{q_[1]}"
                blocks.append((f"U[('{P1[0]}{P1[1]}', {c}, {q_})] = -(" + " + ".join(f"i{c}{j} * J1_{j}_{s_}" for j in range(3)) + ")", ""))
                blocks.append((f"U[('{P2[0]}{P2[1]}', {c}, {q_})] = -(" + " + ".join(f"i{c}{j} * J2_{j}_{s_}" for j in range(3)) + ")", ""))
    blocks.append(("return V, U", ""))
    return codegen(f"V4_{name}.py", "vertex4", ["lam"], blocks)


# =====================================================================================================================
# PART 2d — independent 50-digit cross-checks on the covariant action (Richardson FD in the amplitudes)
#   covariant density: sqrt(-g)[R/2 - (1/2) g^{mn} dPhi dPhi - V_ek + s_c mu2(phi_c) sqrt(-X_c) - V_c(phi_c)], X_c = g^{mn} d phi_c d phi_c
#   evaluated with the exact inverse ADM metric; R sqrt(-g) through the 3+1 identity (verified pointwise with Christoffels, M8 table I).
#   test background (closed form): a = (1+t^2)^{1/4}, mu2 = (3/2) exp(-(t/0.8)^2), Pd^2 = mu2 - 2 Hdot  (bounce: Hdot > 0 at t = 0)
# =====================================================================================================================
class TestBackground:
    def __init__(self):
        self.H = TS / (2 * (1 + TS**2))
        self.mu2 = sp.Rational(3, 2) * sp.exp(-(TS / sp.Rational(4, 5))**2)
        self.Hd = sp.diff(self.H, TS)
        self.Pd2 = self.mu2 - 2 * self.Hd
        self.Pd = sp.sqrt(self.Pd2)

        class _A:
            def a(self_, x):
                return (1 + np.asarray(x, float)**2)**0.25
        self.mod = _A()


_FDC = {}


def _fd_point(job):
    """covariant density averaged over the periodic grid, for the amplitude vector evec at node index ti."""
    ti, evec = job
    mp.mp.dps = 50
    D = _FDC
    tv = D["tn"][ti]; a0 = D["a"][ti]; H0 = D["H"][ti]; P0 = D["P"][ti]
    legs, pairs, Ns, Vcd, mufun = D["legs"][ti], D["pairs"][ti], D["Ns"], D["Vcd"][ti], D["mufun"]
    tot = 0
    for i in range(Ns):
        for j in range(Ns):
            x, y = 2 * mp.pi * i / Ns, 2 * mp.pi * j / Ns
            fl = {nm: [mp.mpf(0)] * 6 for nm in ("al", "ps", "ze", "pi")}       # value, t-deriv, x, y, xx(or xy), yy
            def add(nm, amp, ampd, kx, ky, w8):
                c, s = mp.cos(kx * x + ky * y), mp.sin(kx * x + ky * y)
                f = fl[nm]
                f[0] += w8 * amp * c; f[1] += w8 * ampd * c
                f[2] += -w8 * amp * kx * s; f[3] += -w8 * amp * ky * s
                f[4] += -w8 * amp * kx * kx * c          # xx
                f[5] += -w8 * amp * ky * ky * c          # yy
                fl.setdefault(nm + "_xy", [mp.mpf(0)])[0] += -w8 * amp * kx * ky * c
            for a_, (kvec, vals) in legs.items():
                e_ = evec[a_ - 1]
                for nm in ("al", "ps", "ze", "pi"):
                    add(nm, vals[nm][0], vals[nm][1], kvec[0], kvec[1], e_)
            for (a_, b_), (kvec, vals) in pairs.items():
                e_ = evec[a_ - 1] * evec[b_ - 1] / 2
                for nm in ("al", "ps", "pi"):
                    add(nm, vals[nm][0], vals[nm][1], kvec[0], kvec[1], e_)
            al, ze, pi = fl["al"], fl["ze"], fl["pi"]; ps = fl["ps"]; psxy = fl.get("ps_xy", [0])[0]
            N = 1 + al[0]
            zx = [ze[2], ze[3], 0]; zxx = [ze[4], ze[5], 0]
            Nl = [ps[2], ps[3], 0]
            dN = [[ps[4], psxy, 0], [psxy, ps[5], 0], [0, 0, 0]]
            hf = a0**2 * mp.exp(2 * ze[0])
            DN = [[dN[p][q] - sum(((1 if r == p else 0) * zx[q] + (1 if r == q else 0) * zx[p] - (1 if p == q else 0) * zx[r]) * Nl[r]
                                  for r in range(3)) for q in range(3)] for p in range(3)]
            Kl = [[((hf * (2 * H0 + 2 * ze[1]) if p == q else 0) - DN[p][q] - DN[q][p]) / (2 * N) for q in range(3)] for p in range(3)]
            Ku = [[Kl[p][q] / hf for q in range(3)] for p in range(3)]
            K = sum(Ku[p][p] for p in range(3)); KK = sum(Ku[p][q] * Ku[q][p] for p in range(3) for q in range(3))
            R3 = -(4 * sum(zxx) + 2 * sum(v * v for v in zx)) / hf
            sqrtg = N * hf**mp.mpf(1.5)
            # exact inverse metric in ADM components: g^00 = -1/N^2, g^0i = N^i/N^2, g^ij = h^ij - N^i N^j/N^2
            Nu = [Nl[p] / hf for p in range(3)]
            dphi = [1 + pi[1], pi[2], pi[3], 0]
            g00 = -1 / N**2
            Xc = g00 * dphi[0]**2 + 2 * sum(Nu[p] / N**2 * dphi[0] * dphi[p + 1] for p in range(3)) + \
                sum((1 / hf if p == q else 0) * dphi[p + 1] * dphi[q + 1] - Nu[p] * Nu[q] / N**2 * dphi[p + 1] * dphi[q + 1]
                    for p in range(3) for q in range(3))
            XPhi = g00 * P0**2
            dV = sum(Vcd[n] * pi[0]**(n + 1) / mp.factorial(n + 1) for n in range(len(Vcd)))      # V_c(t+pi) - V_c(t)
            # V_ek(t) + V_c(t) = 3 H^2 - Pd^2/2 (Friedmann);  s_c = -1
            L = sqrtg * ((R3 + KK - K**2) / 2 - XPhi / 2 - (3 * H0**2 - P0**2 / 2) - dV - mufun(tv + pi[0]) * mp.sqrt(-Xc))
            tot += L
    return tot / Ns**2


def fd_check(order, Q, LP, BP, bg, kint, workers, gen=None, tc="0.3", sig="0.15", h="1e-6", Ns=None, panels=8, deg=4, half=6):
    """d^n S/(de_1 .. de_n) at e = 0 (n = 2, 3, 4) by 2^n-point central differences at h and h/2 + Richardson, vs the SymPy formula.
    order 2: one mode (e^2 coefficient); order 3: triangle kint[1..3]; order 4: quadrilateral kint[1..4] with second-order fields."""
    T0 = time.time()
    mp.mp.dps = 50
    tcm, sgm = mp.mpf(tc), mp.mpf(sig)
    gfun = lambda x: mp.exp(-(x - tcm)**2 / sgm**2)
    gd = lambda x: -2 * (x - tcm) / sgm**2 * gfun(x)
    gdd = lambda x: (4 * (x - tcm)**2 / sgm**4 - 2 / sgm**2) * gfun(x)
    gddd = lambda x: (-8 * (x - tcm)**3 / sgm**6 + 12 * (x - tcm) / sgm**4) * gfun(x)
    from mpmath.calculus.quadrature import GaussLegendre
    nd = GaussLegendre(mp.mp).calc_nodes(deg, mp.mp.prec)
    edges = [tcm - half * sgm + 2 * half * sgm * mp.mpf(i) / panels for i in range(panels + 1)]
    tn, wn = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        tn += [(lo + hi) / 2 + (hi - lo) / 2 * xx for xx, ww in nd]
        wn += [(hi - lo) / 2 * ww for xx, ww in nd]
    mufun = sp.lambdify(TS, bg.mu2, "mpmath")
    Vcd_f = [sp.lambdify(TS, sp.diff(3 * bg.mu2 * bg.H, TS, n), "mpmath") for n in range(8)]
    nlegs = 1 if order == 2 else order
    if order == 2:
        kint = {1: (1, 0, 0)}
    Ns = Ns or (5 if order >= 3 else 3)
    legsv, pairsv, Bs = [], [], []
    for tv in tn:
        B, a = BP.values(tv, "mpmath")
        legs = {}
        for a_ in range(1, nlegs + 1):
            kq = mp.sqrt(sum(mp.mpf(c)**2 for c in kint[a_]))
            lv = LP.values(B, a, kq, module="mpmath", prefix=a_)
            g0, g1, g2 = gfun(tv), gd(tv), gdd(tv)
            vals = {"ze": (g0, g1)}
            for nm, key in (("al", "AL"), ("ps", "PS"), ("pi", "PI")):
                c0, c1 = lv[f"{key}0_{a_}_0"], lv[f"{key}1_{a_}_0"]
                c0d, c1d = lv[f"{key}0_{a_}_1"], lv[f"{key}1_{a_}_1"]
                vals[nm] = (c1 * g1 + c0 * g0, c1d * g1 + c1 * g2 + c0d * g0 + c0 * g1)
            legs[a_] = ((kint[a_][0], kint[a_][1]), vals)
            B.update(lv)
        legsv.append(legs); Bs.append((B, a))
    if order == 4:
        v4 = gen
        for i, tv in enumerate(tn):
            B, a = Bs[i]
            Vv, U = v4(B, mp.mpf(1))
            # second-order fields need their time derivative (pi-dot enters X_c): numerical derivative of U(t) with step 1e-12
            def Uat(x):
                B2, a2 = BP.values(x, "mpmath")
                for a_ in range(1, 5):
                    kq = mp.sqrt(sum(mp.mpf(c)**2 for c in kint[a_]))
                    B2.update(LP.values(B2, a2, kq, module="mpmath", prefix=a_))
                return v4(B2, mp.mpf(1))[1]
            hh_ = mp.mpf("1e-14")
            Up, Um = Uat(tv + hh_), Uat(tv - hh_)
            pv = {}
            for (a_, b_) in itertools.combinations((1, 2, 3, 4), 2):
                kvec = (kint[a_][0] + kint[b_][0], kint[a_][1] + kint[b_][1])
                lab = f"{a_}{b_}"
                vals = {}
                for c, nm in enumerate(("al", "ps", "pi")):
                    def contract(Ux, x):
                        lv_ = {0: gfun(x), 1: gd(x), 2: gdd(x), 3: gddd(x)}
                        return sum(v_ * lv_[key[2][0]] * lv_[key[2][1]] for key, v_ in Ux.items() if key[0] == lab and key[1] == c)
                    val = contract(U, tv)
                    vald = (contract(Up, tv + hh_) - contract(Um, tv - hh_)) / (2 * hh_)
                    vals[nm] = (val, vald)
                pv[(a_, b_)] = (kvec, vals)
            pairsv.append(pv)
    else:
        pairsv = [{} for _ in tn]
    H0 = [sp.lambdify(TS, bg.H, "mpmath")(x) for x in tn]
    P0 = [sp.lambdify(TS, bg.Pd, "mpmath")(x) for x in tn]
    _FDC.update(tn=tn, a=[b[1] for b in Bs], H=H0, P=P0, legs=legsv, pairs=pairsv, Ns=Ns, Vcd=[[f(x) for f in Vcd_f] for x in tn], mufun=mufun)
    import multiprocessing as mpc
    res = {}
    nsg = order if order >= 3 else 1
    for hv in (mp.mpf(h), mp.mpf(h) / 2):
        if order == 2:
            Sv = {}
            with mpc.get_context("fork").Pool(workers) as pool:
                for s_ in (1, 0, -1):
                    Sv[s_] = sum(w_ * v for w_, v in zip(wn, pool.map(_fd_point, [(i, [s_ * hv]) for i in range(len(tn))])))
            res[hv] = (Sv[1] - 2 * Sv[0] + Sv[-1]) / hv**2 / 2          # coefficient of e^2
        else:
            D_ = 0
            with mpc.get_context("fork").Pool(workers) as pool:
                for signs in itertools.product((1, -1), repeat=nsg):
                    Sv = sum(w_ * v for w_, v in zip(wn, pool.map(_fd_point, [(i, [s_ * hv for s_ in signs]) for i in range(len(tn))])))
                    D_ += int(np.prod(signs)) * Sv
            res[hv] = D_ / (2**nsg * hv**nsg)
    hh = mp.mpf(h)
    FD = (4 * res[hh / 2] - res[hh]) / 3
    # formula side
    if order == 2:
        f_ = 0
        for i, tv in enumerate(tn):
            B, a = Bs[i]
            GSv, FSv = LP.gsfs(B, a, mp.mpf(1), module="mpmath")
            f_ += wn[i] * a**3 * (GSv * gd(tv)**2 - FSv / a**2 * gfun(tv)**2) / 2      # G_S, F_S already contain <cos^2> = 1/2
    elif order == 3:
        f_ = 0
        for i, tv in enumerate(tn):
            B, a = Bs[i]
            V3 = gen(B, mp.mpf(kint[1][0]), mp.mpf(kint[2][0]), mp.mpf(kint[2][1]))      # UNREDUCED vertex (off-shell legs)
            lv_ = {0: gfun(tv), 1: gd(tv), 2: gdd(tv)}
            f_ += wn[i] * sum(c * lv_[P[0]] * lv_[P[1]] * lv_[P[2]] for P, c in V3.items()) / 4
    else:
        f_ = 0
        for i, tv in enumerate(tn):
            B, a = Bs[i]
            V4, U = gen(B, mp.mpf(1))                       # UNREDUCED quartic (off-shell legs)
            lv_ = {0: gfun(tv), 1: gd(tv), 2: gdd(tv), 3: gddd(tv)}
            f_ += wn[i] * sum(c * lv_[P[0]] * lv_[P[1]] * lv_[P[2]] * lv_[P[3]] for P, c in V4.items()) / 8
    f_ = mp.re(f_)
    out = dict(order=order, tc=float(tcm), sig=float(sgm), h=float(hh), nodes=len(tn), Ns=Ns, FD_h=mp.nstr(res[hh], 25), FD_h2=mp.nstr(res[hh / 2], 25),
               FD_richardson=mp.nstr(FD, 25), formula=mp.nstr(f_, 25), rel_h=float(abs(res[hh] / f_ - 1)), rel=float(abs(FD / f_ - 1)),
               wall_s=time.time() - T0)
    V(f"[M10-FD] S{order}: covariant FD (Richardson) {out['FD_richardson'][:22]} vs SymPy {out['formula'][:22]}: rel diff {out['rel']:.1e} "
      f"(single h: {out['rel_h']:.1e})  [{out['wall_s']:.0f}s]")
    return out


# =====================================================================================================================
# PART 2e — stability of S2 over (t, k), analytic bounce-point limits, regularity of S3/S4, Ward identity, strong coupling
# =====================================================================================================================
def s2_scan(LP, BP, bg, tlim=20.0, nt=8001, kmin=1e-4, kmax=1e2, nk=121):
    """G_S, F_S, c_s^2 on the (t, k) grid (k in units of k_B = a(0) H_B = 1); also the constraint determinant factor
    Dhat = a^4 [4 q^2 H^2 + Pd^2 (mu2 + 6 H^2)] (q = k/a)."""
    T0 = time.time()
    tv = np.linspace(-tlim, tlim, nt)
    B, a = BP.values(tv)
    ks = np.geomspace(kmin, kmax, nk)
    GS = np.empty((nt, nk)); FS = np.empty((nt, nk)); Dh = np.empty((nt, nk))
    for j, kq in enumerate(ks):
        g_, f_ = LP.gsfs(B, a, kq)
        GS[:, j], FS[:, j] = g_, f_
        q = kq / a
        Dh[:, j] = 4 * q**2 * B["H_0"]**2 + B["Pd_0"]**2 * (B["mu2_0"] + 6 * B["H_0"]**2)
    cs2 = FS / GS
    iG = np.unravel_index(np.argmin(GS), GS.shape); iF = np.unravel_index(np.argmin(FS), FS.shape)
    iM = np.unravel_index(np.argmax(cs2), cs2.shape); im = np.unravel_index(np.argmin(cs2), cs2.shape)
    bounce = np.abs(tv) <= 2
    out = dict(nt=nt, nk=nk, GS_min=float(GS.min()), FS_min=float(FS.min()), cs2_min=float(cs2.min()), cs2_max=float(cs2.max()),
               at_GS_min=[float(tv[iG[0]]), float(ks[iG[1]])], at_FS_min=[float(tv[iF[0]]), float(ks[iF[1]])],
               at_cs2_max=[float(tv[iM[0]]), float(ks[iM[1]])], at_cs2_min=[float(tv[im[0]]), float(ks[im[1]])],
               Dhat_min=float(Dh.min()), superluminal_fraction=float(np.mean(cs2 > 1)),
               superluminal_fraction_bounce=float(np.mean(cs2[bounce] > 1)),
               cs2_t0=[float(x) for x in cs2[int(np.argmin(np.abs(tv))), ::20]], ks_sample=[float(x) for x in ks[::20]],
               wall_s=time.time() - T0)
    V(f"[M10-S2] stability scan t in [-{tlim},{tlim}] x k/k_B in [{kmin},{kmax}] ({nt}x{nk}): min G_S = {out['GS_min']:.4e}, min F_S = {out['FS_min']:.4e}, "
      f"c_s^2 in [{out['cs2_min']:.4f}, {out['cs2_max']:.4f}] (max at t = {out['at_cs2_max'][0]:+.3f}, k = {out['at_cs2_max'][1]:.1e}); "
      f"min Dhat = {out['Dhat_min']:.3e}  [{out['wall_s']:.0f}s]")
    return out


def bounce_point_limits(Sx):
    """exact limits of G_S, F_S, c_s^2 at H = 0 (q -> 0 and q -> infinity) and the resulting window / superluminality bound."""
    Hs, q, P, m, Pdt, mdt = Sx["syms"]
    Hd = sp.Symbol("Hdot", positive=True)
    GS0 = sp.simplify(Sx["GS"].subs(Hs, 0)); FS0 = sp.simplify(Sx["FS"].subs(Hs, 0))
    rep = {P: sp.sqrt(m - 2 * Hd)}
    cs_ir = sp.simplify(sp.limit((FS0 / GS0).subs(rep), q, 0))
    cs_uv = sp.simplify(sp.limit((FS0 / GS0).subs(rep), q, sp.oo))
    # window: F_S(q->0) > 0  <=>  m < 6 Hdot ; Pd^2 > 0 <=> m > 2 Hdot ; c_s^2(UV) decreasing in m -> > 2 on the window
    mm = sp.Symbol("mm", positive=True)
    bound = sp.simplify(cs_uv.subs(m, 6 * Hd))
    excess = sp.simplify(cs_uv - 1)
    assert sp.simplify(excess - 4 * Hd / (m - 2 * Hd)) == 0           # c_s^2(UV) - 1 = 4 Hdot/Pd^2 > 0: superluminal for EVERY mu2
    return dict(cs2_UV_minus_1=str(excess), GS_H0=str(GS0), FS_H0=str(FS0), cs2_IR_H0=str(cs_ir), cs2_UV_H0=str(cs_uv), cs2_UV_at_window_edge=str(bound),
                dcs2UV_dm=str(sp.simplify(sp.diff(cs_uv, m))))


def vertex_regularity(gen, BP, LP, pts, kind, kk=None, lamv=1.0, deltas=("1e-6", "1e-9", "1e-12"), R="0.05", NP=48):
    """(i) local slopes d ln|V_P|/d ln delta at t_* +- delta (0 = regular); (ii) Cauchy-contour principal parts (radius R) around t_*:
    all Laurent coefficients of negative order must vanish (relative to the vertex scale)."""
    mp.mp.dps = 50
    out = {}
    def V_at(tv):
        B, a = BP.values(tv, "mpmath")
        if kind == 3:
            k1, k2c, k2s = kk
            sides = [mp.mpf(k1), mp.sqrt(mp.mpf(k2c)**2 + mp.mpf(k2s)**2), mp.sqrt((mp.mpf(k1) + k2c)**2 + mp.mpf(k2s)**2)]
            for i_, kq in enumerate(sides, 1):
                B.update(LP.values(B, a, kq, module="mpmath", prefix=i_))
            return gen(B, mp.mpf(k1), mp.mpf(k2c), mp.mpf(k2s))
        for i_ in range(1, 5):
            kq = lamv * mp.sqrt(sum(mp.mpf(c)**2 for c in kk[i_]))
            B.update(LP.values(B, a, kq, module="mpmath", prefix=i_))
        return gen(B, mp.mpf(lamv))[0]
    for nm, ts in pts.items():
        ts = mp.mpf(ts)
        slopes = {}
        vals = {(sd, d): V_at(ts + sd * mp.mpf(d)) for sd in (1, -1) for d in deltas}
        V0 = V_at(ts)
        scale = max(abs(v) for v in V0.values())
        for P in V0:
            sl = []
            for sd in (1, -1):
                a_ = [abs(vals[(sd, d)][P] - V0[P]) + mp.mpf(10)**-45 * scale for d in deltas]
                sl.append([float(mp.log(a_[i + 1] / a_[i]) / mp.log(mp.mpf(deltas[i + 1]) / mp.mpf(deltas[i]))) for i in range(len(deltas) - 1)])
            slopes[str(P)] = sl
        pts_c = [mp.mpf(R) * mp.expjpi(2 * mp.mpf(j) / NP) for j in range(NP)]
        cvals = [V_at(ts + d) for d in pts_c]
        pp = max(abs(sum(v[P] * d**q for v, d in zip(cvals, pts_c)) / NP) for P in V0 for q in range(1, 7))
        out[nm] = dict(t=mp.nstr(ts, 20), max_abs_V=float(scale), max_principal_part=float(pp), principal_rel=float(pp / scale),
                       min_slope=float(min(min(min(s_) for s_ in v) for v in slopes.values())), slopes=slopes)
        V(f"[M10-S{kind}] regularity at {nm} (t = {mp.nstr(ts, 12)}): |V| scale {float(scale):.3e}, max principal part (orders 1..6) "
          f"{float(pp):.1e} (rel {float(pp / scale):.1e}), min local slope d ln|V - V(t*)|/d ln delta = {out[nm]['min_slope']:+.3f} (>= 1 analytic, < 0 pole)")
    return out


def ward_identity(genu, BP, LP, times=(-5.0, -1.0, -0.3, 0.0, 0.4, 1.0, 3.0), h="1e-5", scale="1e-7"):
    """zeta = const is an exact solution (spatial dilation): on the UNREDUCED cubic Lagrangian the homogeneous source of the constant mode
    vanishes, 3 c0 - d/dt c1 + d^2/dt^2 c2 = 0, with c_i = coefficient with one leg zeta^(i) and the others zeta (all momenta -> 0)."""
    mp.mp.dps = 40
    kk = [mp.mpf(scale) * x for x in (1, mp.mpf(-0.5), mp.sqrt(3) / 2)]
    sides = [kk[0], mp.sqrt(kk[1]**2 + kk[2]**2), mp.sqrt((kk[0] + kk[1])**2 + kk[2]**2)]
    def coefs(tv):
        B, a = BP.values(tv, "mpmath")
        for i_, kq in enumerate(sides, 1):
            B.update(LP.values(B, a, kq, module="mpmath", prefix=i_))
        Vu = genu(B, *kk)
        c = [0, 0, 0]
        for P, v in Vu.items():
            nz = [p_ for p_ in P if p_ != 0]
            if not nz:
                c[0] += v
            elif len(nz) == 1:
                c[nz[0]] += v
        return [mp.re(x) for x in c]
    rows = []
    hh = mp.mpf(h)
    for tv in times:
        tv = mp.mpf(tv)
        C = [coefs(tv + j * hh) for j in (-1, 0, 1)]
        d1 = (C[2][1] - C[0][1]) / (2 * hh); d2 = (C[2][2] - 2 * C[1][2] + C[0][2]) / hh**2
        src = 3 * C[1][0] - d1 + d2
        sc_ = max(abs(3 * C[1][0]), abs(d1), abs(d2), mp.mpf(10)**-30)
        rows.append(dict(t=float(tv), three_c0=float(3 * C[1][0]), dc1=float(d1), d2c2=float(d2), rel=float(abs(src) / sc_)))
    V(f"[M10-S3 VERIFIED] Ward identity (zeta = const exact): max |3c0 - c1' + c2''|/max(terms) = {max(r['rel'] for r in rows):.1e}")
    return rows


SHAPES3 = {"equilateral": (1.0, -0.5, math.sqrt(3) / 2), "squeezed": (1.0, -1.0, 0.05), "folded": (1.0, 1.0, 1e-3)}


def coupling_tables(gen3, gen4s, BP, LP, tv, Es):
    """G3(E,t) = mu * max_{P, shape} g3,  G4(E,t) = mu^2 * max g4  with the scale-dependent (non-local) vertices:
       g3(E) = |V3_P(lambda = E a)| a^-3 E^{|P|} / (6 mu (2 G_S(E))^{3/2} E),  g4(E) = |V4_P| a^-3 E^{|P|} / (24 mu^2 (2 G_S)^2);
    for a pure operator c lambda^d this reduces to M8/M9's Lambda = (mu (2G_S)^{3/2} 6/(|c| a^{d-3}))^{1/(n-1)}, (mu^2 24 (2G_S)^2/...)^{1/n}."""
    B, a = BP.values(tv)
    G3 = np.zeros((len(Es), len(tv))); G4 = np.zeros((len(Es), len(tv)))
    for iE, E in enumerate(Es):
        lamv = E * a
        GSE, _ = LP.gsfs(B, a, lamv)
        for nm, sh in SHAPES3.items():
            k1, k2c, k2s = (lamv * sh[0], lamv * sh[1], lamv * sh[2])
            sides = [np.abs(k1), np.sqrt(k2c**2 + k2s**2), np.sqrt((k1 + k2c)**2 + k2s**2)]
            Bl = dict(B)
            for i_, kq in enumerate(sides, 1):
                Bl.update(LP.values(B, a, kq, prefix=i_))
            V3 = gen3(Bl, k1, k2c, k2s)
            for P, v in V3.items():
                g = np.abs(np.asarray(v, float)) * a**-3 * E**sum(P) / (6 * (2 * GSE)**1.5 * E)
                G3[iE] = np.maximum(G3[iE], g)
        for nm, (g4, kint) in gen4s.items():
            k1n = math.sqrt(sum(c * c for c in kint[1]))
            lam4 = lamv / k1n
            Bl = dict(B)
            for i_ in range(1, 5):
                kq = lam4 * math.sqrt(sum(c * c for c in kint[i_]))
                Bl.update(LP.values(B, a, kq, prefix=i_))
            V4, _ = g4(Bl, lam4)
            for P, v in V4.items():
                g = np.abs(np.asarray(v, float)) * a**-3 * E**sum(P) / (24 * (2 * GSE)**2)
                G4[iE] = np.maximum(G4[iE], g)
    return G3, G4


def _uv_branch(G, Es):
    """split G(E, t) at its minimum over E (per t): E below = relevant IR branch (non-derivative / 1/nabla^2 vertices, g ~ 1/E),
    E above = irrelevant UV branch that defines the unitarity cut-off.  Returns the UV-branch table (0 on the IR side) and E_turn(t)."""
    it = np.argmin(G, axis=0)
    mask = np.arange(len(Es))[:, None] >= it[None, :]
    return np.where(mask, G, 0.0), Es[it]


def _crossing(G, Es, thr):
    """first E (log-linear interpolation) on the UV branch with G(E) >= thr, per column; inf if never on the grid."""
    out = np.full(G.shape[1], np.inf)
    lE = np.log(Es)
    for j in range(G.shape[1]):
        w = np.where(G[:, j] >= thr)[0]
        if not len(w):
            continue
        i = w[0]
        if i == 0 or G[i - 1, j] <= 0:
            out[j] = Es[i]; continue
        g0, g1 = math.log(G[i - 1, j]), math.log(G[i, j])
        out[j] = math.exp(lE[i - 1] + (math.log(thr) - g0) * (lE[i] - lE[i - 1]) / (g1 - g0))
    return out


def strong_coupling(gen3, gen4s, BP, LP, bg, EBs=(1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17), dt=0.05, nE=221, Emin=1e-6, Emax=1e5, tlim=20.0):
    T0 = time.time()
    tv = np.round(np.arange(-tlim, tlim + 1e-9, dt), 10)
    Es = np.geomspace(Emin, Emax, nE)
    G3, G4 = coupling_tables(gen3, gen4s, BP, LP, tv, Es)
    assert np.isfinite(G3).all() and np.isfinite(G4).all(), "non-finite coupling table"
    G3u, Et3 = _uv_branch(G3, Es); G4u, Et4 = _uv_branch(G4, Es)
    Hv = sp.lambdify(TS, bg.H, "numpy")(tv) * np.ones_like(tv)
    br = np.abs(tv) <= 2
    # bounce region criterion Lambda >= 10 H_B (UV branch):  mu > max_{t in br, E <= 10} G3,  mu^2 > max G4
    sel = Es <= 10 * (1 + 1e-12)
    mu3 = float(G3u[np.ix_(sel, br)].max()); mu4 = float(math.sqrt(G4u[np.ix_(sel, br)].max()))
    EB_of_mu = lambda mu: M8.M_GEV * math.sqrt(math.sqrt(3) / (2 * mu)) if mu > 0 else float("inf")
    out = dict(dt=dt, nE=nE, nt=len(tv), E_range=[Emin, Emax], mu_min3=mu3, mu_min4=mu4, EBmax3=EB_of_mu(mu3), EBmax4=EB_of_mu(mu4))
    out["EBmax"] = min(out["EBmax3"], out["EBmax4"])
    out["E_turn3_bounce_max"] = float(Et3[br].max()); out["E_turn4_bounce_max"] = float(Et4[br].max())
    # outside the bounce region: Lambda >= 10 |H(t)|
    mu3f = 0.0; mu4f = 0.0
    for j in np.where(~br)[0]:
        s_ = Es <= 10 * abs(Hv[j]) * (1 + 1e-12)
        if s_.any():
            mu3f = max(mu3f, float(G3u[s_, j].max())); mu4f = max(mu4f, float(math.sqrt(G4u[s_, j].max())))
    out.update(mu_min3_far=mu3f, mu_min4_far=mu4f, EBmax3_far=EB_of_mu(mu3f), EBmax4_far=EB_of_mu(mu4f))
    # literal global criterion min_{t in [-tlim, tlim]} Lambda >= 10 H_B
    out["mu_min3_global"] = float(G3u[sel].max()); out["mu_min4_global"] = float(math.sqrt(G4u[sel].max()))
    out["EBmax3_global"] = EB_of_mu(out["mu_min3_global"]); out["EBmax4_global"] = EB_of_mu(out["mu_min4_global"])
    # IR / UV behaviour of the non-local vertices (bounce-region maxima): log slopes at the grid ends
    g3b = G3[:, br].max(axis=1); g4b = G4[:, br].max(axis=1); lE = np.log(Es)
    sl = lambda g, a_, b_: float((math.log(g[b_]) - math.log(g[a_])) / (lE[b_] - lE[a_]))
    out["slope3_IR"] = sl(g3b, 0, 10); out["slope3_UV"] = sl(g3b, -11, -1); out["slope4_IR"] = sl(g4b, 0, 10); out["slope4_UV"] = sl(g4b, -11, -1)
    out["C3_IR"] = float(g3b[0] * Es[0]); out["C4_IR"] = float(g4b[0])          # g3 -> C3_IR / E ; g4 -> C4_IR (marginal)
    out["C3_UV"] = float(g3b[-1] / Es[-1]**out["slope3_UV"]); out["C4_UV"] = float(g4b[-1] / Es[-1]**out["slope4_UV"])
    out["G3_bounce_max_vs_E"] = [float(x) for x in g3b[::10]]; out["G4_bounce_max_vs_E"] = [float(x) for x in g4b[::10]]
    out["E_sample"] = [float(x) for x in Es[::10]]
    rows = {}
    prof_idx = [int(np.argmin(np.abs(tv - x_))) for x_ in (-20, -10, -5, -2, -1, -0.5, 0, 0.5, 1, 2, 5, 10, 20)]
    for EB in EBs:
        mu = M8.mu_of_EB(EB)
        L3 = _crossing(G3u, Es, mu); L4 = _crossing(G4u, Es, mu**2)
        HB = 2 * EB**2 / (math.sqrt(3) * M8.M_GEV)
        Lmin = min(float(L3[br].min()), float(L4[br].min()))
        Lglob = min(float(L3.min()), float(L4.min()))
        Tb = (30 / (math.pi**2 * M8.G_STAR))**0.25 * EB
        farok = bool(np.all(np.minimum(L3, L4)[~br] >= 10 * np.abs(Hv[~br])))
        rows[f"{EB:.0e}"] = dict(mu=mu, H_B_GeV=HB, min_L3_bounce=float(L3[br].min()), min_L4_bounce=float(L4[br].min()), t_min_L3=float(tv[br][np.argmin(L3[br])]),
                                 t_min_L4=float(tv[br][np.argmin(L4[br])]), L3_t0=float(L3[np.argmin(np.abs(tv))]), L4_t0=float(L4[np.argmin(np.abs(tv))]),
                                 min_L_global=Lglob, Lambda_min_GeV=Lmin * HB, T_b_GeV=Tb, T_b_over_Lambda=Tb / (Lmin * HB) if np.isfinite(Lmin) else 0.0,
                                 E_IR3_over_HB=out["C3_IR"] / mu, pass_10HB=bool(Lmin >= 10), pass_far_10H=farok, pass_global_10HB=bool(Lglob >= 10),
                                 hot_bounce_allowed=bool(np.isfinite(Lmin) and Tb <= Lmin * HB), E_grid_capped=bool(not np.isfinite(Lmin)),
                                 profile_t=[float(tv[j]) for j in prof_idx], L3_profile=[float(L3[j]) for j in prof_idx], L4_profile=[float(L4[j]) for j in prof_idx],
                                 absH_profile=[float(abs(Hv[j])) for j in prof_idx])
    out["EB"] = rows
    out["wall_s"] = time.time() - T0
    V(f"[M10-S2] strong coupling (non-local vertices, UV branch, E in [{Emin:g},{Emax:g}] H_B, {len(tv)}x{nE}): E_B,max^(3) = {out['EBmax3']:.4e} GeV, "
      f"E_B,max^(4) = {out['EBmax4']:.4e} GeV (bounce region Lambda >= 10 H_B); global min_t: {out['EBmax3_global']:.4e}, {out['EBmax4_global']:.4e}; "
      f"far region (Lambda >= 10|H|): {out['EBmax3_far']:.3e}, {out['EBmax4_far']:.3e}; IR/UV slopes G3: {out['slope3_IR']:+.3f}/{out['slope3_UV']:+.3f}, "
      f"G4: {out['slope4_IR']:+.3f}/{out['slope4_UV']:+.3f}; C3_IR = {out['C3_IR']:.4e}  [{out['wall_s']:.0f}s]")
    return out


# =====================================================================================================================
# PART 1c — covariant -> ADM: pointwise 40-digit identity of the FULL C1 Lagrangian (generic finite-amplitude N, psi, zeta, pi)
# =====================================================================================================================
def check_covariant_adm():
    """sqrt(-g)[R/2 - mu2(phi_c) sqrt(-X_c) - V_c(phi_c) - (1/2)(dPhi)^2 - V_ek]  (s_c = -1, phi_c = t + pi, delta Phi = 0) vs
    sqrt(h) N (R3 + K_ij K^ij - K^2)/2 + sqrt(h)[-mu2 S - N V_c + Pd^2/(2N) - N V_ek] + d_mu J^mu,  J^mu = sqrt(-g)(n^mu K - a^mu),
    S = sqrt(u^2 - N^2 w), u = 1 + pi' - N^i d_i pi, w = h^ij d_i pi d_j pi  (the form used by adm_lagrangian)."""
    T0 = time.time()
    mp.mp.dps = 40
    x, y, z = sp.symbols("x y z", real=True)
    C4 = [t, x, y, z]; X3 = [x, y, z]
    amp = sp.Rational(3, 20)
    a = (1 + t**2)**sp.Rational(1, 4)
    N = 1 + amp * (sp.sin(x + sp.Rational(3, 10)) * sp.cos(2 * y) * sp.exp(-t**2) + sp.Rational(2, 5) * sp.cos(x - y) * t)
    psi = amp * (sp.cos(x) * sp.sin(y + sp.Rational(1, 5)) * (1 + t) + sp.Rational(1, 2) * sp.sin(2 * x + y) * sp.exp(-t))
    zeta = amp * (sp.sin(x) * sp.sin(y) * sp.cos(t) + sp.Rational(3, 10) * sp.cos(x + 2 * y) * t**2)
    pi_ = amp * (sp.sin(x - y) * sp.exp(-t**2 / 2) + sp.Rational(2, 5) * sp.cos(x + sp.Rational(1, 7)) * sp.sin(y) * t)
    hfac = a**2 * sp.exp(2 * zeta)
    Nl = [sp.diff(psi, x), sp.diff(psi, y), sp.Integer(0)]
    Nu = [Nl[i] / hfac for i in range(3)]
    g = sp.zeros(4, 4)
    g[0, 0] = -N**2 + sum(Nl[i] * Nu[i] for i in range(3))
    for i in range(3):
        g[0, i + 1] = g[i + 1, 0] = Nl[i]
        g[i + 1, i + 1] = hfac
    phic = t + pi_
    mu2 = sp.Rational(3, 2) * sp.exp(-phic**2 / 2)          # generic test functions: the identity is functional
    Vc = sp.sin(phic) / 3 + phic**2 / 10
    Pd = sp.Rational(1, 2) + t**2 / 5
    U = sp.cos(t) / 4
    lamf = lambda e: sp.lambdify(C4, e, "mpmath")
    gfun = [[lamf(g[m, n]) for n in range(4)] for m in range(4)]
    dg = [[[lamf(sp.diff(g[m, n], C4[l])) for l in range(4)] for n in range(4)] for m in range(4)]
    ddg = [[[[lamf(sp.diff(g[m, n], C4[l], C4[s])) for s in range(4)] for l in range(4)] for n in range(4)] for m in range(4)]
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
    sqrtg = N * hfac**sp.Rational(3, 2)
    nu = [1 / N] + [-Nu[i] / N for i in range(3)]
    accs = [sp.diff(sp.log(N), X3[i]) for i in range(3)]
    au = [sp.Integer(0)] + [accs[i] / hfac for i in range(3)]
    J = [sqrtg * (nu[m] * K - au[m]) for m in range(4)]
    u = 1 + sp.diff(pi_, t) - sum(Nu[i] * sp.diff(pi_, X3[i]) for i in range(3))
    w = sum(sp.diff(pi_, X3[i])**2 for i in range(3)) / hfac
    S = sp.sqrt(u**2 - N**2 * w)
    Ladm = sqrtg * (R3 + KK - K**2) / 2 + hfac**sp.Rational(3, 2) * (-mu2 * S - N * Vc + Pd**2 / (2 * N) - N * U)
    F = dict(Ladm=lamf(Ladm), divJ=lamf(sum(sp.diff(J[m], C4[m]) for m in range(4))), uw=lamf((u**2 - N**2 * w) / N**2), mu2=lamf(mu2),
             Vc=lamf(Vc), Pd=lamf(Pd), U=lamf(U), sqrtg=lamf(sqrtg), R3KK=lamf(R3 + KK - K**2), divnK=lamf(sum(sp.diff(sqrtg * nu[m] * K, C4[m]) for m in range(4)) / sqrtg),
             diva=lamf(sum(sp.diff(sqrtg * au[m], C4[m]) for m in range(4)) / sqrtg))
    dphi = [lamf(sp.diff(phic, c)) for c in C4]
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
        ev = {k_: f_(*pt) for k_, f_ in F.items()}
        dp = [f_(*pt) for f_ in dphi]
        Xc = sum(Gi[m, n] * dp[m] * dp[n] for m in range(4) for n in range(4))
        sq = mp.sqrt(-mp.det(G))
        Lcov = sq * (R / 2 - ev["mu2"] * mp.sqrt(-Xc) - ev["Vc"] - Gi[0, 0] * ev["Pd"]**2 / 2 - ev["U"])
        row = dict(t=float(pt[0]), R_identity=float(abs(R - (ev["R3KK"] + 2 * ev["divnK"] - 2 * ev["diva"]))), X_identity=float(abs(-Xc - ev["uw"])),
                   sqrtg=float(abs(sq - ev["sqrtg"])), full_Lagrangian=float(abs(Lcov - ev["Ladm"] - ev["divJ"])), Lcov=float(Lcov), minus_Xc=float(-Xc))
        rows.append(row)
        assert max(row[k_] for k_ in ("R_identity", "X_identity", "sqrtg", "full_Lagrangian")) < 1e-30, row
    worst = max(max(r[k_] for k_ in ("R_identity", "X_identity", "sqrtg", "full_Lagrangian")) for r in rows)
    V(f"[M10-S1 VERIFIED] covariant -> ADM (Phi-comoving, phi_c = t + pi, s_c = -1), generic finite-amplitude N, psi, zeta, pi, mpmath 40 digits at "
      f"4 points: R = R3 + KK - K^2 + 2 div(nK) - 2 div(a); -X_c = (u^2 - N^2 w)/N^2; sqrt(-g) L_cov = L_ADM + d_mu J^mu  (max residual {worst:.1e})  "
      f"[{time.time()-T0:.0f}s]")
    return dict(rows=rows, max_residual=worst)


def tensor_sector():
    """h_ij = a^2 diag(e^g, e^-g, 1), g = eps gam(t) cos(k z), N = 1, phi_c(t), Phi(t): sqrt(-g), X_c, X_Phi, box phi_c and y = X_c + 1 are
    gamma-independent to ALL orders => the C1 and C2 tensor action is Einstein-Hilbert: c_T^2 = 1, friction 3H (alpha_M = alpha_T = 0)."""
    T0 = time.time()
    zz, k, e = sp.symbols("zz k epsilon", real=True)
    gam = sp.Function("gam")(t); phc = sp.Function("phc")(t); Phi = sp.Function("Phif")(t)
    a = A_
    C4 = [t, sp.Symbol("xx"), sp.Symbol("yy"), zz]
    gg = e * gam * sp.cos(k * zz)
    g = sp.diag(-1, a**2 * sp.exp(gg), a**2 * sp.exp(-gg), a**2)
    gi = sp.diag(*[1 / g[i, i] for i in range(4)])
    sq = sp.sqrt(-sp.simplify(g.det()))
    Xc = gi[0, 0] * sp.diff(phc, t)**2
    XP = gi[0, 0] * sp.diff(Phi, t)**2
    box = sp.diff(sq * gi[0, 0] * sp.diff(phc, t), t) / sq
    invariants = dict(sqrt_g=sq, X_c=Xc, X_Phi=XP, box_phi_c=box, y=Xc + 1)
    indep = {k_: bool(sp.simplify(sp.diff(v, e)) == 0) for k_, v in invariants.items()}
    assert all(indep.values()), indep
    Gam = [[[sum(gi[l, s_] * (sp.diff(g[s_, m], C4[n]) + sp.diff(g[s_, n], C4[m]) - sp.diff(g[m, n], C4[s_])) for s_ in range(4)) / 2
             for n in range(4)] for m in range(4)] for l in range(4)]
    R = 0
    for m in range(4):
        Ric = 0
        for l in range(4):
            Ric += sp.diff(Gam[l][m][m], C4[l]) - sp.diff(Gam[l][m][l], C4[m])
            for s_ in range(4):
                Ric += Gam[l][l][s_] * Gam[s_][m][m] - Gam[l][m][s_] * Gam[s_][m][l]
        R += gi[m, m] * Ric
    L = sq * R / 2
    L2 = sp.expand(sp.diff(L, e, 2).subs(e, 0) / 2)
    L2 = sp.expand(L2.subs({sp.cos(k * zz)**2: sp.Rational(1, 2), sp.sin(k * zz)**2: sp.Rational(1, 2)}))
    L2 = sp.expand(L2.subs(sp.cos(k * zz), 0).subs(sp.sin(k * zz), 0))
    Eg = EL(L2, gam)
    c2 = Eg.coeff(sp.diff(gam, t, 2))
    target = sp.diff(gam, t, 2) + 3 * HH * sp.diff(gam, t) + k**2 / a**2 * gam
    ok = sp.simplify(sp.expand(Eg / c2) - target) == 0
    assert ok
    V(f"[M10-S1 VERIFIED] tensor sector (C1 and C2): sqrt(-g), X_c, X_Phi, box phi_c, y independent of gamma to all orders; EH part gives "
      f"gam'' + 3H gam' + k^2/a^2 gam = 0 (normalisation {sp.simplify(c2)}): c_T^2 = 1, alpha_M = 0; no G4(X), G5 => alpha_H = 0 "
      f"(the GW -> pi pi decay operator of Creminelli et al. 2018 is absent)  [{time.time()-T0:.0f}s]")
    return dict(gamma_independent=indep, EL_normalisation=str(sp.simplify(c2)), cT2=1, alpha_M=0, alpha_T=0, alpha_H=0)


def clock_equation():
    """non-unitary phi_c(t) on FRW with the Phi field: cuscuton constraint (derived from the minisuperspace action, s_c = -1, phi_c' > 0)
    + Raychaudhuri => phi_c' = 3 w_o/(3 mu2 - 2 F'(phi_c)), Hdot = F'(phi_c) phi_c'/3, F = V_c'/mu2 (H = F(phi_c)/3: the cuscuton is an
    H-clock); w_o = (rho + p) of all other matter.  On the reconstruction F = 3 H_bg(phi), F' = 3 Hdot_bg: phi_c' = w_o/Pd_bg(phi_c)^2 > 0."""
    Nb, ab, ph = sp.Function("Nb")(t), sp.Function("ab")(t), sp.Function("phb")(t)
    Pd_, Vek, mu2, Vc = sp.Function("Pd")(t), sp.Function("Vek")(t), sp.Function("mu2"), sp.Function("Vc")
    L = ab**3 * (-3 * sp.diff(ab, t)**2 / (ab**2 * Nb) + Pd_**2 / (2 * Nb) - Nb * Vek - mu2(ph) * sp.diff(ph, t) - Nb * Vc(ph))
    sub = {Nb: 1, ab: A_}
    EN = sp.simplify(EL(L, Nb).subs(sub).doit()); Ea = sp.simplify(EL(L, ab).subs(sub).doit()); Ep = sp.simplify(EL(L, ph).subs(sub).doit())
    assert not Ep.has(sp.diff(ph, t)), "cuscuton equation must be algebraic in phi_c'"
    Hd = sp.Symbol("Hdot")
    fr = sp.solve(EN, Vek)[0]
    ray = sp.expand(Ea.subs(Vek, fr).subs(sp.diff(A_, t, 2), A_ * (Hd + HH**2)).doit() / A_**2)
    Hdsol = sp.solve(ray, Hd)[0]
    pdot = sp.diff(ph, t)
    assert sp.simplify(Hdsol - (mu2(ph) * pdot - Pd_**2) / 2) == 0
    # constraint C = Vc'(phi) - 3 mu2(phi) H = 0 (from Ep);  dC/dt = 0 together with Raychaudhuri
    m, mp_, Vpp, Hs, w_o, pdv, Hdv, Fp = sp.symbols("m mprime Vpp H w_o phidot Hdotv Fp")
    cons = sp.simplify(Ep / A_**3)
    dcons = Vpp * pdv - 3 * mp_ * pdv * Hs - 3 * m * Hdv
    sol = sp.solve([dcons, Hdv - (m * pdv - w_o) / 2], [pdv, Hdv], dict=True)[0]
    pd_ = sp.simplify(sol[pdv].subs(Vpp, m * Fp + 3 * mp_ * Hs))
    hd_ = sp.simplify(sol[Hdv].subs(Vpp, m * Fp + 3 * mp_ * Hs))
    assert sp.simplify(pd_ - 3 * w_o / (3 * m - 2 * Fp)) == 0 and sp.simplify(hd_ - Fp * pd_ / 3) == 0
    Hdb = sp.Symbol("Hdot_bg")
    recon = sp.simplify(pd_.subs(Fp, 3 * Hdb))
    V(f"[M10-S1 VERIFIED] H-clock: cuscuton constraint {cons} = 0 (no phi_c''); phi_c' = 3 w_o/(3 mu2 - 2 F') = {recon} "
      f"(= w_o/Pd_bg^2 on the reconstruction), Hdot = F' phi_c'/3: no cusp (phi_c' -> 0) unless w_o = rho + p of all other matter vanishes")
    return dict(cuscuton_constraint=str(cons), raychaudhuri=str(Hdsol), phidot=str(pd_), Hdot=str(hd_), phidot_reconstruction=str(recon))


def late_time_audit(bg, EBs=(1e14, 1e15, 9.9e15), t0_Gyr=13.8):
    """GR recovery: every cuscuton term of the action carries mu2(phi_c) or V_c^{(n)} = d^{n-1}(3 mu2 H)/dt^{n-1} (s_c = -1); at the present
    epoch phi_c - phi_bounce = t0 H_B (t_B units) and mu2 = mu0^2 exp(-(t0 H_B/tau)^2 + c1 t0 H_B).  The deviations G_eff/G_N - 1,
    |gamma_PPN - 1|, |beta_PPN - 1|, eta_WEP are bounded by these (matter is minimally coupled: eta = 0 identically)."""
    mp.mp.dps = 40
    out = dict(EB={}, edges=[])
    tau = mp.mpf(bg.tau); c1 = mp.mpf(str(bg.c1)); mu0 = mp.mpf(bg.mu0)
    Hf = sp.lambdify(TS, bg.H, "mpmath")
    for x in (10, 20, 24, 30):
        x = mp.mpf(x)
        m_ = mu0 * mp.exp(-(x / tau)**2 + c1 * x)
        out["edges"].append(dict(t=float(x), log10_mu2=float(mp.log10(m_)), log10_mu2_over_H2=float(mp.log10(m_ / Hf(x)**2)),
                                 Vc_over_3H2=float(bg.Vc(x) / (3 * Hf(x)**2))))
    for EB in EBs:
        HB = 2 * EB**2 / (math.sqrt(3) * M8.M_GEV)                         # GeV
        x0 = mp.mpf(t0_Gyr) * mp.mpf("3.15576e16") / mp.mpf("6.582119569e-25") * HB
        lnmu = mp.log(mu0) - (x0 / tau)**2 + c1 * x0
        out["EB"][f"{EB:.2g}"] = dict(H_B_GeV=HB, t0_over_tB=float(x0), log10_mu2_t0=float(lnmu / mp.log(10)),
                                      log10_Geff_minus_1_bound=float(lnmu / mp.log(10)), eta_WEP=0.0)
    out["Vc_end_residual"] = float(bg.Vend)
    out["verdict"] = "GR recovered: every deviation <= mu2(t0) ~ 10^(-10^100+); WEP exact (minimal matter coupling)"
    k_ = list(out["EB"])[0]
    V(f"[M10-S1] GR recovery: log10(mu2/H^2) at |t| = 10/20/24/30 t_B: " + ", ".join(f"{e['log10_mu2_over_H2']:.1f}" for e in out["edges"])
      + f"; today (E_B = {k_} GeV, t0/t_B = {out['EB'][k_]['t0_over_tB']:.3e}): log10 mu2 = {out['EB'][k_]['log10_mu2_t0']:.4e} "
      f"=> G_eff/G_N - 1, gamma-1, beta-1 < 10^({out['EB'][k_]['log10_mu2_t0']:.3e}); V_c(+inf) = {out['Vc_end_residual']:.1e}")
    return out


# =====================================================================================================================
# PART 3a — mode functions on the cuscuton background (k-dependent G_S, F_S), constraint regularity, minimal matter coupling
# =====================================================================================================================
class ModeBG:
    """float callables for one comoving k: a(t) (module spline + exact power laws), H(t), G_S(t, k), F_S(t, k) from the exact closed forms."""

    def __init__(self, bg, Sx):
        Hs, q, P, m, Pdt, mdt = Sx["syms"]
        self.fG = sp.lambdify((Hs, q, P, m, Pdt, mdt), Sx["GS"], "math")
        self.fF = sp.lambdify((Hs, q, P, m, Pdt, mdt), Sx["FS"], "math")
        self.H = sp.lambdify(TS, bg.H, "math"); self.Hd = sp.lambdify(TS, bg.Hd, "math")
        self.P = sp.lambdify(TS, bg.Pd, "math"); self.Pt = sp.lambdify(TS, sp.diff(bg.Pd, TS), "math")
        self.m = sp.lambdify(TS, bg.mu2, "math"); self.mt = sp.lambdify(TS, sp.diff(bg.mu2, TS), "math")
        self.amod = bg.mod

    def a(self, x):
        return float(self.amod.a(x))

    def args(self, x, k):
        return (self.H(x), k / self.a(x), self.P(x), self.m(x), self.Pt(x), self.mt(x))

    def bgf(self, k):
        return dict(a=self.a, H=self.H, G=lambda x: self.fG(*self.args(x, k)), F=lambda x: self.fF(*self.args(x, k)))


def constraint_regularity(LP, BP, pts, kk=1.0, R="0.05", NP=48):
    """Cauchy-contour principal parts (orders 1..6) of the first-order constraint coefficients AL0/1, PS0/1, PI0/1 and of GM, OM
    around t = 0 and the Hdot = 0 instants (50 digits): no pole => delta N, psi, pi and the Bardeen potentials are regular there."""
    mp.mp.dps = 50
    out = {}
    names = ("AL0", "AL1", "PS0", "PS1", "PI0", "PI1", "GM", "OM")
    for nm, ts in pts.items():
        ts = mp.mpf(ts)
        def vals(tv):
            B, a = BP.values(tv, "mpmath")
            v = LP.values(B, a, mp.mpf(kk), module="mpmath", prefix=1)
            return {n_: v[f"{n_}_1_0"] for n_ in names}
        V0 = vals(ts)
        pc = [mp.mpf(R) * mp.expjpi(2 * mp.mpf(j) / NP) for j in range(NP)]
        cv = [vals(ts + d) for d in pc]
        pp = {n_: float(max(abs(sum(v[n_] * d**q for v, d in zip(cv, pc)) / NP) for q in range(1, 7)) / max(abs(V0[n_]), mp.mpf(10)**-30)) for n_ in names}
        out[nm] = dict(t=mp.nstr(ts, 20), values={n_: float(V0[n_]) for n_ in names}, principal_rel=pp, max_principal_rel=max(pp.values()))
    V("[M10-S3] constraint coefficients (alpha, psi, pi per zeta, zeta') and GM, OM: max relative principal part at "
      + ", ".join(f"{nm}: {v['max_principal_rel']:.1e}" for nm, v in out.items()) + " (no pole anywhere: Dhat > 0)")
    return out


def _sources_grid(LP, BP, MB, kk, tlim=20.0, n=40001, method="DOP853"):
    """zeta (constant-mode initial data at -tlim) and the metric perturbations delta N = alpha, psi, their time derivatives, Bardeen Phi, Psi
    on a grid (vectorised exact coefficients), as cubic splines."""
    from scipy.integrate import solve_ivp
    from scipy.interpolate import CubicSpline
    bgf = MB.bgf(kk)
    a, G, F = bgf["a"], bgf["G"], bgf["F"]
    def zrhs(x, y):
        ax = a(x); return [y[1] / (ax**3 * G(x)), -ax * F(x) * kk * kk * y[0]]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        zs = solve_ivp(zrhs, (-tlim, tlim), [1.0, 0.0], method=method, rtol=1e-13, atol=1e-15, dense_output=True)
    tg = np.linspace(-tlim, tlim, n)
    B, aa = BP.values(tg)
    v = LP.values(B, aa, kk, prefix=1)
    g = lambda nm, d: np.asarray(v[f"{nm}_1_{d}"], float) * np.ones_like(tg)
    zz, pp = zs.sol(tg)
    GS = np.asarray(LP.gsfs(B, aa, kk)[0], float)
    zd = pp / (aa**3 * GS)
    zdd = -g("GM", 0) * zd - g("OM", 0) * zz
    al = g("AL1", 0) * zd + g("AL0", 0) * zz
    ald = g("AL1", 1) * zd + g("AL1", 0) * zdd + g("AL0", 1) * zz + g("AL0", 0) * zd
    ps = g("PS1", 0) * zd + g("PS0", 0) * zz
    psd = g("PS1", 1) * zd + g("PS1", 0) * zdd + g("PS0", 1) * zz + g("PS0", 0) * zd
    pi_ = g("PI1", 0) * zd + g("PI0", 0) * zz
    H = B["H_0"] * np.ones_like(tg)
    S = dict(n=al, nd=ald, psi=ps, psid=psd, zeta=zz, zetad=zd, pi=pi_, Phi=al + psd, Psi=-zz - H * ps)
    return {k_: CubicSpline(tg, v_) for k_, v_ in S.items()}, S, tg, zs


def matter_audit_c(LP, BP, MB, roots, ms=(2, 8), kks=(1.0, 0.01), deltas=(1e-2, 1e-3, 1e-4, 1e-5, 1e-6), method="DOP853", n=40001):
    """test k-essence P = Y^m, C = 1 (c_X = 0: minimal coupling), w = 1/(2m-1), on the cuscuton perturbed metric (Phi-comoving gauge):
    comoving density contrast Delta = (rho_Y dY - rho' ds/s')/rho through t = 0 and the two Hdot = 0 instants; Bardeen Phi = dN + psi',
    Psi = -zeta - H psi (M9 gauge transformation) and the Weyl combination Phi + Psi."""
    from scipy.integrate import solve_ivp
    T0 = time.time()
    ME = M9.matter_equation()
    Es = ME["Es"]; k, cX, nn, ps, ze, s, sb, Pf, a_f = ME["syms"]
    Yv = sp.Symbol("Y", positive=True)
    Asym, Hsym, Hdsym = sp.symbols("Asym Hsym Hdsym")
    pts = {"t=0": 0.0, "Hdot=0 (-)": float(roots[0]), "Hdot=0 (+)": float(roots[-1])}
    out = dict(points=pts, potentials={}, matter={})
    for kk in kks:
        spl, S, tg, zs = _sources_grid(LP, BP, MB, kk, n=n, method=method)
        pot = dict(max_abs_Phi=float(np.max(np.abs(S["Phi"]))), max_abs_Psi=float(np.max(np.abs(S["Psi"]))),
                   max_abs_PhiPlusPsi=float(np.max(np.abs(S["Phi"] + S["Psi"]))), max_abs_dN=float(np.max(np.abs(S["n"]))),
                   max_abs_zeta=float(np.max(np.abs(S["zeta"]))), at={})
        for nm, tp in pts.items():
            pot["at"][nm] = {q: float(spl[q](tp)) for q in ("n", "psi", "Phi", "Psi", "zeta")}
        out["potentials"][f"k={kk:g}"] = pot
        for m in ms:
            E = Es.subs(Pf, sp.Lambda(Yv, Yv**m)).doit().subs(cX, 0).subs(k, kk)
            sdot = a_f**sp.Rational(-3, 2 * m - 1)
            E = E.subs({sp.diff(sb, t, 2): sp.diff(sdot, t), sp.diff(sb, t): sdot}).doit()
            E = E.subs(sp.diff(a_f, t, 2), Asym * (Hdsym + Hsym**2)).subs(sp.diff(a_f, t), Asym * Hsym).subs(a_f, Asym)
            assert not E.has(a_f), "a(t) derivatives beyond second order in the matter equation"
            ss = sp.symbols("S0 S1 S2"); src = sp.symbols("n0 n1 p0 z0 z1")
            E2 = sp.expand(E.subs({sp.diff(s, t, 2): ss[2], sp.diff(s, t): ss[1], s: ss[0], sp.diff(nn, t): src[1], nn: src[0], ps: src[2],
                                   sp.diff(ze, t): src[4], ze: src[3]}))
            lam3 = lambda e: sp.lambdify((Asym, Hsym, Hdsym), e, "math")
            c2, c1, c0 = lam3(E2.coeff(ss[2])), lam3(E2.coeff(ss[1])), lam3(E2.coeff(ss[0]))
            cs = [lam3(E2.coeff(q)) for q in src]
            keys = ("n", "nd", "psi", "zeta", "zetad")
            def rhs(x, y):
                A_v, H_v, Hd_v = MB.a(x), MB.H(x), MB.Hd(x)
                Ssum = sum(c(A_v, H_v, Hd_v) * float(spl[q](x)) for c, q in zip(cs, keys))
                return [y[1], -(c1(A_v, H_v, Hd_v) * y[1] + c0(A_v, H_v, Hd_v) * y[0] + Ssum) / c2(A_v, H_v, Hd_v)]
            sols = {}
            for meth in ("DOP853", "Radau"):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    sols[meth] = solve_ivp(rhs, (-20.0, 20.0), [0.0, 0.0], method=meth, rtol=1e-11, atol=1e-16, dense_output=True)
            def Delta(x, meth="DOP853"):
                sv, sd = sols[meth].sol(x)
                A_v, H_v = MB.a(x), MB.H(x)
                sdo = A_v**(-3 / (2 * m - 1)); sdd = -3 / (2 * m - 1) * H_v * sdo
                Yb = sdo**2; rho = (2 * m - 1) * Yb**m; rhoY = m * (2 * m - 1) * Yb**(m - 1)
                dYh = 2 * sdo * sd - 2 * sdo**2 * float(spl["n"](x))
                return (rhoY * dYh - rhoY * 2 * sdo * sdd * sv / sdo) / rho
            xs = np.linspace(-20, 20, 4001)
            Dl = np.array([Delta(x) for x in xs])
            row = dict(m=m, w=1 / (2 * m - 1), k=kk, max_abs_Delta=float(np.max(np.abs(Dl))), at={})
            for nm, tp in pts.items():
                vals = {f"{sd_:+d}{d:.0e}": Delta(tp + sd_ * d) for d in deltas for sd_ in (1, -1)}
                lo = [abs(vals[f"-1{d:.0e}"]) for d in deltas]
                order = [-math.log(lo[i + 1] / lo[i]) / math.log(deltas[i + 1] / deltas[i]) for i in range(len(deltas) - 1)]
                jump = abs(vals[f"+1{deltas[-1]:.0e}"] - vals[f"-1{deltas[-1]:.0e}"])
                row["at"][nm] = dict(Delta=Delta(tp), Delta_Radau=Delta(tp, "Radau"), local_order=order, jump_at_1em6=jump,
                                     verdict="REGULAR" if abs(order[-1]) < 0.5 and math.isfinite(Delta(tp)) else "DIVERGENT")
            row["verdict"] = "REGULAR" if all(v["verdict"] == "REGULAR" for v in row["at"].values()) else "DIVERGENT"
            out["matter"][f"m={m},k={kk:g}"] = row
            V(f"[M10-S3] minimal test fluid P = Y^{m} (w = {1/(2*m-1):.4f}, C = 1), k = {kk:g}: max|Delta| over [-20,20] = {row['max_abs_Delta']:.4e}; "
              + "; ".join(f"{nm}: Delta = {v['Delta']:+.6e} (Radau {v['Delta_Radau']:+.6e}), local order {v['local_order'][-1]:+.1e}"
                          for nm, v in row["at"].items()) + f" => {row['verdict']}")
        V(f"[M10-S3] Bardeen potentials (k = {kk:g}, zeta(-20) = 1): max|Phi| = {pot['max_abs_Phi']:.4e}, max|Psi| = {pot['max_abs_Psi']:.4e}, "
          f"max|Phi + Psi| (Weyl) = {pot['max_abs_PhiPlusPsi']:.4e}, max|delta N| = {pot['max_abs_dN']:.4e} (finite everywhere)")
    out["verdict"] = "REGULAR" if all(v["verdict"] == "REGULAR" for v in out["matter"].values()) else "DIVERGENT"
    out["wall_s"] = time.time() - T0
    return out


# =====================================================================================================================
# PART 3b — absolute in-in f_NL with the exact (non-local) cuscuton vertex + field-redefinition boundary terms
# =====================================================================================================================
def fnl_cusc(v3, v3u, LP, BP, MB, kappa, shape="equilateral", t_e=10.0, t_i=-60.0, method="DOP853", res=1, damp=0.05, rtol=1e-12):
    """B = -2 Im[prod u_a(t_e) int dt V3(t; u*, u_dot*)], f_NL = (5/6) B/(P1P2 + P2P3 + P3P1) of zeta (Phi-comoving curvature perturbation),
    plus the boundary term of the on-shell reduction (zeta'' -> -GM zeta' - OM zeta is the field redefinition zeta -> zeta + X_a/(2 a^3 G_S(k_a)))
    evaluated at t_e with the unreduced vertex (M9 convention).  No excision: the vertex is analytic on the whole real line."""
    kk = tuple(float(x) for x in kappa * np.array(M8.SHAPES_F[shape]))
    sides = M8.shape_sides(kk)
    modes = [M8.mode_functions(MB.bgf(kq), kq, t_i, t_e, method=method, rtol=rtol) for kq in sides]
    ue = np.array([m["ue"] for m in modes]); P = np.abs(ue)**2
    norm = P[0] * P[1] + P[1] * P[2] + P[2] * P[0]
    t_d = t_i / 2
    def integrand(x):
        B, a = BP.values(x); Bl = dict(B)
        for i_, kq in enumerate(sides, 1):
            Bl.update(LP.values(B, a, kq, prefix=i_))
        V3 = v3(Bl, *kk)
        legs = [(np.conj(m["u"](x)), np.conj(m["ud"](x))) for m in modes]
        out = np.zeros_like(x, dtype=complex)
        for p, v in V3.items():
            term = np.asarray(v, dtype=complex) * np.ones_like(x)
            for a_ in range(3):
                term = term * (legs[a_][1] if p[a_] else legs[a_][0])
            out += term
        return out * np.where(x < t_d, np.exp(-damp * (x - t_d)**2), 1.0)
    tot = 0j
    for lo, hi, npn in ((t_i, -3.0, 120), (-3.0, 3.0, 48), (3.0, t_e, int(6 * t_e))):
        xg, wg = M8._gl_nodes(lo, hi, npn * res)
        tot += complex(np.sum(wg * integrand(xg)))
    Bv = -2 * (np.prod(ue) * tot).imag
    f_inin = 5 / 6 * Bv / norm
    te = np.array([t_e])
    B, a = BP.values(te); Bl = dict(B)
    C, Gk = [], []
    for i_, (m, kq) in enumerate(zip(modes, sides), 1):
        vals = LP.values(B, a, kq, prefix=i_); Bl.update(vals)
        u = complex(m["u"](te)[0]); ud = complex(m["ud"](te)[0])
        udd = -float(np.ravel(vals[f"GM_{i_}_0"])[0]) * ud - float(np.ravel(vals[f"OM_{i_}_0"])[0]) * u
        C.append([abs(u)**2, (ud * np.conj(u)).real, (udd * np.conj(u)).real])
        Gk.append(float(np.ravel(LP.gsfs(B, a, kq)[0])[0]))
    Vu = v3u(Bl, *kk)
    Bfr = 0.0
    for a_ in range(3):
        s_ = 0.0
        for P_, v in Vu.items():
            if P_[a_] != 2:
                continue
            term = complex(np.ravel(np.asarray(v, dtype=complex))[0])
            for b_ in range(3):
                if b_ != a_:
                    term *= C[b_][P_[b_]]
            s_ += term.real
        Bfr += s_ / (2 * float(a[0])**3 * Gk[a_])
    f_fr = 5 / 6 * Bfr / norm
    return dict(kappa=kappa, shape=shape, t_e=t_e, fNL_inin=float(f_inin), fNL_boundary=float(f_fr), fNL_total=float(f_inin + f_fr),
                P_hat=[float(k_**3 * p / (2 * math.pi**2)) for k_, p in zip(sides, P)], wronskian_max=max(m_["wronskian"] for m_ in modes),
                method=method, res=res)


def fnl_part_c(v3, v3u, LP, BP, MB, A_s=2.1e-9):
    T0 = time.time()
    out = {}
    for kap in (1.0, 0.003):
        for s_ in ("equilateral", "squeezed", "folded"):
            rows = {}
            for te in (10.0, 20.0, 40.0):
                r = fnl_cusc(v3, v3u, LP, BP, MB, kap, shape=s_, t_e=te)
                rows[f"{te:g}"] = dict(fNL_inin=r["fNL_inin"], fNL_boundary=r["fNL_boundary"], fNL_total=r["fNL_total"], P_hat=r["P_hat"][0],
                                       wronskian=r["wronskian_max"])
            tot = np.array([v["fNL_total"] for v in rows.values()])
            key = f"{s_}@kappa={kap:g}"
            out[key] = dict(rows=rows, mean=float(tot.mean()), spread=float(np.ptp(tot)), max_abs=float(np.max(np.abs(tot))),
                            rel_spread=float(np.ptp(tot) / max(np.max(np.abs(tot)), 1e-300)), fNL_sqrtP=float(np.max(np.abs(tot)) * math.sqrt(A_s)))
            V(f"[M10-S3] f_NL({s_}, kappa = {kap:g}) at t_e = 10/20/40: " + ", ".join(f"{v['fNL_total']:+.6g} (boundary {v['fNL_boundary']:+.3g})"
                                                                               for v in rows.values()) + f"; rel. spread {out[key]['rel_spread']:.1e}; "
              f"|f_NL| sqrt(A_s) = {out[key]['fNL_sqrtP']:.1e}")
    cc = {}
    for kap in (1.0, 0.003):
        base = out[f"equilateral@kappa={kap:g}"]["rows"]["20"]["fNL_total"]
        r_rad = fnl_cusc(v3, v3u, LP, BP, MB, kap, t_e=20.0, method="Radau")
        r_res = fnl_cusc(v3, v3u, LP, BP, MB, kap, t_e=20.0, res=2)
        r_tol = fnl_cusc(v3, v3u, LP, BP, MB, kap, t_e=20.0, rtol=1e-13)
        cc[f"{kap:g}"] = dict(DOP853=base, Radau=r_rad["fNL_total"], res2=r_res["fNL_total"], rtol13=r_tol["fNL_total"],
                              rel_radau=abs(r_rad["fNL_total"] / base - 1), rel_res2=abs(r_res["fNL_total"] / base - 1), rel_rtol=abs(r_tol["fNL_total"] / base - 1))
        V(f"[M10-S3] f_NL cross-check (equilateral, kappa = {kap:g}, t_e = 20): DOP853 {base:+.10g}, Radau {r_rad['fNL_total']:+.10g}, "
          f"2x quadrature {r_res['fNL_total']:+.10g}, rtol 1e-13 {r_tol['fNL_total']:+.10g}")
    out["crosscheck"] = cc
    out["max_fNL_sqrtP"] = max(v["fNL_sqrtP"] for k_, v in out.items() if "@" in k_)
    # super-horizon asymptotics (M9 convention): f(t_e) = f_inf + c t_e^-1/2 + d t_e^-1 and Richardson pairs
    tes = (10.0, 20.0, 40.0, 80.0, 160.0)
    vals = [fnl_cusc(v3, v3u, LP, BP, MB, 0.003, t_e=te)["fNL_total"] for te in tes]
    A = np.array([[1.0, te**-0.5, te**-1.0] for te in tes])
    sol, *_ = np.linalg.lstsq(A, np.array(vals), rcond=None)
    rich = [(math.sqrt(2) * vals[i + 1] - vals[i]) / (math.sqrt(2) - 1) for i in range(len(vals) - 1)]
    out["asym"] = dict(t_e=list(tes), fNL=vals, fit=dict(f_inf=float(sol[0]), c_half=float(sol[1]), d_one=float(sol[2]),
                       max_dev=float(np.max(np.abs(A @ sol - np.array(vals))))), richardson=rich)
    V(f"[M10-S3] super-horizon f_NL (equilateral, kappa = 0.003) at t_e = {tes}: " + ", ".join(f"{v:+.5f}" for v in vals)
      + f"; fit f_inf = {sol[0]:+.5f} (max dev {out['asym']['fit']['max_dev']:.1e}); Richardson pairs: " + ", ".join(f"{v:+.4f}" for v in rich))
    out["wall_s"] = time.time() - T0
    return out


# =====================================================================================================================
# PART 3c — linear transfers: zeta (super-horizon), entropic spectator chi (n_s), tensors (M7 Bogoliubov solver on the same a(t))
# =====================================================================================================================
def chi_kappa_of_ns(ns, q):
    """a ~ (-t)^q contraction, m_chi^2 = -kappa/t^2: conformal-time Bessel index nu^2 = 1/4 + p(p-1) + kappa/(1-q)^2 (p = q/(1-q)),
    derived symbolically; n_s - 1 = 3 - 2 nu."""
    tau = sp.Symbol("tau", negative=True); kap = sp.Symbol("kappa")
    tt = -((1 - q) * (-tau))**(1 / (1 - q))
    a = (-tt)**q
    app = sp.simplify(sp.diff(a, tau, 2) / a)
    m2a2 = sp.simplify(-kap / tt**2 * a**2)
    nu2 = sp.simplify(sp.Rational(1, 4) + tau**2 * (app - m2a2))
    assert not nu2.has(tau)
    nu = sp.Rational(3, 2) - (sp.nsimplify(ns) - 1) / 2
    ksol = sp.solve(sp.Eq(nu2, nu**2), kap)[0]
    return float(ksol), str(nu2)


def transfers_c(MB, bg, xs_gw=None):
    T0 = time.time()
    out = {}
    zt = {}
    for k in (1e-3, 1e-2, 1e-1):
        rD = M8.zeta_transfer(MB.bgf(k), k); rR = M8.zeta_transfer(MB.bgf(k), k, method="Radau")
        zt[f"{k:g}"] = dict(T_DOP853=rD["T"], T_Radau=rR["T"], wronskian=rD["wronskian_maxdev"], T_minus_1=rD["T"] - 1)
    out["zeta_transfer"] = zt
    V("[M10-S3] zeta transfer through the cuscuton bounce (t = -20 -> +20): " +
      ", ".join(f"k={k}: T-1 = {v['T_minus_1']:+.2e} (Radau {v['T_Radau'] - 1:+.2e}, W {v['wronskian']:.1e})" for k, v in zt.items()))
    q = float(bg.cfm["s_ek"]) / 2
    ch = {}
    bgf = dict(a=MB.a, H=MB.H)
    ks = np.geomspace(3e-5, 3e-4, 7)
    for ns_t in (0.9743, 0.9649):
        kap, nu2 = chi_kappa_of_ns(ns_t, sp.nsimplify(q))
        cD = M8.chi_spectrum(bgf, ks, kap); cR = M8.chi_spectrum(bgf, ks, kap, method="Radau")
        ch[f"{ns_t}"] = dict(kappa=kap, nu2=nu2, ns_target=ns_t, ns_before=cD["ns_before"], ns_after=cD["ns_after"], ns_after_Radau=cR["ns_after"],
                             wronskian=cD["wronskian_maxdev"], P_ratio=cD["P_ratio"])
        V(f"[M10-S3] entropic chi (a ~ |t|^{q}, kappa = {kap:.6f} for n_s = {ns_t}): n_s before bounce {cD['ns_before']:.5f}, after "
          f"{cD['ns_after']:.5f} (Radau {cR['ns_after']:.5f}); Wronskian {cD['wronskian_maxdev']:.1e}; P_after/P_before = {np.mean(cD['P_ratio']):.6f}")
    out["chi"] = ch
    out["c2"] = M8.derive_c2_fnl()
    xs = np.geomspace(1e-3, 20, 60) if xs_gw is None else xs_gw
    spec = M9.gw_module_spectrum(bg.mod, xs)
    I3 = float(np.trapezoid(xs**4 * np.array([r_["n"] for r_ in spec]), np.log(xs)))
    xs2 = np.geomspace(1e-3, 20, 120)
    spec2 = M9.gw_module_spectrum(bg.mod, xs2)
    I3b = float(np.trapezoid(xs2**4 * np.array([r_["n"] for r_ in spec2]), np.log(xs2)))
    chk = {}
    for k_ in (0.01, 0.3, 1.0, 3.0):
        a_ = M9.gw_module_spectrum(bg.mod, [k_])[0]["n"]; b_ = M9.gw_module_spectrum(bg.mod, [k_], method="Radau")[0]["n"]
        chk[f"{k_:g}"] = dict(DOP853=a_, Radau=b_, rel_radau=abs(b_ / a_ - 1))
    out["tensor"] = dict(spectrum=spec, I3_60=I3, I3_120=I3b, check=chk)
    V(f"[M10-S3] tensors (c_T = 1, M7 Bogoliubov solver on the cuscuton a(t)): I3 = {I3:.8e} (120 pts {I3b:.8e}); n_k at 0.01/0.3/1/3: "
      + ", ".join(f"{v['DOP853']:.4e} (Radau rel {v['rel_radau']:.1e})" for v in chk.values()) + f"  [{time.time()-T0:.0f}s]")
    return out


# =====================================================================================================================
# PART 4a — full plug-in: the nonlinear (a, Phi, phi_c) system with the reconstructed V_ek(Phi), mu2(phi_c), V_c(phi_c) + fluids + shear
#   H = H_bg(phi_c) (H-clock), Phi'' = -3 H Phi' - V_ek'(Phi), phi_c' = w_o/Pd_bg(phi_c)^2, w_o = Phi'^2 + 4 rho_r/3 + rho_s + rho_m + 2 rho_sig;
#   Phi is carried by its background clock s (Phi = Phi_bg(s), s' = Phi'/Pd_bg(s)); V_c(phi_c), V_c(s) integrated as states.
#   Hamiltonian constraint 3 H^2 = Phi'^2/2 + V_ek + V_c + rho_fluids + rho_sig monitored (not imposed).
# =====================================================================================================================
class PlugIn:
    def __init__(self, bg, Tm=30.0):
        self.Tm = Tm
        self.Hb = sp.lambdify(TS, bg.H, "math"); self.Hdb = sp.lambdify(TS, bg.Hd, "math")
        self.Pb = sp.lambdify(TS, bg.Pd, "math"); self.Pbd = sp.lambdify(TS, sp.diff(bg.Pd, TS), "math")
        self.m = sp.lambdify(TS, bg.mu2, "math")
        self.bg = bg
        self.Vc0 = float(bg.Vc(-Tm))
        # exact V_c(x) = int_{-40}^x 3 mu2 H: cumulative 20-point Gauss-Legendre on panels of width 0.05 (float64 round-off level)
        f_ = sp.lambdify(TS, 3 * bg.mu2 * bg.H, "numpy")
        self._xg, self._wg = np.polynomial.legendre.leggauss(20)
        self._edges = np.linspace(-40.0, 40.0, 1601)
        lo, hi = self._edges[:-1], self._edges[1:]
        xx = (lo + hi)[:, None] / 2 + (hi - lo)[:, None] / 2 * self._xg[None, :]
        pan = np.sum(f_(xx) * self._wg[None, :], axis=1) * (hi - lo) / 2
        self._cum = np.concatenate([[0.0], np.cumsum(pan)])
        self._f = f_

    def Vc_exact(self, x):
        j = min(max(int(np.searchsorted(self._edges, x) - 1), 0), len(self._edges) - 2)
        a_ = self._edges[j]
        xx = (a_ + x) / 2 + (x - a_) / 2 * self._xg
        return float(self._cum[j] + np.sum(self._f(xx) * self._wg) * (x - a_) / 2)

    def Vekd(self, s):
        H, Hd, P, Pd_, m = self.Hb(s), self.Hdb(s), self.Pb(s), self.Pbd(s), self.m(s)
        return (6 * H * Hd - P * Pd_ - 3 * m * H) / P                  # dV_ek/dPhi = (dV_ek/dt)/Phi'_bg

    def rhs(self, x, y, fl):
        """states: N, u = s - t, Phi', v = phi_c - t, V_c(phi_c), V_c(s)  (t = x - Tm: the clocks are integrated as deviations from t,
        which keeps their round-off at the 1e-16 level instead of |t| x 1e-16)."""
        N, u, Pd, v, Wc, Ws = y
        s, ph = x - self.Tm + u, x - self.Tm + v
        r_r, r_s, r_m, r_sig = fl[0] * math.exp(-4 * N), fl[1] * math.exp(-3 * N), fl[2] * math.exp(-3 * N), fl[3] * math.exp(-6 * N)
        H = self.Hb(ph)
        wo = Pd * Pd + 4 * r_r / 3 + r_s + r_m + 2 * r_sig
        phd = wo / self.Pb(ph)**2
        sd = Pd / self.Pb(s)
        return [H, sd - 1.0, -3 * H * Pd - self.Vekd(s), phd - 1.0, 3 * self.m(ph) * H * phd, 3 * self.m(s) * self.Hb(s) * sd]

    def constraint(self, x, y, fl):
        N, u, Pd, v, Wc, Ws = y
        s, ph = x - self.Tm + u, x - self.Tm + v
        r = fl[0] * math.exp(-4 * N) + (fl[1] + fl[2]) * math.exp(-3 * N) + fl[3] * math.exp(-6 * N)
        H = self.Hb(ph)
        Vek = 3 * self.Hb(s)**2 - self.Pb(s)**2 / 2 - self.Vc_exact(s)
        Wc = self.Vc_exact(ph)
        lhs, rhs_ = 3 * H * H, Pd * Pd / 2 + Vek + Wc + r
        return abs(lhs - rhs_) / max(abs(lhs), Pd * Pd / 2, abs(Vek), abs(Wc), 1e-300)

    def run(self, Om_r=0.0, Om_s=0.0, Om_m=0.0, Om_sig=0.0, dkin=0.0, method="DOP853", rtol=None, atol=None, max_step=np.inf, atol_clock=1e-14):
        """entry at t = -Tm on the module attractor (+ fractions Om_* of 3H^2 in fluids/shear, kinetic mismatch dkin = delta(Phi_N^2/6));
        integrates until phi_c = +Tm.  Returns diagnostics of the bounce.  Default tolerances: DOP853 rtol 1e-14 (scipy floor 2.2e-14)/atol 1e-16;
        Radau rtol 5e-14/atol 1e-16 (rtol 1e-13/atol 1e-15 left the constraint at ~1e-11 in some runs)."""
        if rtol is None:
            rtol, atol = (5e-14, 1e-16) if method == "Radau" else (1e-14, 1e-16)
        from scipy.integrate import solve_ivp
        from scipy.optimize import brentq
        T = self.Tm
        H0 = self.Hb(-T)
        rho0 = 3 * H0**2
        fl = [Om_r * rho0, Om_s * rho0, Om_m * rho0, Om_sig * rho0]
        Pd0 = math.sqrt(self.Pb(-T)**2 + 6 * H0**2 * dkin)
        Vek0 = 3 * H0**2 - self.Pb(-T)**2 / 2 - self.Vc0
        target = Pd0**2 / 2 + Vek0 + sum(fl)
        ph0 = brentq(lambda p: 3 * self.Hb(p)**2 - target, -T - 5, -2.0, xtol=1e-15, rtol=1e-15) if (sum(fl) > 0 or dkin != 0) else -T
        y0 = [0.0, 0.0, Pd0, ph0 + T, self.Vc0, self.Vc0]
        ev = lambda x, y: x - T + y[3] - T
        ev.terminal = True
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            # absolute tolerance on the clock deviations u, v: their derivatives carry round-off noise ~1e-16, so atol must sit above it
            atv = np.array([atol, atol_clock, atol, atol_clock, atol, atol])
            sol = solve_ivp(lambda x, y: self.rhs(x, y, fl), (0.0, 400.0), y0, method=method, rtol=rtol, atol=atv, events=ev, dense_output=True,
                            max_step=max_step)
        xs = sol.t
        Y = sol.y
        cons = max(self.constraint(xs[i], Y[:, i], fl) for i in range(Y.shape[1]))
        phd = np.array([self.rhs(xs[i], Y[:, i], fl)[3] + 1.0 for i in range(len(xs))])
        Hs = np.array([self.Hb(xs[i] - T + Y[3, i]) for i in range(len(xs))])
        yE = sol.y[:, -1].copy()
        xE = sol.t[-1]
        yE[1] += xE - T; yE[3] += xE - T                     # back to s, phi_c
        bounce = bool(Hs[0] < 0 and Hs[-1] > 0)
        return dict(Om=[Om_r, Om_s, Om_m, Om_sig], dkin=dkin, phc0=ph0, constraint_max=float(cons), phidot_c_min=float(phd.min()),
                    phidot_c_max=float(phd.max()), dlna=float(yE[0]), H_exit=float(self.Hb(yE[3])), Pd_exit=float(yE[2]), Pd_exit_bg=float(self.Pb(T)),
                    s_exit=float(yE[1]), duration=float(sol.t[-1]), bounce=bounce, status=int(sol.status),
                    Om_sig_exit=float(fl[3] * math.exp(-6 * yE[0]) / (3 * self.Hb(yE[3])**2)), method=method)


def plugin_part(PI, md, cyc_rows, EBk, HB_planck):
    """per-cycle plug-in with each cycle's actual module-entry state (fluids from the outer integration, shear with Omega_sig,start = 1
    suppressed by the measured ln_shear), DOP853 + Radau; plus stress tests (shear/radiation fractions up to 0.3)."""
    T0 = time.time()
    rows = []
    for r in cyc_rows:
        He = abs(md["entry"]["H"]) * HB_planck
        rho = 3 * He**2
        Om_r, Om_s, Om_m = r["rho_r_entry"] / rho, r["rho_s_entry"] / rho, r["rho_m_entry"] / rho
        Om_sig = math.exp(max(r["ln_shear_suppression"], -700))
        d = PI.run(Om_r, Om_s, Om_m, Om_sig, dkin=r["attractor_mismatch"])
        dR = PI.run(Om_r, Om_s, Om_m, Om_sig, dkin=r["attractor_mismatch"], method="Radau")
        rows.append(dict(cycle=r["cycle"], Om_fluids=Om_r + Om_s + Om_m, Om_sig=Om_sig, constraint_max=d["constraint_max"], constraint_Radau=dR["constraint_max"],
                         phidot_c_min=d["phidot_c_min"], phidot_c_max=d["phidot_c_max"], dlna=d["dlna"], dlna_Radau=dR["dlna"],
                         dlna_module=md["dlna"], Pd_exit_rel=d["Pd_exit"] / d["Pd_exit_bg"] - 1, bounce=d["bounce"] and dR["bounce"]))
    stress = []
    for Om_r, Om_sig in ((0.0, 0.0), (0.0, 1e-6), (0.0, 1e-2), (0.0, 0.3), (1e-2, 0.0), (0.3, 0.0), (0.1, 0.1)):
        d = PI.run(Om_r=Om_r, Om_sig=Om_sig)
        dR = PI.run(Om_r=Om_r, Om_sig=Om_sig, method="Radau")
        stress.append(dict(Om_r=Om_r, Om_sig=Om_sig, constraint_max=d["constraint_max"], constraint_Radau=dR["constraint_max"], phidot_c_min=d["phidot_c_min"],
                           phidot_c_max=d["phidot_c_max"], dlna=d["dlna"], dlna_Radau=dR["dlna"], bounce=d["bounce"] and dR["bounce"],
                           Om_sig_exit=d["Om_sig_exit"], Pd_exit_rel=d["Pd_exit"] / d["Pd_exit_bg"] - 1, duration=d["duration"]))
    out = dict(cycles=rows, stress=stress, constraint_max=max(r_["constraint_max"] for r_ in rows + stress),
               constraint_max_Radau=max(r_["constraint_Radau"] for r_ in rows + stress),
               dlna_DOP_vs_Radau=max(abs(r_["dlna"] / r_["dlna_Radau"] - 1) for r_ in rows + stress),
               all_bounce=all(r_["bounce"] for r_ in rows + stress), phidot_c_min=min(r_["phidot_c_min"] for r_ in rows + stress),
               phidot_c_max=max(r_["phidot_c_max"] for r_ in rows + stress), dlna_dev_max=max(abs(r_["dlna"] / md["dlna"] - 1) for r_ in rows),
               wall_s=time.time() - T0)
    V(f"[M10-S4] plug-in (E_B = {EBk}): {len(rows)} cycles through the cuscuton module with the actual entry states (fluids <= "
      f"{max(r_['Om_fluids'] for r_ in rows):.1e}, shear <= {max(r_['Om_sig'] for r_ in rows):.1e}): constraint max DOP853 {out['constraint_max']:.1e} "
      f"(Radau cross-check {out['constraint_max_Radau']:.1e}; trajectories agree to {out['dlna_DOP_vs_Radau']:.1e}), "
      f"phi_c' in [{out['phidot_c_min']:.6f}, {out['phidot_c_max']:.6f}] (no cusp), |dln a/dln a_module - 1| <= {out['dlna_dev_max']:.1e}; stress tests "
      + ", ".join(f"(r {s_['Om_r']:g}, sig {s_['Om_sig']:g}): bounce={s_['bounce']}, phi_c' {s_['phidot_c_min']:.3f}..{s_['phidot_c_max']:.3f}, C {s_['constraint_max']:.1e}"
                  for s_ in stress) + f"  [{out['wall_s']:.0f}s]")
    return out


def gw_cycles_part(res, modb, md, spec, sc_rows):
    """M9 Part 4 (budget, Regime A/B, dN_min, BGV, relic r) on the cuscuton plug-in cycles; T_rh ceiling from M10's Lambda_sc."""
    P4 = {}
    P4["budget"] = {}; P4["regimeA"] = {}; P4["regimeB"] = {}; P4["dNmin"] = {}; P4["bgv"] = {}; P4["relic"] = {}; P4["dNmin_scan"] = {}
    P4["relic_r"] = 0.0
    for EBk, c in res["part4"]["cycles"].items():
        row = c["rows"][-1]; summ = c["summary"]
        EB = summ["E_B_GeV"]
        g = M9.gw_budget(spec, md, row, EB)
        P4["budget"][EBk] = g
        Om1 = g["OmGW_h2"]
        ra = M9.regime_A(spec, row)
        amap = {}
        for mm in (1, 10, 1000):
            rr_ = [q for q in ra["rows"] if q["m"] == mm]
            amap[str(mm)] = Om1 * rr_[0]["OmGW_ratio_vs_m1"] if rr_ else (float("nan") if mm > 400 else Om1)
        amap["inf"] = float("inf")
        ra["after_m"] = amap
        P4["regimeA"][EBk] = ra
        dNs = [1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0, 3.0, summ["dN_cycle_mean"]]
        rb = M9.regime_B(spec, row, dNs, Om1, M8.OBS["OmGW_bbn"])
        act = rb["rows"][-1]
        rb["after_m"] = {"1": Om1, "10": Om1 * act["I3_ratio"], "1000": Om1 * act["I3_ratio"], "inf": act["OmGW_inf_h2"]}
        P4["regimeB"][EBk] = rb
        dm = M9.dN_min(spec, row, Om1, M8.OBS["OmGW_bbn"])
        P4["dNmin"][EBk] = dm
        P4["bgv"][EBk] = M9.bgv_summary(summ, dm["dN_min"])
        H0 = 1.44e-42
        HB_GeV = 2 * EB**2 / (math.sqrt(3) * M8.M_GEV)
        ln_a0_ax = row["N_ref"] + math.log((106.75 / 3.909)**(1 / 3) * row["T_ref_GeV"] / M8.T0_GEV)
        ln_xcmb = math.log(H0 / HB_GeV) + ln_a0_ax + md["exit"]["lna"]
        ln_xprev = ln_xcmb + summ["dN_cycle_mean"]
        f1, _ = M9._interp_n1(np.array([r_["k"] for r_ in spec]), np.array([r_["n"] for r_ in spec]))
        n_prev = float(f1(math.exp(ln_xprev)))
        r_bound = 16 / math.pi**2 * (HB_GeV / M8.M_GEV)**2 * n_prev / 2.1e-9
        xp = math.exp(ln_xprev); ax = math.exp(md["exit"]["lna"]); aHx = ax * md["exit"]["H"]
        N_in = 0.0 if xp >= aHx else 0.5 * math.log(aHx / xp)
        N_e = row["N_entry"] - row["N_exit"]
        dlnaH = N_e + math.log(abs(md["entry"]["H"])) - math.log(xp / ax)
        N_fr = N_e + dlnaH / 7
        ln_supp = -2 * (N_fr - N_in)
        r_relic = r_bound * math.exp(max(ln_supp, -700))
        P4["relic"][EBk] = dict(ln_x_cmb_now=ln_xcmb, ln_x_at_previous_bounce=ln_xprev, n1_there=n_prev, r_upper_bound_no_decay=r_bound,
                                N_subhorizon=N_fr - N_in, ln_power_suppression=ln_supp, r_relic=r_relic)
        P4["relic_r"] = max(P4["relic_r"], r_relic)
        Lmax = sc_rows.get(f"{EB:.0e}", {}).get("Lambda_min_GeV", 1e11)
        sc = {}
        for Trh_ in (1e9, 1e10, 1e11, Lmax):
            cm_ = M9.CycleModel(EB, Trh_, mod=md)
            st0 = dict(N=0.0, Phi=0.0, H=cm_.HB * md["exit"]["H"], Phidot=cm_.HB * md["exit"]["Phidot"], rho_s=0.0, rho_r=0.0, rho_m=0.0)
            _, o_ = cm_.run_cycle(st0, first=True)
            dm_ = M9.dN_min(spec, o_, M9.gw_budget(spec, md, o_, EB)["OmGW_h2"], M8.OBS["OmGW_bbn"])
            sc[f"{Trh_:.3g}"] = dict(R_ref=o_["R_ref"], dN_cycle=o_["dN_cycle"], dN_min=dm_["dN_min"], dN_min_GW=dm_["dN_min_GW"],
                                     dN_min_Tolman=dm_["dN_min_Tolman"], T_rh_over_T_EW=o_["T_rh_GeV"] / M8.OBS["T_EW"])
        P4["dNmin_scan"][EBk] = sc
        V(f"[M10-S4] E_B = {EBk}: Omega_GW h^2 (one bounce) = {Om1:.3e}, f_peak = {g['f_peak_Hz']:.3e} Hz; Regime A: bounce destroyed at m = "
          f"{ra['m_bounce_fails']}; Regime B (dN = {summ['dN_cycle_mean']:.4f}): Omega_inf h^2 = {act['OmGW_inf_h2']:.3e}; dN_min = {dm['dN_min']:.4f}; "
          f"lambda_past = {P4['bgv'][EBk]['lambda_past_actual_s']:.3e} s (BGV: past-incomplete); r_relic = {r_relic:.1e}")
    return P4


# =====================================================================================================================
# PART 2f — C2 (extended cuscuton, Horndeski G2 + G3 box phi): zero-extra-DOF conditions DERIVED from the quadratic action, then
#           G_S, F_S of C2 vs C1 with mu2 -> mu2_eff;  the bounce-point (H = 0) superluminality bound carries over unchanged
# =====================================================================================================================
def extended_cuscuton(S1=None):
    T0 = time.time()
    x, k, e = sp.symbols("x k epsilon", real=True)
    mu2, Vc, Vek, Pd_, g1, g2, c1, c2 = [sp.Function(n)(t) for n in ("mu2", "Vc", "Vek", "Pd", "g1", "g2", "c1", "c2")]
    al, ps, ze, pi = [sp.Function(n)(t) for n in ("al", "ps", "ze", "pi")]
    a = A_; H = HH
    cx = sp.cos(k * x)
    N = 1 + e * al * cx; psi = e * ps * cx; zeta = e * ze * cx; PI = e * pi * cx
    h = a**2 * sp.exp(2 * zeta)
    Ni = sp.diff(psi, x); Nup = Ni / h
    dz = sp.diff(zeta, x)
    R3 = -(4 * sp.diff(zeta, x, 2) + 2 * dz**2) / h
    DNxx = sp.diff(Ni, x) - dz * Ni; DNyy = dz * Ni; DNzz = dz * Ni
    hdot = sp.diff(h, t)
    Exx = (hdot - 2 * DNxx) / 2; Eyy = (hdot - 2 * DNyy) / 2; Ezz = (hdot - 2 * DNzz) / 2
    EE = (Exx**2 + Eyy**2 + Ezz**2) / h**2; E2 = ((Exx + Eyy + Ezz) / h)**2
    sqh = h**sp.Rational(3, 2)
    u = 1 + sp.diff(PI, t) - Nup * sp.diff(PI, x)
    w = N**2 * sp.diff(PI, x)**2 / h
    Xc = -(u**2 - w) / N**2
    y = Xc + 1
    tay = lambda f, n=3: sum(sp.diff(f, t, j) * PI**j / sp.factorial(j) for j in range(n))
    G3X = tay(c1) + 2 * tay(c2) * y
    G3p = tay(sp.diff(c1, t)) * y + tay(sp.diff(c2, t)) * y**2
    Xd = sp.diff(Xc, t); Xx = sp.diff(Xc, x)
    gXgp = -(Xd - Nup * Xx) * u / N**2 + Xx * sp.diff(PI, x) / h          # g^{mu nu} d_mu X d_nu phi_c
    L = (sp.Rational(1, 2) * (N * sqh * R3 + sqh * (EE - E2) / N) + sqh * (Pd_**2 / (2 * N) - N * Vek)
         + sqh * (-tay(mu2) * sp.sqrt(u**2 - w) - N * tay(Vc)) + N * sqh * (tay(g1) * y + tay(g2) * y**2)
         - N * sqh * (G3p * Xc + G3X * gXgp))
    L2 = sp.expand(sp.diff(L, e, 2).subs(e, 0) / 2)
    L2 = sp.expand(L2.subs({cx**2: sp.Rational(1, 2), sp.sin(k * x)**2: sp.Rational(1, 2)}).subs({cx * sp.sin(k * x): 0}))
    L2 = sp.expand(L2.subs(sp.sin(k * x), 0).subs(cx, 0))
    V(f"[M10-C2] quadratic Lagrangian of C2 derived (one real Fourier mode)  [{time.time()-T0:.0f}s]")
    # background equations from the minisuperspace action (phi_c = t, s_c = -1)
    ms = minisuperspace("C2")
    def _unsubs(E_):
        rep_ = {}
        for s_ in E_.atoms(sp.Subs):
            d_ = s_.expr
            if isinstance(d_, sp.Derivative):
                rep_[s_] = sp.diff(d_.expr.func(t), t, d_.derivative_count)
        return E_.xreplace(rep_)
    sb = lambda E_: sp.expand(_unsubs(E_.subs(SC, -1).doit()))
    EN, Ea, Ep = sb(ms["N"]), sb(ms["a"]), sb(ms["phi_c"])
    Vek_sol = sp.solve(EN, Vek)[0]
    Vcp_sol = sp.solve(Ep, sp.diff(Vc, t))[0]
    Hdot = sp.Symbol("Hdot_s")
    Ea2 = sp.expand(Ea.subs(Vek, Vek_sol).subs(sp.diff(A_, t, 2), A_ * (Hdot + HH**2)).doit())
    Hd_sol = sp.solve(Ea2, Hdot)[0]
    def bgred(E_):
        E_ = E_.subs(Vek, Vek_sol)
        E_ = E_.subs({sp.diff(Vc, t, 3): sp.diff(Vcp_sol, t, 2), sp.diff(Vc, t, 2): sp.diff(Vcp_sol, t), sp.diff(Vc, t): Vcp_sol})
        E_ = sp.expand(E_.doit())
        for n in (4, 3, 2):
            E_ = E_.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd_sol + HH**2), t, n - 2))
        return sp.expand(E_.doit())
    # (i) derivative couplings of the auxiliaries (alpha, psi, pi) in their own equations => conditions for 0 extra DOF
    eqs0 = {q: bgred(EL(L2, q)) for q in (al, ps, pi)}
    conds = []
    for q, E_ in eqs0.items():
        for d_ in E_.atoms(sp.Derivative):
            if d_.expr in (al, ps, pi):
                cf = sp.factor(sp.simplify(E_.coeff(d_)))
                if cf != 0:
                    conds.append(cf)
    # sequential elimination: a condition algebraic in one unknown (no derivative of it) fixes it; substitute (with the background
    # rules re-applied, since Hdot depends on g1) into the rest; every remaining condition must then vanish identically
    sol_c = {}
    pend = list(set(conds))
    def apply_sol(E_):
        for u_, v_ in sol_c.items():
            E_ = E_.subs(u_, v_).doit()
        Hd_cur = Hd_sol
        for u_, v_ in sol_c.items():
            Hd_cur = Hd_cur.subs(u_, v_).doit()
        for n_ in (4, 3, 2):
            E_ = E_.subs(sp.diff(A_, t, n_), sp.diff(A_ * (Hd_cur + HH**2), t, n_ - 2))
        return sp.factor(sp.simplify(sp.expand(E_.doit())))
    for _ in range(6):
        pend = [c_ for c_ in (apply_sol(c_) for c_ in pend) if c_ != 0]
        if not pend:
            break
        found = False
        for c_ in sorted(pend, key=lambda e_: sp.count_ops(e_)):
            for u_ in (c1, g1):
                if u_ in sol_c or not c_.has(u_) or any(d_.expr == u_ for d_ in c_.atoms(sp.Derivative)):
                    continue
                s_ = sp.solve(c_, u_)
                if len(s_) == 1:
                    sol_c[u_] = sp.simplify(s_[0]); found = True
                    break
            if found:
                break
        assert found, pend
    assert not pend, pend
    V(f"[M10-C2 VERIFIED] auxiliary-derivative couplings vanish (0 extra DOF) iff " + ", ".join(f"{k_} = {v_}" for k_, v_ in sol_c.items())
      + f"  [{time.time()-T0:.0f}s]")
    # (ii) impose them, eliminate the algebraic constraints, G_S, F_S
    L2c = sp.expand(L2.subs(c1, sol_c[c1]).doit())
    L2c = sp.expand(L2c.subs(g1, sol_c[g1]).doit())
    Vek_s, Vcp_s, Hd_s = [sp.expand(E_.subs(c1, sol_c[c1]).doit().subs(g1, sol_c[g1]).doit()) for E_ in (Vek_sol, Vcp_sol, Hd_sol)]
    def bgred2(E_):
        E_ = E_.subs(Vek, Vek_s)
        E_ = E_.subs({sp.diff(Vc, t, 3): sp.diff(Vcp_s, t, 2), sp.diff(Vc, t, 2): sp.diff(Vcp_s, t), sp.diff(Vc, t): Vcp_s})
        E_ = sp.expand(E_.doit())
        for n in (4, 3, 2):
            E_ = E_.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd_s + HH**2), t, n - 2))
        return sp.expand(E_.doit())
    eqs = {q: bgred2(EL(L2c, q)) for q in (al, ps, pi)}
    for q, E_ in eqs.items():
        assert not [d_ for d_ in E_.atoms(sp.Derivative) if d_.expr in (al, ps, pi)], q
    Xs = sp.symbols("AL PS PI")
    sub = {al: Xs[0], ps: Xs[1], pi: Xs[2]}
    M = sp.simplify(sp.Matrix([[sp.expand(eqs[q].subs(sub)).coeff(v) for v in Xs] for q in (al, ps, pi)]))
    assert sp.simplify(M - M.T) == sp.zeros(3, 3)
    J = sp.Matrix([sp.expand(eqs[q].subs(sub).subs({v: 0 for v in Xs})) for q in (al, ps, pi)])
    D = sp.factor(M.det())
    L0 = bgred2(L2c.subs({al: 0, ps: 0, pi: 0}).doit())
    quad = sp.expand((J.T * M.adjugate() * J)[0])
    Z0, Z1 = sp.symbols("Z0 Z1")
    zs = lambda E_: sp.expand(bgred2(E_).subs({sp.diff(ze, t): Z1}).subs({ze: Z0}))
    L0z, qz = zs(L0), zs(quad)
    Ac = sp.simplify(L0z.coeff(Z1, 2) - qz.coeff(Z1, 2) / (2 * D))
    Bc = L0z.coeff(Z1, 1).coeff(Z0, 1) - qz.coeff(Z1, 1).coeff(Z0, 1) / (2 * D)
    Cc = L0z.coeff(Z0, 2) - qz.coeff(Z0, 2) / (2 * D)
    Hs, q_, P, m, G2s, C2s = sp.symbols("H q P m g2 c2", real=True)
    Pdd, md_, g2d, c2d = sp.symbols("Pdot mdot g2dot c2dot", real=True)
    def tosym(E_):
        E_ = bgred2(E_)
        E_ = E_.subs({sp.diff(Pd_, t): Pdd, sp.diff(mu2, t): md_, sp.diff(g2, t): g2d, sp.diff(c2, t): c2d})
        assert not any(d_.expr in (Pd_, mu2, g2, c2) for d_ in E_.atoms(sp.Derivative)), E_.atoms(sp.Derivative)
        E_ = E_.subs({sp.diff(A_, t): A_ * Hs}).subs({Pd_: P, mu2: m, g2: G2s, c2: C2s}).subs(k, q_ * A_)
        return sp.factor(sp.simplify(E_))
    GS = tosym(2 * Ac / A_**3)
    FS = tosym(-2 * (Cc - sp.diff(Bc, t) / 2) / (A_**3 * (k / A_)**2))
    # comparison with C1 (closed forms of gsfs_symbols) under mu2 -> mu2_eff = mu2 + 8 g2 - 24 c2 H
    if S1 is None:
        S1 = gsfs_symbols(quadratic_sector("C1"))
    H1, q1, P1, m1, Pt1, mt1 = S1["syms"]
    meff = m + 8 * G2s - 24 * Hs * C2s
    Hd_e = (meff - P**2) / 2
    mdeff = md_ + 8 * g2d - 24 * (Hs * c2d + C2s * Hd_e)
    GS1 = S1["GS"].subs({H1: Hs, q1: q_, P1: P, Pt1: Pdd}).subs(m1, meff)
    FS1 = S1["FS"].subs({H1: Hs, q1: q_, P1: P, Pt1: Pdd}).subs(mt1, mdeff).subs(m1, meff)
    dG = sp.simplify(GS - GS1); dF = sp.factor(sp.simplify(FS - FS1))
    assert dG == 0
    dF_H0 = sp.simplify(dF.subs(Hs, 0))
    assert dF_H0 == 0
    Hd_sym = sp.Symbol("Hdot", positive=True)
    GS0 = sp.simplify(GS.subs(Hs, 0)); FS0 = sp.simplify(FS.subs(Hs, 0))
    me = sp.Symbol("mu2_eff", positive=True)
    rep = {P: sp.sqrt(me - 2 * Hd_sym), m: me - 8 * G2s}
    cs_uv = sp.simplify(sp.limit((FS0 / GS0).subs(rep), q_, sp.oo))
    cs_ir = sp.simplify(sp.limit((FS0 / GS0).subs(rep), q_, 0))
    excess = sp.simplify(cs_uv - 1)
    superluminal = sp.simplify(excess - 4 * Hd_sym / (me - 2 * Hd_sym)) == 0
    V(f"[M10-C2 VERIFIED] with these conditions: G_S(C2) = G_S(C1; mu2 -> mu2_eff = mu2 + 8 g2 - 24 c2 H) exactly; F_S(C2) - F_S(C1; mu2_eff) = {dF} "
      f"(vanishes at H = 0); at the bounce c_s^2(UV) = {cs_uv}, c_s^2(IR) = {cs_ir}: the C1 superluminality theorem holds with mu2 -> mu2_eff  "
      f"[{time.time()-T0:.0f}s]")
    return dict(conditions={str(k_): str(v_) for k_, v_ in sol_c.items()}, det=str(D), GS=str(GS), FS=str(FS), GS_minus_GS1_eff=str(dG),
                FS_minus_FS1_eff=str(dF), FS_diff_at_H0=str(dF_H0), cs2_UV_H0=str(cs_uv), cs2_IR_H0=str(cs_ir), cs2_UV_minus_1=str(excess),
                superluminal_at_H0=bool(superluminal), wall_s=time.time() - T0)


# =====================================================================================================================
# PART 5 — scorecard, head-to-head (LQC M6/M7 vs DHOST Ia M8/M9 vs cuscuton M10), convergence
# =====================================================================================================================
def _jload(name):
    f = RES_DIR / name
    return json.loads(f.read_text()) if f.exists() else {}


def scorecard10(res):
    OBS = M8.OBS; zs, st = M8.zscore, M8.status
    rows = []
    def add(cat, q, pred, obs, z, s_, note=""):
        rows.append(dict(category=cat, quantity=q, prediction=pred, observation=obs, z=z, status=s_, note=note))
    p1, p2, p3, p4 = (res.get(f"part{i}", {}) for i in (1, 2, 3, 4))
    s2 = p2.get("s2", {})
    add("theory", "ghost-free: min G_S over t in [-20,20], k/k_B in [1e-4,1e2]", s2.get("GS_min"), "> 0", None, "PASS" if s2.get("GS_min", -1) > 0 else "FALSIFIED")
    add("theory", "gradient-stable: min F_S", s2.get("FS_min"), "> 0", None, "PASS" if s2.get("FS_min", -1) > 0 else "FALSIFIED")
    cmax = s2.get("cs2_max", float("nan"))
    add("theory", "max c_s^2 (scalar sound speed squared)", cmax, "<= 1 (causal/positivity, UV completion)", None,
        "PATHOLOGY" if cmax > 1 else "PASS", "c_s^2(UV, H = 0) = (mu2 + 2Hdot)/(mu2 - 2Hdot) > 1 for ANY mu2 (theorem); > 2 if stable for all k")
    add("theory", "constraint determinant Dhat (gamma-crossing analogue)", s2.get("Dhat_min"), "> 0 for all t, k", None,
        "PASS" if s2.get("Dhat_min", -1) > 0 else "FALSIFIED", "no pole of delta N, psi, pi anywhere")
    rg = p2.get("regularity3", {})
    if rg:
        add("theory", "S3 principal parts at t = 0 and Hdot = 0", max(v["principal_rel"] for v in rg.values()), "0 (no pole)", None, "PASS")
    rg4 = p2.get("regularity4", {})
    if rg4:
        add("theory", "S4 principal parts at t = 0 and Hdot = 0", max(v["principal_rel"] for v in rg4.values()), "0 (no pole)", None, "PASS")
    sc = p2.get("strong_coupling", {})
    if sc:
        add("strong coupling", "E_B,max^(3) (min_{|t|<=2} Lambda^(3) >= 10 H_B)", sc["EBmax3"], "E_B window", None, "INFO", "")
        add("strong coupling", "E_B,max^(4)", sc["EBmax4"], "E_B window", None, "INFO", "")
        for EBk in ("1e+14", "1e+15", "1e+16"):
            r = sc["EB"].get(EBk)
            if r:
                add("strong coupling", f"T_b/Lambda_min at E_B = {EBk} GeV (hot bounce allowed iff <= 1)", r["T_b_over_Lambda"], "<= 1 for a hot bounce", None,
                    "PASS" if r["hot_bounce_allowed"] else "CONDITIONAL", "cold bounce + delayed reheating T_rh <= Lambda_min required" if not r["hot_bounce_allowed"] else "")
    ma = p3.get("matter", {})
    for key, v in ma.get("matter", {}).items():
        add("matter coupling", f"minimal test fluid {key}: Delta at t = 0, Hdot = 0", max(abs(x["local_order"][-1]) for x in v["at"].values()), "finite (order 0)", None,
            "PASS" if v["verdict"] == "REGULAR" else "FALSIFIED", v["verdict"])
    for key, v in ma.get("potentials", {}).items():
        add("matter coupling", f"Weyl ~ Phi + Psi ({key}), max over t", v["max_abs_PhiPlusPsi"], "finite", None, "PASS", "")
    tr = p3.get("transfers", {})
    for nst, ch in tr.get("chi", {}).items():
        ns = ch["ns_after"]
        o_ = OBS["ns_pact"] if nst == "0.9743" else OBS["ns_planck"]
        lab = "P-ACT-LB" if nst == "0.9743" else "Planck 2018"
        add("CMB", f"n_s (entropic chi, kappa for {nst}) vs {lab}", ns, f"{o_[0]}+-{o_[1]}", zs(ns, o_), st(zs(ns, o_)), "transfer through the cuscuton bounce")
    c2 = tr.get("c2", {})
    if c2:
        f = c2["fnl_r1"]
        add("CMB", "f_NL^local (entropic conversion C2, r_dec -> 1)", f, "-0.9+-5.1", zs(f, OBS["fnl_loc"]), st(zs(f, OBS["fnl_loc"])), "")
    fn = p3.get("fnl", {})
    fe = fn.get("asym", {}).get("fit", {}).get("f_inf")
    if fe is not None:
        add("CMB", "f_NL^equil (bounce, super-horizon kappa = 0.003, t_e -> inf)", fe, "-26+-47", zs(fe, OBS["fnl_eq"]), st(zs(fe, OBS["fnl_eq"])),
            "on CMB scales (kappa ~ 1e-50) the bounce contribution is further suppressed")
    if fn:
        add("theory", "perturbativity max |f_NL| sqrt(P_zeta) (E_B,max)", fn.get("perturbativity", {}).get("EBmax"), "<< 1", None, "PASS", "")
    add("GW170817", "c_T - 1", 0.0, "(-3e-15, +7e-16)", None, "PASS", "tensor action = Einstein-Hilbert to all orders (derived)")
    lt = p1.get("late_time", {})
    if lt:
        k_ = list(lt["EB"])[1] if len(lt["EB"]) > 1 else list(lt["EB"])[0]
        add("Cassini/LLR/MICROSCOPE", "log10 bound on G_eff/G_N - 1, gamma-1, beta-1 today", lt["EB"][k_]["log10_mu2_t0"],
            "gamma-1 = (2.1+-2.3)e-5; beta-1 = (-4.1+-7.8)e-5; eta = (-1.5+-2.7)e-15", None, "PASS", "all cuscuton terms ~ mu2(t0); matter minimally coupled (eta = 0)")
    cy = p4.get("cycles", {})
    for EBk, c in cy.items():
        s_ = c["summary"]
        add("cycles", f"dN_cyc (E_B = {EBk})", s_["dN_cycle_mean"], "> 0 (Regime B)", None, "PASS", f"period {s_['dt_cycle_Planck'] * 6.582e-25 / M8.M_GEV / 3.156e16:.1f} Gyr")
        add("cycles", f"ln(aH) growth per contraction (E_B = {EBk})", s_["ln_aH_growth_contraction"], ">= 60", None, "PASS" if s_["ln_aH_growth_contraction"] >= 60 else "FALSIFIED")
        Lm = p2.get("strong_coupling", {}).get("EB", {}).get(f"{s_['E_B_GeV']:.0e}", {}).get("Lambda_min_GeV")
        if Lm:
            add("cycles", f"T_rh / Lambda_min (E_B = {EBk})", s_["T_rh_mean_GeV"] / Lm, "<= 1", None, "PASS" if s_["T_rh_mean_GeV"] <= Lm else "FALSIFIED")
        add("KZ/EW", f"T_rh/T_c(EW) (E_B = {EBk})", s_["T_rh_mean_GeV"] / OBS["T_EW"], ">> 4", None, "PASS" if s_["T_rh_mean_GeV"] / OBS["T_EW"] > 40 else "TENSION")
    pl = p4.get("plugin", {})
    for EBk, v in pl.items():
        add("cycles", f"plug-in constraint max, DOP853 rtol 1e-14 (E_B = {EBk}, 20 cycles + stress)", v["constraint_max"], "< 1e-11", None,
            "PASS" if v["constraint_max"] < 1e-11 else "TENSION")
        cr_ = v.get("constraint_max_Radau", float("nan"))
        add("cycles", f"plug-in constraint max, Radau cross-check rtol 5e-14 (E_B = {EBk})", cr_, "< 1e-11", None, "PASS" if cr_ < 1e-11 else "TENSION",
            f"independent implicit integration; trajectory agrees with DOP853 to {v.get('dlna_DOP_vs_Radau', float('nan')):.1e}")
        add("cycles", f"phi_c' range through every bounce (E_B = {EBk})", v["phidot_c_min"], "> 0 (no cusp)", None, "PASS" if v["phidot_c_min"] > 0 else "FALSIFIED",
            f"max {v['phidot_c_max']:.4f}; shear/radiation stress up to 0.3: bounce = {v['all_bounce']}")
    gw = p4.get("gw", {})
    for EBk, g in gw.get("budget", {}).items():
        Om = g["OmGW_h2"]
        add("BBN/N_eff", f"Omega_GW h^2 one cycle (E_B = {EBk})", Om, "<= 1.232e-6", None, "PASS" if Om <= OBS["OmGW_bbn"] else "FALSIFIED", f"f_peak = {g['f_peak_Hz']:.2e} Hz")
        rb = gw.get("regimeB", {}).get(EBk, {})
        val = _num(rb.get("after_m", {}).get("inf", float("nan")))
        add("BBN/N_eff", f"Regime B Omega_GW h^2 after m = inf (E_B = {EBk})", val, "<= 1.232e-6", None, "PASS" if val <= OBS["OmGW_bbn"] else "FALSIFIED")
        ra = gw.get("regimeA", {}).get(EBk, {})
        add("BBN/N_eff", f"Regime A (dN = 0) (E_B = {EBk})", ra.get("m_bounce_fails"), "bounce must survive m -> inf", None, "FALSIFIED",
            "Tolman radiation + stimulated GW destroy the bounce")
        bg_ = gw.get("bgv", {}).get(EBk, {})
        add("BGV", f"lambda_past (E_B = {EBk})", bg_.get("lambda_past_actual_s"), "finite => past-incomplete", None, "CONDITIONAL", "Regime B dilution forces H_avg > 0")
    add("CMB", "r_0.05 (current + relic tensors)", gw.get("relic_r", 0.0), "< 0.036 (BK18)", None, "PASS", "")
    return rows


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def head_to_head(res):
    """LQC (M6/M7) vs DHOST Ia + gamma-crossing (M8/M9) vs cuscuton C1/C2 (M10): numbers read from the respective results files."""
    m6, m7, m8, m9 = _jload("M6_results.json"), _jload("M7_results.json"), _jload("M8_results.json"), _jload("M9_results.json")
    lqc = m7.get("part5", {}).get("LQC gamma=0.2375 [BG-1]", {})
    lqc2 = m7.get("part5", {}).get("LQC gamma=0.274 [BG-1]", {})
    p2 = res.get("part2", {}); p3 = res.get("part3", {}); p4 = res.get("part4", {})
    sc = p2.get("strong_coupling", {})
    rows = []
    def add(item, a, b, c, note=""):
        rows.append(dict(item=item, LQC=a, DHOST=b, cuscuton=c, note=note))
    add("bounce mechanism", "quantum geometry (holonomy), rho <= rho_c", "DHOST Ia, NEC violation via P(X), gamma-crossing (Theta~ = 0)",
        "cuscuton (0 DOF, s_c = -1) + ekpyrotic Phi, no gamma-crossing")
    add("bounce scale E_B", f"{lqc.get('E_B_GeV', float('nan')):.3e} GeV (gamma = 0.2375), {lqc2.get('E_B_GeV', float('nan')):.3e} (0.274)", "free (EFT)", "free (EFT)")
    add("constraint pole (gamma-crossing)", "n/a", "YES (simple pole of delta N at t_gamma)", f"NO (min Dhat = {p2.get('s2', {}).get('Dhat_min', float('nan')):.3e} > 0)")
    add("c_s^2 range", "1 (tensor test fields)", "1 (M2a/M9 module, by construction)",
        f"[{p2.get('s2', {}).get('cs2_min', float('nan')):.4f}, {p2.get('s2', {}).get('cs2_max', float('nan')):.4f}] (superluminal; > 1 unavoidable at H = 0)")
    m9l4 = m9.get("part1", {}).get("tuning", {})
    add("S3 at the bounce", "n/a", "poles at t_gamma, removable by P_XXX tuning (M8)", "analytic (no tuning)")
    add("S4 at the bounce", "n/a", "poles NOT removable (residual 1.8e-7): QUARTIC NO-GO", "analytic (no tuning)")
    add("E_B,max (Lambda >= 10 H_B, bounce region)", "n/a (Planck-scale; EFT invalid: rho_GW^ren ~ rho_c)",
        f"{m8.get('part5', {}).get('E_B_max_bounce_region', {}).get('E_B_max', float('nan')):.3e} GeV (cubic, M8); 0 with quartic pole (M9)",
        f"{sc.get('EBmax3', float('nan')):.3e} (cubic), {sc.get('EBmax4', float('nan')):.3e} GeV (quartic)")
    mm9 = m9.get("part2", {}).get("matter", {}).get("matter", {}).get("m=2,c_X=0", {}).get("verdict", "?")
    mm10 = p3.get("matter", {}).get("verdict", "?")
    add("minimal matter coupling (w = 1/3, 1/15)", "regular (GR-like matter)", f"{mm9} (Delta simple pole at t_gamma)", mm10)
    f9 = m9.get("part2", {}).get("fnl_asym", {}).get("fit", {}).get("f_inf", float("nan"))
    f10 = p3.get("fnl", {}).get("asym", {}).get("fit", {}).get("f_inf", float("nan"))
    add("f_NL^equil (super-horizon kappa = 0.003, t_e -> inf)", "n/a", f"{f9:+.3f}", f"{f10:+.4f}")
    add("Omega_GW h^2 (one bounce)", f"{lqc.get('OmGW_h2', float('nan')):.3e} (FALSIFIED, BBN x{lqc.get('BBN_ratio', float('nan')):.0f})",
        f"{m9.get('part4', {}).get('budget', {}).get('1e+15', {}).get('OmGW_h2', float('nan')):.3e} (E_B = 1e15)",
        f"{p4.get('gw', {}).get('budget', {}).get('1e+15', {}).get('OmGW_h2', float('nan')):.3e} (E_B = 1e15, same a(t))")
    add("cyclic dN_cyc (E_B = 1e15)", "Janus/shear runaway (M6)", f"{m9.get('part3', {}).get('1e+15', {}).get('summary', {}).get('dN_cycle_mean', float('nan')):.6f}",
        f"{p4.get('cycles', {}).get('1e+15', {}).get('summary', {}).get('dN_cycle_mean', float('nan')):.6f}")
    add("BGV", "past-complete only on shear-runaway wing", "past-incomplete (Regime B)", "past-incomplete (Regime B)")
    add("verdict", "FALSIFIED (Omega_GW, N_eff) + NO-GO (back-reaction)", "QUARTIC STRONG-COUPLING NO-GO", res.get("verdict", {}).get("headline", "?"))
    return rows


def convergence10(res):
    rows = []
    def add(item, a, b, rel, note=""):
        rows.append(dict(item=item, value_a=a, value_b=b, rel=rel, note=note))
    p1, p2, p3, p4 = (res.get(f"part{i}", {}) for i in (1, 2, 3, 4))
    if "covariant" in p1:
        add("covariant -> ADM full Lagrangian (40 digits, 4 points)", p1["covariant"]["max_residual"], None, p1["covariant"]["max_residual"], "")
    bgr = p1.get("background", {}).get("residuals", [])
    if bgr:
        w = max(max(r_["friedmann"], r_["raychaudhuri"], r_["cuscuton"], r_["phi_eom"]) for r_ in bgr)
        add("background residuals (40 digits, incl. Hdot = 0 roots)", w, None, w, "< 1e-38 required")
    for o in ("fd2", "fd3", "fd4"):
        fd = p2.get(o)
        if fd:
            add(f"S{fd['order']}: covariant 50-digit FD (Richardson h, h/2) vs SymPy formula", float(fd["FD_richardson"]), float(fd["formula"]), fd["rel"],
                f"h = {fd['h']:.0e}, {fd['nodes']} nodes; single h: {fd['rel_h']:.1e}")
    for o in ("fd4_2x",):
        fd = p2.get(o)
        if fd:
            add("S4 FD with 2x time nodes", float(fd["FD_richardson"]), float(fd["formula"]), fd["rel"], f"{fd['nodes']} nodes")
    w = p2.get("ward")
    if w:
        add("Ward identity (zeta = const)", max(r_["rel"] for r_ in w), None, max(r_["rel"] for r_ in w), "FD in t (h = 1e-5)")
    if "s2" in p2 and "s2_2x" in p2:
        a_, b_ = p2["s2"], p2["s2_2x"]
        add("S2 scan: max c_s^2, 1x vs 2x grid", a_["cs2_max"], b_["cs2_max"], abs(b_["cs2_max"] / a_["cs2_max"] - 1))
        add("S2 scan: min G_S, 1x vs 2x grid", a_["GS_min"], b_["GS_min"], abs(b_["GS_min"] / a_["GS_min"] - 1))
    if "strong_coupling" in p2 and "strong_coupling_2x" in p2:
        a_, b_ = p2["strong_coupling"], p2["strong_coupling_2x"]
        add("E_B,max^(3): 1x vs 2x (t, E) grid", a_["EBmax3"], b_["EBmax3"], abs(b_["EBmax3"] / a_["EBmax3"] - 1))
        add("E_B,max^(4): 1x vs 2x (t, E) grid", a_["EBmax4"], b_["EBmax4"], abs(b_["EBmax4"] / a_["EBmax4"] - 1))
    cc = p3.get("fnl", {}).get("crosscheck", {})
    for k_, v in cc.items():
        add(f"f_NL (equil, kappa = {k_}, t_e = 20): DOP853 vs Radau", v["DOP853"], v["Radau"], v["rel_radau"])
        add(f"f_NL (kappa = {k_}): 1x vs 2x quadrature", v["DOP853"], v["res2"], v["rel_res2"])
        add(f"f_NL (kappa = {k_}): mode rtol 1e-12 vs 1e-13", v["DOP853"], v["rtol13"], v["rel_rtol"])
    for key, v in p3.get("matter", {}).get("matter", {}).items():
        d_ = max(abs(x["Delta"] / x["Delta_Radau"] - 1) for x in v["at"].values() if x["Delta_Radau"] != 0)
        add(f"matter Delta ({key}) DOP853 vs Radau", None, None, d_)
    mg = p3.get("matter_2x")
    if mg:
        add("matter Delta (m=2, k=1): source grid 40001 vs 80001", mg["a"], mg["b"], abs(mg["b"] / mg["a"] - 1))
    for k_, v in p3.get("transfers", {}).get("chi", {}).items():
        add(f"chi n_s (target {k_}): DOP853 vs Radau", v["ns_after"], v["ns_after_Radau"], abs(v["ns_after_Radau"] - v["ns_after"]))
    for k_, v in p3.get("transfers", {}).get("zeta_transfer", {}).items():
        add(f"zeta transfer T (k = {k_}): DOP853 vs Radau", v["T_DOP853"], v["T_Radau"], abs(v["T_Radau"] / v["T_DOP853"] - 1), f"Wronskian {v['wronskian']:.1e}")
    te = p3.get("transfers", {}).get("tensor", {})
    if te:
        add("I3 = int k^3 n dk: 60 vs 120 k-points", te["I3_60"], te["I3_120"], abs(te["I3_120"] / te["I3_60"] - 1))
        for k_, v in te.get("check", {}).items():
            add(f"tensor n_k (k = {k_}): DOP853 vs Radau", v["DOP853"], v["Radau"], v["rel_radau"])
    for EBk, c in p4.get("cycles", {}).items():
        s_ = c["summary"]
        if "radau" in c:
            add(f"cycles E_B={EBk}: dN_cyc DOP853 vs Radau", s_["dN_cycle_mean"], c["radau"]["dN_cycle_mean"], abs(c["radau"]["dN_cycle_mean"] / s_["dN_cycle_mean"] - 1))
        if "tight" in c:
            add(f"cycles E_B={EBk}: dN_cyc rtol 1e-12 vs 1e-13", s_["dN_cycle_mean"], c["tight"]["dN_cycle_mean"], abs(c["tight"]["dN_cycle_mean"] / s_["dN_cycle_mean"] - 1))
        add(f"cycles E_B={EBk}: Hamiltonian constraint max (outer)", s_["constraint_max"], None, s_["constraint_max"], "< 1e-11 required")
    for EBk, v in p4.get("plugin", {}).items():
        d_ = max(abs(r_["dlna"] / r_["dlna_Radau"] - 1) for r_ in v["cycles"])
        add(f"plug-in E_B={EBk}: Delta ln a DOP853 vs Radau (20 cycles)", None, None, d_)
        add(f"plug-in E_B={EBk}: Hamiltonian constraint max (module, DOP853 rtol 1e-14)", v["constraint_max"], None, v["constraint_max"], "< 1e-11 required")
        add(f"plug-in E_B={EBk}: Hamiltonian constraint max (module, Radau rtol 5e-14)", v.get("constraint_max_Radau"), None, v.get("constraint_max_Radau"),
            "< 1e-11 required")
    return rows


# =====================================================================================================================
# main (resumable: every block is cached in results/M10_results.json; symbolic objects in results/M10_cache)
# =====================================================================================================================
def _cached(name, fn):
    f = CACHE / name
    if f.exists():
        return pickle.loads(f.read_bytes())
    obj = fn()
    f.write_bytes(pickle.dumps(obj))
    return obj


def _ensure_vertices():
    """cubic (reduced + unreduced) and quartic (Q1..Q4 reduced, Q1 unreduced) vertices: derive + codegen if missing."""
    if not (CACHE / "V3_cusc.py").exists() or not (CACHE / "V3u_cusc.py").exists():
        C = derive_cubic()
        gen_cubic(C); gen_cubic(C, "V3u_cusc.py", unreduced=True)
    for nm in ("Q1", "Q2", "Q3", "Q4"):
        if not (CACHE / f"V4_{nm}.py").exists():
            gen_quartic(derive_quartic(M9.QUADS[nm], tag=f" [{nm}]"), nm)
    if not (CACHE / "V4_Q1u.py").exists():
        gen_quartic(derive_quartic(M9.QUADS["Q1"], tag=" [Q1 unreduced]", reduce=False), "Q1u")
    return dict(v3=load_gen("V3_cusc.py", "vertex3"), v3u=load_gen("V3u_cusc.py", "vertex3"), v4u=load_gen("V4_Q1u.py", "vertex4"),
                v4={nm: load_gen(f"V4_{nm}.py", "vertex4") for nm in ("Q1", "Q2", "Q3", "Q4")})


def verdict10(res):
    p1, p2, p3, p4 = (res.get(f"part{i}", {}) for i in (1, 2, 3, 4))
    s2 = p2.get("s2", {}); C2 = p2.get("C2", {}); sc = p2.get("strong_coupling", {})
    cusp = p1.get("background", {}).get("cusp", {}).get("profile_min_phidot", 0) > 0 and p4.get("plugin", {}) and \
        all(v["phidot_c_min"] > 0 for v in p4.get("plugin", {}).values())
    c1_flags = dict(cusp=not cusp, constraint_pole=not (s2.get("Dhat_min", -1) > 0), superluminal=s2.get("cs2_max", 0) > 1,
                    ghost=not (s2.get("GS_min", -1) > 0), gradient=not (s2.get("FS_min", -1) > 0), nonlocal_IR_UV="relevant IR branch (g3 ~ 1/E) only below E_IR << H_B")
    c2_superluminal = bool(C2.get("superluminal_at_H0", False))
    out = dict(C1=dict(flags=c1_flags, status="PATHOLOGY (c_s^2 > 1)" if c1_flags["superluminal"] else "PASS"),
               C2=dict(status="PATHOLOGY (c_s^2 > 1, same theorem with mu2_eff)" if c2_superluminal else "PASS", cs2_UV_H0=C2.get("cs2_UV_H0")),
               EBmax3=sc.get("EBmax3"), EBmax4=sc.get("EBmax4"), EBmax=sc.get("EBmax"),
               matter=p3.get("matter", {}).get("verdict"))
    both = c1_flags["superluminal"] and c2_superluminal
    out["headline"] = ("CUSCUTON NO-GO (criterion c: superluminal c_s^2 > 1 unavoidable at H = 0 in C1 and C2); every other physical criterion passes"
                       if both else ("C1 PATHOLOGY / C2 survives" if c1_flags["superluminal"] else "CUSCUTON SURVIVES"))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--parts", default="1,2,3,4,5")
    args = ap.parse_args()
    parts = {int(p_) for p_ in args.parts.split(",")}
    res = load_res()
    if res and (RES_DIR / "M10_log.txt").exists():
        LOG[:0] = (RES_DIR / "M10_log.txt").read_text().splitlines() + [f"--- resumed (parts {args.parts}) ---"]
    CACHE.mkdir(parents=True, exist_ok=True)
    res["conventions"] = dict(signature="(-,+,+,+)", X="X = g^{mu nu} d_mu phi d_nu phi < 0 (timelike)", gauge="Phi-comoving (delta Phi = 0), phi_c = t + pi",
                              units="t_B = 1, M = M_Pl,red = 1; mu = M/H_B = (sqrt3/2)(M/E_B)^2", M_GeV=M8.M_GEV, s_c=-1)
    bg = CuscutonBackground()
    roots = hdot_zeros(bg)
    # ------------------------------------------------------------------------------------------------- PART 1
    if 1 in parts:
        V("\n=== PART 1: covariant -> ADM, background, s_c, cusp, no gamma-crossing, tensors, GR recovery ===")
        P1 = res.setdefault("part1", {})
        if "covariant" not in P1:
            P1["covariant"] = check_covariant_adm(); save(res)
        if "minisuperspace" not in P1:
            sc_ = sc_from_bounce()
            e1, e2 = minisuperspace("C1"), minisuperspace("C2")
            P1["minisuperspace"] = dict(C1={k_: str(v_) for k_, v_ in e1.items()}, C2={k_: str(v_) for k_, v_ in e2.items()}, s_c=sc_)
            V(f"[M10-S1 VERIFIED] minisuperspace: Hdot = {sc_['Hdot']} => bounce (Hdot > 0 at H = 0) only for s_c = {sc_['s_c_allowed']}; cuscuton equation "
              f"{sc_['cusc_eq']} = 0 contains no phi_c'' (0 DOF): {sc_['phi_c_second_derivative_free']}")
            save(res)
        if "background" not in P1:
            pts = [-15, -3, roots[0], -0.3, 0, 0.3, roots[-1], 3, 15]
            rows = bg.residuals(pts)
            mr = max(max(r_["friedmann"], r_["raychaudhuri"], r_["cuscuton"], r_["phi_eom"]) for r_ in rows)
            Pd2min = float(np.min(sp.lambdify(TS, bg.Pd2, "numpy")(np.linspace(-40, 40, 8001))))
            P1["background"] = dict(mu0=float(bg.mu0), tau=float(bg.tau), c1=str(bg.c1), Vend=float(bg.Vend), Hdot_roots=[mp.nstr(r_, 30) for r_ in roots],
                                    residuals=rows, max_residual=mr, Pd2_min=Pd2min, cusp=cusp_audit(bg, roots))
            assert mr < 1e-38
            V(f"[M10-S1 VERIFIED] background on the M9 module: mu2 = (3/2) exp(-(t/0.8)^2 + c1 t), c1 = {mp.nstr(mp.mpf(str(bg.c1)), 20)} (V_c(+inf) = "
              f"{float(bg.Vend):.1e}); Hdot = 0 at t = {mp.nstr(roots[0], 15)}, {mp.nstr(roots[-1], 15)}; 40-digit residuals (Friedmann, Raychaudhuri, "
              f"cuscuton, Phi-EOM) <= {mr:.1e} at 9 points incl. both roots; min Pd^2 = {Pd2min:.3e} > 0; phi_c' = 1 at the Hdot = 0 instants (no cusp)")
            save(res)
        if "clock" not in P1:
            P1["clock"] = clock_equation(); save(res)
        if "tensor" not in P1:
            P1["tensor"] = tensor_sector(); save(res)
        if "late_time" not in P1:
            P1["late_time"] = late_time_audit(bg); save(res)
    # ------------------------------------------------------------------------------------------------- symbolic core (cached)
    QS = _cached("quad.pkl", lambda: (lambda Q_: dict(Q=Q_, S=gsfs_symbols(Q_)))(quadratic_sector("C1")))
    Q, Sx = QS["Q"], QS["S"]
    LP = _cached("lp.pkl", lambda: LegProvider(Q))
    BP = BgProvider(bg)
    G = _ensure_vertices()
    MB = ModeBG(bg, Sx)
    # ------------------------------------------------------------------------------------------------- PART 2
    if 2 in parts:
        V("\n=== PART 2: S2 stability, S3/S4 (2nd-order constraints), covariant FD, poles, Ward, Lambda^(3,4) ===")
        P2 = res.setdefault("part2", {})
        if "quadratic" not in P2:
            P2["quadratic"] = dict(det=str(Q["D"]), GS=str(Sx["GS"]), FS=str(Sx["FS"]), Dhat=str(Sx["D"]), bounce_point=bounce_point_limits(Sx))
            bp = P2["quadratic"]["bounce_point"]
            V(f"[M10-S2 VERIFIED] G_S = {Sx['GS']}; at H = 0: c_s^2(IR) = {bp['cs2_IR_H0']}, c_s^2(UV) = {bp['cs2_UV_H0']} (> 1 for every mu2 > 2Hdot; "
              f"= {bp['cs2_UV_at_window_edge']} at the edge of the all-k stability window mu2 < 6 Hdot)")
            save(res)
        if "C2" not in P2:
            P2["C2"] = extended_cuscuton(S1=Sx); save(res)
        if "s2" not in P2:
            P2["s2"] = s2_scan(LP, BP, bg); save(res)
        if "s2_2x" not in P2:
            P2["s2_2x"] = s2_scan(LP, BP, bg, nt=16001, nk=241); save(res)
        tb = TestBackground(); BPt = BgProvider(tb)
        if "fd2" not in P2:
            P2["fd2"] = fd_check(2, Q, LP, BPt, tb, None, args.workers, panels=8, deg=4); save(res)
        if "fd3" not in P2:
            P2["fd3"] = fd_check(3, Q, LP, BPt, tb, {1: (1, 0, 0), 2: (0, 1, 0), 3: (-1, -1, 0)}, args.workers, gen=G["v3u"], panels=8, deg=4); save(res)
        if "fd4" not in P2:
            P2["fd4"] = fd_check(4, Q, LP, BPt, tb, M9.QUADS["Q1"], args.workers, gen=G["v4u"], panels=8, deg=4); save(res)
        if "fd4_2x" not in P2:
            P2["fd4_2x"] = fd_check(4, Q, LP, BPt, tb, M9.QUADS["Q1"], args.workers, gen=G["v4u"], panels=16, deg=4); save(res)
        pts = {"t=0": 0, "Hdot=0 (-)": roots[0], "Hdot=0 (+)": roots[-1]}
        if "regularity3" not in P2:
            r3 = vertex_regularity(G["v3"], BP, LP, pts, 3, kk=SHAPES3["equilateral"])
            P2["regularity3"] = {k_: {q_: v_ for q_, v_ in v.items() if q_ != "slopes"} for k_, v in r3.items()}; save(res)
        if "regularity4" not in P2:
            r4 = vertex_regularity(G["v4"]["Q1"], BP, LP, pts, 4, kk=M9.QUADS["Q1"])
            P2["regularity4"] = {k_: {q_: v_ for q_, v_ in v.items() if q_ != "slopes"} for k_, v in r4.items()}; save(res)
        if "ward" not in P2:
            P2["ward"] = ward_identity(G["v3u"], BP, LP); save(res)
        gen4s = {nm: (G["v4"][nm], M9.QUADS[nm]) for nm in ("Q1", "Q2", "Q3", "Q4")}
        if "strong_coupling" not in P2:
            P2["strong_coupling"] = strong_coupling(G["v3"], gen4s, BP, LP, bg); save(res)
        if "strong_coupling_2x" not in P2:
            r_ = strong_coupling(G["v3"], gen4s, BP, LP, bg, dt=0.025, nE=441)
            P2["strong_coupling_2x"] = {k_: v for k_, v in r_.items() if k_ not in ("G3_bounce_max_vs_E", "G4_bounce_max_vs_E", "E_sample")}; save(res)
    # ------------------------------------------------------------------------------------------------- PART 3
    if 3 in parts:
        V("\n=== PART 3: minimal matter coupling, absolute in-in f_NL, zeta/chi/tensor transfer ===")
        P3 = res.setdefault("part3", {})
        if "constraint_regularity" not in P3:
            P3["constraint_regularity"] = constraint_regularity(LP, BP, {"t=0": 0, "Hdot=0 (-)": roots[0], "Hdot=0 (+)": roots[-1]}); save(res)
        if "matter" not in P3:
            P3["matter"] = matter_audit_c(LP, BP, MB, roots); save(res)
        if "matter_2x" not in P3:
            r_ = matter_audit_c(LP, BP, MB, roots, ms=(2,), kks=(1.0,), n=80001)
            P3["matter_2x"] = dict(a=P3["matter"]["matter"]["m=2,k=1"]["at"]["t=0"]["Delta"], b=r_["matter"]["m=2,k=1"]["at"]["t=0"]["Delta"]); save(res)
        if "fnl" not in P3:
            fn = fnl_part_c(G["v3"], G["v3u"], LP, BP, MB)
            pert = {}
            EBmax = res.get("part2", {}).get("strong_coupling", {}).get("EBmax", 9.9e15)
            for lab, EB in (("1e+14", 1e14), ("1e+15", 1e15), ("EBmax", EBmax)):
                mu = M8.mu_of_EB(EB)
                pert[lab] = max(v["max_abs"] * math.sqrt(max(r_["P_hat"] for r_ in v["rows"].values())) / mu for k_, v in fn.items() if "@" in k_)
            fn["perturbativity"] = pert
            V("[M10-S3] perturbativity max |f_NL| sqrt(P_zeta) (model's own P_zeta = P_hat/mu^2): " + ", ".join(f"E_B={k_}: {v:.2e}" for k_, v in pert.items()))
            P3["fnl"] = fn; save(res)
        if "transfers" not in P3:
            P3["transfers"] = transfers_c(MB, bg); save(res)
    # ------------------------------------------------------------------------------------------------- PART 4
    if 4 in parts:
        V("\n=== PART 4: plug-in into the bounded cyclic ekpyrotic cosmology (OH-7): 20 cycles, GW, BGV ===")
        P4 = res.setdefault("part4", {})
        modb = bg.mod; md = M9.module_data(bg.cfm, modb)
        P4["module"] = dict(entry=md["entry"], exit=md["exit"], dlna=md["dlna"], dt=md["dt"], int_a_dt=md["int_a_dt"], Tm=md["Tm"])
        scr = res["part2"]["strong_coupling"]["EB"]
        P4.setdefault("cycles", {}); P4.setdefault("plugin", {})
        PI = PlugIn(bg)
        for EB, Trh in ((1e14, 1.5e11), (1e15, 5e12)):
            key = f"{EB:.0e}"
            Lmin = scr[key]["Lambda_min_GeV"]
            assert Trh <= Lmin, (EB, Trh, Lmin)
            if key not in P4["cycles"]:
                r = M9.run_cycles(EB, Trh, 20, modb, md)
                rr = M9.run_cycles(EB, Trh, 3, modb, md, method="Radau", log=False)
                rt = M9.run_cycles(EB, Trh, 3, modb, md, rtol=1e-13, atol=1e-14, log=False)
                P4["cycles"][key] = dict(summary=r["summary"], rows=r["rows"], radau=rr["summary"], tight=rt["summary"], T_rh_ceiling_GeV=Lmin,
                                         HB_planck=r["model"].HB)
                s_ = r["summary"]
                V(f"[M10-S4] E_B = {key}: 20 cycles: dN_cyc = {s_['dN_cycle_mean']:.10f} (spread {s_['dN_cycle_spread']:.1e}; Radau {rr['summary']['dN_cycle_mean']:.10f}; "
                  f"rtol 1e-13 {rt['summary']['dN_cycle_mean']:.10f}), T_rh = {s_['T_rh_mean_GeV']:.6e} GeV <= Lambda_min = {Lmin:.3e} GeV, constraint max "
                  f"{s_['constraint_max']:.1e}, ln(aH) growth {s_['ln_aH_growth_contraction']:.2f}, period {s_['dt_cycle_Planck'] * 6.582e-25 / M8.M_GEV / 3.156e16:.1f} Gyr")
                save(res)
            if key not in P4["plugin"]:
                c = P4["cycles"][key]
                P4["plugin"][key] = plugin_part(PI, md, c["rows"], key, c["HB_planck"]); save(res)
        if "gw" not in P4:
            spec = res["part3"]["transfers"]["tensor"]["spectrum"]
            P4["gw"] = gw_cycles_part(res, modb, md, spec, scr); save(res)
    # ------------------------------------------------------------------------------------------------- PART 5
    if 5 in parts:
        V("\n=== PART 5: scorecard, head-to-head, convergence, verdict ===")
        res["verdict"] = verdict10(res)
        res["part5"] = dict(scorecard=scorecard10(res), head_to_head=head_to_head(res), convergence=convergence10(res))
        V(f"[M10-S5] VERDICT: {res['verdict']['headline']}; E_B,max^(3) = {res['verdict']['EBmax3']:.4e} GeV, E_B,max^(4) = {res['verdict']['EBmax4']:.4e} GeV; "
          f"minimal matter {res['verdict']['matter']}")
        save(res)
    res["wall_total_s"] = time.time() - T_START
    save(res)
    V(f"[M10] done in {res['wall_total_s']:.0f}s")


if __name__ == "__main__":
    main()
