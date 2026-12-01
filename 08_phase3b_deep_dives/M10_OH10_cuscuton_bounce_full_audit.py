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
        return mp.quad(lambda s: 3 * self.fmu(s) * self.fH(s), [-40, min(-10, x), x]) if x > -40 else mp.mpf(0)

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


def derive_quartic(kint, nmax=4, tag=""):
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
    L0 = onshell(Ls.subs(zero).doit(), zt)
    piece = {}
    for P1, P2 in pairings:
        E1 = [EL(Ls, u_) for u_ in U[P1]]
        E2 = [EL(Ls, u_) for u_ in U[P2]]
        for e_ in E1 + E2:
            assert not any(d.expr in allU for d in e_.atoms(sp.Derivative)), "pair-field derivatives in a second-order constraint"
        Mm = sp.Matrix(3, 3, lambda i, j: sp.expand(sp.diff(E1[i], U[P2][j])))
        Mt = sp.Matrix(3, 3, lambda i, j: sp.expand(sp.diff(E2[i], U[P1][j])))
        assert sp.simplify(Mm - Mt.T) == sp.zeros(3, 3)
        J2 = [onshell(e_.subs(zero).doit(), zt) for e_ in E1]
        J1 = [onshell(e_.subs(zero).doit(), zt) for e_ in E2]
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
        GSc = sp.simplify(to_syms(Q["GS"], k)); FSc = sp.simplify(to_syms(Q["FS"], k))
        ex["GM"] = sp.simplify(3 * HSYM[0] + Dsym(GSc) / GSc)
        ex["OM"] = sp.simplify(FSc * KS**2 / (AA**2 * GSc))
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
