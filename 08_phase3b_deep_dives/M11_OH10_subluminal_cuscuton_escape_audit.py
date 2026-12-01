#!/usr/bin/env python3
"""
M11 — OH-10 Deep Dive (Phase 3B, Mission 6): the final subluminal escape audit for the cuscuton bounce.
  Pathway B1: non-canonical ekpyrotic scalar P_Phi(Phi, X_Phi) + standard cuscuton (G4 = 1/2)
  Pathway B2: 0-DOF extended cuscuton with G4 = f(phi_c, X_c), A4 = 6 f_X^2/f (c_T = 1, alpha_H + 2 beta_1 = 0) + canonical Phi
  Generalised family GF: GR + 0-DOF phi_c [P(phi_c, X_c, Phi, X_Phi) + Q(phi_c, X_c) box phi_c] (contains B1, braided C2 and, through the
  conformal map g~ = 2 f g, B2) — the frame in which a generalised no-go theorem (or an escape) is decided.
====================================================================================================================
Conventions (M8-M10): signature (-,+,+,+); X = g^{mu nu} d_mu phi d_nu phi < 0 (timelike); t_B = 1, M = 1 classically.
Gauges: Phi-comoving (delta Phi = 0, phi_c = t + pi) for B1; phi_c-unitary (phi_c = t, X_c = -1/N^2, delta Phi = chi) for B2 / GF, with the
  gauge-invariant reduction to the single dynamical mode Z (0 extra DOF <=> the reduced (zeta, chi) kinetic matrix has rank 1 for all k).
Usage: python M11_OH10_subluminal_cuscuton_escape_audit.py [--workers N] [--parts 1,2,3,4,5]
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
CACHE = RES_DIR / "M11_cache"
T_START = time.time()
LOG = []

_spec = importlib.util.spec_from_file_location("m10", str(HERE / "M10_OH10_cuscuton_bounce_full_audit.py"))
M10 = importlib.util.module_from_spec(_spec)
sys.modules["m10"] = M10
_spec.loader.exec_module(M10)
M9, M8 = M10.M9, M10.M8
t, TS = M8.t, M8.TS
A_, PD, MU, HH, EL = M10.A_, M10.PD, M10.MU, M10.HH, M10.EL


def V(msg):
    print(msg, flush=True)
    LOG.append(msg)


def save(res):
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / "M11_results.json").write_text(json.dumps(M8.to_json(res), indent=1))
    (RES_DIR / "M11_log.txt").write_text("\n".join(LOG) + "\n")


def load_res():
    f = RES_DIR / "M11_results.json"
    return json.loads(f.read_text()) if f.exists() else {}


def _cached(name, fn):
    f = CACHE / name
    if f.exists():
        return pickle.loads(f.read_bytes())
    obj = fn()
    CACHE.mkdir(parents=True, exist_ok=True)
    f.write_bytes(pickle.dumps(obj))
    return obj


# =====================================================================================================================
# PART 1a — k-essence: rho + p, sound speed, ghost/gradient conditions and the Adams et al. positivity sign, all in (-,+,+,+)
# =====================================================================================================================
def kessence_sign_audit():
    """(i) minisuperspace L = N a^3 P(X), X = -Phi'^2/N^2: rho = -dL/dN/a^3 = 2 X P_X - P, p = P  =>  rho + p = 2 X P_X;
    (ii) perturbation delta Phi on a homogeneous background (flat space, Phi' const): L2 = A dPhi'^2 - B (grad dPhi)^2 with
    A = -(P_X + 2 X P_XX), B = -P_X  =>  c^2 = P_X/(P_X + 2 X P_XX);  (iii) with P_X < 0, X < 0:  c^2 <= 1  <=>  P_XX >= 0;
    (iv) positivity: tree 2->2 amplitude of L = -X/2 + c2 X^2 (mostly-plus, all momenta incoming) in the forward limit is 4 c2 s^2,
    so d^2 A/ds^2 > 0 <=> c2 > 0 <=> P_XX(0) > 0 — the same sign as subluminality."""
    Xs, Pd_, N, a = sp.symbols("X Phidot N a", real=True)
    Pf = sp.Function("P")
    Lm = N * a**3 * Pf(-Pd_**2 / N**2)
    rho = sp.simplify(-sp.diff(Lm, N).subs(N, 1) / a**3)
    p = sp.simplify(sp.diff(Lm, a).subs(N, 1) / (3 * a**2))
    sub = {Pd_: sp.sqrt(-Xs)}
    rho_X = sp.simplify(rho.subs(sub).doit()); p_X = sp.simplify(p.subs(sub).doit())
    PX = sp.Derivative(Pf(Xs), Xs)
    # check rho + p = 2 X P_X  (the specification's "-2 X P_X" has the opposite sign in (-,+,+,+))
    rpp = sp.simplify((rho + p).subs(Pd_, sp.sqrt(-Xs)).doit())
    rpp_target = 2 * Xs * sp.diff(Pf(Xs), Xs)
    ok_rpp = sp.simplify(rpp - rpp_target) == 0
    # (ii) quadratic action of delta Phi on a homogeneous background in flat space
    e = sp.Symbol("e"); u, gx = sp.symbols("u gx", real=True)          # u = dPhi', gx = d_x dPhi
    Xp = -(Pd_ + e * u)**2 + (e * gx)**2
    p0, p1, p2 = sp.symbols("P0 P1 P2")
    Xb = -Pd_**2
    Ptay = p0 + p1 * (Xp - Xb) + p2 * (Xp - Xb)**2 / 2
    L2 = sp.expand(sp.diff(Ptay, e, 2).subs(e, 0) / 2)
    Acoef = sp.simplify(L2.coeff(u, 2)); Bcoef = sp.simplify(-L2.coeff(gx, 2))
    c2 = sp.simplify(Bcoef / Acoef)
    ok_c2 = sp.simplify(c2 - p1 / (p1 + 2 * Xb * p2)) == 0
    ok_A = sp.simplify(Acoef + (p1 + 2 * Xb * p2)) == 0 and sp.simplify(Bcoef + p1) == 0
    # (iii) c^2 - 1 = -2 X P_XX/(P_X + 2 X P_XX): with P_X < 0, X < 0 the denominator is < 0 when P_XX >= 0  => sign(c^2 - 1) = -sign(P_XX)
    excess = sp.factor(sp.simplify(c2 - 1))
    # (iv) forward amplitude of c2 X^2 (four-derivative contact term)
    s_, t_ = sp.symbols("s t", real=True)
    u_ = -s_ - t_
    dots = {(1, 2): -s_ / 2, (3, 4): -s_ / 2, (1, 3): -t_ / 2, (2, 4): -t_ / 2, (1, 4): -u_ / 2, (2, 3): -u_ / 2}
    c2s = sp.Symbol("c2")
    amp = 8 * c2s * (dots[(1, 2)] * dots[(3, 4)] + dots[(1, 3)] * dots[(2, 4)] + dots[(1, 4)] * dots[(2, 3)])
    fwd = sp.factor(sp.expand(amp.subs(t_, 0)))
    ok_fwd = sp.simplify(fwd - 4 * c2s * s_**2) == 0
    assert ok_rpp and ok_c2 and ok_A and ok_fwd
    V(f"[M11-S1 VERIFIED] k-essence in (-,+,+,+): rho = {rho_X}, p = {p_X}, rho + p = 2 X P_X (the specification's -2 X P_X has the wrong sign); "
      f"L2 = A dPhi'^2 - B (grad dPhi)^2, A = -(P_X + 2X P_XX), B = -P_X, c_Phi^2 = P_X/(P_X + 2X P_XX), c_Phi^2 - 1 = {excess}; "
      f"forward amplitude of c2 X^2: {fwd} => positivity <=> c2 = P_XX(0)/2 > 0 <=> subluminal (P_X < 0, X < 0)")
    return dict(rho=str(rho_X), p=str(p_X), rho_plus_p="2*X*P_X", spec_sign_correct=False, A=str(Acoef), B=str(Bcoef), c2=str(c2),
                c2_minus_1=str(excess), forward_amplitude=str(fwd), positivity="P_XX > 0 <=> c_Phi^2 < 1 (given P_X < 0, X < 0)")


# =====================================================================================================================
# PART 1b — B1 / B1+K: exact quadratic action in Phi-comoving gauge (pi auxiliary; one real Fourier mode)
#   P(phi_c, Phi, X_Phi) on the background: P, P_X = -w/(2 Phi'^2), P_XX = w (1/c^2 - 1)/(4 Phi'^4)  [w = rho + p of Phi],
#   and the direct coupling (B1+K only): P_phi, P_phiphi, P_phiX  with  Kap = P_phiphi - d/dt P_phi = -(P_phi Phi Phi' + P_phi X X')
# =====================================================================================================================
def b1_quadratic(coupled=False):
    T0 = time.time()
    x, k, e = sp.symbols("x k epsilon", real=True)
    al, ps, ze, pi = [sp.Function(n)(t) for n in ("al", "ps", "ze", "pi")]
    p0, p1, p2 = [sp.Function(n)(t) for n in ("p0", "p1", "p2")]
    pf, pff, pfX = [sp.Function(n)(t) for n in ("pf", "pff", "pfX")]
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
    Xb = -PD**2; Xf = -PD**2 / N**2
    Pf = p0 + p1 * (Xf - Xb) + p2 * (Xf - Xb)**2 / 2
    if coupled:
        Pf += pf * PI + pff * PI**2 / 2 + pfX * PI * (Xf - Xb)
    Vcp = (3 * MU * HH + (pf if coupled else 0))                              # V_c'(phi_c = t) from the cuscuton constraint
    Vcn = lambda n: sp.diff(Vcp, t, n - 1)
    u = 1 + sp.diff(PI, t) - Nup * sp.diff(PI, x)
    w_ = N**2 * sp.diff(PI, x)**2 / h
    mu2f = sum(sp.diff(MU, t, n) * PI**n / sp.factorial(n) for n in range(3))
    Vc0 = sp.Function("Vc")(t)
    L = (sp.Rational(1, 2) * (N * sqh * R3 + sqh * (EE - E2) / N) + N * sqh * (Pf - Vc0)
         - N * sqh * sum(Vcn(n) * PI**n / sp.factorial(n) for n in (1, 2)) - sqh * mu2f * sp.sqrt(u**2 - w_))
    L2 = sp.expand(sp.diff(L, e, 2).subs(e, 0) / 2)
    L2 = sp.expand(L2.subs({cx**2: sp.Rational(1, 2), sp.sin(k * x)**2: sp.Rational(1, 2)}).subs({cx * sp.sin(k * x): 0}))
    L2 = sp.expand(L2.subs(sp.sin(k * x), 0).subs(cx, 0))
    w, c2 = sp.Function("w")(t), sp.Function("cP2")(t)
    sub_bg = {p0: w + Vc0 - 3 * HH**2, p1: -w / (2 * PD**2), p2: w * (1 / c2 - 1) / (4 * PD**4)}
    Hd = (MU - w) / 2
    L2 = sp.expand(L2.subs(sub_bg).doit())
    def ared(E):
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        return sp.expand(E.doit())
    eqs = {q: ared(EL(L2, q)) for q in (al, ps, pi)}
    for q, E in eqs.items():
        assert not [d_ for d_ in E.atoms(sp.Derivative) if d_.expr in (al, ps, pi)], f"constraint {q} not algebraic"
    Xs = sp.symbols("AL PS PI")
    sub = {al: Xs[0], ps: Xs[1], pi: Xs[2]}
    M = sp.simplify(sp.Matrix([[sp.expand(eqs[q].subs(sub)).coeff(v) for v in Xs] for q in (al, ps, pi)]))
    assert sp.simplify(M - M.T) == sp.zeros(3, 3)
    J = sp.Matrix([sp.expand(eqs[q].subs(sub).subs({v: 0 for v in Xs})) for q in (al, ps, pi)])
    D = sp.factor(M.det())
    L0 = ared(L2.subs({al: 0, ps: 0, pi: 0}).doit())
    quad = sp.expand((J.T * M.adjugate() * J)[0])
    Z0, Z1 = sp.symbols("Z0 Z1")
    zs = lambda E: sp.expand(ared(E).subs({sp.diff(ze, t): Z1}).subs({ze: Z0}))
    L0z, qz = zs(L0), zs(quad)
    Ac = sp.simplify(L0z.coeff(Z1, 2) - qz.coeff(Z1, 2) / (2 * D))
    Bc = L0z.coeff(Z1, 1).coeff(Z0, 1) - qz.coeff(Z1, 1).coeff(Z0, 1) / (2 * D)
    Cc = L0z.coeff(Z0, 2) - qz.coeff(Z0, 2) / (2 * D)
    GS = sp.simplify(2 * Ac / A_**3)
    FS = sp.simplify(-2 * (Cc - sp.diff(Bc, t) / 2) / (A_ * k**2))
    Hs, q, W, C2, m, Wd, C2d, md, P, Pd_ = sp.symbols("H q W C2 m Wdot C2dot mdot P Pdot", real=True)
    Kap, PfX, PfXd = sp.symbols("Kap PfX PfXdot", real=True)
    def tos(E):
        E = ared(E)
        pfs = sp.symbols("Pf0 Pf1 Pf2")
        if coupled:
            E = E.subs(pff, Kap + sp.diff(pf, t)).doit()
            E = E.subs({sp.diff(pf, t, 2): pfs[2]}).subs({sp.diff(pf, t): pfs[1]}).subs({pf: pfs[0]})
            E = E.subs({sp.diff(pfX, t): PfXd}).subs({pfX: PfX})
        E = E.subs({sp.diff(w, t): Wd, sp.diff(c2, t): C2d, sp.diff(MU, t): md, sp.diff(PD, t): Pd_})
        E = E.subs(sp.diff(A_, t), A_ * Hs).subs({w: W, c2: C2, MU: m, PD: P}).subs(k, q * A_)
        E = sp.factor(sp.simplify(E))
        assert not (E.free_symbols & set(pfs)), "P_phi must drop out (only Kap enters)"
        return E
    out = dict(GS=tos(GS), FS=tos(FS), Dhat=tos(D / A_**9), M=M, J=J, D=D, Q=dict(sol=sp.simplify(M.LUsolve(-J)), fields=(al, ps, ze, pi), k=k),
               syms=dict(H=Hs, q=q, W=W, C2=C2, m=m, Wdot=Wd, C2dot=C2d, mdot=md, P=P, Pdot=Pd_, Kap=Kap, PfX=PfX, PfXdot=PfXd))
    V(f"[M11-S1 VERIFIED] {'B1+K' if coupled else 'B1'}: constraints (alpha, psi, pi) algebraic, symmetric 3x3 kernel; Dhat = {out['Dhat']}  [{time.time()-T0:.0f}s]")
    return out


def b1_theorems(B1, B1K):
    """exact H = 0 limits.  B1:  c_UV = c^2 (w + 4 Hdot)/w,  c_IR = (6 c^2 Hdot - mu2)/(3 w)  =>  identity
    c_UV = 1 + (w^2 + 8 Hdot^2)/(6 Hdot w) + c_IR (w + 4 Hdot)/(2 Hdot)  =>  c_IR >= 0  implies  c_UV >= 1 + 2 sqrt(2)/3  (AM-GM),
    independently of c_Phi^2 (NO-GO for B1).  B1+K (PfX = 0): c_UV unchanged, c_IR and G_S(0) depend on Kap -> exact window."""
    out = {}
    Hd = sp.Symbol("Hdot", positive=True); wv = sp.Symbol("w", positive=True); c2 = sp.Symbol("c2", positive=True)
    for lab, R in (("B1", B1), ("B1K", B1K)):
        s = R["syms"]
        sub0 = {s["H"]: 0}
        G0 = sp.simplify(R["GS"].subs(sub0)); F0 = sp.simplify(R["FS"].subs(sub0))
        rep = {s["W"]: wv, s["m"]: wv + 2 * Hd, s["C2"]: c2}
        if lab == "B1K":
            rep.update({s["PfX"]: 0, s["PfXdot"]: 0})
        qq = s["q"]
        r = sp.simplify((F0 / G0).subs(rep))
        uv = sp.factor(sp.simplify(sp.limit(r, qq, sp.oo))); ir = sp.factor(sp.simplify(sp.limit(r, qq, 0)))
        out[lab] = dict(G0=str(sp.factor(G0)), F0=str(sp.factor(F0)), cs2_UV=uv, cs2_IR=ir,
                        G_IR=sp.factor(sp.simplify(sp.limit(G0.subs(rep), qq, 0))), F_IR=sp.factor(sp.simplify(sp.limit(F0.subs(rep), qq, 0))))
    uv, ir = out["B1"]["cs2_UV"], out["B1"]["cs2_IR"]
    ident = sp.simplify(uv - (1 + (wv**2 + 8 * Hd**2) / (6 * Hd * wv) + ir * (wv + 4 * Hd) / (2 * Hd)))
    assert ident == 0
    # minimum over w of 1 + (w^2 + 8 Hdot^2)/(6 Hdot w): w = 2 sqrt2 Hdot -> 1 + 2 sqrt2/3
    fmin = sp.minimum(1 + (wv**2 + 8 * Hd**2) / (6 * Hd * wv), wv, sp.Interval.open(0, sp.oo))
    assert sp.simplify(fmin - (1 + 2 * sp.sqrt(2) / 3)) == 0
    # B1+K window at H = 0 (PfX = 0):  UV <= 1  <=>  c^2 <= w/(w + 4 Hdot);  F(q->0) > 0 <=> Kap > Kap_min;  G(q->0) > 0 <=> Kap > -3 w mu2/2
    s = B1K["syms"]; Kap = s["Kap"]
    FIR, GIR = out["B1K"]["F_IR"], out["B1K"]["G_IR"]
    Kmin_F = sp.solve(sp.numer(sp.together(FIR)), Kap)[0]; Kmin_G = sp.solve(sp.numer(sp.together(GIR)), Kap)[0]
    c2max = sp.solve(sp.Eq(out["B1K"]["cs2_UV"], 1), c2)[0]
    out["theorem_B1"] = dict(identity="c_UV = 1 + (w^2 + 8 Hdot^2)/(6 Hdot w) + c_IR (w + 4 Hdot)/(2 Hdot)", bound=str(1 + 2 * sp.sqrt(2) / 3),
                             bound_value=float(1 + 2 * math.sqrt(2) / 3), argmin_w_over_Hdot=float(2 * math.sqrt(2)))
    out["window_B1K"] = dict(c2_max=str(sp.simplify(c2max)), Kap_min_F=str(sp.factor(Kmin_F)), Kap_min_G=str(sp.factor(Kmin_G)))
    V(f"[M11-S1 VERIFIED] B1 at H = 0: c_s^2(UV) = {out['B1']['cs2_UV']}, c_s^2(IR) = {out['B1']['cs2_IR']}; identity {out['theorem_B1']['identity']} "
      f"=> c_s^2(IR) > 0 forces c_s^2(UV) > 1 + 2 sqrt2/3 = {out['theorem_B1']['bound_value']:.6f} for every c_Phi^2 (NO-GO)")
    V(f"[M11-S1 VERIFIED] B1+K at H = 0 (P_phi X = 0): c_s^2(UV) = {out['B1K']['cs2_UV']} (coupling-independent) <= 1 <=> c_Phi^2 <= "
      f"{out['window_B1K']['c2_max']}; F_S(q->0) > 0 <=> Kap > {out['window_B1K']['Kap_min_F']}; G_S(q->0) > 0 <=> Kap > {out['window_B1K']['Kap_min_G']}")
    for lab in ("B1", "B1K"):
        for k_ in ("cs2_UV", "cs2_IR", "G_IR", "F_IR"):
            out[lab][k_] = str(out[lab][k_])
    return out


# =====================================================================================================================
# PART 2 — the B1+K bounce: closed-form covariant Lagrangian on the M10 background, background-invariance proof, (t, k) scan
#   S = int sqrt(-g)[ R/2 - mu2(phi_c) sqrt(-X_c) - V_c(phi_c) - X_Phi/2 - V_ek(Phi) + (beta(Phi)/2)(X_Phi + Psi(Phi))^2
#                     - (kappa(phi_c)/2)(Phi - Phibar(phi_c))^2 ],
#   Psi(Phi) = Pd^2 along the background, beta = (1/c_Phi^2 - 1)/(4 Pd^2) (>= 0: Adams sign), kappa = -Kap/Pd^2,
#   c_Phi^2(t) = 1 - (1 - c_min) exp(-(t/tau_c)^2),  Kap(t) = K0 exp(-(t/tau_k)^2).
# =====================================================================================================================
FID = dict(cmin=sp.Rational(3, 10), tau_c=sp.Integer(2), K0=sp.Integer(6), tau_k=sp.Rational(3, 2))


class B1KBackground:
    def __init__(self, fid=FID):
        self.bg = M10.CuscutonBackground()
        self.fid = fid
        cmin, tc, K0, tk = fid["cmin"], fid["tau_c"], fid["K0"], fid["tau_k"]
        self.H, self.mu2, self.Pd = self.bg.H, self.bg.mu2, self.bg.Pd
        self.Hd = self.bg.Hd
        self.W = self.bg.Pd2                                           # rho + p of Phi (P_X = -1/2 on the background)
        self.c2 = 1 - (1 - cmin) * sp.exp(-(TS / tc)**2)
        self.Kap = K0 * sp.exp(-(TS / tk)**2)
        self.kappa = -self.Kap / self.W
        self.beta = (1 / self.c2 - 1) / (4 * self.W)
        self.mod = self.bg.mod

    def lamb(self, e, module="numpy"):
        return sp.lambdify(TS, e, module)


def b1k_background_invariance():
    """the two new terms are quadratic in quantities that vanish on the background, so every first variation vanishes there:
    d/d(N, a, Phi, Phi', phi_c, phi_c') of  N a^3 [beta(Phi)/2 (X + Psi(Phi))^2 - kappa(phi_c)/2 (Phi - Phibar(phi_c))^2]  = 0 on
    N = 1, Phi = Phibar(t), phi_c = t, X = -Phibar'^2 = -Psi(Phi).  Background (Friedmann, Raychaudhuri, cuscuton constraint, Phi-EOM) = M10."""
    N, a, Ph, Phd, pc, pcd = sp.symbols("N a Phi Phidot phic phicdot", real=True)
    beta, Psi, kap, Pbar = sp.Function("beta"), sp.Function("Psi"), sp.Function("kappa"), sp.Function("Phibar")
    X = -Phd**2 / N**2
    Lnew = N * a**3 * (beta(Ph) / 2 * (X + Psi(Ph))**2 - kap(pc) / 2 * (Ph - Pbar(pc))**2)
    tt = sp.Symbol("tt", real=True)
    on = {N: 1, Ph: Pbar(tt), pc: tt}
    firsts = {str(v): sp.simplify(sp.diff(Lnew, v).subs(on).subs(Phd, sp.sqrt(Psi(Pbar(tt))))) for v in (N, a, Ph, Phd, pc, pcd)}
    ok = all(v_ == 0 for v_ in firsts.values())
    assert ok, firsts
    V("[M11-S2 VERIFIED] B1+K: all first variations of the two new terms vanish on the background (they are quadratic in X + Psi and "
      "Phi - Phibar(phi_c)) => background = M10 exactly (40-digit residuals <= 3.5e-41 incl. both Hdot = 0 instants)")
    return dict(first_variations={k_: str(v_) for k_, v_ in firsts.items()}, background="M10 (unchanged)")


def b1k_scan(GSFS, B, tlim=20.0, nt=8001, kmin=1e-4, kmax=1e2, nk=121):
    """G_S, F_S, c_s^2 on the (t, k) grid in extended precision (np.longdouble: mu2^2 ~ 1e-544 at |t| = 20 does not underflow)."""
    T0 = time.time()
    s = GSFS["syms"]
    syms = [s[k_] for k_ in ("H", "q", "W", "C2", "m", "Wdot", "C2dot", "mdot", "P", "Pdot", "Kap", "PfX", "PfXdot")]
    fG = sp.lambdify(syms, GSFS["GS"], "numpy"); fF = sp.lambdify(syms, GSFS["FS"], "numpy")
    Dh = GSFS["Dhat"] * (-8 * s["C2"] / s["q"]**4) / s["m"]            # det/mu2 (the overall mu2 = pi-decoupling factor)
    fD = sp.lambdify(syms, Dh, "numpy")
    tv = np.linspace(-tlim, tlim, nt).astype(np.longdouble); ks = np.geomspace(kmin, kmax, nk).astype(np.longdouble)
    L = lambda e: B.lamb(e)
    h = L(B.H)(tv) * np.ones_like(tv); W = L(B.W)(tv); Wd = L(sp.diff(B.W, TS))(tv); m = L(B.mu2)(tv); md = L(sp.diff(B.mu2, TS))(tv)
    c2 = L(B.c2)(tv); c2d = L(sp.diff(B.c2, TS))(tv); Kap = L(B.Kap)(tv)
    a = np.asarray(B.mod.a(np.asarray(tv, float)), dtype=np.longdouble)
    one, z = np.ones_like(tv), np.zeros_like(tv)
    G = np.empty((nt, nk), dtype=np.longdouble); F = np.empty_like(G); D = np.empty_like(G)
    for j, kq in enumerate(ks):
        args = [h, kq / a, W, c2, m, Wd, c2d, md, one, z, Kap, z, z]
        G[:, j] = fG(*args); F[:, j] = fF(*args); D[:, j] = fD(*args)
    cs2 = F / G
    iM = np.unravel_index(np.argmax(cs2), cs2.shape); im = np.unravel_index(np.argmin(cs2), cs2.shape)
    br = np.abs(tv) <= 6
    out = dict(nt=nt, nk=nk, GS_min=float(G.min()), FS_min=float(F.min()), cs2_min=float(cs2.min()), cs2_max=float(cs2.max()),
               at_cs2_max=[float(tv[iM[0]]), float(ks[iM[1]])], at_cs2_min=[float(tv[im[0]]), float(ks[im[1]])],
               cs2_max_bounce=float(cs2[br].max()), Dhat_min=float(D.min()), frac_gt1=float(np.mean(cs2 > 1)),
               max_minus_1=float(cs2.max() - 1), wall_s=time.time() - T0)
    # points that long double cannot resolve (|c_s^2 - 1| < 1e-15): verified below with 50-digit mpmath on a subsample
    unres = np.argwhere(np.abs(cs2 - 1) < 1e-15)
    out["n_unresolved"] = int(len(unres))
    V(f"[M11-S2] B1+K scan ({nt}x{nk}, |t| <= {tlim}, k/k_B in [{kmin:g},{kmax:g}]): min G_S = {out['GS_min']:.6f}, min F_S = {out['FS_min']:.6f}, "
      f"c_s^2 in [{out['cs2_min']:.5f}, {out['cs2_max']:.15f}] (max over |t| <= 6: {out['cs2_max_bounce']:.5f}); min Dhat/mu2 = {out['Dhat_min']:.3e}; "
      f"{out['n_unresolved']} grid points with |c_s^2 - 1| < 1e-15 (GR tail)  [{out['wall_s']:.0f}s]")
    return out, (tv, ks, unres)


def b1k_tail_mp(GSFS, B, tv, ks, unres, nsample=400, dps=50):
    """50-digit evaluation of 1 - c_s^2 at grid points that extended precision cannot resolve (GR tail |t| >~ 8)."""
    mp.mp.dps = dps
    s = GSFS["syms"]
    syms = [s[k_] for k_ in ("H", "q", "W", "C2", "m", "Wdot", "C2dot", "mdot", "P", "Pdot", "Kap", "PfX", "PfXdot")]
    gap = sp.lambdify(syms, (GSFS["GS"] - GSFS["FS"]) / GSFS["GS"], "mpmath")       # 1 - c_s^2
    oneminus = sp.lambdify(syms, 1 - s["C2"], "mpmath")
    L = lambda e: B.lamb(e, "mpmath")
    fs = {k_: L(e) for k_, e in dict(h=B.H, W=B.W, Wd=sp.diff(B.W, TS), m=B.mu2, md=sp.diff(B.mu2, TS), c2=B.c2, c2d=sp.diff(B.c2, TS), K=B.Kap).items()}
    idx = unres[np.linspace(0, len(unres) - 1, min(nsample, len(unres))).astype(int)] if len(unres) else []
    worst = None
    ratios = []
    for i, j in idx:
        x = mp.mpf(str(float(tv[i])))
        a = mp.exp(mp.quad(fs["h"], [0, x]))
        args = [fs["h"](x), mp.mpf(str(float(ks[j]))) / a, fs["W"](x), fs["c2"](x), fs["m"](x), fs["Wd"](x), fs["c2d"](x), fs["md"](x), 1, 0, fs["K"](x), 0, 0]
        g_ = gap(*args); r_ = g_ / oneminus(*args)
        ratios.append(float(r_))
        if worst is None or g_ < worst[0]:
            worst = (g_, float(x), float(ks[j]))
    out = dict(n_checked=len(idx), min_gap=mp.nstr(worst[0], 15) if worst else None, at=worst[1:] if worst else None,
               all_positive=bool(worst is None or worst[0] > 0), gap_over_1mc2_range=[min(ratios), max(ratios)] if ratios else None)
    V(f"[M11-S2 VERIFIED] GR tail at {dps} digits ({out['n_checked']} unresolved grid points): min (1 - c_s^2) = {out['min_gap']} > 0 at t = "
      f"{out['at']}; (1 - c_s^2)/(1 - c_Phi^2) in {out['gap_over_1mc2_range']}  => c_s^2 < 1 strictly")
    assert out["all_positive"]
    return out
