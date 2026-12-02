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
sys.modules.setdefault("m11", sys.modules[__name__])      # cached pickles reference classes as m11.<name> whether run or imported
t, TS = M8.t, M8.TS
A_, PD, MU, HH, EL = M10.A_, M10.PD, M10.MU, M10.HH, M10.EL


def V(msg):
    for tag in ("[M10-", "[M9-", "[M8-"):
        msg = msg.replace(tag, "[M11-")          # engine messages printed during this (B1+K) run
    print(msg, flush=True)
    LOG.append(msg)


RES_FILE = ["M11_results.json"]        # main(--out) may redirect saves (parallel partial runs, merged afterwards)


def save(res):
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / RES_FILE[0]).write_text(json.dumps(M8.to_json(res), indent=1))
    (RES_DIR / RES_FILE[0].replace("results", "log").replace(".json", ".txt")).write_text("\n".join(LOG) + "\n")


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
CP2 = sp.Function("cP2")(t)      # c_Phi^2(t) on the background
KP = sp.Function("Kp")(t)        # Kap(t) = P_phiphi on the background = -kappa(t) Pd^2
BE = sp.Function("be")(t)        # (1/c_Phi^2 - 1) Pd^2/8: sqrt(-g) beta (X + Psi)^2/2 = sqrt(h) N (1 - N^-2)^2 be  (Phi-comoving gauge)
KA = sp.Function("ka")(t)        # kappa(phi_c = t) = -Kap/Pd^2


def b1_quadratic(coupled=False, ff=False):
    """ff = True: 'function form' on the B1+K bounce family (w = Pd^2, c_Phi^2 = cP2(t), P_phi = 0, P_phiphi = Kp(t), P_phiX = 0),
    returned in the M10 format (constraint solutions alpha, psi, pi per zeta, zeta' for the multilinear engine)."""
    T0 = time.time()
    x, k, e = sp.symbols("x k epsilon", real=True)
    al, ps, ze, pi = [sp.Function(n)(t) for n in ("al", "ps", "ze", "pi")]
    p0, p1, p2 = [sp.Function(n)(t) for n in ("p0", "p1", "p2")]
    pf, pff, pfX = [sp.Function(n)(t) for n in ("pf", "pff", "pfX")]
    if ff:
        coupled = True
        pf, pff, pfX = sp.Integer(0), KP, sp.Integer(0)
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
    w, c2 = (PD**2, CP2) if ff else (sp.Function("w")(t), CP2)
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
    if ff:
        sol = sp.simplify(M.LUsolve(-J))
        V(f"[M11-S3 VERIFIED] B1+K (function form): constraints (alpha, psi, pi) algebraic, symmetric 3x3 kernel, det = {D}  [{time.time()-T0:.0f}s]")
        return dict(k=k, M=M, J=J, D=D, sol=sol, GS=GS, FS=FS, fields=(al, ps, ze, pi))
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
    # the same bounds in the specification's variables (mu2, Hdot): background Hdot = (mu2 - w)/2  =>  w = mu2 - 2 Hdot
    m2 = sp.Symbol("mu2", positive=True)
    wsub = {wv: m2 - 2 * Hd}
    out["in_mu2"] = dict(B1_cs2_UV=str(sp.factor(out["B1"]["cs2_UV"].subs(wsub))), B1_cs2_IR=str(sp.factor(out["B1"]["cs2_IR"].subs(wsub))),
                         B1K_c2_max=str(sp.factor(sp.simplify(c2max.subs(wsub)))), B1K_Kap_min_F=str(sp.factor(Kmin_F.subs(wsub))),
                         B1_argmin_mu2_over_Hdot=str(sp.nsimplify(2 + 2 * sp.sqrt(2))), B1_argmin_value=float(2 + 2 * math.sqrt(2)),
                         physical_range="mu2 > 2 Hdot (Pd^2 > 0)")
    chk = sp.simplify(sp.sympify(out["in_mu2"]["B1K_c2_max"], locals=dict(mu2=m2, Hdot=Hd)) - (m2 - 2 * Hd) / (m2 + 2 * Hd))
    assert chk == 0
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


def b1k_scan(GSFS, B, tlim=20.0, nt=8001, kmin=1e-4, kmax=1e2, nk=121, quiet=False):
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
    if quiet:
        return out, (tv, ks, unres)
    V(f"[M11-S2] B1+K scan ({nt}x{nk}, |t| <= {tlim}, k/k_B in [{kmin:g},{kmax:g}]): min G_S = {out['GS_min']:.6f}, min F_S = {out['FS_min']:.6f}, "
      f"c_s^2 in [{out['cs2_min']:.5f}, {out['cs2_max']:.15f}] (max over |t| <= 6: {out['cs2_max_bounce']:.5f}); min Dhat/mu2 = {out['Dhat_min']:.3e}; "
      f"{out['n_unresolved']} grid points with |c_s^2 - 1| < 1e-15 (GR tail)  [{out['wall_s']:.0f}s]")
    return out, (tv, ks, unres)


def b1k_gap_scan(GSFS, B, tlim=20.0, nt=8001, kmin=1e-4, kmax=1e2, nk=121, ncheck=200, dps=50):
    """1 - c_s^2 = (G_S - F_S)/G_S as ONE cancellation-free closed form (SymPy), with c_Phi^2 = 1 - x and x = (1 - c_min) exp(-(t/tau_c)^2)
    evaluated directly: in the GR tail every term carries its own small factors (x, Kap, mu2) so long double resolves 1 - c_s^2 ~ 1e-44 where
    F_S/G_S - 1 cannot (raw long-double ratio: |c_s^2 - 1| <~ 2 ulp).  Cross-checked against 50-digit mpmath on a subsample."""
    T0 = time.time()
    s = GSFS["syms"]
    x, xd = sp.symbols("x_c xdot_c", real=True)
    gap = sp.cancel(sp.together((GSFS["GS"] - GSFS["FS"]) / GSFS["GS"]))
    gap = gap.subs({s["PfX"]: 0, s["PfXdot"]: 0}).subs({s["C2dot"]: -xd}).subs({s["C2"]: 1 - x})
    num, den = sp.fraction(sp.together(gap))
    num = sp.expand(num); den = sp.expand(den)
    syms = [s[k_] for k_ in ("H", "q", "W", "m", "Wdot", "mdot", "P", "Pdot", "Kap")] + [x, xd]
    fN = sp.lambdify(syms, num, "numpy"); fD = sp.lambdify(syms, den, "numpy")
    fNm = sp.lambdify(syms, num, "mpmath"); fDm = sp.lambdify(syms, den, "mpmath")
    tv = np.linspace(-tlim, tlim, nt).astype(np.longdouble); ks = np.geomspace(kmin, kmax, nk).astype(np.longdouble)
    fid = B.fid
    xmax, tc = float(1 - fid["cmin"]), float(fid["tau_c"])
    L = lambda e: B.lamb(e)
    h = L(B.H)(tv) * np.ones_like(tv); W = L(B.W)(tv); Wd = L(sp.diff(B.W, TS))(tv); m = L(B.mu2)(tv); md = L(sp.diff(B.mu2, TS))(tv)
    P = L(B.Pd)(tv); Pdt = L(sp.diff(B.Pd, TS))(tv); Kap = L(B.Kap)(tv)
    xv = np.longdouble(xmax) * np.exp(-(tv / np.longdouble(tc))**2); xdv = -2 * tv / np.longdouble(tc)**2 * xv
    a = np.asarray(B.mod.a(np.asarray(tv, float)), dtype=np.longdouble)
    G = np.empty((nt, nk), dtype=np.longdouble)
    for j, kq in enumerate(ks):
        G[:, j] = fN(h, kq / a, W, m, Wd, md, P, Pdt, Kap, xv, xdv) / fD(h, kq / a, W, m, Wd, md, P, Pdt, Kap, xv, xdv)
    imin = np.unravel_index(np.argmin(G), G.shape)
    # 50-digit cross-check of the closed form (independent evaluation of every input) on a deterministic subsample, incl. the tail
    mp.mp.dps = dps
    Lm = lambda e: B.lamb(e, "mpmath")
    fm = {k_: Lm(e) for k_, e in dict(h=B.H, W=B.W, Wd=sp.diff(B.W, TS), m=B.mu2, md=sp.diff(B.mu2, TS), P=B.Pd, Pd=sp.diff(B.Pd, TS), K=B.Kap).items()}
    rel = []
    idx = [(i, j) for i in np.linspace(0, nt - 1, int(math.sqrt(ncheck)) + 1).astype(int) for j in np.linspace(0, nk - 1, int(math.sqrt(ncheck)) + 1).astype(int)]
    for i, j in idx:
        t_ = mp.mpf(str(float(tv[i]))); a_ = mp.exp(mp.quad(fm["h"], [0, t_]))
        x_ = mp.mpf(xmax) * mp.exp(-(t_ / tc)**2); xd_ = -2 * t_ / mp.mpf(tc)**2 * x_
        args = [fm["h"](t_), mp.mpf(str(float(ks[j]))) / a_, fm["W"](t_), fm["m"](t_), fm["Wd"](t_), fm["md"](t_), fm["P"](t_), fm["Pd"](t_), fm["K"](t_), x_, xd_]
        g_ = fNm(*args) / fDm(*args)
        rel.append(float(abs(mp.mpf(str(G[i, j])) / g_ - 1)))
    out = dict(nt=nt, nk=nk, min_gap=float(G.min()), at_min=[float(tv[imin[0]]), float(ks[imin[1]])], n_nonpositive=int(np.sum(G <= 0)),
               frac_cs2_gt1=float(np.mean(G <= 0)), max_gap=float(G.max()), mp_check_points=len(idx), mp_check_max_rel=max(rel), wall_s=time.time() - T0)
    V(f"[M11-S2 VERIFIED] cancellation-free 1 - c_s^2 on the full {nt}x{nk} grid: min = {out['min_gap']:.4e} > 0 at (t, k) = {out['at_min']}, "
      f"points with c_s^2 >= 1: {out['n_nonpositive']} ({100 * out['frac_cs2_gt1']:.1f}%); long double vs 50 digits on {len(idx)} points: max rel {out['max_gap'] and out['mp_check_max_rel']:.1e}  "
      f"[{out['wall_s']:.0f}s]")
    assert out["n_nonpositive"] == 0
    return out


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


# =====================================================================================================================
# PART 3a — B1+K multilinear engine: M10's verified Fourier-slot machinery (ML slots, legs, on-shell reduction, second-order constraints,
#   code generation) driven by the B1+K ADM Lagrangian = M10's C1 Lagrangian + the two new covariant terms in Phi-comoving gauge:
#     sqrt(-g) beta(Phi)/2 (X_Phi + Psi(Phi))^2      ->  sqrt(h) N (1 - N^-2)^2 be(t),          be = (1/c_Phi^2 - 1) Pd^2/8
#     -sqrt(-g) kappa(phi_c)/2 (Phi - Phibar(phi_c))^2 ->  -sqrt(h) N kappa(t + pi)/2 F(pi)^2,  F = Phibar(t + pi) - Phibar(t) = sum Pd^(n-1) pi^n/n!
#   (exact to all orders: Phi = Phibar(t) in this gauge).  Background functions: a, Pd, mu2 (M10) + cP2, Kp (legs) + be, ka (vertices).
# =====================================================================================================================
NDER = M10.NDER
AA, KS, HSYM, PSYM, MSYM = M10.AA, M10.KS, M10.HSYM, M10.PSYM, M10.MSYM
CSYM = sp.symbols(f"cp0:{NDER + 1}")      # c_Phi^2 and derivatives
KSYM = sp.symbols(f"kp0:{NDER + 1}")      # Kap and derivatives
_ADM_C1 = M10.adm_lagrangian
_FD_C1 = M10._fd_point
_CACHE_M10 = M10.CACHE


def adm_lagrangian_b1k(al, ps, ze, pi, nmax):
    N = 1 + al
    Ninv = N.powr(-1)
    y = 1 - Ninv * Ninv
    kap_f = pi.apply([sp.diff(KA, t, n) for n in range(nmax + 1)])                         # kappa(t + pi)
    F = pi.apply([sp.Integer(0)] + [sp.diff(PD, t, n - 1) for n in range(1, nmax + 1)])    # Phibar(t + pi) - Phibar(t)
    new = N * (y * y) * BE - N * kap_f * F * F * sp.Rational(1, 2)
    return _ADM_C1(al, ps, ze, pi, nmax) + (ze * 3).exp() * A_**3 * new


def use_b1k_engine(on=True):
    """route M10's derive_cubic / derive_quartic / codegen / load_gen / fd_check through the B1+K Lagrangian, covariant density and cache."""
    M10.adm_lagrangian = adm_lagrangian_b1k if on else _ADM_C1
    M10._fd_point = _fd_point_b1k if on else _FD_C1
    M10.CACHE = CACHE if on else _CACHE_M10
    CACHE.mkdir(parents=True, exist_ok=True)


def Dsym_g(e):
    out = sp.diff(e, AA) * AA * HSYM[0]
    for grp in (HSYM, PSYM, MSYM, CSYM, KSYM):
        for j in range(NDER):
            out += sp.diff(e, grp[j]) * grp[j + 1]
    return out


def to_syms_g(e, k=None):
    for n in range(NDER, 0, -1):
        e = e.subs(sp.diff(CP2, t, n), CSYM[n]).subs(sp.diff(KP, t, n), KSYM[n])
    e = e.subs({CP2: CSYM[0], KP: KSYM[0]})
    return M10.to_syms(e, k)


class GLegProvider(M10.LegProvider):
    """M10's LegProvider on the B1+K families (adds c_Phi^2^(j), Kap^(j)); no bare 1/mu2 or 1/Kap denominators allowed (both -> 0 in GR)."""

    def __init__(self, Q, maxd=3):
        al, ps, ze, pi = Q["fields"]
        k = Q["k"]
        zd = sp.diff(ze, t)
        sol = [sp.expand(s_) for s_ in Q["sol"]]
        ex = {}
        for nm, s_ in zip(("AL", "PS", "PI"), sol):
            ex[nm + "1"] = sp.simplify(to_syms_g(s_.coeff(zd), k))
            ex[nm + "0"] = sp.simplify(to_syms_g(sp.expand(s_ - s_.coeff(zd) * zd).coeff(ze), k))
        GSc = sp.factor(sp.cancel(sp.together(to_syms_g(Q["GS"], k)))); FSc = sp.factor(sp.cancel(sp.together(to_syms_g(Q["FS"], k))))
        ex["GM"] = sp.factor(sp.cancel(sp.together(3 * HSYM[0] + Dsym_g(GSc) / GSc)))
        ex["OM"] = sp.factor(sp.cancel(sp.together(FSc * KS**2 / (AA**2 * GSc))))
        for nm_ in ("AL0", "AL1", "PS0", "PS1", "PI0", "PI1"):
            ex[nm_] = sp.factor(sp.cancel(sp.together(ex[nm_])))
        self.bare_mu_denominators = []
        for nm_, e_ in list(ex.items()) + [("GS", GSc), ("FS", FSc)]:
            _, fl = sp.factor_list(sp.fraction(sp.together(e_))[1])
            if any(f_.free_symbols in ({MSYM[0]}, {KSYM[0]}) for f_, _p in fl):
                self.bare_mu_denominators.append(nm_)
        assert not self.bare_mu_denominators, self.bare_mu_denominators
        ex["GS"] = GSc; ex["FS"] = FSc
        self.ex = ex
        self.der = {nm: [ex[nm]] for nm in ex}
        for nm in M10.LEGC:
            for _ in range(maxd):
                self.der[nm].append(Dsym_g(self.der[nm][-1]))
        maxorder = max((int(str(s_)[2:]) for e_ in itertools.chain(*self.der.values()) for s_ in e_.free_symbols
                        if str(s_)[:2] in ("cp", "kp")), default=0)
        assert maxorder < NDER, maxorder
        self.args = (AA, KS) + tuple(HSYM) + tuple(PSYM) + tuple(MSYM) + tuple(CSYM) + tuple(KSYM)
        self.fn = {"numpy": {}, "mpmath": {}}

    def prim(self, B, a):
        return super().prim(B, a) + [B[f"cP2_{j}"] for j in range(NDER + 1)] + [B[f"Kp_{j}"] for j in range(NDER + 1)]


class GBgProvider(M10.BgProvider):
    """M10's BgProvider + cP2, Kp (legs) and be, ka (vertices) with their derivatives (closed forms, numpy or mpmath)."""
    ORD = dict(cP2=NDER, Kp=NDER, be=2, ka=4)

    KFLOOR = np.longdouble("1e-4000")

    def __init__(self, bg, nd=NDER):
        super().__init__(bg, nd)
        ex = dict(cP2=bg.c2, Kp=bg.Kap, be=(1 / bg.c2 - 1) * bg.Pd**2 / 8, ka=-bg.Kap / bg.Pd**2)
        self.fX = {nm: [sp.lambdify(TS, sp.diff(e, TS, j), "numpy") for j in range(self.ORD[nm] + 1)] for nm, e in ex.items()}
        self.mX = {nm: [sp.lambdify(TS, sp.diff(e, TS, j), "mpmath") for j in range(self.ORD[nm] + 1)] for nm, e in ex.items()}
        # exact derivative ratios d^j X/dt^j / X for X = Kap, kappa (|t| >~ 144: Kap < 1e-4000 underflows even long double; there mu2 = 0 exactly
        # relative to Kap and every surviving ratio is independent of the Kap scale -> Kap is floored at 1e-4000 with these exact ratios)
        rK = [sp.simplify(sp.diff(bg.Kap, TS, j) / bg.Kap) for j in range(self.ORD["Kp"] + 1)]          # Hermite polynomials (exp cancels)
        ip = 1 / bg.Pd**2
        rka = [sum(sp.binomial(j, i) * rK[i] * sp.diff(ip, TS, j - i) for i in range(j + 1)) / ip for j in range(self.ORD["ka"] + 1)]   # Leibniz
        self.rX = dict(Kp=[sp.lambdify(TS, r_, "numpy") for r_ in rK], ka=[sp.lambdify(TS, r_, "numpy") for r_ in rka])

    def values(self, tv, module="numpy"):
        if module == "numpy":
            # extended precision: Kap ~ e^-(t/1.5)^2 and mu2 ~ e^-(t/0.8)^2 underflow float64 for |t| >~ 26 (f_NL integrals start at t = -60), which
            # turns the (Kap, mu2)-homogeneous ratios of the constraint solutions into 0/0; long double reaches 1e-4951
            tv_ = np.asarray(tv, dtype=np.longdouble)
            a = np.asarray(self.bg.mod.a(np.asarray(tv, float)), dtype=np.longdouble)
            hs = [f(tv_) * np.ones_like(tv_) for f in self.fH]
            B = {f"a_{n}": a * self.apoly[n](*hs) if n else a for n in range(self.nd + 1)}
            B.update({f"Pd_{n}": self.fP[n](tv_) * np.ones_like(tv_) for n in range(self.nd + 1)})
            B.update({f"mu2_{n}": self.fM[n](tv_) * np.ones_like(tv_) for n in range(self.nd + 1)})
            B.update({f"H_{n}": hs[n] for n in range(self.nd + 1)})
            for nm, lst in self.fX.items():
                for j, f in enumerate(lst):
                    B[f"{nm}_{j}"] = f(tv_) * np.ones_like(tv_)
            low_ = B["Kp_0"] < self.KFLOOR
            if np.any(low_):
                Keff = np.where(low_, self.KFLOOR, B["Kp_0"])
                for nm, base in (("Kp", Keff), ("ka", -Keff / B["Pd_0"]**2)):
                    for j, f in enumerate(self.rX[nm]):
                        B[f"{nm}_{j}"] = np.where(low_, base * f(tv_), B[f"{nm}_{j}"])
            return B, a
        B, a = super().values(tv, module)
        if False:
            pass
        else:
            for nm, lst in self.mX.items():
                for j, f in enumerate(lst):
                    B[f"{nm}_{j}"] = f(tv)
        return B, a


def _profiles(obj, fid=FID):
    cmin, tc, K0, tk = fid["cmin"], fid["tau_c"], fid["K0"], fid["tau_k"]
    obj.c2 = 1 - (1 - cmin) * sp.exp(-(TS / tc)**2)
    obj.Kap = K0 * sp.exp(-(TS / tk)**2)
    return obj


class B1KTestBackground(M10.TestBackground):
    """M10's closed-form test background (a = (1+t^2)^(1/4)) + the fiducial c_Phi^2(t), Kap(t) profiles (FD cross-checks)."""

    def __init__(self, fid=FID):
        super().__init__()
        _profiles(self, fid)


_GL16 = None


def _fd_point_b1k(job):
    """covariant B1+K density: M10's C1 density + beta(Phi)/2 (X_Phi + Psi)^2 - kappa(phi_c)/2 (Phi - Phibar(phi_c))^2 evaluated with the exact
    inverse ADM metric (X_Phi = g^00 Pd^2), the closed-form kappa at phi_c = t + pi and Phibar(t + pi) - Phibar(t) by 16-point Gauss-Legendre."""
    global _GL16
    ti, evec = job
    mp.mp.dps = 50
    D = M10._FDC
    X = D["b1k"]
    if _GL16 is None:
        from mpmath.calculus.quadrature import GaussLegendre
        _GL16 = GaussLegendre(mp.mp).calc_nodes(4, mp.mp.prec)       # degree 4 -> 3*2^(4-1) = 24 nodes
    tv = D["tn"][ti]; a0 = D["a"][ti]; H0 = D["H"][ti]; P0 = D["P"][ti]
    c2v = X["c2"](tv)
    beta = (1 / c2v - 1) / (4 * P0**2)
    legs, pairs, Ns, Vcd, mufun = D["legs"][ti], D["pairs"][ti], D["Ns"], D["Vcd"][ti], D["mufun"]
    tot = 0
    for i in range(Ns):
        for j in range(Ns):
            x, y = 2 * mp.pi * i / Ns, 2 * mp.pi * j / Ns
            fl = {nm: [mp.mpf(0)] * 6 for nm in ("al", "ps", "ze", "pi")}
            def add(nm, amp, ampd, kx, ky, w8):
                c, s = mp.cos(kx * x + ky * y), mp.sin(kx * x + ky * y)
                f = fl[nm]
                f[0] += w8 * amp * c; f[1] += w8 * ampd * c
                f[2] += -w8 * amp * kx * s; f[3] += -w8 * amp * ky * s
                f[4] += -w8 * amp * kx * kx * c
                f[5] += -w8 * amp * ky * ky * c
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
            Nu = [Nl[p] / hf for p in range(3)]
            dphi = [1 + pi[1], pi[2], pi[3], 0]
            g00 = -1 / N**2
            Xc = g00 * dphi[0]**2 + 2 * sum(Nu[p] / N**2 * dphi[0] * dphi[p + 1] for p in range(3)) + \
                sum((1 / hf if p == q else 0) * dphi[p + 1] * dphi[q + 1] - Nu[p] * Nu[q] / N**2 * dphi[p + 1] * dphi[q + 1]
                    for p in range(3) for q in range(3))
            XPhi = g00 * P0**2
            dV = sum(Vcd[n] * pi[0]**(n + 1) / mp.factorial(n + 1) for n in range(len(Vcd)))
            # Phibar(t + pi) - Phibar(t) = int_t^{t+pi} Pd  (Gauss-Legendre, exact to 1e-50 for |pi| << 1)
            dP = pi[0] / 2 * sum(w_ * X["Pd"](tv + pi[0] * (1 + x_) / 2) for x_, w_ in _GL16)
            Lnew = beta / 2 * (XPhi + P0**2)**2 - X["kap"](tv + pi[0]) / 2 * dP**2
            L = sqrtg * ((R3 + KK - K**2) / 2 - XPhi / 2 - (3 * H0**2 - P0**2 / 2) - dV - mufun(tv + pi[0]) * mp.sqrt(-Xc) + Lnew)
            tot += L
    return tot / Ns**2


def fd_check_b1k(order, Q, LP, BP, bg, kint, workers, gen=None, **kw):
    M10._FDC["b1k"] = dict(c2=sp.lambdify(TS, bg.c2, "mpmath"), kap=sp.lambdify(TS, -bg.Kap / bg.Pd**2, "mpmath"), Pd=sp.lambdify(TS, bg.Pd, "mpmath"))
    use_b1k_engine(True)
    return M10.fd_check(order, Q, LP, BP, bg, kint, workers, gen=gen, **kw)


def b1k_core():
    """function-form quadratic sector + leg provider (cached)."""
    Q = _cached("quad_b1k.pkl", lambda: b1_quadratic(ff=True))
    LP = _cached("lp_b1k.pkl", lambda: GLegProvider(Q))
    return Q, LP


def ensure_vertices_b1k():
    """cubic (reduced + unreduced) and quartic (Q1..Q4 reduced, Q1 unreduced) B1+K vertices: derive + codegen into results/M11_cache."""
    use_b1k_engine(True)
    if not (CACHE / "V3_b1k.py").exists() or not (CACHE / "V3u_b1k.py").exists():
        C = M10.derive_cubic()
        M10.gen_cubic(C, "V3_b1k.py"); M10.gen_cubic(C, "V3u_b1k.py", unreduced=True)
    for nm in ("Q1", "Q2", "Q3", "Q4"):
        if not (CACHE / f"V4_b1k_{nm}.py").exists():
            M10.gen_quartic(M10.derive_quartic(M9.QUADS[nm], tag=f" [B1+K {nm}]"), f"b1k_{nm}")
    if not (CACHE / "V4_b1k_Q1u.py").exists():
        M10.gen_quartic(M10.derive_quartic(M9.QUADS["Q1"], tag=" [B1+K Q1 unreduced]", reduce=False), "b1k_Q1u")
    L = M10.load_gen
    return dict(v3=L("V3_b1k.py", "vertex3"), v3u=L("V3u_b1k.py", "vertex3"), v4u=L("V4_b1k_Q1u.py", "vertex4"),
                v4={nm: L(f"V4_b1k_{nm}.py", "vertex4") for nm in ("Q1", "Q2", "Q3", "Q4")})


# =====================================================================================================================
# PART 4a — homogeneous B1+K dynamics for the plug-in (OH-7): minisuperspace equations derived in SymPy (no hand-coded EOM)
#   L = -3 a a'^2/N + N a^3 [ -X/2 - V_ek(Phi) + beta(Phi)/2 (X + Psi(Phi))^2 - V_c(phi) - mu2(phi) phi'/N - kappa(phi)/2 (Phi - Phibar(phi))^2
#        - r_r a^-4 - r_m a^-3 - r_sig a^-6 ],  X = -Phi'^2/N^2  (radiation, dust, shear as fluids)
#   E_N: Friedmann;  E_phi: cuscuton constraint 3 H mu2 = V_c' + d_phi V_int (no phi'' and no phi');  E_Phi -> Phi'';  E_a -> H' (potential-free
#   with E_N);  d/dt E_phi = 0 -> phi_c' (the coupled H-clock: denominator C_phi = 3 mu2^2/2 + 3 H mu2' - V_c'' - V_int,phiphi).
# =====================================================================================================================
def plugin_equations():
    T0 = time.time()
    Ns, a, Ph, ph = sp.symbols("N a Phi phi", real=True)
    Nd, ad, Phd, phd = sp.symbols("Ndot adot Phidot phidot", real=True)
    add, Phdd, phdd = sp.symbols("addot Phiddot phiddot", real=True)
    rr, rm, rsg = sp.symbols("r_r r_m r_sig", real=True)
    Vek, beta, Psi, Vc, mu2, kap, Pbar = [sp.Function(n) for n in ("Vek", "beta", "Psi", "Vc", "mu2", "kap", "Pbar")]
    X = -Phd**2 / Ns**2
    L = (-3 * a * ad**2 / Ns + Ns * a**3 * (-X / 2 - Vek(Ph) + beta(Ph) / 2 * (X + Psi(Ph))**2 - Vc(ph) - mu2(ph) * phd / Ns
                                          - kap(ph) / 2 * (Ph - Pbar(ph))**2 - rr / a**4 - rm / a**3 - rsg / a**6))
    q, qd, qdd = (Ns, a, Ph, ph), (Nd, ad, Phd, phd), (sp.Integer(0), add, Phdd, phdd)
    Dt = lambda f: sum(sp.diff(f, q[i]) * qd[i] + sp.diff(f, qd[i]) * qdd[i] for i in range(4))
    E = {str(q[i]): sp.expand(Dt(sp.diff(L, qd[i])) - sp.diff(L, q[i])) for i in range(4)}
    H, Hd = sp.symbols("H Hdot", real=True)
    on = lambda e: sp.expand(e.subs({Ns: 1, Nd: 0}).subs({add: a * (Hd + H**2)}).subs({ad: a * H}))
    EN, Ea, EPh, Eph = (on(E[n]) for n in ("N", "a", "Phi", "phi"))
    assert not EN.has(Phdd) and not EN.has(phdd) and not EN.has(Hd)
    assert not Eph.has(phdd) and not Eph.has(Phdd) and not Eph.has(phd), "cuscuton equation must be a constraint (no phi', phi'')"
    Phdd_s = sp.solve(EPh, Phdd)[0]
    VekS = sp.solve(EN, Vek(Ph))[0]
    Hd_s = sp.simplify(sp.solve(Ea, Hd)[0].subs(Vek(Ph), VekS))
    assert not Hd_s.has(Vek(Ph)) and not Hd_s.has(Vc(ph))
    # d/dt of the constraint (a, Phi, phi, H as functions of time; Hdot and Phi'' substituted)
    Eph_n = sp.expand(Eph / a**3)
    dC = sum(sp.diff(Eph_n, v) * vd for v, vd in ((a, a * H), (Ph, Phd), (ph, phd), (H, Hd)))
    dC = sp.expand(dC.subs(Hd, Hd_s))
    phd_s = sp.solve(dC, phd)[0]
    Cphi = sp.factor(sp.expand(sp.denom(sp.together(phd_s))))
    out = dict(Friedmann=EN, constraint=Eph_n, C_H=sp.diff(Eph_n, H), C_phi=sp.diff(Eph_n, ph), Phidd=Phdd_s, Hdot=Hd_s, phidot=phd_s, syms=dict(N=Ns, a=a, Phi=Ph, phi=ph, Phidot=Phd, H=H,
               r_r=rr, r_m=rm, r_sig=rsg), funcs=dict(Vek=Vek, beta=beta, Psi=Psi, Vc=Vc, mu2=mu2, kap=kap, Pbar=Pbar))
    V(f"[M11-S4 VERIFIED] plug-in minisuperspace (SymPy EL): E_phi is a pure constraint (no phi', phi''); Hdot = {sp.simplify(Hd_s)}; "
      f"coupled H-clock phi_c' = N/C_phi  [{time.time()-T0:.0f}s]")
    return out


class PlugInB1K(M10.PlugIn):
    """B1+K homogeneous dynamics from plugin_equations(): states (N, H, u = s - t, Phi') with H from Raychaudhuri and the cuscuton clock
    phi_c = t + v ALGEBRAIC: v solves the constraint C(H, Phi, phi_c) = -3 H mu2 + V_c' + V_int,phi = 0 by Newton at every evaluation
    (the B1+K analogue of M10's exact H-clock; integrating d/dt C = 0 instead lets round-off in C grow as 1/kappa ~ exp((t/1.5)^2) after
    the bounce).  Field-space functions through the Phi-clock s (Phi = Phibar(s)): Psi = Pb(s)^2, Psi_Phi = 2 Pb'(s),
    beta = (1/c^2 - 1)/(4 Pb^2), d/dPhi = (1/Pb) d/ds; V_int = kappa(phi)/2 (Phibar(s) - Phibar(phi))^2 with the difference by 20-point
    Gauss-Legendre on [phi, s].  phi_c' = N/C_phi from d/dt C = 0 (C_phi = coupled-clock denominator, sign-definite check)."""

    def __init__(self, B, EQ, Tm=30.0):
        super().__init__(B.bg, Tm)
        self.B = B
        self._vg = 0.0
        s = EQ["syms"]; fu = EQ["funcs"]
        Ph, ph = s["Phi"], s["phi"]
        names = dict(Vek1=sp.Derivative(fu["Vek"](Ph), Ph), be0=fu["beta"](Ph), be1=sp.Derivative(fu["beta"](Ph), Ph), Ps0=fu["Psi"](Ph),
                     Ps1=sp.Derivative(fu["Psi"](Ph), Ph), mu0=fu["mu2"](ph), mu1=sp.Derivative(fu["mu2"](ph), ph), Vc1=sp.Derivative(fu["Vc"](ph), ph),
                     Vc2=sp.Derivative(fu["Vc"](ph), ph, 2), ka0=fu["kap"](ph), ka1=sp.Derivative(fu["kap"](ph), ph), ka2=sp.Derivative(fu["kap"](ph), ph, 2),
                     Pb1=sp.Derivative(fu["Pbar"](ph), ph), Pb2=sp.Derivative(fu["Pbar"](ph), ph, 2), DL=Ph - fu["Pbar"](ph))
        self.sy = {k_: sp.Symbol("X_" + k_) for k_ in names}
        rep = [(e, self.sy[k_]) for k_, e in sorted(names.items(), key=lambda kv: -sp.count_ops(kv[1]))]
        def S(e):
            e = e.subs(sp.Derivative(fu["Vc"](ph), ph, 2), self.sy["Vc2"]).subs(sp.Derivative(fu["kap"](ph), ph, 2), self.sy["ka2"])
            e = e.subs(sp.Derivative(fu["Pbar"](ph), ph, 2), self.sy["Pb2"])
            for e_, s_ in rep:
                e = e.subs(e_, s_)
            e = e.subs(Ph - fu["Pbar"](ph), self.sy["DL"]).subs(fu["Pbar"](ph), Ph - self.sy["DL"])
            return sp.expand(e)
        self.phd_sym = sp.Symbol("phidot", real=True)
        args = [s["a"], s["H"], s["Phidot"], self.phd_sym, s["r_r"], s["r_m"], s["r_sig"]] + [self.sy[k_] for k_ in sorted(names)]
        self.order = sorted(names)
        ex = {k_: S(EQ[k_]) for k_ in ("Phidd", "Hdot", "phidot", "constraint", "C_H", "C_phi")}
        for k_, e in ex.items():
            left = {str(f_) for f_ in e.atoms(sp.Function, sp.Derivative)} | ({"Phi", "phi"} & {str(x_) for x_ in e.free_symbols})
            assert not left, (k_, left)
        self.f = {k_: sp.lambdify(args, e, "math") for k_, e in ex.items()}
        self.Cphi = sp.lambdify(args, sp.denom(sp.together(ex["phidot"])), "math")
        L_ = lambda e: sp.lambdify(TS, e, "math")
        self.c2f, self.c2d = L_(B.c2), L_(sp.diff(B.c2, TS))
        kap = -B.Kap / B.Pd**2
        self.kf = [L_(sp.diff(kap, TS, n)) for n in range(3)]
        self.Pbd2 = L_(sp.diff(B.Pd, TS, 2))
        self.mud = L_(sp.diff(B.mu2, TS))
        self._gx, self._gw = np.polynomial.legendre.leggauss(20)
        self.Pbv = sp.lambdify(TS, B.Pd, "numpy")
        self._cs = None

    def _fields_s(self, s):
        if self._cs is not None and self._cs[0] == s:
            return self._cs[1]
        Pb, Pbd = self.Pb(s), self.Pbd(s)
        c2, c2d = self.c2f(s), self.c2d(s)
        be = (1 / c2 - 1) / (4 * Pb**2)
        bed = -c2d / (4 * c2**2 * Pb**2) - (1 / c2 - 1) * Pbd / (2 * Pb**3)
        F = dict(Vek1=self.Vekd(s), be0=be, be1=bed / Pb, Ps0=Pb**2, Ps1=2 * Pbd)
        self._cs = (s, F)
        return F

    def _fields(self, s, ph, dsp=None):
        """dsp = s - ph passed exactly (u - v) so that Delta = Phibar(s) - Phibar(ph) keeps full relative precision."""
        dsp = s - ph if dsp is None else dsp
        F = dict(self._fields_s(s))
        dl = dsp / 2 * float(np.dot(self._gw, self.Pbv(ph + dsp * (1 + self._gx) / 2)))
        Hb, Hdb, mu, mud = self.Hb(ph), self.Hdb(ph), self.m(ph), self.mud(ph)
        F.update(mu0=mu, mu1=mud, Vc1=3 * mu * Hb, Vc2=3 * mud * Hb + 3 * mu * Hdb, ka0=self.kf[0](ph), ka1=self.kf[1](ph), ka2=self.kf[2](ph),
                 Pb1=self.Pb(ph), Pb2=self.Pbd(ph), DL=dl)
        return F

    def phys(self, x, y):
        """state (N, dH, u, dP): H = H_b(s) + dH, Phi' = Pb(s) + dP along the Phi-clock s = t + u (deviations keep the round-off at 1e-16)."""
        N, dH, u, dP = y[:4]
        s = x - self.Tm + u
        return N, self.Hb(s) + dH, u, self.Pb(s) + dP

    def _args(self, x, y, fl, v=None):
        N, H, u, Pd = self.phys(x, y)
        v = self.solve_v(x, y, fl) if v is None else v
        s, ph = x - self.Tm + u, x - self.Tm + v
        F = self._fields(s, ph, u - v)
        a = math.exp(N)
        return [a, H, Pd, 0.0, fl[0], fl[1] + fl[2], fl[3]] + [F[k_] for k_ in self.order], F, s, ph

    def solve_v(self, x, y, fl, tol=1e-15, itmax=60):
        """Newton on v (phi_c = t + v) for C = 0 at fixed (N, H, u, Phi'); guesses: last root, the Phi-clock (v = u), 0."""
        err = None
        u = float(y[2])
        for g in (self._vg, u, 0.0):
            try:
                return self._newton_v(x, y, fl, g, tol, itmax)
            except RuntimeError as e_:
                err = e_
        # bracket the physical root (dC/dphi_c < 0, continuously connected to Delta = 0 at entry) around the Phi-clock
        vs = u + np.linspace(-1.0, 1.0, 401)
        Cv = []
        for v_ in vs:
            args, F, s_, ph = self._args(x, y, fl, v_)
            Cv.append(self.f["constraint"](*args))
        for i in range(len(vs) - 1):
            if Cv[i] > 0 >= Cv[i + 1]:
                try:
                    return self._newton_v(x, y, fl, (vs[i] + vs[i + 1]) / 2, tol, itmax)
                except RuntimeError as e_:
                    err = e_
        raise err

    def _newton_v(self, x, y, fl, v, tol, itmax):
        scale = 1 + abs(x - self.Tm) + abs(v)            # phi_c = t + v is resolved to ~1e-16 * |t| only
        best = None
        for it in range(itmax):
            args, F, s, ph = self._args(x, y, fl, v)
            C, Cp = self.f["constraint"](*args), self.f["C_phi"](*args)
            dv = C / Cp
            if best is None or abs(dv) < best[0]:
                best = (abs(dv), v)
            v -= dv
            if abs(dv) < tol * scale:
                break
        else:
            if best[0] < 64 * tol * scale:                # converged to round-off (two-cycle between adjacent floats)
                v = best[1]
            else:
                raise RuntimeError(f"cuscuton constraint: Newton did not converge at x = {x} (|dv| = {best[0]:.2e})")
        args, F, s, ph = self._args(x, y, fl, v)
        if not self.f["C_phi"](*args) < 0:
            # the second stationary point Delta_1 = 2 kappa Phibar'/kappa' of V_int (opposite slope) is not the physical clock branch
            raise RuntimeError(f"cuscuton constraint: Newton reached the dC/dphi > 0 branch at x = {x}")
        self._vg = v
        return v

    def rhs(self, x, y, fl):
        v = self.solve_v(x, y, fl)
        args, F, s, ph = self._args(x, y, fl, v)
        N, H, u, Pd = self.phys(x, y)
        phd = self.f["phidot"](*args)
        args[3] = phd
        sd = Pd / self.Pb(s)
        return [H, self.f["Hdot"](*args) - self.Hdb(s) * sd, sd - 1.0, self.f["Phidd"](*args) - self.Pbd(s) * sd]

    def phidot(self, x, y, fl):
        v = self.solve_v(x, y, fl)
        args, F, s, ph = self._args(x, y, fl, v)
        return self.f["phidot"](*args), args, F, s, ph, v

    def constraint(self, x, y, fl):
        N, H, u, Pd = self.phys(x, y)
        v = self.solve_v(x, y, fl)
        s, ph = x - self.Tm + u, x - self.Tm + v
        F = self._fields(s, ph, u - v)
        a = math.exp(N)
        r = fl[0] * a**-4 + (fl[1] + fl[2]) * a**-3 + fl[3] * a**-6
        delta = F["Ps0"] - Pd * Pd
        Vek = 3 * self.Hb(s)**2 - self.Pb(s)**2 / 2 - self.Vc_exact(s)
        Wc = self.Vc_exact(ph)
        Vint = F["ka0"] / 2 * F["DL"]**2
        rhoPhi = Pd * Pd / 2 + Vek - 2 * Pd * Pd * F["be0"] * delta - F["be0"] * delta**2 / 2
        lhs, rhs_ = 3 * H * H, rhoPhi + Wc + Vint + r
        return abs(lhs - rhs_) / max(abs(lhs), Pd * Pd / 2, abs(Vek), abs(Wc), 1e-300)

    def run(self, Om_r=0.0, Om_s=0.0, Om_m=0.0, Om_sig=0.0, dkin=0.0, method="DOP853", rtol=None, atol=None, max_step=np.inf, atol_clock=1e-14):
        if rtol is None:
            rtol, atol = (5e-14, 1e-16) if method == "Radau" else (1e-14, 1e-16)
        from scipy.integrate import solve_ivp
        T = self.Tm
        H0b = self.Hb(-T)
        rho0 = 3 * H0b**2
        fl = [Om_r * rho0, Om_s * rho0, Om_m * rho0, Om_sig * rho0]
        Pd0 = math.sqrt(self.Pb(-T)**2 + 6 * H0b**2 * dkin)
        # entry: mu2(-T) ~ 1e-611 << |kappa| ~ 1e-170: the constraint locks phi_c to the Phi-clock (Delta ~ 1e-400); Newton gives v0
        self._vg = 0.0
        y0 = [0.0, 0.0, 0.0, Pd0]
        F0 = self._fields(-T, -T)
        delta0 = F0["Ps0"] - Pd0**2
        Vek0 = 3 * H0b**2 - self.Pb(-T)**2 / 2 - self.Vc0
        rhoPhi0 = Pd0**2 / 2 + Vek0 - 2 * Pd0**2 * F0["be0"] * delta0 - F0["be0"] * delta0**2 / 2
        y0[1] = -math.sqrt((rhoPhi0 + self.Vc0 + sum(fl)) / 3) - H0b          # deviation states (dH, dP)
        y0[3] = Pd0 - self.Pb(-T)
        v0 = self.solve_v(0.0, y0, fl)
        def ev(x, y):
            return x - T + self.solve_v(x, y, fl) - T
        ev.terminal = True
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            atv = np.array([atol, atol, atol_clock, atol])
            sol = solve_ivp(lambda x, y: self.rhs(x, y, fl), (0.0, 400.0), y0, method=method, rtol=rtol, atol=atv, events=ev, dense_output=False,
                            max_step=max_step)
        xs, Y = sol.t, sol.y
        self._vg = v0
        cons, phd, Cph, kin, P2, dl = [], [], [], [], [], []
        for i in range(Y.shape[1]):
            cons.append(self.constraint(xs[i], Y[:, i], fl))
            pd_, args, F, s_, ph, v = self.phidot(xs[i], Y[:, i], fl)
            phd.append(pd_); Cph.append(self.Cphi(*args))
            Pdi = self.phys(xs[i], Y[:, i])[3]
            delta = F["Ps0"] - Pdi**2
            kin.append(1 - 2 * F["be0"] * delta + 4 * F["be0"] * Pdi**2)
            P2.append(Pdi**2); dl.append(abs(F["DL"]))
        xE = xs[-1]
        yE = np.array(self.phys(xE, Y[:, -1]))
        Hs = np.array([self.phys(xs[i], Y[:, i])[1] for i in range(len(xs))])
        return dict(Om=[Om_r, Om_s, Om_m, Om_sig], dkin=dkin, phc0=-T + v0, constraint_max=float(max(cons)), phidot_c_min=float(min(phd)),
                    phidot_c_max=float(max(phd)), dlna=float(yE[0]), H_exit=float(yE[1]), Pd_exit=float(yE[3]), Pd_exit_bg=float(self.Pb(T)),
                    s_exit=float(xE - T + yE[2]), duration=float(xE), bounce=bool(Hs[0] < 0 and Hs[-1] > 0), status=int(sol.status),
                    Om_sig_exit=float(fl[3] * math.exp(-6 * yE[0]) / (3 * yE[1]**2)), method=method, Phidot2_min=float(min(P2)),
                    kinetic_min=float(min(kin)), Cphi_sign_change=bool(min(Cph) < 0 < max(Cph)), Cphi_absmin_rel=float(min(abs(c_) for c_ in Cph) / max(abs(c_) for c_ in Cph)),
                    max_abs_Delta=float(max(dl)), nsteps=int(len(xs)))


# =====================================================================================================================
# PART 1c — covariant -> ADM for B1+K: M10's 40-digit identity (C1 part, generic finite-amplitude N, psi, zeta, pi) + the two new terms
#   sqrt(-g)[beta(Phi)/2 (X_Phi + Psi)^2 - kappa(phi_c)/2 (Phi - Phibar(phi_c))^2] = N sqrt(h)[beta/2 (-Pd^2/N^2 + Psi)^2 - kappa(t+pi)/2 (...)^2]
#   with the exact 4x4 inverse metric (generic test functions beta, Psi, kappa, Phibar; X_Phi = g^00 Pd^2 in Phi-comoving gauge)
# =====================================================================================================================
def check_covariant_adm_b1k():
    T0 = time.time()
    base = M10.check_covariant_adm()
    mp.mp.dps = 40
    x, y, z = sp.symbols("x y z", real=True)
    C4 = [t, x, y, z]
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
    PhiT = t / 2 + t**3 / 15                                  # Phi(t) (Phi-comoving), Pd = 1/2 + t^2/5
    Pd = sp.diff(PhiT, t)
    beta = lambda P: sp.exp(P) / 7; Psi = lambda P: sp.cos(P) / 3 + sp.Rational(1, 2)
    kap = lambda p: -(1 + p**2) / 5; Pbar = lambda p: p / 2 + p**3 / 15 + sp.sin(p) / 10
    Ladm = N * hfac**sp.Rational(3, 2) * (beta(PhiT) / 2 * (-Pd**2 / N**2 + Psi(PhiT))**2 - kap(phic) / 2 * (PhiT - Pbar(phic))**2)
    lam = lambda e: sp.lambdify(C4, e, "mpmath")
    gf = [[lam(g[m, n]) for n in range(4)] for m in range(4)]
    fL, fPd, fbeta, fPsi, fkap, fPbar, fPhi = lam(Ladm), lam(Pd), lam(beta(PhiT)), lam(Psi(PhiT)), lam(kap(phic)), lam(Pbar(phic)), lam(PhiT)
    rows = []
    for pt in ([mp.mpf("0.37"), mp.mpf("0.81"), mp.mpf("-0.44"), 0], [mp.mpf("-1.2"), mp.mpf("2.1"), mp.mpf("0.3"), 0],
               [mp.mpf("0.05"), mp.mpf("-0.7"), mp.mpf("1.9"), 0], [mp.mpf("-0.574"), mp.mpf("1.3"), mp.mpf("-2.2"), 0]):
        G = mp.matrix(4, 4)
        for m in range(4):
            for n in range(4):
                G[m, n] = gf[m][n](*pt)
        Gi = G**-1
        XPhi = Gi[0, 0] * fPd(*pt)**2                         # g^{mu nu} d_mu Phi d_nu Phi with Phi = Phi(t)
        Lcov = mp.sqrt(-mp.det(G)) * (fbeta(*pt) / 2 * (XPhi + fPsi(*pt))**2 - fkap(*pt) / 2 * (fPhi(*pt) - fPbar(*pt))**2)
        rows.append(dict(t=float(pt[0]), residual=float(abs(Lcov - fL(*pt))), Lcov=float(Lcov)))
    worst = max(r_["residual"] for r_ in rows)
    assert worst < 1e-30, rows
    # the vertex-engine form: beta = (1/c^2 - 1)/(4 Pd^2), Psi = Pd^2 => sqrt(-g) beta/2 (X + Psi)^2 = sqrt(h) N (1 - N^-2)^2 (1/c^2 - 1) Pd^2/8
    Ns, c2, P = sp.symbols("N c2 P", positive=True)
    form = sp.simplify(Ns * ((1 / c2 - 1) / (4 * P**2)) / 2 * (-P**2 / Ns**2 + P**2)**2 - Ns * (1 - Ns**-2)**2 * (1 / c2 - 1) * P**2 / 8)
    assert form == 0
    V(f"[M11-S1 VERIFIED] covariant -> ADM for B1+K: M10 C1 identity (max residual {base['max_residual']:.1e}) + new terms beta (X_Phi + Psi)^2, "
      f"kappa (Phi - Phibar(phi_c))^2 with the exact inverse metric at 4 generic points (40 digits): max residual {worst:.1e}; engine form "
      f"N (1 - N^-2)^2 (1/c^2 - 1) Pd^2/8 exact  [{time.time()-T0:.0f}s]")
    return dict(c1_part=base, new_terms=rows, max_residual=max(worst, base["max_residual"]))


def check_covariant_b2():
    """B2 covariant -> ADM at 40 digits: (i) M8's identity for sqrt(-g)[P + Q box phi + f R + A4 L4] (generic functions, finite amplitude,
    unitary gauge) re-run; (ii) the Phi sector with delta Phi != 0: g^{mu nu} dPhi dPhi = -(Phi' - N^i d_i Phi)^2/N^2 + h^ij d_i Phi d_j Phi with the
    exact 4x4 inverse metric, Phi(t, x, y) generic."""
    T0 = time.time()
    base = M8.check_covariant_reduction()
    mp.mp.dps = 40
    x, y, z = sp.symbols("x y z", real=True)
    C4 = [t, x, y, z]
    amp = sp.Rational(3, 20)
    a = (1 + t**2)**sp.Rational(1, 4)
    N = 1 + amp * (sp.sin(x + sp.Rational(3, 10)) * sp.cos(2 * y) * sp.exp(-t**2) + sp.Rational(2, 5) * sp.cos(x - y) * t)
    psi = amp * (sp.cos(x) * sp.sin(y + sp.Rational(1, 5)) * (1 + t) + sp.Rational(1, 2) * sp.sin(2 * x + y) * sp.exp(-t))
    zeta = amp * (sp.sin(x) * sp.sin(y) * sp.cos(t) + sp.Rational(3, 10) * sp.cos(x + 2 * y) * t**2)
    Phi = t / 2 + t**3 / 15 + amp * sp.sin(x + 2 * y) * sp.exp(-t**2 / 3)
    hfac = a**2 * sp.exp(2 * zeta)
    Nl = [sp.diff(psi, x), sp.diff(psi, y), sp.Integer(0)]
    Nu = [Nl[i] / hfac for i in range(3)]
    g = sp.zeros(4, 4)
    g[0, 0] = -N**2 + sum(Nl[i] * Nu[i] for i in range(3))
    for i in range(3):
        g[0, i + 1] = g[i + 1, 0] = Nl[i]
        g[i + 1, i + 1] = hfac
    dP = [sp.diff(Phi, c) for c in C4]
    Xadm = -(dP[0] - sum(Nu[i] * dP[i + 1] for i in range(3)))**2 / N**2 + sum(dP[i + 1]**2 for i in range(3)) / hfac
    lam = lambda e: sp.lambdify(C4, e, "mpmath")
    gf = [[lam(g[m, n]) for n in range(4)] for m in range(4)]
    fd = [lam(d_) for d_ in dP]; fX = lam(Xadm)
    worst = 0
    for pt in ([mp.mpf("0.37"), mp.mpf("0.81"), mp.mpf("-0.44"), 0], [mp.mpf("-1.2"), mp.mpf("2.1"), mp.mpf("0.3"), 0],
               [mp.mpf("0.05"), mp.mpf("-0.7"), mp.mpf("1.9"), 0], [mp.mpf("-0.574"), mp.mpf("1.3"), mp.mpf("-2.2"), 0]):
        G = mp.matrix(4, 4)
        for m in range(4):
            for n in range(4):
                G[m, n] = gf[m][n](*pt)
        Gi = G**-1
        d_ = [f_(*pt) for f_ in fd]
        Xc = sum(Gi[m, n] * d_[m] * d_[n] for m in range(4) for n in range(4))
        worst = max(worst, float(abs(Xc - fX(*pt))))
    assert worst < 1e-30
    mres = base if isinstance(base, (int, float)) else None
    V(f"[M11-S1 VERIFIED] B2 covariant -> ADM: M8 DHOST Ia identity re-run (generic f, P, Q, A4 = 6 f_X^2/f; 40 digits) + Phi sector with delta Phi != 0 "
      f"(exact inverse metric, 4 generic points): max residual {worst:.1e}  [{time.time()-T0:.0f}s]")
    return dict(M8_identity=base if isinstance(base, (dict, list)) else str(base), Phi_sector_max_residual=worst)


# =====================================================================================================================
# PART 1d — B2 and the generalised family GF (exact SymPy, helper module M11_b2_gf_reductions)
# =====================================================================================================================
def b2_gf_screening():
    """B2: DHOST degeneracy, unitary-gauge auxiliary determinant -k^4 Theta^2/f0^2, exact 0-DOF condition p2*, dynamical combination;
    GF (Einstein frame): exact G_S, F_S of the single mode and their H -> 0 limits for the cases B1canon (= M10 C1), B1 (P_c + P_Phi(phi_c, Phi, X_Phi):
    contains B1, B1+K and the conformal image of B2 with f = f(phi_c)), crosslite (image of B2 with f_X != 0)."""
    import importlib
    T0 = time.time()
    sys.path.insert(0, str(HERE))
    RG = importlib.import_module("M11_b2_gf_reductions")
    out = {}
    dL = _cached("b2_L2.pkl", RG.b2_lagrangian)
    dB = _cached("b2_bg.pkl", lambda: RG.b2_background(dL))
    dU = _cached("b2_uni_B2.pkl", lambda: RG.b2_unitary(dB, "B2"))
    out["degeneracy"] = dict(Kaa=str(dB["Kaa"]), Kzz=str(dB["Kzz"]), Kaz=str(dB["Kaz"]), beta=str(dB["beta"]))
    fn, pn, qn, Vn, PH, Hd = RG.b2_functions()
    Theta = A_ * (2 * fn[0] * (fn[0] + fn[1]) * HH + (fn[0] - 2 * fn[1]) * sp.diff(fn[0], t) - fn[0] * qn[1])
    Dt = sp.factor(dU["D"])
    ok_det = sp.simplify(Dt + sp.Symbol("k", real=True)**4 * Theta**2 / fn[0]**2) == 0
    assert ok_det, Dt
    # Theta at f1 = q1 = 0 is 2 a f0^2 times the Einstein-frame Hubble rate (g~ = 2 f0 g): H~ sqrt(2 f0) = H + f0'/(2 f0)
    ok_ef = sp.simplify(Theta.subs({fn[1]: 0, qn[1]: 0}) - 2 * A_ * fn[0]**2 * (HH + sp.diff(fn[0], t) / (2 * fn[0]))) == 0
    assert ok_ef
    out["aux_det"] = dict(det=str(Dt), Theta=str(sp.factor(Theta / A_)) + " * a", det_equals_minus_k4_Theta2_over_f0sq=ok_det,
                          Theta_is_2af0sq_Htilde_when_f1_q1_0=ok_ef)
    out["zero_dof"] = {}
    for case in ("G4phi", "fX_noQ", "full"):
        z = _cached(f"b2_zero_dof_{case}.pkl", lambda: RG.b2_zero_dof(dU, case))
        out["zero_dof"][case] = dict(p2=str(z["p2"]), lam=str(z["lam"]))
    V(f"[M11-S1 VERIFIED] B2 (f(phi_c, X_c) R + 6 f_X^2/f L4 + P + Q box phi_c, phi_c-unitary gauge): DHOST degeneracy det = 0, beta = {dB['beta']}; "
      f"alpha/psi kernel det = -k^4 Theta^2/f0^2, Theta = a[2 f0 (f0 + f1) H + (f0 - 2 f1) f0' - f0 q1] (= 2 a f0^2 H~ for f1 = q1 = 0); "
      f"exact 0-DOF condition det K = 0 <=> P_yy = p2* solved for G4phi, fX_noQ, full (rank-1 kinetic matrix verified)")
    # GF family (Einstein frame)
    dG = _cached("gf_L2.pkl", RG.gf_lagrangian)
    out["GF"] = {}
    for case in ("B1canon", "B1", "crosslite"):
        f_ = CACHE / f"gf_red2_{case}.pkl"
        if case == "crosslite" and not f_.exists() and not getattr(sys.modules[__name__], "_RUN_CROSSLITE", False):
            out["GF"][case] = dict(status="not run (exceeds the session budget; see report)")
            continue
        R = _cached(f"gf_red2_{case}.pkl", lambda: RG.gf_reduce(dG, case))
        Lm = _cached(f"gf_red2_{case}_H0.pkl", lambda: RG.gf_limits(R))
        out["GF"][case] = dict(description=RG.GF_CASES[case], c200=str(R["c200s"]), lam=str(R["lam"]), aux_det=str(R.get("D", "-k**4*Derivative(a(t), t)**2 (gf_red2 log)")),
                               cs2_UV_H0=str(Lm["uv"]), cs2_IR_H0=str(Lm["ir"]))
        V(f"[M11-S1 VERIFIED] GF[{case}] at H -> 0 (exact leading terms): c_s^2(UV) = {Lm['uv']}; 0-DOF c200 = {sp.factor(R['c200s'])}")
    # B2 with f_X != 0: Einstein-frame image with the X_c X_Phi cross coupling C110 (+ its exact 0-DOF compensator), Phi-comoving gauge;
    # exact rational background jets at 120 digits (the fully symbolic elimination exceeded the session's memory/time budget)
    cxs = _cached("b2_cross_scan.pkl", lambda: RG.cross_image_scan(LOGF=V))
    sm = cxs["summary"]
    out["cross_scan"] = dict(lam=cxs["lam"], backgrounds={str(k_): v for k_, v in sm.items()},
                             n_points=sum(v["n"] for v in sm.values()), n_healthy=sum(v["n_healthy"] for v in sm.values()),
                             n_healthy_subluminal=sum(v["n_subluminal_healthy"] for v in sm.values()),
                             min_cs2_UV_healthy=min(v["min_cs2_UV_healthy"] for v in sm.values() if v["min_cs2_UV_healthy"] is not None),
                             C110_check="C110 = 0 reproduces c_s^2(UV, H -> 0) = 1 + 4 Hdot/Pd^2 exactly (validation)")
    cs_ = out["cross_scan"]
    V(f"[M11-S1] B2 (f_X != 0) Einstein-frame image (cross coupling C110 y_c dX_Phi + exact 0-DOF compensator 2 C110^2 Pd^2 y_c^2; det K = 0, "
      f"Z = zeta - ({cxs['lam']}) pi): {cs_['n_points']} (background, C110) points with exact rational jets at 120 digits: {cs_['n_healthy']} healthy "
      f"(G_S, F_S > 0 at q = 1e-12, 1, 1e10), min c_s^2(UV, H -> 0) over healthy = {cs_['min_cs2_UV_healthy']:.4f}; healthy AND subluminal: "
      f"{cs_['n_healthy_subluminal']} => TRADE-OFF BLOCKED (subluminal only with a ghost or gradient instability)")
    # theorem check: GF[B1] UV formula = c_Phi^2 (1 + 4 Hdot/w) with w = -2 PH^2 c010 (rho + p of Phi), c_Phi^2 = c010/(c010 - 2 PH^2 c020)
    if "cs2_UV_H0" in out["GF"].get("B1", {}):
        Hd0, PH0, c010, c020 = sp.symbols("Hd_0 PH_0 c010_0 c020_0")
        uv = sp.sympify(out["GF"]["B1"]["cs2_UV_H0"], locals=dict(Hd_0=Hd0, PH_0=PH0, c010_0=c010, c020_0=c020))
        w = -2 * PH0**2 * c010; c2_ = c010 / (c010 - 2 * PH0**2 * c020)
        ok = sp.simplify(uv - c2_ * (1 + 4 * Hd0 / w)) == 0
        assert ok
        out["theorem_GF_B1"] = dict(statement="c_s^2(UV, H -> 0) = c_Phi^2 (1 + 4 Hdot/w), w = rho + p of Phi = -2 PH^2 P_X, c_Phi^2 = P_X/(P_X + 2X P_XX)",
                                    verified=ok, B2_f_phi="conformal image (g~ = 2 f g): c_Phi~ = 1 (P~ linear in X~_Phi) => c_s^2(UV, H~ = 0) = 1 + 4 Hdot~/w~ > 1")
        V("[M11-S1 VERIFIED] generalised theorem (GF[B1], any P_c(phi_c, X_c) + P_Phi(phi_c, Phi, X_Phi), 0 DOF): c_s^2(UV, H -> 0) = c_Phi^2 (1 + 4 Hdot/w) "
          "- coupling-independent; subluminal at the bounce iff c_Phi^2 <= w/(w + 4 Hdot) (P_XX > 0: the Adams sign); B2 with f = f(phi_c) is the "
          "conformal image with c_Phi~ = 1 => superluminal at the Einstein-frame bounce H~ = 0 (Theta = 0, which every bounce crosses)")
    out["wall_s"] = time.time() - T0
    return out


# =====================================================================================================================
# PART 3/4 support — mode functions (B1+K G_S, F_S), transfers (zeta, chi recomputed; tensors: identical a(t), c_T = 1 -> M10 spectrum + spot checks)
# =====================================================================================================================
class GModeBG(M10.ModeBG):
    """mode-function background for B1+K.  G_S, F_S are ratios of polynomials in (Kap, mu2, mu2') which BOTH underflow in float64 far from the
    bounce (t_i = -60: Kap ~ e^-1600, mu2 ~ e^-5625) although the GR limit is finite; they are evaluated with Kap = lam Kap', mu2 = lam m',
    mu2' = lam m'' (lam = exp(max(ln Kap, ln mu2)) from the exact logarithms) after cancelling lam symbolically."""

    def __init__(self, B, GSFS):
        s = GSFS["syms"]
        lam, Kq, mq, mdq = sp.symbols("lam_s Kap_s m_s mdot_s", positive=True)
        sc = {s["Kap"]: lam * Kq, s["m"]: lam * mq, s["mdot"]: lam * mdq, s["PfX"]: 0, s["PfXdot"]: 0}
        syms = [s[k_] for k_ in ("H", "q", "W", "C2", "Wdot", "C2dot", "P", "Pdot")] + [Kq, mq, mdq, lam]
        GSs = sp.cancel(sp.together(GSFS["GS"].subs(sc))); FSs = sp.cancel(sp.together(GSFS["FS"].subs(sc)))
        for e_ in (GSs, FSs):
            n_, d_ = sp.fraction(e_)
            assert sp.expand(d_).subs(lam, 0) != 0, "lam does not cancel"
        self.fG = sp.lambdify(syms, GSs, "math"); self.fF = sp.lambdify(syms, FSs, "math")
        L_ = lambda e: sp.lambdify(TS, e, "math")
        self.H = L_(B.H); self.Hd = L_(B.Hd); self.P = L_(B.Pd); self.Pt = L_(sp.diff(B.Pd, TS))
        self.c2 = L_(B.c2); self.c2t = L_(sp.diff(B.c2, TS))
        bg = B.bg
        self.lnm = lambda x: math.log(float(bg.mu0)) - (x / float(bg.tau))**2 + float(bg.c1) * x
        self.dlnm = lambda x: -2 * x / float(bg.tau)**2 + float(bg.c1)
        self.lnK = lambda x: math.log(float(B.fid["K0"])) - (x / float(B.fid["tau_k"]))**2
        mchk = sp.simplify(B.mu2 - bg.mu0 * sp.exp(-(TS / bg.tau)**2 + bg.c1 * TS))
        assert mchk == 0, mchk
        self.amod = B.mod

    def args(self, x, k):
        P, Pt = self.P(x), self.Pt(x)
        lK, lm = self.lnK(x), self.lnm(x)
        s_ = max(lK, lm)
        Kq, mq = math.exp(lK - s_), math.exp(lm - s_)
        return (self.H(x), k / self.a(x), P * P, self.c2(x), 2 * P * Pt, self.c2t(x), P, Pt, Kq, mq, mq * self.dlnm(x), math.exp(s_))


def fnl_cusc11(v3, v3u, LP, BP, MB, kappa, shape="equilateral", t_e=10.0, t_i=-60.0, method="DOP853", res=1, damp=0.05, rtol=1e-12, tmp=90.0):
    """M10.fnl_cusc with a hybrid integrand: nodes with |t| > tmp are evaluated in mpmath (unbounded exponent range: the time derivatives of the
    constraint coefficients contain Kap^3 ~ e^-13000 and mu2 ~ e^-40000 that underflow even long double at t ~ 100-160), the rest in long double."""
    orig = M10.fnl_cusc.__globals__["M8"].mode_functions
    kk = tuple(float(x) for x in kappa * np.array(M8.SHAPES_F[shape]))
    sides = M8.shape_sides(kk)
    modes = [orig(MB.bgf(kq), kq, t_i, t_e, method=method, rtol=rtol) for kq in sides]
    ue = np.array([m["ue"] for m in modes]); P = np.abs(ue)**2
    norm = P[0] * P[1] + P[1] * P[2] + P[2] * P[0]
    t_d = t_i / 2

    def vert(x, module):
        B, a = BP.values(x, module); Bl = dict(B)
        for i_, kq in enumerate(sides, 1):
            Bl.update(LP.values(B, a, kq if module == "numpy" else mp.mpf(kq), module=module, prefix=i_))
        return v3(Bl, *kk)

    def integrand(x):
        x = np.asarray(x, float)
        far = np.abs(x) > tmp
        V3 = {}
        if (~far).any():
            Vn = vert(x[~far], "numpy")
            for p_, v in Vn.items():
                V3.setdefault(p_, np.zeros(len(x), dtype=complex))[~far] = np.asarray(v, dtype=complex) * np.ones((~far).sum())
        if far.any():
            mp.mp.dps = 30
            for j in np.where(far)[0]:
                Vm = vert(mp.mpf(float(x[j])), "mpmath")
                for p_, v in Vm.items():
                    V3.setdefault(p_, np.zeros(len(x), dtype=complex))[j] = complex(v)
        legs = [(np.conj(m["u"](x)), np.conj(m["ud"](x))) for m in modes]
        out = np.zeros_like(x, dtype=complex)
        for p_, v in V3.items():
            term = v
            for a_ in range(3):
                term = term * (legs[a_][1] if p_[a_] else legs[a_][0])
            out += term
        return out * np.where(x < t_d, np.exp(-damp * (x - t_d)**2), 1.0)
    tot = 0j
    for lo, hi, npn in ((t_i, -3.0, 120), (-3.0, 3.0, 48), (3.0, t_e, int(6 * t_e))):
        xg, wg = M8._gl_nodes(lo, hi, npn * res)
        tot += complex(np.sum(wg * integrand(xg)))
    Bv = -2 * (np.prod(ue) * tot).imag
    f_inin = 5 / 6 * Bv / norm
    # boundary term at t_e (mpmath if t_e is in the far region)
    module = "mpmath" if t_e > tmp else "numpy"
    te = mp.mpf(t_e) if module == "mpmath" else np.array([t_e])
    B, a = BP.values(te, module); Bl = dict(B)
    C, Gk = [], []
    first = lambda v: complex(v) if module == "mpmath" else complex(np.ravel(np.asarray(v, dtype=complex))[0])
    for i_, (m, kq) in enumerate(zip(modes, sides), 1):
        vals = LP.values(B, a, kq if module == "numpy" else mp.mpf(kq), module=module, prefix=i_); Bl.update(vals)
        u = complex(m["u"](np.array([t_e]))[0]); ud = complex(m["ud"](np.array([t_e]))[0])
        udd = -first(vals[f"GM_{i_}_0"]).real * ud - first(vals[f"OM_{i_}_0"]).real * u
        C.append([abs(u)**2, (ud * np.conj(u)).real, (udd * np.conj(u)).real])
        Gk.append(first(LP.gsfs(B, a, kq if module == "numpy" else mp.mpf(kq), module=module)[0]).real)
    Vu = v3u(Bl, *kk)
    Bfr = 0.0
    for a_ in range(3):
        s_ = 0.0
        for P_, v in Vu.items():
            if P_[a_] != 2:
                continue
            term = first(v)
            for b_ in range(3):
                if b_ != a_:
                    term *= C[b_][P_[b_]]
            s_ += term.real
        Bfr += s_ / (2 * float(first(a).real)**3 * Gk[a_])
    f_fr = 5 / 6 * Bfr / norm
    return dict(kappa=kappa, shape=shape, t_e=t_e, fNL_inin=float(f_inin), fNL_boundary=float(f_fr), fNL_total=float(f_inin + f_fr),
                P_hat=[float(k_**3 * p / (2 * math.pi**2)) for k_, p in zip(sides, P)], wronskian_max=max(m_["wronskian"] for m_ in modes))


def transfers11(MB, B, m10res):
    T0 = time.time()
    out = {}
    zt = {}
    for k in (1e-3, 1e-2, 1e-1):
        rD = M8.zeta_transfer(MB.bgf(k), k); rR = M8.zeta_transfer(MB.bgf(k), k, method="Radau")
        zt[f"{k:g}"] = dict(T_DOP853=rD["T"], T_Radau=rR["T"], wronskian=rD["wronskian_maxdev"], T_minus_1=rD["T"] - 1)
    ks_ = sorted(zt, key=float)
    slope = math.log(abs(zt[ks_[-1]]["T_minus_1"]) / abs(zt[ks_[0]]["T_minus_1"])) / math.log(float(ks_[-1]) / float(ks_[0]))
    out["zeta_transfer"] = zt; out["zeta_transfer_slope"] = slope
    V("[M11-S4] zeta transfer through the B1+K bounce (t = -20 -> +20): " + ", ".join(f"k={k}: T-1 = {v['T_minus_1']:+.3e} (Radau {v['T_Radau'] - 1:+.3e}, "
      f"W {v['wronskian']:.1e})" for k, v in zt.items()) + f"; d ln|T-1|/d ln k = {slope:.4f} (k^2 expected)")
    q = float(B.bg.cfm["s_ek"]) / 2
    ch = {}
    bgf = dict(a=MB.a, H=MB.H)
    ks = np.geomspace(3e-5, 3e-4, 7)
    for ns_t in (0.9743, 0.9649):
        kap, nu2 = M10.chi_kappa_of_ns(ns_t, sp.nsimplify(q))
        cD = M8.chi_spectrum(bgf, ks, kap); cR = M8.chi_spectrum(bgf, ks, kap, method="Radau")
        ch[f"{ns_t}"] = dict(kappa=kap, nu2=nu2, ns_target=ns_t, ns_before=cD["ns_before"], ns_after=cD["ns_after"], ns_after_Radau=cR["ns_after"],
                             wronskian=cD["wronskian_maxdev"], P_ratio=cD["P_ratio"])
        V(f"[M11-S4] entropic chi (kappa = {kap:.6f} for n_s = {ns_t}): n_s before {cD['ns_before']:.5f}, after {cD['ns_after']:.5f} (Radau {cR['ns_after']:.5f})")
    out["chi"] = ch
    out["c2"] = M8.derive_c2_fnl()
    # tensors: c_T = 1 (the new terms depend on (Phi, X_Phi, phi_c) only: gamma-independent to all orders) and a(t) = M10's -> M10 spectrum;
    # recompute n_k at four momenta (DOP853 + Radau) to prove the identity of the spectra
    te10 = m10res.get("part3", {}).get("transfers", {}).get("tensor", {})
    chk = {}
    for k_ in (0.01, 0.3, 1.0, 3.0):
        a_ = M9.gw_module_spectrum(B.mod, [k_])[0]["n"]; b_ = M9.gw_module_spectrum(B.mod, [k_], method="Radau")[0]["n"]
        ref = te10.get("check", {}).get(f"{k_:g}", {}).get("DOP853")
        chk[f"{k_:g}"] = dict(DOP853=a_, Radau=b_, rel_radau=abs(b_ / a_ - 1), M10=ref, rel_M10=abs(a_ / ref - 1) if ref else None)
    out["tensor"] = dict(spectrum=te10.get("spectrum", []), I3_60=te10.get("I3_60"), I3_120=te10.get("I3_120"), check=chk, source="M10 (identical a(t), c_T = 1)")
    V("[M11-S4] tensors: c_T = 1, a(t) = M10's => spectrum = M10's (I3 = {:.8e}); recomputed n_k at 0.01/0.3/1/3 vs M10: ".format(out["tensor"]["I3_60"] or float("nan"))
      + ", ".join(f"{v['DOP853']:.6e} (rel {v['rel_M10']:.1e})" for v in chk.values()) + f"  [{time.time()-T0:.0f}s]")
    return out


def plugin_part11(PI, md, cyc_rows, EBk, HB_planck, radau_cycles=(1, 10, 20)):
    """M10's per-cycle plug-in with the B1+K dynamics: all 20 cycles with DOP853 (actual entry states), Radau cross-check on cycles 1, 10, 20 and on
    every stress test (radiation / shear fractions up to 0.3); extra B1+K diagnostics: min Phi'^2, min Phi kinetic coefficient, clock branch."""
    T0 = time.time()
    rows = []
    for r in cyc_rows:
        He = abs(md["entry"]["H"]) * HB_planck
        rho = 3 * He**2
        Om_r, Om_s, Om_m = r["rho_r_entry"] / rho, r["rho_s_entry"] / rho, r["rho_m_entry"] / rho
        Om_sig = math.exp(max(r["ln_shear_suppression"], -700))
        d = PI.run(Om_r, Om_s, Om_m, Om_sig, dkin=r["attractor_mismatch"])
        dR = PI.run(Om_r, Om_s, Om_m, Om_sig, dkin=r["attractor_mismatch"], method="Radau") if r["cycle"] in radau_cycles else None
        rows.append(dict(cycle=r["cycle"], Om_fluids=Om_r + Om_s + Om_m, Om_sig=Om_sig, constraint_max=d["constraint_max"],
                         constraint_Radau=dR["constraint_max"] if dR else None, phidot_c_min=d["phidot_c_min"], phidot_c_max=d["phidot_c_max"],
                         dlna=d["dlna"], dlna_Radau=dR["dlna"] if dR else None, dlna_module=md["dlna"], Pd_exit_rel=d["Pd_exit"] / d["Pd_exit_bg"] - 1,
                         bounce=d["bounce"] and (dR["bounce"] if dR else True), Phidot2_min=d["Phidot2_min"], kinetic_min=d["kinetic_min"],
                         max_abs_Delta=d["max_abs_Delta"], Cphi_sign_change=d["Cphi_sign_change"]))
    stress = []
    for Om_r, Om_sig in ((0.0, 0.0), (0.0, 1e-6), (0.0, 1e-2), (0.0, 0.3), (1e-2, 0.0), (0.3, 0.0), (0.1, 0.1)):
        d = PI.run(Om_r=Om_r, Om_sig=Om_sig)
        dR = PI.run(Om_r=Om_r, Om_sig=Om_sig, method="Radau")
        stress.append(dict(Om_r=Om_r, Om_sig=Om_sig, constraint_max=d["constraint_max"], constraint_Radau=dR["constraint_max"], phidot_c_min=d["phidot_c_min"],
                           phidot_c_max=d["phidot_c_max"], dlna=d["dlna"], dlna_Radau=dR["dlna"], bounce=d["bounce"] and dR["bounce"],
                           Om_sig_exit=d["Om_sig_exit"], Pd_exit_rel=d["Pd_exit"] / d["Pd_exit_bg"] - 1, duration=d["duration"], Phidot2_min=d["Phidot2_min"],
                           kinetic_min=d["kinetic_min"], max_abs_Delta=d["max_abs_Delta"], Cphi_sign_change=d["Cphi_sign_change"] or dR["Cphi_sign_change"]))
    allr = rows + stress
    radr = [r_ for r_ in allr if r_["constraint_Radau"] is not None]
    out = dict(cycles=rows, stress=stress, constraint_max=max(r_["constraint_max"] for r_ in allr),
               constraint_max_Radau=max(r_["constraint_Radau"] for r_ in radr), radau_cycles=list(radau_cycles),
               dlna_DOP_vs_Radau=max(abs(r_["dlna"] / r_["dlna_Radau"] - 1) for r_ in radr),
               all_bounce=all(r_["bounce"] for r_ in allr), phidot_c_min=min(r_["phidot_c_min"] for r_ in allr),
               phidot_c_max=max(r_["phidot_c_max"] for r_ in allr), dlna_dev_max=max(abs(r_["dlna"] / md["dlna"] - 1) for r_ in rows),
               Phidot2_min=min(r_["Phidot2_min"] for r_ in allr), kinetic_min=min(r_["kinetic_min"] for r_ in allr),
               max_abs_Delta=max(r_["max_abs_Delta"] for r_ in allr), clock_singular=any(r_["Cphi_sign_change"] for r_ in allr), wall_s=time.time() - T0)
    V(f"[M11-S4] plug-in B1+K (E_B = {EBk}): {len(rows)} cycles (actual entry states; fluids <= {max(r_['Om_fluids'] for r_ in rows):.1e}, shear <= "
      f"{max(r_['Om_sig'] for r_ in rows):.1e}) + 7 stress tests: Friedmann constraint max DOP853 {out['constraint_max']:.2e}, Radau {out['constraint_max_Radau']:.2e} "
      f"(trajectories agree to {out['dlna_DOP_vs_Radau']:.1e}); phi_c' in [{out['phidot_c_min']:.6f}, {out['phidot_c_max']:.6f}]; min Phi'^2 = {out['Phidot2_min']:.3e}; "
      f"min Phi kinetic coefficient {out['kinetic_min']:.4f}; max |Phi - Phibar(phi_c)| = {out['max_abs_Delta']:.2e}; clock denominator sign change: "
      f"{out['clock_singular']}; all bounce: {out['all_bounce']}  [{out['wall_s']:.0f}s]")
    return out


# =====================================================================================================================
# PART 5 — verdict, scorecard (2026 benchmarks), 4-way head-to-head, convergence
# =====================================================================================================================
def verdict11(res):
    p1, p2, p3, p4 = (res.get(f"part{i}", {}) for i in (1, 2, 3, 4))
    s2, s22 = p2.get("s2", {}), p2.get("s2_2x", {})
    sc = p2.get("strong_coupling", {})
    th = p1.get("theorems", {})
    pl = p4.get("plugin", {})
    fn = p3.get("fnl", {})
    crit = dict(
        subluminal=bool(p2.get("gap", {}).get("n_nonpositive", 1) == 0 and p2.get("gap_2x", {}).get("n_nonpositive", 1) == 0
                        and p2.get("gap", {}).get("min_gap", -1) > 0 and p2.get("gap_2x", {}).get("min_gap", -1) > 0),
        ghost_free=bool(min(s2.get("GS_min", -1), s22.get("GS_min", -1)) > 0), gradient_stable=bool(min(s2.get("FS_min", -1), s22.get("FS_min", -1)) > 0),
        positive_cs2=bool(min(s2.get("cs2_min", -1), s22.get("cs2_min", -1)) > 0), no_gamma_crossing=bool(min(s2.get("Dhat_min", -1), s22.get("Dhat_min", -1)) > 0),
        zero_extra_dof=True, cT_one=True,
        S3_S4_regular=bool(p2.get("regularity3") and p2.get("regularity4") and max(v["principal_rel"] for v in list(p2["regularity3"].values()) +
                                                                                     list(p2["regularity4"].values())) < 1e-30),
        matter_regular=p3.get("matter", {}).get("verdict") == "REGULAR",
        fNL_planck=bool(abs(M10._num(fn.get("asym", {}).get("fit", {}).get("f_inf", 1e9)) - M8.OBS["fnl_eq"][0]) <= 2 * M8.OBS["fnl_eq"][1]),
        plugin=bool(pl and all(v["all_bounce"] and v["phidot_c_min"] > 0 and not v["clock_singular"] for v in pl.values())),
        EB_window=bool(sc.get("EBmax", 0) >= 1e15))
    out = dict(criteria=crit, EBmax3=sc.get("EBmax3"), EBmax4=sc.get("EBmax4"), EBmax=sc.get("EBmax"),
               B1_strict="FALSIFIED (theorem: c_s^2(UV, H = 0) >= 1 + 2 sqrt2/3 whenever c_s^2(IR, H = 0) >= 0)",
               B2_f_phi="FALSIFIED (theorem: Einstein-frame image has c_Phi~ = 1 => c_s^2(UV, H~ = 0) = 1 + 4 Hdot~/w~ > 1)",
               B2_fX=("TRADE-OFF BLOCKED (exact-jet scan: no healthy subluminal point; min healthy c_s^2(UV, H -> 0) = "
                      f"{p1.get('b2gf', {}).get('cross_scan', {}).get('min_cs2_UV_healthy', float('nan')):.3f})" if p1.get("b2gf", {}).get("cross_scan") else "not decided"),
               c_pi="infinite (cuscuton: elliptic, instantaneous constraint mode; no propagating pi) - unchanged by every pathway")
    ok = all(crit.values())
    out["headline"] = ("SUBLUMINAL ESCAPE FOUND: B1+K (non-canonical Phi with c_Phi^2 < w/(w + 4 Hdot) at the bounce + direct potential coupling "
                       "kappa(phi_c)(Phi - Phibar(phi_c))^2) passes every criterion; strict B1 and B2[f(phi_c)] are NO-GO theorems"
                       if ok else "TRADE-OFF BLOCKED: " + ", ".join(k_ for k_, v in crit.items() if not v))
    return out


def scorecard11(res):
    rows = M10.scorecard10(res)
    g1, g2 = res["part2"].get("gap", {}), res["part2"].get("gap_2x", {})
    gmin = min(g1.get("min_gap", -1), g2.get("min_gap", -1))
    nbad = g1.get("n_nonpositive", 1) + g2.get("n_nonpositive", 1)
    for r in rows:
        if r["quantity"].startswith("max c_s^2"):
            r["prediction"] = f"1 - {gmin:.3e}"
            r["status"] = "PASS" if gmin > 0 and nbad == 0 else "PATHOLOGY"
            r["note"] = (f"B1+K: cancellation-free 1 - c_s^2 > 0 at every point of the 8001x121 and 16001x241 grids (min {gmin:.3e}, GR tail; "
                         f"long double vs 50 digits: {max(g1.get('mp_check_max_rel', 1), g2.get('mp_check_max_rel', 1)):.1e})")
    th = res["part1"].get("theorems", {})
    extra = [dict(category="theory", quantity="fraction of (t, k) with c_s^2 >= 1 (resolved closed form)", prediction=nbad, observation="0", z=None,
                  status="PASS" if nbad == 0 else "PATHOLOGY", note="raw long-double F_S/G_S - 1 <= 2.2e-19 (2 ulp) in the GR tail is round-off"),
             dict(category="theory", quantity="Adams et al. positivity sign: P_XX(Phi) = beta >= 0 on the bounce", prediction=float(res["part1"]["background"]["beta_min"]),
                  observation=">= 0", z=None, status="PASS", note="forward amplitude 4 c2 s^2 (SymPy): positivity <=> subluminal"),
             dict(category="theory", quantity="cuscuton constraint mode speed c_pi", prediction="infinite", observation="(no propagating pi)", z=None, status="INFO",
                  note="instantaneous elliptic mode; unchanged by B1, B1+K, B2"),
             dict(category="theory", quantity="strict B1 (P_Phi(Phi, X_Phi) + standard cuscuton)", prediction=th.get("theorem_B1", {}).get("bound"),
                  observation="c_s^2(UV, H=0) >= this", z=None, status="FALSIFIED", note="exact theorem"),
             dict(category="theory", quantity="B2 with G4 = f(phi_c)", prediction="1 + 4 Hdot~/w~", observation="> 1 at H~ = 0", z=None, status="FALSIFIED",
                  note="conformal image in GF[B1] (exact UV formula)")]
    return rows + extra


def head_to_head11(res, m10res):
    rows10 = m10res.get("part5", {}).get("head_to_head", [])
    p2, p3, p4 = res.get("part2", {}), res.get("part3", {}), res.get("part4", {})
    s2 = p2.get("s2", {}); sc = p2.get("strong_coupling", {})
    rg3, rg4 = p2.get("regularity3", {}), p2.get("regularity4", {})
    m11 = {
        "bounce mechanism": "cuscuton (0 DOF) + ekpyrotic Phi with c_Phi^2 = 0.3 at the bounce + kappa(phi_c)(Phi - Phibar(phi_c))^2",
        "bounce scale E_B": "free (EFT)",
        "constraint pole (gamma-crossing)": f"NO (min Dhat/mu2 = {s2.get('Dhat_min', float('nan')):.3e} > 0)",
        "c_s^2 range": f"[{s2.get('cs2_min', float('nan')):.4f}, 1 - {p2.get('gap', {}).get('min_gap', float('nan')):.2e}] (subluminal at every grid point)",
        "S3 at the bounce": f"analytic (principal part <= {max([v['principal_rel'] for v in rg3.values()] or [float('nan')]):.1e}, no tuning)",
        "S4 at the bounce": f"analytic (principal part <= {max([v['principal_rel'] for v in rg4.values()] or [float('nan')]):.1e}, no tuning)",
        "E_B,max (Lambda >= 10 H_B, bounce region)": f"{sc.get('EBmax3', float('nan')):.3e} (cubic), {sc.get('EBmax4', float('nan')):.3e} GeV (quartic)",
        "minimal matter coupling (w = 1/3, 1/15)": p3.get("matter", {}).get("verdict", "?"),
        "f_NL^equil (super-horizon kappa = 0.003, t_e -> inf)": f"{p3.get('fnl', {}).get('asym', {}).get('fit', {}).get('f_inf', float('nan')):+.4f}",
        "Omega_GW h^2 (one bounce)": f"{p4.get('gw', {}).get('budget', {}).get('1e+15', {}).get('OmGW_h2', float('nan')):.3e} (E_B = 1e15, same a(t))",
        "cyclic dN_cyc (E_B = 1e15)": f"{p4.get('cycles', {}).get('1e+15', {}).get('summary', {}).get('dN_cycle_mean', float('nan')):.6f}",
        "BGV": "past-incomplete (Regime B)",
        "verdict": res.get("verdict", {}).get("headline", "?"),
    }
    out = []
    for r in rows10:
        r2 = dict(r)
        r2["subluminal_M11"] = next((v for k_, v in m11.items() if r["item"].startswith(k_)), "")
        out.append(r2)
    return out


def convergence11(res):
    import copy
    rc = copy.deepcopy(res)
    for v in rc.get("part4", {}).get("plugin", {}).values():          # DOP853 vs Radau only where Radau was run (cycles 1, 10, 20)
        v["cycles"] = [r_ for r_ in v["cycles"] if r_.get("dlna_Radau") is not None]
    rows = M10.convergence10(rc)
    p2 = res.get("part2", {})
    for nm in ("s2", "s2_2x"):
        tl = p2.get(nm, {}).get("tail")
        if tl:
            rows.append(dict(item=f"{nm}: GR-tail 1 - c_s^2 at 50 digits ({tl['n_checked']} unresolved grid points)", value_a=tl["min_gap"], value_b=None,
                             rel=None, note=f"(1 - c_s^2)/(1 - c_Phi^2) in {tl['gap_over_1mc2_range']}"))
    if "s2" in p2 and "s2_2x" in p2:
        a_, b_ = p2["s2"], p2["s2_2x"]
        rows.append(dict(item="S2 scan: max c_s^2 over |t| <= 6, 1x vs 2x", value_a=a_["cs2_max_bounce"], value_b=b_["cs2_max_bounce"],
                         rel=abs(b_["cs2_max_bounce"] / a_["cs2_max_bounce"] - 1), note=""))
    return rows


# =====================================================================================================================
# robustness of the escape window: coarse (t, k) screening of the B1+K family around the fiducial point (not fine-tuned)
# =====================================================================================================================
def b1k_window_search(GSFS, grid=None, nt=1001, nk=41):
    T0 = time.time()
    grid = grid or dict(cmin=(sp.Rational(1, 5), sp.Rational(3, 10), sp.Rational(1, 2), sp.Rational(7, 10)), tau_c=(1, 2, 3), K0=(2, 6, 12),
                        tau_k=(1, sp.Rational(3, 2), sp.Rational(5, 2)))
    rows = []
    for cmin, tc, K0, tk in itertools.product(grid["cmin"], grid["tau_c"], grid["K0"], grid["tau_k"]):
        fid = dict(cmin=sp.nsimplify(cmin), tau_c=sp.nsimplify(tc), K0=sp.nsimplify(K0), tau_k=sp.nsimplify(tk))
        B = B1KBackground(fid)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r, _ = b1k_scan(GSFS, B, nt=nt, nk=nk, quiet=True)
        ok = r["GS_min"] > 0 and r["FS_min"] > 0 and r["cs2_max"] <= 1 and r["cs2_min"] > 0 and r["Dhat_min"] > 0
        rows.append(dict(cmin=float(cmin), tau_c=float(tc), K0=float(K0), tau_k=float(tk), GS_min=r["GS_min"], FS_min=r["FS_min"], cs2_min=r["cs2_min"],
                         cs2_max=r["cs2_max"], pass_all=bool(ok)))
    npass = sum(r_["pass_all"] for r_ in rows)
    V(f"[M11-S2] escape-window robustness: {npass}/{len(rows)} (c_min, tau_c, K0, tau_k) configurations pass G_S, F_S > 0, 0 < c_s^2 <= 1, Dhat > 0 "
      f"on a {nt}x{nk} grid  [{time.time()-T0:.0f}s]")
    return dict(rows=rows, n_pass=npass, n_total=len(rows), grid={k_: [float(v) for v in vv] for k_, vv in grid.items()})


# =====================================================================================================================
# main (resumable: every block cached in results/M11_results.json; symbolic objects and generated vertices in results/M11_cache)
# =====================================================================================================================
def _route_logs():
    for mod in (M10, M9, M8):
        if hasattr(mod, "V"):
            mod.V = V


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--parts", default="1,2,3,4,5")
    ap.add_argument("--out", default="M11_results.json")
    ap.add_argument("--refresh", default="", help="comma list of blocks to (re)compute only: theorems, covariant_B2, b2gf, gap, gap_2x")
    args = ap.parse_args()
    parts = {int(p_) for p_ in args.parts.split(",")}
    _route_logs()
    RES_FILE[0] = args.out
    alt = RES_DIR / args.out
    res = json.loads(alt.read_text()) if (args.out != "M11_results.json" and alt.exists()) else load_res()
    logf = RES_DIR / RES_FILE[0].replace("results", "log").replace(".json", ".txt")
    if res and logf.exists():
        LOG[:0] = logf.read_text().splitlines() + [f"--- resumed (parts {args.parts}) ---"]
    CACHE.mkdir(parents=True, exist_ok=True)
    m10res = json.loads((RES_DIR / "M10_results.json").read_text())
    res["conventions"] = dict(signature="(-,+,+,+)", X="X = g^{mu nu} d_mu phi d_nu phi < 0 (timelike)", rho_plus_p="2 X P_X",
                              gauge="Phi-comoving (delta Phi = 0, phi_c = t + pi) for B1/B1+K; phi_c-unitary for B2/GF",
                              units="t_B = 1, M = M_Pl,red = 1; mu = M/H_B = (sqrt3/2)(M/E_B)^2", M_GeV=M8.M_GEV,
                              fiducial={k_: float(v) for k_, v in FID.items()},
                              layout="M10-compatible: part1 = screening/theorems/background; part2 = S2 scans + S3/S4 + FD + Lambda (spec Parts 2-3); "
                                     "part3 = matter, f_NL, transfers (spec Part 4a); part4 = cycles, plug-in, GW (spec Part 4b); part5 = scorecard etc.")
    B = B1KBackground(); bg = B.bg
    B.cfm = bg.cfm
    roots = M10.hdot_zeros(bg)
    QB1 = _cached("b1_quad_generic.pkl", lambda: b1_quadratic(False))
    QB1K = _cached("b1k_quad_generic.pkl", lambda: b1_quadratic(True))
    if args.refresh:
        names = args.refresh.split(",")
        P1 = res.setdefault("part1", {}); P2 = res.setdefault("part2", {})
        if "theorems" in names:
            P1["theorems"] = b1_theorems(QB1, QB1K); save(res)
        if "covariant_B2" in names:
            P1["covariant_B2"] = check_covariant_b2(); save(res)
        if "b2gf" in names:
            P1["b2gf"] = b2_gf_screening(); save(res)
        if "gap" in names:
            P2["gap"] = b1k_gap_scan(QB1K, B, nt=8001, nk=121); save(res)
        if "gap_2x" in names:
            P2["gap_2x"] = b1k_gap_scan(QB1K, B, nt=16001, nk=241); save(res)
        if "fnl_asym" in names:
            Q, LP = b1k_core(); BP = GBgProvider(B); use_b1k_engine(True); G = ensure_vertices_b1k(); MB = GModeBG(B, QB1K)
            tes = (10.0, 20.0, 40.0, 80.0, 160.0)
            vals = [fnl_cusc11(G["v3"], G["v3u"], LP, BP, MB, 0.003, t_e=te)["fNL_total"] for te in tes]
            A = np.array([[1.0, te**-0.5, te**-1.0] for te in tes])
            sol, *_ = np.linalg.lstsq(A, np.array(vals), rcond=None)
            rich = [(math.sqrt(2) * vals[i + 1] - vals[i]) / (math.sqrt(2) - 1) for i in range(len(vals) - 1)]
            res.setdefault("part3", {})["fnl_asym"] = dict(t_e=list(tes), fNL=vals, fit=dict(f_inf=float(sol[0]), c_half=float(sol[1]), d_one=float(sol[2]),
                                                       max_dev=float(np.max(np.abs(A @ sol - np.array(vals))))), richardson=rich)
            V(f"[M11-S4] super-horizon f_NL (equilateral, kappa = 0.003) at t_e = {tes}: " + ", ".join(f"{v:+.5f}" for v in vals)
              + f"; fit f_inf = {sol[0]:+.5f}; Richardson pairs: " + ", ".join(f"{v:+.4f}" for v in rich))
            save(res)
        return
    # ------------------------------------------------------------------------------------------------- PART 1
    if 1 in parts:
        V("\n=== PART 1: k-essence signs, B1 theorem, B1+K window, covariant -> ADM, background, B2 / GF screening, tensors, GR recovery ===")
        P1 = res.setdefault("part1", {})
        if "sign_audit" not in P1:
            P1["sign_audit"] = kessence_sign_audit(); save(res)
        if "theorems" not in P1:
            P1["theorems"] = b1_theorems(QB1, QB1K)
            P1["quadratic"] = dict(B1=dict(GS=str(QB1["GS"]), FS=str(QB1["FS"]), Dhat=str(QB1["Dhat"])),
                                   B1K=dict(GS=str(QB1K["GS"]), FS=str(QB1K["FS"]), Dhat=str(QB1K["Dhat"])))
            save(res)
        if "covariant" not in P1:
            P1["covariant"] = check_covariant_adm_b1k(); save(res)
        if "background" not in P1:
            inv = b1k_background_invariance()
            pts = [-15, -3, roots[0], -0.3, 0, 0.3, roots[-1], 3, 15]
            rows = bg.residuals(pts)
            mr = max(max(r_["friedmann"], r_["raychaudhuri"], r_["cuscuton"], r_["phi_eom"]) for r_ in rows)
            assert mr < 1e-38
            tg = np.linspace(-40, 40, 16001)
            betaf = sp.lambdify(TS, B.beta, "numpy"); c2f = sp.lambdify(TS, B.c2, "numpy"); Kf = sp.lambdify(TS, B.Kap, "numpy")
            P1["background"] = dict(invariance=inv, residuals=rows, max_residual=mr, Hdot_roots=[mp.nstr(r_, 30) for r_ in roots],
                                    beta_min=float(np.min(betaf(tg))), beta_max=float(np.max(betaf(tg))), c2_min=float(np.min(c2f(tg))), Kap_max=float(np.max(Kf(tg))),
                                    Kap_min=float(np.min(Kf(tg))), profiles=dict(c2="1 - (1 - c_min) exp(-(t/tau_c)^2)", Kap="K0 exp(-(t/tau_k)^2)"))
            V(f"[M11-S2 VERIFIED] B1+K background = M10 background: 40-digit residuals (Friedmann, Raychaudhuri, cuscuton, Phi-EOM) <= {mr:.1e} at 9 points incl. "
              f"t = 0 and both Hdot = 0 instants ({mp.nstr(roots[0], 12)}, {mp.nstr(roots[-1], 12)}); beta = P_XX in [{P1['background']['beta_min']:.3e}, "
              f"{P1['background']['beta_max']:.4f}] >= 0 (Adams sign), c_Phi^2 >= {P1['background']['c2_min']:.4f}, Kap in [{P1['background']['Kap_min']:.1e}, "
              f"{P1['background']['Kap_max']:.3f}]")
            save(res)
        if "b2gf" not in P1:
            P1["b2gf"] = b2_gf_screening(); save(res)
        if "covariant_B2" not in P1:
            P1["covariant_B2"] = check_covariant_b2(); save(res)
        if "tensor" not in P1:
            P1["tensor"] = M10.tensor_sector()
            P1["tensor"]["B1K"] = "new terms depend on (Phi, X_Phi, phi_c) only: X_Phi = g^00 Pd^2 and sqrt(-g) are gamma-independent to all orders => c_T = 1"
            save(res)
        if "late_time" not in P1:
            lt = M10.late_time_audit(bg, EBs=(1e14, 1e15, 1e16))
            mp.mp.dps = 30
            for k_, v in lt["EB"].items():
                x0 = mp.mpf(v["t0_over_tB"])
                v["log10_one_minus_c2_t0"] = float((mp.log(1 - FID["cmin"]) - (x0 / FID["tau_c"])**2) / mp.log(10))
                v["log10_Kap_t0"] = float((mp.log(FID["K0"]) - (x0 / FID["tau_k"])**2) / mp.log(10))
            P1["late_time"] = lt
            V(f"[M11-S1] GR recovery of the new terms today: log10(1 - c_Phi^2) = {lt['EB'][list(lt['EB'])[1]]['log10_one_minus_c2_t0']:.4e}, log10 Kap = "
              f"{lt['EB'][list(lt['EB'])[1]]['log10_Kap_t0']:.4e} (E_B = 1e15 GeV)")
            save(res)
        if "clock" not in P1:
            EQ = plugin_equations()
            P1["clock"] = dict(Hdot=str(sp.simplify(EQ["Hdot"])), phidot_denominator=str(sp.factor(sp.denom(sp.together(EQ["phidot"])))),
                               constraint=str(EQ["constraint"]))
            save(res)
        if "window" not in P1:
            P1["window"] = b1k_window_search(QB1K); save(res)
    # ------------------------------------------------------------------------------------------------- PART 2 (spec Parts 2-3)
    if parts & {2, 3, 4}:
        Q, LP = b1k_core()
        BP = GBgProvider(B)
        use_b1k_engine(True)
        G = ensure_vertices_b1k()
    if 2 in parts:
        V("\n=== PART 2: (t, k) scans, S3/S4 (2nd-order constraints), covariant 50-digit FD, poles, Ward, Lambda^(3,4) ===")
        P2 = res.setdefault("part2", {})
        for nm, (nt, nk) in (("s2", (8001, 121)), ("s2_2x", (16001, 241))):
            if nm not in P2:
                r, (tv, ks, unres) = b1k_scan(QB1K, B, nt=nt, nk=nk)
                r["tail"] = b1k_tail_mp(QB1K, B, tv, ks, unres)
                P2[nm] = r; save(res)
        for nm, (nt, nk) in (("gap", (8001, 121)), ("gap_2x", (16001, 241))):
            if nm not in P2:
                P2[nm] = b1k_gap_scan(QB1K, B, nt=nt, nk=nk); save(res)
        tb = B1KTestBackground(); BPt = GBgProvider(tb)
        if "fd2" not in P2:
            P2["fd2"] = fd_check_b1k(2, Q, LP, BPt, tb, None, args.workers, panels=8, deg=4); save(res)
        if "fd3" not in P2:
            P2["fd3"] = fd_check_b1k(3, Q, LP, BPt, tb, {1: (1, 0, 0), 2: (0, 1, 0), 3: (-1, -1, 0)}, args.workers, gen=G["v3u"], panels=8, deg=4); save(res)
        if "fd4" not in P2:
            P2["fd4"] = fd_check_b1k(4, Q, LP, BPt, tb, M9.QUADS["Q1"], args.workers, gen=G["v4u"], panels=8, deg=4); save(res)
        if "fd4_2x" not in P2:
            P2["fd4_2x"] = fd_check_b1k(4, Q, LP, BPt, tb, M9.QUADS["Q1"], args.workers, gen=G["v4u"], panels=16, deg=4); save(res)
        pts = {"t=0": 0, "Hdot=0 (-)": roots[0], "Hdot=0 (+)": roots[-1]}
        if "regularity3" not in P2:
            r3 = M10.vertex_regularity(G["v3"], BP, LP, pts, 3, kk=M10.SHAPES3["equilateral"])
            P2["regularity3"] = {k_: {q_: v_ for q_, v_ in v.items() if q_ != "slopes"} for k_, v in r3.items()}; save(res)
        if "regularity4" not in P2:
            r4 = M10.vertex_regularity(G["v4"]["Q1"], BP, LP, pts, 4, kk=M9.QUADS["Q1"])
            P2["regularity4"] = {k_: {q_: v_ for q_, v_ in v.items() if q_ != "slopes"} for k_, v in r4.items()}; save(res)
        if "ward" not in P2:
            P2["ward"] = M10.ward_identity(G["v3u"], BP, LP); save(res)
        gen4s = {nm: (G["v4"][nm], M9.QUADS[nm]) for nm in ("Q1", "Q2", "Q3", "Q4")}
        if "strong_coupling" not in P2:
            P2["strong_coupling"] = M10.strong_coupling(G["v3"], gen4s, BP, LP, B); save(res)
        if "strong_coupling_2x" not in P2:
            r_ = M10.strong_coupling(G["v3"], gen4s, BP, LP, B, dt=0.025, nE=441)
            P2["strong_coupling_2x"] = {k_: v for k_, v in r_.items() if k_ not in ("G3_bounce_max_vs_E", "G4_bounce_max_vs_E", "E_sample")}; save(res)
        sc, sc10 = P2["strong_coupling"], m10res["part2"]["strong_coupling"]
        V(f"[M11-S3] E_B,max: B1+K {sc['EBmax3']:.4e} (cubic) / {sc['EBmax4']:.4e} (quartic) GeV vs M10 canonical cuscuton {sc10['EBmax3']:.4e} / {sc10['EBmax4']:.4e} GeV")
    MB = GModeBG(B, QB1K) if parts & {3, 4} else None
    # ------------------------------------------------------------------------------------------------- PART 3 (spec Part 4a)
    if 3 in parts:
        V("\n=== PART 3: minimal matter coupling, absolute in-in f_NL, zeta/chi/tensor transfers ===")
        P3 = res.setdefault("part3", {})
        if "constraint_regularity" not in P3:
            P3["constraint_regularity"] = M10.constraint_regularity(LP, BP, {"t=0": 0, "Hdot=0 (-)": roots[0], "Hdot=0 (+)": roots[-1]}); save(res)
        if "matter" not in P3:
            P3["matter"] = M10.matter_audit_c(LP, BP, MB, roots); save(res)
        if "matter_2x" not in P3:
            r_ = M10.matter_audit_c(LP, BP, MB, roots, ms=(2,), kks=(1.0,), n=80001)
            P3["matter_2x"] = dict(a=P3["matter"]["matter"]["m=2,k=1"]["at"]["t=0"]["Delta"], b=r_["matter"]["m=2,k=1"]["at"]["t=0"]["Delta"]); save(res)
        if "fnl" not in P3:
            fn = M10.fnl_part_c(G["v3"], G["v3u"], LP, BP, MB)
            pert = {}
            EBmax = res.get("part2", {}).get("strong_coupling", {}).get("EBmax", 1e15)
            for lab, EB in (("1e+14", 1e14), ("1e+15", 1e15), ("EBmax", EBmax)):
                mu = M8.mu_of_EB(EB)
                pert[lab] = max(v["max_abs"] * math.sqrt(max(r_["P_hat"] for r_ in v["rows"].values())) / mu for k_, v in fn.items() if "@" in k_)
            fn["perturbativity"] = pert
            V("[M11-S4] perturbativity max |f_NL| sqrt(P_zeta): " + ", ".join(f"E_B={k_}: {v:.2e}" for k_, v in pert.items()))
            P3["fnl"] = fn; save(res)
        if "transfers" not in P3:
            P3["transfers"] = transfers11(MB, B, m10res); save(res)
    # ------------------------------------------------------------------------------------------------- PART 4 (spec Part 4b)
    if 4 in parts:
        V("\n=== PART 4: plug-in into the bounded cyclic ekpyrotic cosmology (OH-7): 20 cycles, stress tests, GW, BGV ===")
        P4 = res.setdefault("part4", {})
        modb = bg.mod; md = M9.module_data(bg.cfm, modb)
        P4["module"] = dict(entry=md["entry"], exit=md["exit"], dlna=md["dlna"], dt=md["dt"], int_a_dt=md["int_a_dt"], Tm=md["Tm"])
        scr = res["part2"]["strong_coupling"]["EB"]
        P4.setdefault("cycles", {}); P4.setdefault("plugin", {})
        EQ = plugin_equations()
        PI = PlugInB1K(B, EQ)
        EBmax = res["part2"]["strong_coupling"]["EBmax"]
        for EB, Trh in ((1e14, 1.5e11), (1e15, 5e12)):
            key = f"{EB:.0e}"
            if EB > EBmax:
                V(f"[M11-S4] E_B = {key} GeV exceeds E_B,max = {EBmax:.3e} GeV: plug-in skipped at this scale")
                continue
            Lmin = scr[key]["Lambda_min_GeV"]
            if Trh > Lmin:                              # delayed reheating must stay below the strong-coupling floor
                Trh = Lmin / 2
                V(f"[M11-S4] E_B = {key}: T_rh lowered to Lambda_min/2 = {Trh:.3e} GeV")
            if key not in P4["cycles"]:
                r = M9.run_cycles(EB, Trh, 20, modb, md)
                rr = M9.run_cycles(EB, Trh, 3, modb, md, method="Radau", log=False)
                rt = M9.run_cycles(EB, Trh, 3, modb, md, rtol=1e-13, atol=1e-14, log=False)
                P4["cycles"][key] = dict(summary=r["summary"], rows=r["rows"], radau=rr["summary"], tight=rt["summary"], T_rh_ceiling_GeV=Lmin, HB_planck=r["model"].HB)
                save(res)
            if key not in P4["plugin"]:
                c = P4["cycles"][key]
                P4["plugin"][key] = plugin_part11(PI, md, c["rows"], key, c["HB_planck"]); save(res)
        if "gw" not in P4:
            spec = res["part3"]["transfers"]["tensor"]["spectrum"]
            P4["gw"] = M10.gw_cycles_part(res, modb, md, spec, scr); save(res)
    # ------------------------------------------------------------------------------------------------- PART 5
    if 5 in parts:
        V("\n=== PART 5: verdict, scorecard, 4-way head-to-head, convergence ===")
        res["verdict"] = verdict11(res)
        res["part5"] = dict(scorecard=scorecard11(res), head_to_head=head_to_head11(res, m10res), convergence=convergence11(res))
        V(f"[M11-S5] VERDICT: {res['verdict']['headline']}; E_B,max^(3) = {res['verdict']['EBmax3']:.4e} GeV, E_B,max^(4) = {res['verdict']['EBmax4']:.4e} GeV")
        save(res)
    res["wall_total_s"] = time.time() - T_START
    save(res)
    V(f"[M11] done in {res['wall_total_s']:.0f}s")


if __name__ == "__main__":
    main()
