#!/usr/bin/env python3
"""
M6 — OH-7 Deep Dive: Macroscopic Janus Polymer Bianchi IX (Phase 3B, Mission 1)
================================================================================
Everything is derived here from the metric  ds^2 = -N^2 dt^2 + sum_i a_i(t)^2 (sigma^i)^2/(4 k_0)
(SU(2) Euler one-forms) with G = c = hbar = 1 (l_Pl = 1, rho_Pl = 1):

  Part 1  SymPy: Cartan-frame Einstein tensor -> minisuperspace Lagrangian -> Legendre transform to (c_i, p_i)
          -> spin connection Gamma_i(p) -> K-type (AWE mu-bar, holonomies of the extrinsic-curvature variable)
          and A-type (connection-based, holonomies of the Ashtekar connection) effective Hamiltonians,
          isotropic and lambda->0 limits, Hamilton equations in (x_i = ln p_i, h_i = mubar_i c_i).
  Part 2  Ensembles (forward and backward in time) for Cases A-D, Janus classification, exact BGV quadratures.
  Part 3  Macroscopic scaling (M_r = 1e2 ... 1e12, gamma = 0.2375 / 0.274) and scaling-law extrapolation.
  Part 4  Confrontation with OBSERVATIONAL_BENCHMARKS_2026.md (z-scores, viable window).
  Part 5  Constraint monitoring, DOP853 vs Radau, 2x tolerance refinement, predictability horizon.

Usage:  python M6_OH7_macroscopic_janus_bianchiIX.py [--fast] [--workers N]
Outputs: results/M6_results.json, results/M6_log.txt
"""
import argparse
import json
import math
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
RES_DIR = HERE / "results"
T_START = time.time()
LOG = []


def V(msg):
    """Log a line (VERIFIED / FALSIFIED / TENSION ... statements are only printed after their assert passes)."""
    print(msg, flush=True)
    LOG.append(msg)


# =====================================================================================================
# PART 1 — SYMBOLIC DERIVATION FROM THE METRIC
# =====================================================================================================
def derive_symbolic():


    tt, th, ph, ps = sp.symbols("t theta phi psi", real=True)
    k0 = sp.Symbol("k_0", positive=True)
    XC = (tt, th, ph, ps)
    sig = [sp.Matrix([0, sp.cos(ps), sp.sin(ps) * sp.sin(th), 0]),
           sp.Matrix([0, sp.sin(ps), -sp.cos(ps) * sp.sin(th), 0]),
           sp.Matrix([0, 0, sp.cos(th), 1])]
    def d1(w, X=XC):
        n = len(X); return sp.Matrix(n, n, lambda m, q: sp.diff(w[q], X[m]) - sp.diff(w[m], X[q]))
    def wedge(u, w):
        n = len(u); return sp.Matrix(n, n, lambda m, q: u[m] * w[q] - u[q] * w[m])
    for i in range(3):
        rhs = sp.zeros(4, 4)
        for j in range(3):
            for k in range(3):
                rhs += sp.Rational(1, 2) * sp.LeviCivita(i, j, k) * wedge(sig[j], sig[k])
        assert (d1(sig[i]) - rhs).applyfunc(sp.simplify) == sp.zeros(4, 4)
    V("[M6-S1 VERIFIED] SU(2) Euler one-forms: d sigma^i = +(1/2) eps_ijk sigma^j ^ sigma^k (exact).")

    def cartan_einstein(cof, X, sig_eta):
        """Unique torsion-free metric connection from Cartan I and curvature from Cartan II, for a coframe whose
        frame components depend on X[0]=t only after projection (homogeneous). Returns (de, W, Ric, Rsc)."""
        n = len(cof)
        Em = sp.Matrix([[cof[a][m] for m in range(n)] for a in range(n)]).inv().applyfunc(sp.simplify)
        de = [(Em.T * d1(cof[a], X) * Em).applyfunc(sp.simplify) for a in range(n)]
        for a in range(n):
            assert all(sp.diff(de[a][b, c], x) == 0 for b in range(n) for c in range(n) for x in X[1:])
        eta = sp.diag(*sig_eta)
        ws = {(a, b, c): sp.Symbol(f"w_{a}{b}{c}") for a in range(n) for b in range(a + 1, n) for c in range(n)}
        def wl(a, b, c):
            if a == b: return 0
            return ws[(a, b, c)] if a < b else -ws[(b, a, c)]
        wu = lambda a, b, c: eta[a, a] * wl(a, b, c)
        eqs = [de[a][c, d] - (wu(a, c, d) - wu(a, d, c)) for a in range(n) for c in range(n) for d in range(c + 1, n)]
        sol = sp.solve(eqs, list(ws.values()), dict=True); assert len(sol) == 1
        W = [[[sp.simplify(sp.sympify(wu(a, b, c)).subs(sol[0])) for c in range(n)] for b in range(n)] for a in range(n)]
        def Riem(a, b, p, q):
            r = 0
            for c in range(n):
                f = W[a][b][c]
                df = [sp.diff(f, X[0])] + [0] * (n - 1)
                r += df[p] * int(c == q) - df[q] * int(c == p) + f * de[c][p, q]
                r += W[a][c][p] * W[c][b][q] - W[a][c][q] * W[c][b][p]
            return r
        Ric = sp.Matrix(n, n, lambda b, q: sp.simplify(sum(Riem(a, b, a, q) for a in range(n))))
        Rsc = sp.simplify(sum(eta[b, b] * Ric[b, b] for b in range(n)))
        return de, W, Ric, Rsc, eta

    A = [sp.Function(f"a{i}", positive=True)(tt) for i in (1, 2, 3)]
    cof4 = [sp.Matrix([1, 0, 0, 0])] + [A[i] / (2 * sp.sqrt(k0)) * sig[i] for i in range(3)]
    de4, W4, Ric4, R4, eta4 = cartan_einstein(cof4, XC, (-1, 1, 1, 1))
    G4 = (Ric4 - sp.Rational(1, 2) * eta4 * R4).applyfunc(sp.simplify)
    a1, a2, a3 = A
    ad = [sp.diff(x, tt) for x in A]
    R3 = -2 * k0 * (a1**4 + a2**4 + a3**4 - 2 * a1**2 * a2**2 - 2 * a2**2 * a3**2 - 2 * a3**2 * a1**2) / (a1**2 * a2**2 * a3**2)
    G00_expect = ad[0] * ad[1] / (a1 * a2) + ad[1] * ad[2] / (a2 * a3) + ad[2] * ad[0] / (a3 * a1) + R3 / 2
    assert sp.simplify(G4[0, 0] - G00_expect) == 0
    assert all(sp.simplify(G4[i, j]) == 0 for i in range(4) for j in range(4) if i != j)
    V(f"[M6-S1 VERIFIED] Cartan frame: G_00 = sum_(i<j) a_i' a_j'/(a_i a_j) + (1/2) R3, R3 = {sp.factor(R3)}; G_ab diagonal (class A, no momentum constraint).")
    V(f"  [t={time.time()-T_START:.1f}s]")

    # --- Minisuperspace Lagrangian (G=1) and its equivalence with the metric Einstein equations ---
    G_N = 1
    V0 = 2 * sp.pi**2 / k0**sp.Rational(3, 2)
    l0 = V0**sp.Rational(1, 3)
    Mr, pchi_s = sp.symbols("M_r p_chi", positive=True)
    chi_f = sp.Function("chi")(tt)
    U0, cc = sp.symbols("V_0 c", positive=True)
    Uchi = lambda x: -U0 * sp.exp(-cc * x)
    Vol = V0 * a1 * a2 * a3
    Lg = Vol * (-(ad[0] * ad[1] / (a1 * a2) + ad[1] * ad[2] / (a2 * a3) + ad[2] * ad[0] / (a3 * a1)) / (8 * sp.pi) + R3 / (16 * sp.pi))
    def EL(L, q):
        return sp.diff(L, q) - sp.diff(sp.diff(L, sp.diff(q, tt)), tt)
    for i in range(3):
        lhs = EL(Lg, A[i]); rhs = -(V0 / (8 * sp.pi)) * (a1 * a2 * a3 / A[i]) * G4[i + 1, i + 1]
        assert sp.simplify(lhs - rhs) == 0
    Egy = sp.simplify(sum(ad[i] * sp.diff(Lg, ad[i]) for i in range(3)) - Lg)
    assert sp.simplify(Egy + Vol * G4[0, 0] / (8 * sp.pi)) == 0
    V("[M6-S1 VERIFIED] Minisuperspace L_grav: E-L_i = -(V0/8pi)(a1a2a3/a_i) G_ii and energy function = -V G_00/(8pi) (exact, all i).")
    # matter: radiation + scalar; E-L reproduce G_ii = 8 pi P_i  (checked via combined Lagrangian)
    Lm = -Mr * Vol**sp.Rational(-1, 3) + Vol * (sp.diff(chi_f, tt)**2 / 2 - Uchi(chi_f))
    rho_r = Mr * Vol**sp.Rational(-4, 3); P_r = rho_r / 3
    rho_chi = sp.diff(chi_f, tt)**2 / 2 + Uchi(chi_f); P_chi = sp.diff(chi_f, tt)**2 / 2 - Uchi(chi_f)
    for i in range(3):
        lhs = EL(Lg + Lm, A[i])
        rhs = -(V0 / (8 * sp.pi)) * (a1 * a2 * a3 / A[i]) * (G4[i + 1, i + 1] - 8 * sp.pi * (P_r + P_chi))
        assert sp.simplify(lhs - rhs) == 0
    V("[M6-S1 VERIFIED] With radiation (rho_r = M_r/V^(4/3)) + scalar: E-L_i <=> G_ii = 8 pi (P_r + P_chi) exactly.")
    V(f"  [t={time.time()-T_START:.1f}s]")

    # --- Legendre transform to (p_i, c_i) without assuming any LQC convention ---
    P = [sp.Function(f"p{i}", positive=True)(tt) for i in (1, 2, 3)]
    a_of_p = [sp.sqrt(P[1] * P[2] / P[0]) / l0, sp.sqrt(P[0] * P[2] / P[1]) / l0, sp.sqrt(P[0] * P[1] / P[2]) / l0]
    for i, (j, k) in enumerate(((1, 2), (0, 2), (0, 1))):
        assert sp.simplify((l0**2 * a_of_p[j] * a_of_p[k]) - P[i]) == 0
    pd_s = sp.symbols("pd1:4", real=True); ps_s = sp.symbols("P1:4", positive=True)
    sub_a = {A[i]: a_of_p[i] for i in range(3)}
    Lg_p = Lg.subs({sp.diff(A[i], tt): sp.diff(a_of_p[i], tt) for i in range(3)}).subs(sub_a)
    Lg_p = Lg_p.subs({sp.diff(P[i], tt): pd_s[i] for i in range(3)}).subs({P[i]: ps_s[i] for i in range(3)})
    Lg_p = sp.simplify(Lg_p)
    pi_s = [sp.simplify(sp.diff(Lg_p, pd_s[i])) for i in range(3)]
    gam = sp.Symbol("gamma", positive=True)
    c_s = sp.symbols("c1:4", real=True)
    # classical velocity a_i' in terms of (p, pdot) and the candidate c_i := -8 pi gamma pi_i
    adot_p = [sp.diff(a_of_p[i], tt).subs({sp.diff(P[j], tt): pd_s[j] for j in range(3)}).subs({P[j]: ps_s[j] for j in range(3)}) for i in range(3)]
    for i in range(3):
        assert sp.simplify(-8 * sp.pi * gam * pi_s[i] - gam * l0 * adot_p[i]) == 0
    V("[M6-S1 VERIFIED] Legendre: momentum pi_i = dL/dp_i' satisfies c_i := -8 pi gamma pi_i = gamma l0 a_i' (=> {c_i, p_j} = 8 pi gamma delta_ij).")
    # Hamiltonian
    sol_pd = sp.solve([sp.Eq(-8 * sp.pi * gam * pi_s[i], c_s[i]) for i in range(3)], pd_s, dict=True)[0]
    Ham_g = sp.simplify((sum(pd_s[i] * pi_s[i] for i in range(3)) - Lg_p).subs(sol_pd))
    Vp = sp.sqrt(ps_s[0] * ps_s[1] * ps_s[2])
    R3_p = sp.simplify(R3.subs({A[i]: a_of_p[i] for i in range(3)}).subs({P[j]: ps_s[j] for j in range(3)}))
    Ham_K_cl = -(ps_s[0] * ps_s[1] * c_s[0] * c_s[1] + ps_s[1] * ps_s[2] * c_s[1] * c_s[2] + ps_s[0] * ps_s[2] * c_s[0] * c_s[2]) / (8 * sp.pi * gam**2 * Vp) \
               - Vp * R3_p / (16 * sp.pi)
    assert sp.simplify(Ham_g - Ham_K_cl) == 0
    V("[M6-S1 VERIFIED] Exact classical Hamiltonian H = -(1/(8 pi gamma^2 V)) sum_(i<j) p_i p_j c_i c_j - V R3(p)/(16 pi) + V rho  (no c_i^2 terms).")
    V(f"  R3(p) = {sp.factor(R3_p)}")
    V(f"  [t={time.time()-T_START:.1f}s]")

    # --- 3D spin connection Gamma_i(p) (Cartan I on the spatial coframe), A-type variables ---
    X3 = (tt, th, ph, ps)
    cof3 = [A[i] / (2 * sp.sqrt(k0)) * sig[i] for i in range(3)]
    # 3D frame: restrict to spatial coords (theta, phi, psi)
    cof3s = [sp.Matrix([cof3[i][m] for m in (1, 2, 3)]) for i in range(3)]
    X3s = (th, ph, ps)
    Em3 = sp.Matrix([[cof3s[a][m] for m in range(3)] for a in range(3)]).inv().applyfunc(sp.simplify)
    de3 = [(Em3.T * d1(cof3s[a], X3s) * Em3).applyfunc(sp.simplify) for a in range(3)]
    ws3 = {(a, b, c): sp.Symbol(f"u_{a}{b}{c}") for a in range(3) for b in range(a + 1, 3) for c in range(3)}
    def wl3(a, b, c):
        if a == b: return 0
        return ws3[(a, b, c)] if a < b else -ws3[(b, a, c)]
    eqs3 = [de3[a][c, d] - (wl3(a, c, d) - wl3(a, d, c)) for a in range(3) for c in range(3) for d in range(c + 1, 3)]
    sol3 = sp.solve(eqs3, list(ws3.values()), dict=True)[0]
    w3 = lambda a, b, c: sp.simplify(sp.sympify(wl3(a, b, c)).subs(sol3))
    # Gamma^i (frame components along e^c):  Gamma^i_c = -(1/2) eps_ijk w_jk c ; component along fiducial omega^i = sigma^i/(2 sqrt k0): multiply by a_i
    Gam = []
    for i in range(3):
        comps = [sp.simplify(-sp.Rational(1, 2) * sum(sp.LeviCivita(i, j, k) * w3(j, k, c) for j in range(3) for k in range(3))) for c in range(3)]
        assert all(comps[c] == 0 for c in range(3) if c != i)   # diagonal Bianchi IX: Gamma^i along e^i only
        Gam.append(sp.simplify(comps[i] * A[i]))
    Gam_expect = [sp.sqrt(k0) * (a2 / a3 + a3 / a2 - a1**2 / (a2 * a3)), sp.sqrt(k0) * (a1 / a3 + a3 / a1 - a2**2 / (a1 * a3)),
                  sp.sqrt(k0) * (a1 / a2 + a2 / a1 - a3**2 / (a1 * a2))]
    sgnG = sp.simplify(Gam[0] / Gam_expect[0])
    assert sgnG in (1, -1) and all(sp.simplify(Gam[i] - sgnG * Gam_expect[i]) == 0 for i in range(3))
    V(f"[M6-S1 VERIFIED] Spin connection (Cartan I, 3D): Gamma_1 = {sgnG}*sqrt(k0)(a2/a3 + a3/a2 - a1^2/(a2 a3)) (+cyclic); isotropic Gamma = {sgnG}*sqrt(k0).")
    Gam_p = [sp.simplify((l0 * Gam[i]).subs({A[j]: a_of_p[j] for j in range(3)}).subs({P[j]: ps_s[j] for j in range(3)})) for i in range(3)]
    for i in range(3):
        for j in range(3):
            assert sp.simplify(sp.diff(Gam_p[i], ps_s[j]) - sp.diff(Gam_p[j], ps_s[i])) == 0
    V("[M6-S1 VERIFIED] d(l0 Gamma_i)/dp_j symmetric => c^A_i = c_i + l0 Gamma_i(p) is canonical: {c^A_i, c^A_j} = 0, {c^A_i, p_j} = 8 pi gamma delta_ij.")
    cA = sp.symbols("cA1:4", real=True)
    Ham_A_cl = sp.expand(Ham_K_cl.subs({c_s[i]: cA[i] - Gam_p[i] for i in range(3)}, simultaneous=True))
    polyA = sp.Poly(Ham_A_cl, *cA)
    for mon in polyA.monoms():
        assert max(mon) <= 1  # only c_i c_j (i != j), linear c_i, constant: unambiguous holonomy replacement
    lin = [sp.simplify(polyA.coeff_monomial(cA[i])) for i in range(3)]
    lin_expect = [sgnG * 2 * sp.sqrt(k0) * l0 * ps_s[1] * ps_s[2] / (8 * sp.pi * gam**2 * Vp),
                  sgnG * 2 * sp.sqrt(k0) * l0 * ps_s[0] * ps_s[2] / (8 * sp.pi * gam**2 * Vp),
                  sgnG * 2 * sp.sqrt(k0) * l0 * ps_s[0] * ps_s[1] / (8 * sp.pi * gam**2 * Vp)]
    assert all(sp.simplify(lin[i] - lin_expect[i]) == 0 for i in range(3))
    V("[M6-S1 VERIFIED] A-type classical H(c^A,p): linear term = (2 sqrt(k0) l0/(8 pi gamma^2 V)) (p2p3 c1 + p1p3 c2 + p1p2 c3) * sign  (Wilson-Ewing structure).")
    V(f"  [t={time.time()-T_START:.1f}s]")

    # ---------- A-type <-> K-type orientation symmetry: H_A(-c, p; -Gamma) = H_A(c, p; Gamma) after polymerisation ----------
    return dict(tt=tt, k0=k0, gam=gam, Mr=Mr, U0=U0, cc=cc, ps_s=ps_s, c_s=c_s, cA=cA, Vp=Vp, R3_p=R3_p,
                Ham_K_cl=Ham_K_cl, Ham_A_cl=Ham_A_cl, polyA=polyA, Gam_p=Gam_p, sgnG=sgnG, l0=l0, V0=V0)


def polymerise_and_build(S):
    """K-type and A-type effective Hamiltonians, limits, and lambdified equations of motion."""
    k0, gam, Mr, U0, cc = S["k0"], S["gam"], S["Mr"], S["U0"], S["cc"]
    P, C, CA, Vp = S["ps_s"], S["c_s"], S["cA"], S["Vp"]
    lam = sp.Symbol("lambda", positive=True)
    chi, pchi = sp.symbols("chi p_chi", real=True)
    mub = [lam * P[i] / Vp for i in range(3)]
    assert sp.simplify(mub[0] - lam * sp.sqrt(P[0] / (P[1] * P[2]))) == 0
    Hm = pchi**2 / (2 * Vp) + Vp * (-U0 * sp.exp(-cc * chi)) + Mr * Vp**sp.Rational(-1, 3)
    pairs = ((0, 1), (1, 2), (0, 2))
    # ---- K-type: holonomies of the extrinsic-curvature connection c_i = gamma l0 a_i' ----
    HK = -(Vp / (8 * sp.pi * gam**2 * lam**2)) * sum(sp.sin(mub[i] * C[i]) * sp.sin(mub[j] * C[j]) for i, j in pairs) \
         - Vp * S["R3_p"] / (16 * sp.pi) + Hm
    # ---- A-type: holonomies of the Ashtekar connection c^A_i = c_i + l0 Gamma_i(p) in the expanded classical H ----
    HA = Hm
    for mon, coef in zip(S["polyA"].monoms(), S["polyA"].coeffs()):
        term = coef
        for i in range(3):
            if mon[i] == 1:
                term *= sp.sin(mub[i] * CA[i]) / mub[i]
        HA += term
    # classical limits: sin(mubar c)/mubar -> c reproduces the exact classical Hamiltonians
    unpoly = lambda e: e.replace(sp.sin, lambda z: z)
    assert sp.simplify(unpoly(HK) - (S["Ham_K_cl"] + Hm)) == 0
    assert sp.simplify(sp.expand(unpoly(HA) - (S["Ham_A_cl"] + Hm))) == 0
    V("[M6-S1 VERIFIED] lambda->0 (sin(mubar c)/mubar -> c): K-type and A-type effective H reduce EXACTLY to the classical H.")
    # orientation symmetry of A-type: Gamma -> -Gamma together with c^A -> -c^A leaves H_A invariant
    HA_flip = HA
    for mon, coef in zip(S["polyA"].monoms(), S["polyA"].coeffs()):
        pass
    G = S["Gam_p"]; Gs = sp.symbols("G1:4", real=True)
    HA_gen = Hm - (Vp * S["R3_p"] / (16 * sp.pi))
    for i, j in pairs:
        HA_gen += -(P[i] * P[j] / (8 * sp.pi * gam**2 * Vp)) * (
            sp.sin(mub[i] * CA[i]) * sp.sin(mub[j] * CA[j]) / (mub[i] * mub[j])
            - Gs[j] * sp.sin(mub[i] * CA[i]) / mub[i] - Gs[i] * sp.sin(mub[j] * CA[j]) / mub[j] + Gs[i] * Gs[j])
    assert sp.simplify(sp.expand(HA_gen.subs({Gs[i]: G[i] for i in range(3)}) - HA)) == 0
    flip = HA_gen.subs({CA[i]: -CA[i] for i in range(3)}, simultaneous=True).subs({Gs[i]: -Gs[i] for i in range(3)}, simultaneous=True)
    assert sp.simplify(sp.expand(flip - HA_gen)) == 0
    V("[M6-S1 VERIFIED] A-type H = sum -(p_i p_j/(8 pi g^2 V)) [s_i s_j/(mu_i mu_j) - G_j s_i/mu_i - G_i s_j/mu_j + G_i G_j] - V R3/16pi + V rho;")
    V("                 orientation flip (Gamma -> -Gamma, c^A -> -c^A) is an exact symmetry => sign of Gamma only maps t -> -t.")

    # ---- isotropic limits (invariant submanifold p_i = p, c_i = c) ----
    p_, c_ = sp.symbols("p_iso c_iso", positive=True)
    iso = {P[0]: p_, P[1]: p_, P[2]: p_}
    hK = sp.Symbol("h_iso", real=True)
    HK_iso = sp.simplify(HK.subs(iso).subs({C[i]: c_ for i in range(3)}))
    rho_c = 3 / (8 * sp.pi * gam**2 * lam**2)
    a_iso = sp.sqrt(p_) / S["l0"]
    rho_k = 3 * k0 / (8 * sp.pi * a_iso**2)
    rho_m = sp.simplify(Hm.subs(iso) / p_**sp.Rational(3, 2))
    # constraint => sin^2 h = (rho - rho_k)/rho_c ; Friedmann H^2 from pdot = -8 pi gamma dH/dc_1
    pdot1 = -8 * sp.pi * gam * sp.diff(HK, C[0])
    H_mean = sp.simplify((pdot1 / (2 * P[0])).subs(iso).subs({C[i]: c_ for i in range(3)}))
    H_mean = sp.simplify(H_mean.subs(c_, hK * p_**sp.Rational(1, 2) / lam))
    constr_iso = sp.simplify(HK_iso.subs(c_, hK * p_**sp.Rational(1, 2) / lam) / p_**sp.Rational(3, 2))
    s2 = sp.Symbol("s2", positive=True)
    assert sp.simplify(constr_iso - (rho_m - rho_k - rho_c * sp.sin(hK)**2)) == 0
    H2 = sp.simplify(sp.expand_trig(H_mean**2).subs(sp.cos(hK)**2, 1 - sp.sin(hK)**2).subs(sp.sin(hK)**2, s2))
    assert sp.simplify(H2.subs(s2, (rho_m - rho_k) / rho_c)
                       - (8 * sp.pi / 3) * (rho_m - rho_k) * (1 - (rho_m - rho_k) / rho_c)) == 0
    V("[M6-S1 VERIFIED] K-type isotropic closed limit: H^2 = (8pi/3)(rho - rho_k)(1 - (rho - rho_k)/rho_c), rho_k = 3k0/(8 pi a^2),")
    V("                 rho_c = 3/(8 pi gamma^2 Delta) = sqrt(3)/(32 pi^2 gamma^3) rho_Pl  (bounce at rho - rho_k = rho_c, recollapse at rho = rho_k).")
    # A-type isotropic
    HA_iso = sp.simplify(HA.subs(iso).subs({CA[i]: c_ for i in range(3)}).subs(c_, hK * p_**sp.Rational(1, 2) / lam))
    D_ = sp.Symbol("D", positive=True)
    constrA = sp.simplify(HA_iso / p_**sp.Rational(3, 2))
    Gi = sp.simplify(S["Gam_p"][0].subs(iso))
    Dval = sp.simplify(lam * Gi / sp.sqrt(p_))    # = mubar * l0 * Gamma (signed)
    assert sp.simplify(Dval - S["sgnG"] * lam * sp.sqrt(k0) / a_iso) == 0
    targetA = rho_m - rho_c * (sp.sin(hK)**2 - 2 * Dval * sp.sin(hK) + (1 + gam**2) * Dval**2)
    assert sp.simplify(sp.expand(constrA - targetA)) == 0
    V("[M6-S1 VERIFIED] A-type isotropic closed limit: rho = rho_c [sin^2 h - 2 D sin h + (1+gamma^2) D^2],  D = sgn*lambda*sqrt(k0)/a")
    V("                 (connection-based k=+1 LQC form; max density rho_c (1 + 2|D| + (1+gamma^2) D^2) -> rho_c as a >> l_Pl).")

    # ---- Hamilton equations in (x_i = ln p_i, h_i = mubar_i c_i), cosmic time (N = 1) ----
    x = sp.symbols("x1:4", real=True); h = sp.symbols("h1:4", real=True)
    to_xh = {P[i]: sp.exp(x[i]) for i in range(3)}

    def eom(Hpoly, Cv):
        dHdc = [sp.diff(Hpoly, Cv[i]) for i in range(3)]
        dHdp = [sp.diff(Hpoly, P[i]) for i in range(3)]
        pdot = [-8 * sp.pi * gam * d for d in dHdc]
        cdot = [8 * sp.pi * gam * d for d in dHdp]
        mub_x = [m.subs(to_xh) for m in mub]
        sub = {Cv[i]: h[i] / mub_x[i] for i in range(3)}

        def tx(e):
            return sp.powsimp(sp.expand_power_exp(e.subs(to_xh).subs(sub)), force=True)
        xdot = [tx(pdot[i] / P[i]) for i in range(3)]
        hdot = [tx(mub[i] * cdot[i]) + h[i] * (xdot[i] - sp.Rational(1, 2) * (xdot[0] + xdot[1] + xdot[2])) for i in range(3)]
        chidot = tx(sp.diff(Hpoly, pchi)); pchidot = tx(-sp.diff(Hpoly, chi))
        return xdot, hdot, chidot, pchidot, tx(Hpoly)
    out = {}
    for name, Hp, Cv in (("K", HK, C), ("A", HA, CA)):
        out[name] = eom(Hp, Cv)
    # independent check of the transformation: d/dt of h_i = mubar_i c_i along the flow (K-type, random point)
    xdK, hdK, _, _, HKxh = out["K"]
    xv = {x[0]: sp.Rational(7, 3), x[1]: sp.Rational(5, 2), x[2]: sp.Rational(8, 3)}
    hv = {h[0]: sp.Rational(1, 3), h[1]: sp.Rational(2, 5), h[2]: sp.Rational(-1, 7)}
    num = {gam: sp.Rational(19, 80), lam: sp.Rational(3, 2), k0: 1, Mr: 5, U0: 0, cc: 4, chi: 0, pchi: 3}
    # finite-difference check: h(t+eps) from p(t+eps), c(t+eps) with c = h/mubar
    eps = sp.Rational(1, 10**12)
    pv = [sp.exp(xv[x[i]]) for i in range(3)]
    mubv = [m.subs({P[j]: pv[j] for j in range(3)}).subs(num) for m in mub]
    cv = [hv[h[i]] / mubv[i] for i in range(3)]
    sub_pc = {**{P[j]: pv[j] for j in range(3)}, **{C[j]: cv[j] for j in range(3)}, **num}
    pdotv = [(-8 * sp.pi * gam * sp.diff(HK, C[i])).subs(sub_pc) for i in range(3)]
    cdotv = [(8 * sp.pi * gam * sp.diff(HK, P[i])).subs(sub_pc) for i in range(3)]
    p2 = [pv[i] + eps * pdotv[i] for i in range(3)]; c2 = [cv[i] + eps * cdotv[i] for i in range(3)]
    mub2 = [m.subs({P[j]: p2[j] for j in range(3)}).subs(num) for m in mub]
    hd_fd = [sp.N((mub2[i] * c2[i] - hv[h[i]]) / eps, 30) for i in range(3)]
    hd_an = [sp.N(hdK[i].subs({**xv, **hv, **num}), 30) for i in range(3)]
    assert max(abs(hd_fd[i] - hd_an[i]) for i in range(3)) < 1e-9
    V("[M6-S1 VERIFIED] (x, h) Hamilton equations agree with the (p, c) flow (30-digit finite-difference check, |diff| < 1e-9).")
    return dict(out=out, x=x, h=h, chi=chi, pchi=pchi, lam=lam, rho_c=rho_c, HK=HK, HA=HA, mub=mub, Hm=Hm)


# =====================================================================================================
# NUMERICAL MODEL (lambdified from the symbolic Hamilton equations; k_0 = 1, fiducial cell = whole S^3)
# =====================================================================================================
K0_NUM = 1
V0_NUM = 2.0 * math.pi**2                 # volume of the unit S^3: V = V0 * a1 a2 a3 (total physical volume)
L0_NUM = V0_NUM ** (1.0 / 3.0)


def gamma_params(gamma):
    Delta = 4.0 * math.sqrt(3.0) * math.pi * gamma          # area gap (l_Pl^2)
    lam = math.sqrt(Delta)
    rho_c = 3.0 / (8.0 * math.pi * gamma**2 * Delta)          # = sqrt(3)/(32 pi^2 gamma^3)
    return dict(gamma=gamma, Delta=Delta, lam=lam, rho_c=rho_c)


class Model:
    """Lambdified K-type or A-type polymer Bianchi IX with scalar chi (U = -V0 e^{-c chi}) + radiation M_r/V^{4/3}.
    State y = [x1, x2, x3, h1, h2, h3, chi, p_chi, t, Lam, Lam1, Lam2, Lam3];  d/dtau = N d/dt with lapse
    N^{-2} = (8pi/3) rho_+ + H^2 + sigma^2/3  (rho_+ = rho_r + K_chi + |U|), so tau ~ e-folds away from bounce/turnaround."""

    def __init__(self, B, S, scheme):
        self.scheme = scheme
        xdot, hdot, chidot, pchidot, Hxh = B["out"][scheme]
        x, h, chi, pchi, lam = B["x"], B["h"], B["chi"], B["pchi"], B["lam"]
        gam, Mr, U0, cc, k0 = S["gam"], S["Mr"], S["U0"], S["cc"], S["k0"]
        sub = {k0: K0_NUM}
        xdot = [e.subs(sub) for e in xdot]; hdot = [e.subs(sub) for e in hdot]
        chidot = chidot.subs(sub); pchidot = pchidot.subs(sub); Hxh = Hxh.subs(sub)
        Vx = sp.exp((x[0] + x[1] + x[2]) / 2)
        l0 = sp.Float(L0_NUM, 30)
        a_dir = [sp.exp((x[1] + x[2] - x[0]) / 2) / l0, sp.exp((x[0] + x[2] - x[1]) / 2) / l0, sp.exp((x[0] + x[1] - x[2]) / 2) / l0]
        a_mean = sp.exp((x[0] + x[1] + x[2]) / 6) / l0
        Hdir = [(xdot[1] + xdot[2] - xdot[0]) / 2, (xdot[0] + xdot[2] - xdot[1]) / 2, (xdot[0] + xdot[1] - xdot[2]) / 2]
        Hmean = (xdot[0] + xdot[1] + xdot[2]) / 6
        sig2 = sum((Hi - Hmean)**2 for Hi in Hdir) / 2
        rho_r = Mr * Vx**sp.Rational(-4, 3)
        K_chi = pchi**2 / (2 * Vx**2)
        Uabs = U0 * sp.exp(-cc * chi)
        rho_plus = rho_r + K_chi + Uabs
        Ninv2 = sp.Rational(8, 3) * sp.pi * rho_plus + Hmean**2 + sig2 / 3
        N = 1 / sp.sqrt(Ninv2)
        rhs = [N * e for e in xdot + hdot + [chidot, pchidot]] + [N, N * a_mean] + [N * ad for ad in a_dir]
        self.args = list(x) + list(h) + [chi, pchi, gam, lam, Mr, U0, cc]
        self._rhs = sp.lambdify(self.args, rhs, modules="math", cse=True)
        self._dlnV = sp.lambdify(self.args, xdot[0] + xdot[1] + xdot[2], modules="math", cse=True)
        rho_c = 3 / (8 * sp.pi * gam**2 * lam**2)
        self._constr = sp.lambdify(self.args, [Hxh / (Vx * rho_c), Hxh / (Vx * (rho_plus + sig2 / (8 * sp.pi)))], modules="math", cse=True)
        # observables (cosmic time)
        R3 = S["R3_p"].subs({S["ps_s"][i]: sp.exp(x[i]) for i in range(3)}).subs(sub)
        ydot_core = xdot + hdot + [chidot, pchidot]
        core = list(x) + list(h) + [chi, pchi]
        Hd_dot = [sum(sp.diff(Hdir[i], core[k]) * ydot_core[k] for k in range(8)) for i in range(3)]
        R_eff = 2 * sum(Hd_dot[i] + Hdir[i]**2 for i in range(3)) + 2 * (Hdir[0] * Hdir[1] + Hdir[1] * Hdir[2] + Hdir[0] * Hdir[2]) + R3
        rho_chi = K_chi - Uabs
        bM = [sp.log(ad / a_mean) for ad in a_dir]          # Misner beta_i = ln(a_i / a)
        beta_p = -bM[2] / 2; beta_m = (bM[0] - bM[1]) / (2 * sp.sqrt(3))
        obs = [Vx, a_mean, rho_r, rho_chi, K_chi, Hmean, sig2, R3, R_eff, beta_p, beta_m] + Hdir
        self.obs_names = ["V", "a", "rho_r", "rho_chi", "K_chi", "H", "sigma2", "R3", "R_eff", "beta_p", "beta_m", "H1", "H2", "H3"]
        self._obs = sp.lambdify(self.args, obs, modules="math", cse=True)
        self._jac_expr = (rhs, list(x) + list(h) + [chi, pchi])
        self._jac = None
        self.Hxh = Hxh; self.xdot = xdot; self.hdot = hdot
        self.sym = dict(x=x, h=h, chi=chi, pchi=pchi, gam=gam, lam=lam, Mr=Mr, U0=U0, cc=cc)

    def build_jacobian(self):
        rhs, core = self._jac_expr
        J = sp.Matrix(rhs).jacobian(core)
        self._jac = sp.lambdify(self.args, J.tolist(), modules="math", cse=True)

    # numeric wrappers ----------------------------------------------------------------------------
    # state y[0:3] = xi_i = x_i - X0 (offset keeps rtol meaningful for macroscopic volumes); P = [gam, lam, Mr, U0, cc, X0]
    def _a(self, y, P):
        X0 = P[5]
        return (y[0] + X0, y[1] + X0, y[2] + X0, y[3], y[4], y[5], y[6], y[7], P[0], P[1], P[2], P[3], P[4])

    def rhs(self, y, P):
        return self._rhs(*self._a(y, P))

    def jac(self, y, P):
        J = np.zeros((13, 13)); J[:, :8] = np.array(self._jac(*self._a(y, P)), dtype=float)
        return J

    def dlnV(self, y, P):
        return self._dlnV(*self._a(y, P))

    def constraint(self, y, P):
        return self._constr(*self._a(y, P))

    def observables(self, y, P):
        return dict(zip(self.obs_names, self._obs(*self._a(y, P))))


# =====================================================================================================
# INITIAL DATA (exact constraint solve) AND INTEGRATION
# =====================================================================================================
def misner_to_x(V, beta_p, beta_m):
    """Total volume V and Misner anisotropies -> x_i = ln p_i  (p_i = l0^2 a_j a_k, a_i = a e^{beta_i})."""
    a = (V / V0_NUM) ** (1.0 / 3.0)
    b = [beta_p + math.sqrt(3.0) * beta_m, beta_p - math.sqrt(3.0) * beta_m, -2.0 * beta_p]
    ai = [a * math.exp(bi) for bi in b]
    return [math.log(L0_NUM**2 * ai[1] * ai[2]), math.log(L0_NUM**2 * ai[0] * ai[2]), math.log(L0_NUM**2 * ai[0] * ai[1])]


def spin_shift(x, lam):
    """D_i = mubar_i l0 Gamma_i(p) (A-type offset between connection and extrinsic-curvature angles), k0 = 1."""
    p = [math.exp(v) for v in x]
    Vv = math.sqrt(p[0] * p[1] * p[2])
    a = [math.sqrt(p[1] * p[2] / p[0]) / L0_NUM, math.sqrt(p[0] * p[2] / p[1]) / L0_NUM, math.sqrt(p[0] * p[1] / p[2]) / L0_NUM]
    G = [-(a[1] / a[2] + a[2] / a[1] - a[0]**2 / (a[1] * a[2])), -(a[0] / a[2] + a[2] / a[0] - a[1]**2 / (a[0] * a[2])),
         -(a[0] / a[1] + a[1] / a[0] - a[2]**2 / (a[0] * a[1]))]           # sgnG = -1 (verified symbolically)
    mub = [lam * p[i] / Vv for i in range(3)]
    return [mub[i] * L0_NUM * G[i] for i in range(3)]


def make_ic(model, P, V, beta_p, beta_m, Om_sig, phi_sh, chi0, pchi, branch="expand"):
    """Constraint-satisfying initial data with prescribed volume, Misner anisotropy, classical shear fraction Om_sig
    (direction phi_sh) and scalar (chi0, pchi).  The isotropic angle hbar is solved EXACTLY from H_eff = 0 (brentq)."""
    gam, lam, Mr, U0, cc = P[:5]
    x = misner_to_x(V, beta_p, beta_m)
    rho_m = Mr * V**(-4.0 / 3.0) + pchi**2 / (2 * V**2) - U0 * math.exp(-cc * chi0)
    a = (V / V0_NUM) ** (1.0 / 3.0)
    H2cl = (8 * math.pi / 3) * rho_m - K0_NUM / a**2
    if H2cl <= 0:
        return None
    Hcl = math.sqrt(H2cl / (1 - Om_sig))
    S = 2.0 * Hcl * math.sqrt(Om_sig)
    s = [S * math.cos(phi_sh + 2 * math.pi * i / 3) / math.sqrt(1.0) for i in range(3)]
    # classical shear sigma^2 = (1/2) sum (H_i - H)^2 = (3/4) S^2 = 3 H^2 Om_sig
    delta = [lam * gam * si for si in s]
    D = spin_shift(x, lam) if model.scheme == "A" else [0.0, 0.0, 0.0]

    X0 = sum(x) / 3.0
    P = list(P[:5]) + [X0]
    xi = [v - X0 for v in x]

    def f(hb):
        y = xi + [hb + delta[i] + D[i] for i in range(3)] + [chi0, pchi] + [0.0] * 5
        return model.constraint(y, P)[0]
    hcl = lam * gam * Hcl
    lo, hi = (0.0, math.pi / 2) if branch == "expand" else (math.pi / 2, math.pi)
    grid = np.linspace(lo + 1e-12, hi - 1e-12, 400)
    vals = [f(g) for g in grid]
    roots = []
    for i in range(len(grid) - 1):
        if vals[i] == 0 or vals[i] * vals[i + 1] < 0:
            roots.append(brentq(f, grid[i], grid[i + 1], xtol=1e-17, maxiter=500))
    if not roots:
        return None
    hb = min(roots, key=lambda r: abs(r - (hcl if branch == "expand" else math.pi - hcl)))
    y0 = np.array(xi + [hb + delta[i] + D[i] for i in range(3)] + [chi0, pchi] + [0.0] * 5, dtype=float)
    return y0, P


def integrate(model, P, y0, direction, n_bounce, tau_max=4000.0, rtol=1e-12, atol=1e-13, method="DOP853",
              entropy_step=0.0, max_chunks=20000, chunk=4.0, x_cap=120.0, recentre=True, max_steps=400000):
    """Integrate in lapse time tau (direction = +1 future, -1 past) until n_bounce bounces (local minima of V).
    entropy_step = Delta S/S applied at every bounce (Case D): M_r -> M_r (1+dS)^{+-4/3}, the energy being taken from
    (future) / returned to (past) the scalar kinetic term, so the Hamiltonian constraint stays exactly satisfied.
    Exact bookkeeping symmetries used at chunk boundaries (they do not change the trajectory):
      * X0 -> X0 + m, xi_i -> xi_i - m   (log-volume offset; keeps rtol acting on O(1) numbers),
      * h_i -> h_i - k*pi (K-type) or - 2k*pi (A-type), the same k for all i (exact symmetry of the flow).
    Returned samples/events carry ABSOLUTE x_i = ln p_i (i.e. X0 = 0 convention)."""
    P = list(P)
    t_cur, y_cur = 0.0, np.array(y0, dtype=float)
    ts, ys, evts = [], [], []           # evts: (tau, y_abs, kind, M_r)
    n_b = 0
    kw = dict(method=method, rtol=rtol, atol=atol)
    if method == "Radau":
        kw["jac"] = lambda tt, yy: model.jac(yy, P)
    fun = lambda tt, yy: model.rhs(yy, P)

    def ev_min(tt, yy):
        return model.dlnV(yy, P)
    ev_min.direction = 1.0 * direction
    ev_min.terminal = True

    def ev_max(tt, yy):
        return model.dlnV(yy, P)
    ev_max.direction = -1.0 * direction

    def ev_cap(tt, yy):
        return x_cap - max(abs(yy[0] + P[5]), abs(yy[1] + P[5]), abs(yy[2] + P[5]))
    ev_cap.terminal = True

    def absolute(yv):
        z = np.array(yv, dtype=float, copy=True)
        z[0:3] += P[5]
        return z
    status = "ok"
    skip_events = False
    nsteps = 0
    for _ in range(max_chunks):
        if abs(t_cur) >= tau_max:
            status = "tau_max"; break
        if nsteps > max_steps:
            status = "step_budget"; break
        if skip_events:      # step just past a bounce so that it is not detected twice
            t_end = t_cur + direction * 1e-3
            evs = [ev_cap]
        else:
            t_end = t_cur + direction * chunk
            evs = [ev_min, ev_max, ev_cap]
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sol = solve_ivp(fun, (t_cur, t_end), y_cur, events=evs, **kw)
        except (OverflowError, ValueError, ZeroDivisionError) as exc:
            status = "overflow:" + type(exc).__name__; break
        if sol.status == -1 or not np.all(np.isfinite(sol.y[:, -1])):
            status = "fail:" + str(sol.message); break
        nsteps += sol.y.shape[1]
        ys.append(np.vstack([sol.y[0:3] + P[5], sol.y[3:]])); ts.append(sol.t)
        t_cur, y_cur = float(sol.t[-1]), sol.y[:, -1].copy()
        if skip_events:
            skip_events = False
            if len(sol.t_events[0]):
                status = "x_cap"; break
        else:
            for kind, k in (("bounce", 0), ("recollapse", 1)):
                for te, ye in zip(sol.t_events[k], sol.y_events[k]):
                    evts.append((float(te), absolute(ye), kind, P[2]))
            if len(sol.t_events[2]):
                status = "x_cap"; break
            if sol.status == 1 and len(sol.t_events[0]):      # stopped at a bounce
                n_b += 1
                if entropy_step > 0.0:
                    Vb = math.exp((y_cur[0] + y_cur[1] + y_cur[2]) / 2 + 1.5 * P[5])
                    fac = (1.0 + entropy_step) ** (4.0 / 3.0 * direction)
                    dE = P[2] * Vb**(-1.0 / 3.0) * (fac - 1.0)       # change of V*rho_r
                    K = y_cur[7]**2 / (2 * Vb)
                    if K - dE <= 0:
                        status = "entropy_exhausted"; break
                    P[2] = P[2] * fac
                    y_cur[7] = math.copysign(math.sqrt(2 * Vb * (K - dE)), y_cur[7])
                if n_b >= n_bounce:
                    status = "done"; break
                skip_events = True
        if recentre:
            m = float(np.mean(y_cur[0:3]))
            y_cur[0:3] -= m; P[5] += m
            per = math.pi if model.scheme == "K" else 2 * math.pi
            kshift = round(float(np.mean(y_cur[3:6])) / per)
            if kshift != 0:
                y_cur[3:6] -= kshift * per
    tt = np.concatenate(ts) if ts else np.array([0.0])
    yy = np.concatenate(ys, axis=1) if ys else absolute(y0)[:, None]
    evts.sort(key=lambda e: direction * e[0])
    Pabs = list(P); Pabs[5] = 0.0
    return dict(tau=tt, y=yy, events=evts, status=status, P_final=Pabs, n_bounce=n_b, nsteps=nsteps)


# =====================================================================================================
# TRAJECTORY ANALYSIS: cycles, Janus classification, exact BGV quadratures
# =====================================================================================================
def event_record(model, P, ye, Mr):
    Pq = list(P); Pq[2] = Mr
    o = model.observables(ye, Pq)
    gp = 3.0 / (8 * math.pi * Pq[0]**2 * Pq[1]**2)
    rho_m = o["rho_r"] + o["rho_chi"]
    f_sig = o["sigma2"] / (o["sigma2"] + 8 * math.pi * abs(rho_m)) if (o["sigma2"] + 8 * math.pi * abs(rho_m)) > 0 else 0.0
    return dict(V=o["V"], a=o["a"], rho_m_over_rhoc=rho_m / gp, rho_r_over_rhoc=o["rho_r"] / gp, f_shear=f_sig,
                sigma2=o["sigma2"], R_eff=o["R_eff"], beta_p=o["beta_p"], beta_m=o["beta_m"], t=float(ye[8]), Lam=float(ye[9]),
                Lam_ax=[float(ye[10]), float(ye[11]), float(ye[12])], a_ax=None, chi=float(ye[6]), pchi=float(ye[7]),
                curv_over_rhoc=(o["R3"] / (16 * math.pi)) / gp, Mr=Mr)


def run_pair(model, P0, ic, n_bounce, rtol=1e-12, atol=1e-13, method="DOP853", entropy_step=0.0, keep=False):
    """Integrate one initial state both ways; return per-cycle records and diagnostics."""
    out = dict(ic=ic)
    mk = make_ic(model, P0, *ic)
    if mk is None or mk[0] is None:
        return None
    y0, P = mk
    o0 = model.observables(y0, P)
    out["a0"] = o0["a"]; out["a0_ax"] = None
    res = {}
    for d, name in ((+1, "fwd"), (-1, "bwd")):
        r = integrate(model, P, y0, d, n_bounce, rtol=rtol, atol=atol, method=method, entropy_step=entropy_step)
        Pa = list(P); Pa[5] = 0.0
        # constraint along the stored samples (M_r piecewise constant in Case D: use the value valid on each sample)
        Cs = [model.constraint(r["y"][:, i], Pa) for i in range(0, r["y"].shape[1])] if entropy_step == 0 else \
             [model.constraint(e[1], [Pa[0], Pa[1], e[3], Pa[3], Pa[4], 0.0]) for e in r["events"]]
        maxC = float(max(abs(c[0]) for c in Cs)); maxCs = float(max(abs(c[1]) for c in Cs))
        bnc = [event_record(model, Pa, e[1], e[3]) for e in r["events"] if e[2] == "bounce"]
        rec = [event_record(model, Pa, e[1], e[3]) for e in r["events"] if e[2] == "recollapse"]
        res[name] = dict(status=r["status"], bounces=bnc, recollapses=rec, maxC=maxC, maxC_strict=maxCs, nsteps=int(r["nsteps"]),
                         tau_end=float(r["tau"][-1]))
        if keep:
            res[name]["traj"] = (r["tau"], r["y"])
    out.update(res)
    out["P"] = P
    return out


def slope_fit(n, yv):
    n = np.asarray(n, float); yv = np.asarray(yv, float)
    if len(n) < 3:
        return float("nan"), float("nan")
    A = np.vstack([n, np.ones_like(n)]).T
    coef, resid, *_ = np.linalg.lstsq(A, yv, rcond=None)
    dof = max(len(n) - 2, 1)
    s2 = float(np.sum((yv - A @ coef)**2) / dof)
    cov = s2 * np.linalg.inv(A.T @ A)
    return float(coef[0]), float(math.sqrt(max(cov[0, 0], 0.0)))


def analyse_pair(pr, n_need):
    """Janus classification and BGV quantities for one forward/backward pair."""
    if pr is None:
        return None
    f, b = pr["fwd"], pr["bwd"]
    ok = len(f["bounces"]) >= n_need and len(b["bounces"]) >= n_need
    lvf = [math.log(x["V"]) for x in f["bounces"][:n_need]]
    lvb = [math.log(x["V"]) for x in b["bounces"][:n_need]]
    lmf = [math.log(x["V"]) for x in f["recollapses"][:n_need]]
    lmb = [math.log(x["V"]) for x in b["recollapses"][:n_need]]
    n = np.arange(1, len(lvf) + 1); nb_ = np.arange(1, len(lvb) + 1)
    sf, sfe = slope_fit(n, lvf); sb, sbe = slope_fit(nb_, lvb)
    smf, _ = slope_fit(np.arange(1, len(lmf) + 1), lmf) if len(lmf) >= 3 else (float("nan"), 0)
    smb, _ = slope_fit(np.arange(1, len(lmb) + 1), lmb) if len(lmb) >= 3 else (float("nan"), 0)
    # Janus: the bounce volume grows away from the reference cycle in BOTH time directions
    gf = (np.mean(lvf[-3:]) - lvf[0]) if len(lvf) >= 4 else float("nan")
    gb = (np.mean(lvb[-3:]) - lvb[0]) if len(lvb) >= 4 else float("nan")
    janus = bool(ok and sf > 0 and sb > 0 and gf > 0 and gb > 0)
    # past-directed exact BGV quadratures (bwd integration: Lam, t negative)
    a0 = pr["a0"]
    past = b["bounces"][:n_need]
    Lam_n = [abs(x["Lam"]) for x in past]
    t_n = [abs(x["t"]) for x in past]
    dLam = np.diff([0.0] + Lam_n); dT = np.diff([0.0] + t_n)
    Hav = [(a0 - x["a"]) / abs(x["Lam"]) if x["Lam"] != 0 else float("nan") for x in past]
    sl_lam, sl_lam_e = slope_fit(np.arange(1, len(dLam) + 1), np.log(np.maximum(dLam, 1e-300))) if len(dLam) >= 3 else (float("nan"), 0)
    sl_T, _ = slope_fit(np.arange(1, len(dT) + 1), np.log(np.maximum(dT, 1e-300))) if len(dT) >= 3 else (float("nan"), 0)
    return dict(ok=ok, janus=janus, slope_lnvmin_fwd=sf, slope_lnvmin_fwd_err=sfe, slope_lnvmin_bwd=sb, slope_lnvmin_bwd_err=sbe,
                slope_lnvmax_fwd=smf, slope_lnvmax_bwd=smb, growth_fwd=gf, growth_bwd=gb,
                Lam_past=Lam_n, T_past=t_n, dLam=list(map(float, dLam)), dT=list(map(float, dT)), Hav_past=Hav,
                slope_ln_dLam=sl_lam, slope_ln_dLam_err=sl_lam_e, slope_ln_dT=sl_T,
                maxC=max(f["maxC"], b["maxC"]), maxC_strict=max(f["maxC_strict"], b["maxC_strict"]),
                f_shear_b_fwd=[x["f_shear"] for x in f["bounces"][:n_need]], f_shear_b_bwd=[x["f_shear"] for x in b["bounces"][:n_need]],
                lnvmin_fwd=lvf, lnvmin_bwd=lvb, lnvmax_fwd=lmf, lnvmax_bwd=lmb,
                R_eff_b=[x["R_eff"] for x in f["bounces"][:n_need]] + [x["R_eff"] for x in b["bounces"][:n_need]],
                status=(f["status"], b["status"]))
