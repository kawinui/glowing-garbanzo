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


def iso_volumes(gamma, Mr, pchi, U0=0.0, cc=4.0, chi0=0.0):
    """Isotropic K-type bounce/recollapse volumes (rho - rho_k = rho_c, rho = rho_k) for rho = M_r V^-4/3 + p^2/(2V^2) + U."""
    rc = gamma_params(gamma)["rho_c"]
    rho = lambda V: Mr * V**(-4.0 / 3.0) + pchi**2 / (2 * V**2) - U0 * math.exp(-cc * chi0)
    rk = lambda V: 3 * K0_NUM / (8 * math.pi * (V / V0_NUM)**(2.0 / 3.0))
    gb = lambda L: rho(math.exp(L)) - rk(math.exp(L)) - rc
    gm = lambda L: rho(math.exp(L)) - rk(math.exp(L))
    Ls = np.linspace(-5, 300, 6000)
    vb = vm = None
    for i in range(len(Ls) - 1):
        if vb is None and gb(Ls[i]) * gb(Ls[i + 1]) < 0:
            vb = math.exp(brentq(gb, Ls[i], Ls[i + 1]))
        if vm is None and gm(Ls[i]) * gm(Ls[i + 1]) < 0 and gm(Ls[i]) > 0:
            vm = math.exp(brentq(gm, Ls[i], Ls[i + 1]))
    return vb, vm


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


def atol_vector(model, y, P, atol):
    """atol per component = atol x natural scale of the variable (the specification atol = 1e-13 refers to O(1)
    variables): h_i scale = lambda*gamma*H_nat with H_nat = 1/N (lapse), which -> lambda*gamma/a_max at turnaround."""
    f = model.rhs(y, P)
    Hnat = 1.0 / f[8] if f[8] > 0 else 1.0
    sh = min(1.0, P[0] * P[1] * Hnat) * math.exp(-4.0)
    v = np.full(13, atol)
    v[3:6] = atol * sh
    v[7] = atol * max(1.0, abs(y[7]))
    v[8:13] = atol * np.maximum(1.0, np.abs(y[8:13]))
    return v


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
    kw = dict(method=method, rtol=rtol)
    if method == "Radau":
        kw["jac"] = lambda tt, yy: model.jac(yy, P)
    max_evals = 14 * max_steps          # hard cap enforced INSIDE solve_ivp (a single chunk can be very stiff)
    evals = [0]

    class _Budget(Exception):
        pass

    def fun(tt, yy):
        evals[0] += 1
        if evals[0] > max_evals:
            raise _Budget()
        return model.rhs(yy, P)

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
                sol = solve_ivp(fun, (t_cur, t_end), y_cur, events=evs, atol=atol_vector(model, y_cur, P, atol), **kw)
        except _Budget:
            status = "step_budget"; break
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
                curv_over_rhoc=(o["R3"] / (16 * math.pi)) / gp, Mr=Mr,
                rsig_over_rhor=((o["sigma2"] / (8 * math.pi)) / o["rho_r"]) if o["rho_r"] > 0 else float("inf"))


def run_pair(model, P0, ic, n_bounce, rtol=1e-12, atol=1e-13, method="DOP853", entropy_step=0.0, keep=False, max_steps=80000):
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
        r = integrate(model, P, y0, d, n_bounce, rtol=rtol, atol=atol, method=method, entropy_step=entropy_step, max_steps=max_steps)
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
    gmf = (np.mean(lmf[-min(3, len(lmf) - 1):]) - lmf[0]) if len(lmf) >= 3 else float("nan")
    gmb = (np.mean(lmb[-min(3, len(lmb) - 1):]) - lmb[0]) if len(lmb) >= 3 else float("nan")
    janus_vmax = bool(ok and smf > 0 and smb > 0 and gmf > 0 and gmb > 0)
    amp_f = [lmf[i] - lvf[i] for i in range(min(len(lmf), len(lvf)))]
    amp_b = [lmb[i] - lvb[i] for i in range(min(len(lmb), len(lvb)))]
    # past-directed exact BGV quadratures (bwd integration: Lam, t negative)
    a0 = pr["a0"]
    past = b["bounces"][:n_need]
    Lam_n = [abs(x["Lam"]) for x in past]
    t_n = [abs(x["t"]) for x in past]
    dLam = np.diff([0.0] + Lam_n); dT = np.diff([0.0] + t_n)
    Hav = [(a0 - x["a"]) / abs(x["Lam"]) if x["Lam"] != 0 else float("nan") for x in past]
    Hav_rec = [(a0 - x["a"]) / abs(x["Lam"]) if x["Lam"] != 0 else float("nan") for x in b["recollapses"][:n_need]]
    sl_lam, sl_lam_e = slope_fit(np.arange(1, len(dLam) + 1), np.log(np.maximum(dLam, 1e-300))) if len(dLam) >= 3 else (float("nan"), 0)
    sl_T, _ = slope_fit(np.arange(1, len(dT) + 1), np.log(np.maximum(dT, 1e-300))) if len(dT) >= 3 else (float("nan"), 0)
    return dict(ok=ok, janus=janus, janus_vmax=janus_vmax, amp_fwd=amp_f, amp_bwd=amp_b, Hav_past_rec=Hav_rec,
                chi_last_fwd=(f["bounces"][-1]["chi"] if f["bounces"] else float("nan")),
                U_over_rhor_last_fwd=None, slope_lnvmin_fwd=sf, slope_lnvmin_fwd_err=sfe, slope_lnvmin_bwd=sb, slope_lnvmin_bwd_err=sbe,
                slope_lnvmax_fwd=smf, slope_lnvmax_bwd=smb, growth_fwd=gf, growth_bwd=gb,
                Lam_past=Lam_n, T_past=t_n, dLam=list(map(float, dLam)), dT=list(map(float, dT)), Hav_past=Hav,
                slope_ln_dLam=sl_lam, slope_ln_dLam_err=sl_lam_e, slope_ln_dT=sl_T,
                maxC=max(f["maxC"], b["maxC"]), maxC_strict=max(f["maxC_strict"], b["maxC_strict"]),
                f_shear_b_fwd=[x["f_shear"] for x in f["bounces"][:n_need]], f_shear_b_bwd=[x["f_shear"] for x in b["bounces"][:n_need]],
                lnvmin_fwd=lvf, lnvmin_bwd=lvb, lnvmax_fwd=lmf, lnvmax_bwd=lmb,
                absbeta_events=[math.hypot(x["beta_p"], x["beta_m"]) for x in (f["bounces"][:n_need] + f["recollapses"][:n_need]
                                                                               + b["bounces"][:n_need] + b["recollapses"][:n_need])],
                rho_r_b_last=(f["bounces"][n_need - 1]["rho_r_over_rhoc"] if len(f["bounces"]) >= n_need else float("nan")),
                rsig_b_fwd=[x["rsig_over_rhor"] for x in f["bounces"][:n_need]], rsig_b_bwd=[x["rsig_over_rhor"] for x in b["bounces"][:n_need]],
                rho_r_b_fwd=[x["rho_r_over_rhoc"] for x in f["bounces"][:n_need]],
                R_eff_b=[x["R_eff"] for x in f["bounces"][:n_need]] + [x["R_eff"] for x in b["bounces"][:n_need]],
                status=(f["status"], b["status"]))


# =====================================================================================================
# FLOQUET (MONODROMY) ANALYSIS OF THE ISOTROPIC POLYMER CYCLE: exact linear criterion for Janus
# =====================================================================================================
def isotropic_cycle_floquet(model, gamma, Mr, pchi, n_cycles=1, rtol=1e-12, atol=1e-13, U0=0.0, cc=4.0, V_start=None, scale_M_atol=False):
    """Integrate the isotropic closed cycle bounce -> bounce together with the variational equation of the
    anisotropic block, dM/dtau = (E^T J E) M, E = {d(x1-x2), d(h1-h2)}/sqrt2.  On the isotropic manifold the Jacobian
    is exactly block-diagonal (iso/aniso decouple by the permutation symmetry; checked numerically via 'leak'), so the
    2x2 block is the exact linearised anisotropy map.  det M = 1 (Hamiltonian, same point after one period up to the exact
    h-translation symmetry); |tr M| > 2 <=> hyperbolic isotropic cycle <=> small anisotropy grows in BOTH time directions
    (linear Janus) with Floquet exponent mu = ln|lambda|; |tr M| < 2 <=> elliptic (linearly stable, no linear Janus)."""
    if model._jac is None:
        model.build_jacobian()
    gp = gamma_params(gamma)
    P0 = (gamma, gp["lam"], Mr, U0, cc)
    rc = gp["rho_c"]
    if V_start is None:
        vb = (Mr / rc) ** 0.75 if Mr > 0 else pchi / math.sqrt(2 * rc)
        vmax = (8 * math.pi * Mr / (3 * V0_NUM**(2.0 / 3.0)))**1.5 if Mr > 0 else (8 * math.pi * pchi**2 / (6 * V0_NUM**(2.0 / 3.0)))**0.75
        V_start = math.sqrt(vb * vmax)
    y0, P = make_ic(model, P0, V_start, 0.0, 0.0, 1e-30, 0.0, 0.0, -pchi)
    y0[3:6] = float(np.mean(y0[3:6]))          # exactly isotropic
    r0 = integrate(model, P, y0, +1, 1, rtol=rtol, atol=atol)
    kinds = [e[2] for e in r0["events"]]
    if "bounce" not in kinds:
        raise RuntimeError("no bounce reached: " + r0["status"])
    yb = r0["events"][kinds.index("bounce")][1].copy()
    yb[0:3] = float(np.mean(yb[0:3])); yb[3:6] = float(np.mean(yb[3:6]))
    P = list(P); m = float(np.mean(yb[0:3])); P[5] = m
    ys = yb.copy(); ys[0:3] -= m
    per = math.pi if model.scheme == "K" else 2 * math.pi
    E = np.zeros((8, 2)); E[0, 0], E[1, 0] = 1 / math.sqrt(2), -1 / math.sqrt(2); E[3, 1], E[4, 1] = 1 / math.sqrt(2), -1 / math.sqrt(2)
    Jb = np.array(model._jac(*model._a(ys, P)), dtype=float)[:8, :]
    leak = float(np.linalg.norm(Jb @ E - E @ (E.T @ Jb @ E)) / max(np.linalg.norm(Jb @ E), 1e-300))
    state = np.concatenate([ys, np.eye(2).ravel()])

    def fun(tt, z):
        y = z[:13]
        f = model.rhs(y, P)
        J = np.array(model._jac(*model._a(y, P)), dtype=float)[:8, :]
        Ja = E.T @ J @ E
        return np.concatenate([f, (Ja @ z[13:].reshape(2, 2)).ravel()])

    def ev_b(tt, z):
        return model.dlnV(z[:13], P)
    ev_b.direction = 1.0; ev_b.terminal = True

    def ev_r(tt, z):
        return model.dlnV(z[:13], P)
    ev_r.direction = -1.0
    bounces, first, Vmax, nsteps, t_cur = 0, True, 0.0, 0, 0.0
    while bounces < n_cycles:
        t_end = t_cur + (1e-3 if first else 4.0)
        av = atol_vector(model, state[:13], P, atol)
        # rows of M: (d xi_-, d h_-); with scale_M_atol the d h_- row gets the same natural-scale atol as h itself
        avM = np.array([atol, atol, av[3], av[3]]) if scale_M_atol else np.full(4, atol)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = solve_ivp(fun, (t_cur, t_end), state, method="DOP853", rtol=rtol, atol=np.concatenate([av, avM]),
                            events=None if first else [ev_b, ev_r])
        nsteps += sol.t.size
        state = sol.y[:, -1].copy(); t_cur = float(sol.t[-1])
        if not first:
            for ye in sol.y_events[1]:
                Vmax = max(Vmax, math.exp(1.5 * P[5] + (ye[0] + ye[1] + ye[2]) / 2))
            if sol.status == 1 and len(sol.t_events[0]):
                bounces += 1
                if bounces < n_cycles:
                    first = True
                    continue
                break
        first = False
        mm = float(np.mean(state[0:3])); state[0:3] -= mm; P[5] += mm
        ks = round(float(np.mean(state[3:6])) / per)
        if ks:
            state[3:6] -= ks * per
        if nsteps > 3_000:      # legitimate cycles need 80-1000 steps; beyond this the run has lost precision
            raise RuntimeError("Floquet integration step budget (3000) exceeded: precision lost")
    Mb = state[13:].reshape(2, 2)
    tr = float(np.trace(Mb)); det = float(np.linalg.det(Mb))
    hyper = abs(tr) > 2 * abs(det) ** 0.5
    lam_big = abs(tr) / 2 + math.sqrt(max(tr**2 / 4 - det, 0.0))
    mu = math.log(lam_big) if hyper else 0.0
    theta = math.acos(max(-1.0, min(1.0, tr / (2 * math.sqrt(abs(det)))))) if not hyper else float("nan")
    # return mismatch of the isotropic angle after the cycle (period identification) and observables at the bounce
    dh = float(np.mean(state[3:6]) - np.mean(ys[3:6]))
    Pa = list(P); Pa[5] = 0.0
    ob = model.observables(yb, Pa)
    yend = state[:13].copy()
    return dict(Mr=Mr, pchi=pchi, gamma=gamma, scheme=model.scheme, n_cycles=n_cycles, M=Mb.tolist(), trace=tr, det=det,
                mu_per_cycle=mu / n_cycles, theta=theta, hyperbolic=bool(hyper), jac_block_leak=leak, h_return_shift=dh,
                normM=float(np.linalg.norm(Mb, 2)),
                V_bounce=ob["V"], a_bounce=ob["a"], V_max=Vmax, a_max=(Vmax / V0_NUM)**(1 / 3),
                T_cyc=abs(yend[8] - yb[8]) / n_cycles, Lam_cyc=abs(yend[9] - yb[9]) / n_cycles, R_eff_bounce=ob["R_eff"],
                curv_radius_bounce=(1 / math.sqrt(ob["R_eff"]) if ob["R_eff"] > 0 else float("nan")),
                rho_r_bounce_over_rhoc=ob["rho_r"] / rc, rho_k_bounce_over_rhoc=(ob["R3"] / (16 * math.pi)) / rc, nsteps=nsteps)


# =====================================================================================================
# ENSEMBLE DRIVER (multiprocessing, fork: lambdified models are inherited by the workers)
# =====================================================================================================
MODELS = {}
GAMMA_MAIN = 0.2375


def case_config(name, scheme, **kw):
    c = dict(name=name, scheme=scheme, gamma=GAMMA_MAIN, Mr=0.0, pchi=300.0, U0=0.0, cc=4.0, nb=6, N=40, entropy=0.0,
             om_lo=1e-3, om_hi=3e-2, beta_amp=0.15, seed=0, scalar_random=False, rtol=1e-12, atol=1e-13, max_steps=80000)
    c.update(kw)
    return c


def draw_ic(cfg, k):
    r = np.random.default_rng(10_000 * cfg["seed"] + 1000 + k)
    gp = gamma_params(cfg["gamma"])
    bp, bm = r.uniform(-1, 1) * cfg["beta_amp"], r.uniform(-1, 1) * cfg["beta_amp"]
    Om = 10 ** r.uniform(math.log10(cfg["om_lo"]), math.log10(cfg["om_hi"]))
    phi = r.uniform(0, 2 * math.pi)
    if cfg["scalar_random"]:     # Case C: chi0 with U/rho_r ~ 1e-3, kinetic fraction K/rho_r in [1e-4, 1e-1], rolling downhill
        vb, vm = iso_volumes(cfg["gamma"], cfg["Mr"], 0.0)
        Vi = math.sqrt(vb * vm)
        rho_r = cfg["Mr"] * Vi**(-4.0 / 3.0)
        chi0 = -math.log(1e-3 * rho_r * 10 ** r.uniform(-1, 1) / cfg["U0"]) / cfg["cc"]
        Kf = 10 ** r.uniform(-4, -1)
        pchi = -math.sqrt(2 * Kf * rho_r) * Vi
    else:
        chi0, pchi = 0.0, -cfg["pchi"]
        vb, vm = iso_volumes(cfg["gamma"], cfg["Mr"], cfg["pchi"])
        Vi = math.sqrt(vb * vm)
    return (Vi, bp, bm, Om, phi, chi0, pchi)


def ens_job(args):
    cfg, k = args
    model = MODELS[cfg["scheme"]]
    gp = gamma_params(cfg["gamma"])
    P0 = (cfg["gamma"], gp["lam"], cfg["Mr"], cfg["U0"], cfg["cc"])
    ic = draw_ic(cfg, k)
    t0 = time.time()
    pr = run_pair(model, P0, ic, cfg["nb"], rtol=cfg["rtol"], atol=cfg["atol"], entropy_step=cfg["entropy"], max_steps=cfg["max_steps"])
    an = analyse_pair(pr, cfg["nb"])
    rerun = None
    if an is not None and an["maxC"] > 1e-11 and cfg["rtol"] >= 1e-12 and all(st == "done" for st in an["status"]):
        # constraint policy: one re-integration with 10x tighter tolerances; both values are reported
        pr2 = run_pair(model, P0, ic, cfg["nb"], rtol=cfg["rtol"] / 10, atol=cfg["atol"] / 10, entropy_step=cfg["entropy"],
                       max_steps=cfg["max_steps"])
        an2 = analyse_pair(pr2, cfg["nb"])
        rerun = dict(maxC_first=an["maxC"], maxC_tight=an2["maxC"] if an2 else None)
        if an2 is not None and an2["maxC"] < an["maxC"]:
            an = an2
    if an is None:
        return dict(k=k, ic=list(ic), failed=True, dt=time.time() - t0)
    an.update(k=k, ic=list(ic), failed=False, dt=time.time() - t0, rerun=rerun)
    for key in ("Lam_past", "T_past", "dLam", "dT"):
        an[key] = [float(v) for v in an[key]]
    return an


def wilson(kk, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    ph = kk / n
    den = 1 + z**2 / n
    c = (ph + z**2 / (2 * n)) / den
    hw = z * math.sqrt(ph * (1 - ph) / n + z**2 / (4 * n**2)) / den
    return (max(0.0, c - hw), min(1.0, c + hw))


def summarise(cfg, rows):
    warnings.simplefilter("ignore", RuntimeWarning)
    good = [r for r in rows if not r["failed"]]
    ok = [r for r in good if r["ok"]]
    n = len(ok)
    nj = sum(r["janus"] for r in ok)
    njm = sum(r["janus_vmax"] for r in ok)
    med = lambda key: float(np.nanmedian([r[key] for r in ok])) if ok else float("nan")
    q = lambda key, qq: float(np.nanpercentile([r[key] for r in ok], qq)) if ok else float("nan")
    # BGV classification per trajectory (past direction)
    cls = []
    for r in ok:
        s_, e_ = r["slope_ln_dLam"], r["slope_ln_dLam_err"]
        cls.append("divergent" if s_ - 2 * e_ > 0 else ("convergent" if s_ + 2 * e_ < 0 else "marginal"))
    maxC = [r["maxC"] for r in good]
    fsh_first = [r["f_shear_b_fwd"][0] for r in ok if r["f_shear_b_fwd"]]
    fsh_last = [r["f_shear_b_fwd"][-1] for r in ok if r["f_shear_b_fwd"]]
    fsh_last_b = [r["f_shear_b_bwd"][-1] for r in ok if r["f_shear_b_bwd"]]
    amp_first = [r["amp_fwd"][0] for r in ok if r["amp_fwd"]]
    amp_last_f = [r["amp_fwd"][-1] for r in ok if r["amp_fwd"]]
    amp_last_b = [r["amp_bwd"][-1] for r in ok if r["amp_bwd"]]
    Hav_last = [r["Hav_past"][-1] for r in ok if r["Hav_past"]]
    Hav_rec_last = [r["Hav_past_rec"][-1] for r in ok if r["Hav_past_rec"]]
    statuses = {}
    for r in good:
        for st in r["status"]:
            statuses[st.split(":")[0]] = statuses.get(st.split(":")[0], 0) + 1
    return dict(config={k: v for k, v in cfg.items()}, n_total=len(rows), n_failed_ic=len(rows) - len(good), n_complete=n,
                status_counts=statuses,
                janus_count=nj, janus_fraction=(nj / n if n else float("nan")), janus_CI95=wilson(nj, n),
                janus_vmax_count=njm, janus_vmax_fraction=(njm / n if n else float("nan")), janus_vmax_CI95=wilson(njm, n),
                median_slope_lnvmin_fwd=med("slope_lnvmin_fwd"), median_slope_lnvmin_bwd=med("slope_lnvmin_bwd"),
                median_slope_lnvmax_fwd=med("slope_lnvmax_fwd"), median_slope_lnvmax_bwd=med("slope_lnvmax_bwd"),
                p16_slope_lnvmin_bwd=q("slope_lnvmin_bwd", 16), p84_slope_lnvmin_bwd=q("slope_lnvmin_bwd", 84),
                median_slope_ln_dLam_past=med("slope_ln_dLam"), median_slope_ln_dT_past=med("slope_ln_dT"),
                BGV_class_counts={c_: cls.count(c_) for c_ in ("divergent", "marginal", "convergent")},
                median_Hav_past_at_last_bounce=float(np.median(Hav_last)) if Hav_last else float("nan"),
                frac_Hav_past_negative_at_last_bounce=float(np.mean(np.array(Hav_last) < 0)) if Hav_last else float("nan"),
                median_Hav_past_at_last_recollapse=float(np.median(Hav_rec_last)) if Hav_rec_last else float("nan"),
                frac_Hav_past_negative_at_last_recollapse=float(np.mean(np.array(Hav_rec_last) < 0)) if Hav_rec_last else float("nan"),
                median_fshear_bounce_first=float(np.median(fsh_first)) if fsh_first else float("nan"),
                median_fshear_bounce_last_fwd=float(np.median(fsh_last)) if fsh_last else float("nan"),
                median_fshear_bounce_last_bwd=float(np.median(fsh_last_b)) if fsh_last_b else float("nan"),
                median_amp_first=float(np.median(amp_first)) if amp_first else float("nan"),
                median_amp_last_fwd=float(np.median(amp_last_f)) if amp_last_f else float("nan"),
                median_amp_last_bwd=float(np.median(amp_last_b)) if amp_last_b else float("nan"),
                maxC_max=float(max(maxC)) if maxC else float("nan"), maxC_median=float(np.median(maxC)) if maxC else float("nan"),
                n_maxC_above_1e11=int(sum(c_ > 1e-11 for c_ in maxC)), n_reruns=int(sum(r["rerun"] is not None for r in good)),
                median_abs_beta_events=float(np.median([b_ for r in ok for b_ in r["absbeta_events"]])) if ok else float("nan"),
                min_abs_beta_events=float(np.min([b_ for r in ok for b_ in r["absbeta_events"]])) if ok else float("nan"),
                cpu_seconds=float(sum(r["dt"] for r in rows)))


def run_ensemble(pool, cfg):
    t0 = time.time()
    rows = pool.map(ens_job, [(cfg, k) for k in range(cfg["N"])], chunksize=1)
    summ = summarise(cfg, rows)
    summ["wall_seconds"] = time.time() - t0
    return summ, rows


def floq_job(args):
    scheme, gamma, Mr, pchi, ncyc = args
    t0 = time.time()
    try:
        f = isotropic_cycle_floquet(MODELS[scheme], gamma, Mr, pchi, n_cycles=ncyc)
        f["ok"] = True
    except Exception as exc:          # recorded, never hidden
        f = dict(scheme=scheme, gamma=gamma, Mr=Mr, pchi=pchi, n_cycles=ncyc, ok=False, error=repr(exc)[:300])
    f["dt"] = time.time() - t0
    return f


# =====================================================================================================
# PART 5 — CONVERGENCE: predictability horizon, Radau vs DOP853, 2x tolerance refinement
# =====================================================================================================
def conv_job(args):
    cfg, k, mode = args
    model = MODELS[cfg["scheme"]]
    gp = gamma_params(cfg["gamma"])
    P0 = (cfg["gamma"], gp["lam"], cfg["Mr"], cfg["U0"], cfg["cc"])
    ic = list(draw_ic(cfg, k))
    nb = cfg["nb"]
    t0 = time.time()

    def vseq(ic_, method="DOP853", rtol=1e-12, atol=1e-13, nb_=nb):
        y0, P = make_ic(model, P0, *ic_)
        r = integrate(model, P, y0, +1, nb_, rtol=rtol, atol=atol, method=method)
        Pa = list(P); Pa[5] = 0.0
        C = max(abs(model.constraint(r["y"][:, i], Pa)[0]) for i in range(r["y"].shape[1]))
        vmin = [math.exp(sum(e[1][:3]) / 2) for e in r["events"] if e[2] == "bounce"]
        vmax = [math.exp(sum(e[1][:3]) / 2) for e in r["events"] if e[2] == "recollapse"]
        return vmin, vmax, C, r["status"]
    out = dict(case=cfg["name"], scheme=cfg["scheme"], k=k, mode=mode)
    base = vseq(ic)
    out["base_vmin"], out["base_vmax"], out["base_maxC"] = base[0], base[1], base[2]
    if mode == "horizon":
        ic2 = list(ic); ic2[0] = ic[0] * (1 + 1e-9)
        pert = vseq(ic2)
        n = min(len(base[0]), len(pert[0]))
        out["rel_diff_vmin"] = [abs(pert[0][i] / base[0][i] - 1) for i in range(n)]
    elif mode == "radau":
        rad = vseq(ic, method="Radau", nb_=3)
        n = min(len(base[0]), len(rad[0]), 3)
        out["radau_vmin"], out["radau_maxC"] = rad[0][:n], rad[2]
        out["rel_diff_vmin"] = [abs(rad[0][i] / base[0][i] - 1) for i in range(n)]
        m = min(len(base[1]), len(rad[1]), 3)
        out["rel_diff_vmax"] = [abs(rad[1][i] / base[1][i] - 1) for i in range(m)]
    elif mode == "tol2x":
        fine = vseq(ic, rtol=5e-13, atol=5e-14)
        n = min(len(base[0]), len(fine[0]))
        out["fine_maxC"] = fine[2]
        out["rel_diff_vmin"] = [abs(fine[0][i] / base[0][i] - 1) for i in range(n)]
        m = min(len(base[1]), len(fine[1]))
        out["rel_diff_vmax"] = [abs(fine[1][i] / base[1][i] - 1) for i in range(m)]
    out["dt"] = time.time() - t0
    return out


def coordinate_crosscheck():
    """Independent derivation of G_00 in a COORDINATE basis (rational chart u = tan(psi/2), w = tan(theta/2)), with
    Christoffel symbols and the Ricci tensor computed directly from g_{mu nu}; no frame, no Cartan equations.
    Slow (~6 min); run in a separate process in production mode."""
    t0 = time.time()
    t_, ph_ = sp.symbols("t phi", real=True)
    u, w = sp.symbols("u w", real=True)
    k0 = sp.Symbol("k_0", positive=True)
    A = sp.symbols("A1:4", positive=True); D = sp.symbols("D1:4", real=True); E = sp.symbols("E1:4", real=True)
    X = [t_, w, ph_, u]
    cps, sps = (1 - u**2) / (1 + u**2), 2 * u / (1 + u**2)
    cth, sth = (1 - w**2) / (1 + w**2), 2 * w / (1 + w**2)
    dth, dps = 2 / (1 + w**2), 2 / (1 + u**2)
    s3 = [[0, cps * dth, sps * sth, 0], [0, sps * dth, -cps * sth, 0], [0, 0, cth, dps]]

    def ddt(e):
        return sum(sp.diff(e, A[i]) * D[i] + sp.diff(e, D[i]) * E[i] for i in range(3))

    def dX(e, m):
        return ddt(e) if m == 0 else sp.diff(e, X[m])
    Sm = sp.Matrix([[s3[i][m] for m in (1, 2, 3)] for i in range(3)])
    Sinv = Sm.inv().applyfunc(sp.cancel)
    g = sp.zeros(4, 4); g[0, 0] = -1; gi = sp.zeros(4, 4); gi[0, 0] = -1
    for i in range(3):
        for m in range(3):
            for n in range(3):
                g[m + 1, n + 1] += A[i]**2 * Sm[i, m] * Sm[i, n] / (4 * k0)
                gi[m + 1, n + 1] += 4 * k0 * Sinv[m, i] * Sinv[n, i] / A[i]**2
    g = g.applyfunc(sp.cancel); gi = gi.applyfunc(sp.cancel)
    assert (g * gi - sp.eye(4)).applyfunc(sp.cancel) == sp.zeros(4, 4)
    dg = [[[dX(g[b, c], d) for d in range(4)] for c in range(4)] for b in range(4)]
    Gam = [[[sp.cancel(sum(gi[a, d] * (dg[d][b][c] + dg[d][c][b] - dg[b][c][d]) for d in range(4)) / 2) for c in range(4)]
            for b in range(4)] for a in range(4)]

    def Ric(b, c):
        r = 0
        for a in range(4):
            r += dX(Gam[a][b][c], a) - dX(Gam[a][b][a], c)
            for d in range(4):
                r += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
        return sp.cancel(r)
    R = sp.zeros(4, 4)
    for b in range(4):
        for c in range(b, 4):
            R[b, c] = Ric(b, c); R[c, b] = R[b, c]
    Rs = sp.cancel(sum(gi[a, b] * R[a, b] for a in range(4) for b in range(4)))
    G00 = sp.cancel(R[0, 0] + Rs / 2)
    A1, A2, A3 = A; D1, D2, D3 = D
    R3 = -(2 * k0) * (A1**4 + A2**4 + A3**4 - 2 * A1**2 * A2**2 - 2 * A2**2 * A3**2 - 2 * A3**2 * A1**2) / (A1**2 * A2**2 * A3**2)
    tgt = D1 * D2 / (A1 * A2) + D2 * D3 / (A2 * A3) + D3 * D1 / (A3 * A1) + R3 / 2
    res = sp.cancel(G00 - tgt)
    return dict(residual=str(res), zero=bool(res == 0), seconds=time.time() - t0)


# =====================================================================================================
# PART 4 — OBSERVATIONAL CONFRONTATION (OBSERVATIONAL_BENCHMARKS_2026.md; z = (pred - obs)/sigma, stat (+) syst)
# =====================================================================================================
OBS = dict(Omega_K=(0.0007, 0.0019), ns_planck=(0.9649, 0.0042), ns_pact=(0.9743, 0.0034),
           alphas_planck=(-0.0045, 0.0067), alphas_pact=(0.0062, 0.0052), r_bk18=0.036, r_bk18pb=0.035,
           fnl_local=(-0.9, 5.1), Neff_planck=(2.99, 0.17), Neff_pact=(2.86, 0.13), dNeff_bbn=0.22,
           OmGW_bbn=5.6e-6 * 0.22, Gmu_pta=1e-10, Gmu_cmb=1.1e-7, H0_planck=(67.4, 0.5), H0_pact=(68.43, 0.27),
           Om_shear_bbn=1e-2, sigH0=1e-10, ln10As=(3.044, 0.014))
E_PL_GEV = 1.22089e19          # Planck energy (G = hbar = c = 1)
MPL_RED_GEV = 2.43532e18
T_PL_K = 1.416784e32
T0_K = 2.7255
S0_CM3 = 2891.2                # present entropy density (photons + 3.044 nu), k_B = 1
MPC_CM = 3.0857e24
T_PL_S = 5.391247e-44
G_STAR_SM = 106.75


def obs_confrontation(res):
    rows = []

    def row(cat, qty, pred, obs, z, status, note=""):
        rows.append(dict(category=cat, quantity=qty, prediction=pred, observed=obs, z=z, status=status, note=note))
        V(f"  [{status}] {qty}: pred = {pred} | obs = {obs} | z = {z} | {note}")
    V("\n=== PART 4: OBSERVATIONAL CONFRONTATION (OBSERVATIONAL_BENCHMARKS_2026.md) ===")
    out = {}
    # ---------- 4.1 Spatial curvature: closed (k=+1) => Omega_K < 0; minimum total entropy ----------
    oK, sK = OBS["Omega_K"]
    OmK_2sig = oK - 2 * sK                      # most negative value allowed at 2 sigma
    win = {}
    for lab, (H0, _) in (("Planck", OBS["H0_planck"]), ("P-ACT+DESI", OBS["H0_pact"])):
        cH0_cm = 299792.458 / H0 * MPC_CM
        R_min = cH0_cm / math.sqrt(abs(OmK_2sig))
        S_min = 2 * math.pi**2 * R_min**3 * S0_CM3
        Mr_min = (math.pi**2 / 30) * G_STAR_SM * (S_min / ((2 * math.pi**2 / 45) * G_STAR_SM))**(4.0 / 3.0)
        win[lab] = dict(R_curv_min_Gpc=R_min / MPC_CM / 1e3, S_min=S_min, Mr_min_planck=Mr_min, log10_Mr_min=math.log10(Mr_min))
    out["Omega_K_window"] = win
    # largest simulated universe: compute its own Omega_K at turnaround / reachable temperature range
    fl = [f for f in res.get("floquet", []) if f.get("ok") and f["scheme"] == "K" and f["gamma"] == GAMMA_MAIN and f["pchi"] == 0]
    big = max(fl, key=lambda f: f["Mr"]) if fl else None
    if big:
        rc = gamma_params(GAMMA_MAIN)["rho_c"]
        T_b = (30 * big["rho_r_bounce_over_rhoc"] * rc / (math.pi**2 * G_STAR_SM))**0.25 * E_PL_GEV
        T_ta = T_b * big["a_bounce"] / big["a_max"]
        out["largest_simulated"] = dict(Mr=big["Mr"], T_bounce_GeV=T_b, T_turnaround_GeV=T_ta)
        row("3", "Omega_K for SIMULATED universes (M_r <= %.0e)" % big["Mr"], "recollapse at T = %.2e GeV (>> T_0)" % T_ta,
            "%.4f +/- %.4f" % (oK, sK), "n/a", "FALSIFIED",
            "closed cycles turn around long before T_CMB,0 = 2.35e-13 GeV: these universes never become our universe")
    zK = (OmK_2sig - oK) / sK
    row("3", "Omega_K (closed Bianchi IX, macroscopic requirement)", "Omega_K = -(c/H0 R)^2 < 0",
        "%.4f +/- %.4f" % (oK, sK), "%.2f at the edge" % zK, "CONDITIONAL",
        "requires total entropy S >= %.2e (Planck H0) <=> M_r >= 10^%.1f (Planck units, g*=106.75); NOT produced by the model"
        % (win["Planck"]["S_min"], win["Planck"]["log10_Mr_min"]))
    # ---------- 4.2 Shear: from simulated bounce shear ratios (Janus point and growth per cycle) ----------
    ens = res.get("ensembles", {})
    shear = {}
    H0p = OBS["H0_planck"][0]
    H0_pl = H0p / (MPC_CM / 1e5) * T_PL_S
    rho_crit0 = 3 * H0_pl**2 / (8 * math.pi)
    T0_pl = T0_K / T_PL_K; T_bbn = 1e-3 / E_PL_GEV
    gs0, gsb, gb = 3.909, 10.75, 10.75

    def shear_today(Rb, rho_rb):
        rc = gamma_params(GAMMA_MAIN)["rho_c"]
        rho_r_b = rho_rb * rc
        T_b = (30 * rho_r_b / (math.pi**2 * G_STAR_SM))**0.25
        # radiation era with entropy conservation: a_b/a = (T/T_b) (g_s(T)/g_s,b)^(1/3)
        ab_a = (T_bbn / T_b) * (gsb / G_STAR_SM)**(1.0 / 3.0)
        rho_sig_bbn = Rb * rho_r_b * ab_a**6
        rho_r_bbn = (math.pi**2 / 30) * gb * T_bbn**4
        Om_bbn = rho_sig_bbn / (rho_sig_bbn + rho_r_bbn)
        abbn_a0 = (T0_pl / T_bbn) * (gs0 / gsb)**(1.0 / 3.0)
        rho_sig0 = rho_sig_bbn * abbn_a0**6
        Om0 = rho_sig0 / rho_crit0
        z = 1100.0
        Om_cmb = rho_sig0 * (1 + z)**6 / (rho_crit0 * (0.315 * (1 + z)**3 + 9.1e-5 * (1 + z)**4 + 0.685))
        return Om_bbn, Om_cmb, Om0, math.sqrt(3 * Om0), T_b * E_PL_GEV
    for name in ("K:B2", "K:B3", "K:B4", "K:C4", "K:C6"):
        if name not in ens:
            continue
        rws = res["ensemble_rows"][name]
        first = [r["rsig_b_fwd"][0] for r in rws if not r["failed"] and r["rsig_b_fwd"]]
        rhob = [r["rho_r_b_fwd"][0] for r in rws if not r["failed"] and r["rho_r_b_fwd"]]
        lastf = [r["rsig_b_fwd"][-1] for r in rws if not r["failed"] and r["rsig_b_fwd"]]
        grow = []
        for r in rws:
            if r["failed"] or len(r["rsig_b_fwd"]) < 3:
                continue
            ls = np.log(np.maximum(np.array(r["rsig_b_fwd"], float), 1e-300))
            grow.append(float(np.polyfit(np.arange(len(ls)), ls, 1)[0]))
        rbl_ = [r["rho_r_b_last"] for r in rws if not r["failed"] and isinstance(r.get("rho_r_b_last"), float) and math.isfinite(r["rho_r_b_last"])]
        Rb0 = float(np.median(first)); rb0 = float(np.median(rhob)); Rbl = float(np.median(lastf))
        rbl = float(np.median(rbl_)) if rbl_ else rb0
        s0_ = shear_today(Rb0, rb0); sl_ = shear_today(Rbl, rbl)
        shear[name] = dict(R_bounce_first_median=Rb0, R_bounce_last_median=Rbl, dlnR_per_cycle_median=float(np.median(grow)) if grow else float("nan"),
                           first=dict(Om_bbn=s0_[0], Om_cmb=s0_[1], Om_0=s0_[2], sigH0=s0_[3], T_b_GeV=s0_[4]),
                           last=dict(Om_bbn=sl_[0], Om_cmb=sl_[1], Om_0=sl_[2], sigH0=sl_[3], T_b_GeV=sl_[4]))
        st_b = "PASS" if sl_[0] < OBS["Om_shear_bbn"] else "FALSIFIED"
        st_c = "PASS" if sl_[3] < OBS["sigH0"] else "FALSIFIED"
        row("3", f"Omega_shear(BBN, T=1 MeV) [{name}, rho_sig/rho_r at bounce {Rb0:.2e} -> {Rbl:.2e}]",
            "%.2e -> %.2e" % (s0_[0], sl_[0]), "<~ 1e-2", "one-sided", st_b,
            "classical a^-6 vs a^-4 scaling from the simulated bounce (Janus point -> last simulated cycle)")
        row("3", f"(sigma/H)_0 [{name}]", "%.2e -> %.2e" % (s0_[3], sl_[3]), "<~ 1e-10", "one-sided", st_c,
            "Omega_shear,0 = %.2e -> %.2e; CMB(z=1100) %.2e" % (s0_[2], sl_[2], sl_[1]))
    out["shear"] = shear
    # growth of the bounce shear ratio per cycle vs M_r (Janus rate) from the Case B ensembles
    gr = {}
    for nm, M in (("K:B1", 1e2), ("K:B2", 1e5), ("K:B3", 1e8), ("K:B4", 1e12)):
        if nm in res.get("ensemble_rows", {}):
            g_ = []
            for r in res["ensemble_rows"][nm]:
                if r["failed"] or len(r["rsig_b_fwd"]) < 3:
                    continue
                ls = np.log(np.maximum(np.array(r["rsig_b_fwd"], float), 1e-300))
                g_.append(float(np.polyfit(np.arange(len(ls)), ls, 1)[0]))
            if g_:
                gr[nm] = dict(Mr=M, median_dlnR_per_cycle=float(np.median(g_)), p16=float(np.percentile(g_, 16)), p84=float(np.percentile(g_, 84)))
    out["shear_growth_per_cycle"] = gr
    # ---------- 4.2b Misner anisotropy of the closed geometry: anisotropic curvature sources late-time shear ----------
    # SymPy: small-beta expansion of the P2-D1-corrected potential W = 3 k e^{-2 alpha} V_M(beta/sqrt6) (canonical beta)
    bp_, bm_, al_, k_ = sp.symbols("bp bm al k", real=True)
    S6_ = sp.sqrt(6)
    VMb = sp.Rational(1, 3) * (sp.exp(-8 * bp_ / S6_) - 4 * sp.exp(-2 * bp_ / S6_) * sp.cosh(2 * sp.sqrt(3) * bm_ / S6_)
                               + 2 * sp.exp(4 * bp_ / S6_) * (sp.cosh(4 * sp.sqrt(3) * bm_ / S6_) - 1))
    eps_ = sp.Symbol("eps")
    ser = sp.series(VMb.subs({bp_: eps_ * bp_, bm_: eps_ * bm_}), eps_, 0, 3).removeO().subs(eps_, 1)
    assert sp.simplify(sp.expand(ser) - (-1 + sp.Rational(4, 3) * (bp_**2 + bm_**2))) == 0
    V("[M6-O VERIFIED] SymPy: V_M(beta/sqrt6) = -1 + (4/3)(beta_+^2 + beta_-^2) + O(beta^3) => dW/dbeta = 8 (k/a^2) beta (canonical beta).")
    # transfer: beta'' + (3 + dlnH/dN) beta' = -8 |Omega_K| (H0/H)^2 e^{-2N} beta  in a LCDM+closed background (INPUT), N = ln a
    Om_m, Om_r = 0.315, 9.1e-5
    trans = {}
    for OmK in (-0.0031, -0.001, -0.0003):
        OL = 1 - Om_m - Om_r - OmK
        E2 = lambda N: Om_r * math.exp(-4 * N) + Om_m * math.exp(-3 * N) + OmK * math.exp(-2 * N) + OL
        dE2 = lambda N: -4 * Om_r * math.exp(-4 * N) - 3 * Om_m * math.exp(-3 * N) - 2 * OmK * math.exp(-2 * N)

        def rhsb(N, y):
            b, bpr = y
            return [bpr, -(3 + 0.5 * dE2(N) / E2(N)) * bpr - 8 * abs(OmK) * math.exp(-2 * N) / E2(N) * b]
        sol = solve_ivp(rhsb, (math.log(1e-10), 0.0), [1.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-15)
        sol2 = solve_ivp(rhsb, (math.log(1e-10), 0.0), [1.0, 0.0], method="Radau", rtol=1e-12, atol=1e-15)
        bpr0 = sol.y[1, -1]; sigH = abs(bpr0) / math.sqrt(2)     # Omega_sigma = beta'^2/6, sigma/H = sqrt(3 Omega_sigma)
        assert abs(sol2.y[1, -1] / bpr0 - 1) < 1e-8
        trans[OmK] = dict(sigH0_per_unit_beta=sigH, beta_max=OBS["sigH0"] / sigH, betaM_max=OBS["sigH0"] / sigH / math.sqrt(6))
    out["misner_anisotropy_transfer"] = trans
    tmax = trans[-0.0031]
    V(f"[M6-O VERIFIED] DOP853 & Radau agree (<1e-8): (sigma/H)_0 = {tmax['sigH0_per_unit_beta']:.3e} x beta_canonical for Omega_K = -0.0031 "
      f"=> CMB (sigma/H)_0 < 1e-10 requires |beta_Misner| < {tmax['betaM_max']:.2e}")
    for nm, summ in res.get("ensembles", {}).items():
        if not nm.startswith("K:"):
            continue
        bmed = summ.get("median_abs_beta_events", float("nan"))
        if not isinstance(bmed, float) or not math.isfinite(bmed):
            continue
        st = "PASS" if bmed < tmax["betaM_max"] else "FALSIFIED"
        row("3", f"Misner anisotropy |beta| of the cycles [{nm}] (CMB via anisotropic curvature)", "median %.2e (min %.2e)" % (bmed, summ["min_abs_beta_events"]),
            "|beta| < %.1e  [(sigma/H)_0 < 1e-10, |Omega_K| = 0.0031]" % tmax["betaM_max"], "ratio %.1e" % (bmed / tmax["betaM_max"]), st,
            "(sigma/H)_0 = %.3e x beta_canonical at Omega_K = -0.0031 (DOP853/Radau transfer, LCDM input)" % tmax["sigH0_per_unit_beta"])
    for nm, summ in res.get("threshold", {}).items():
        bmed = summ.get("median_abs_beta_events", float("nan"))
        if isinstance(bmed, float) and math.isfinite(bmed):
            row("3", f"Misner anisotropy |beta| [threshold scan {nm}, Janus fraction {summ['janus_fraction']:.2f}]", "median %.2e" % bmed,
                "< %.1e" % tmax["betaM_max"], "ratio %.1e" % (bmed / tmax["betaM_max"]), "PASS" if bmed < tmax["betaM_max"] else "FALSIFIED", "")
    # ---------- 4.3 BBN / GW at the bounce scale ----------
    gdil = (G_STAR_SM / 3.363) * ((3.909 / G_STAR_SM)**(4.0 / 3.0))
    Or0h2 = 4.181e-5
    gw = {}
    nT_cases = {"radiation contraction (Case B, w=1/3)": 2.0, "stiff/shear contraction (Case A, Janus runaway, w=1)": 3.0,
                "ekpyrotic c=4 (Case C)": 16.0 / 7.0, "ekpyrotic c=6 (Case C)": 36.0 / 17.0}
    for gam in (0.2375, 0.274):
        rcM = 64 * math.pi**2 * gamma_params(gam)["rho_c"]
        Hcl2 = rcM / 3.0
        for lab, nT in nT_cases.items():
            for hl, H2 in (("H_max", Hcl2 / 4), ("H_cl", Hcl2)):
                Om = Or0h2 * gdil * H2 / (12 * math.pi**2 * nT)
                PT = 2 * H2 / math.pi**2
                gw[f"g={gam}|{lab}|{hl}"] = dict(OmGW_h2=Om, dNeff=Om / 5.6e-6, PT_kB=PT, eps_GW_per_bounce=Om / (Or0h2 * gdil))
    for key in [f"g={g_}|{lab}|{hl}" for g_ in (0.2375, 0.274) for lab in ("radiation contraction (Case B, w=1/3)",
                "stiff/shear contraction (Case A, Janus runaway, w=1)", "ekpyrotic c=4 (Case C)") for hl in ("H_max", "H_cl")]:
        g_ = gw[key]
        st = "PASS" if g_["OmGW_h2"] <= OBS["OmGW_bbn"] else "TENSION"
        row("3", f"Omega_GW h^2 at bounce [{key}]", "%.3e" % g_["OmGW_h2"], "<= 1.23e-6 (BBN dN_eff<=0.22)",
            "ratio %.2f" % (g_["OmGW_h2"] / OBS["OmGW_bbn"]), st,
            "P_T(k_B) = %.1f (>1: linear theory invalid at k_B); per-bounce GW energy fraction eps = %.3f" % (g_["PT_kB"], g_["eps_GW_per_bounce"]))
    for gkey in ("0.2375", "0.274"):
        key = f"g={gkey}|radiation contraction (Case B, w=1/3)|H_max"
        dN = gw[key]["dNeff"]
        for lab, (o, sg) in (("Planck 2018", OBS["Neff_planck"]), ("P-ACT-LB 2025", OBS["Neff_pact"])):
            pred = 3.044 + dN
            z = (pred - o) / sg
            row("3", f"N_eff [{lab}] (one bounce, gamma={gkey}, H_max, face value)", "%.3f" % pred, "%.2f +/- %.2f" % (o, sg), "%+.2f" % z,
                "PASS" if abs(z) < 2 else ("TENSION" if abs(z) < 3 else "FALSIFIED"), "3.044 + Delta N_eff(GW), Delta N_eff = %.3f" % dN)
    # accumulation over a past-eternal sequence of bounces (no dilution without entropy production)
    out["gw"] = gw
    for gkey in ("0.2375", "0.274"):
        g_ = gw[f"g={gkey}|radiation contraction (Case B, w=1/3)|H_max"]
        nmax = int(math.floor(OBS["dNeff_bbn"] / g_["dNeff"]))
        row("3", f"GW accumulated over n bounces since the Janus point (gamma={gkey}, H_max)", "Delta N_eff ~ n x %.3f" % g_["dNeff"],
            "<= 0.22 (BBN 95%)", "n_max = %d" % nmax, "FALSIFIED" if nmax == 0 else "TENSION",
            "past-eternal cycling without dilution accumulates GW radiation; eps per bounce = %.3f; P_T(k_B) > 1 => linear estimate only" % g_["eps_GW_per_bounce"])
    # ---------- 4.4 Primordial perturbations of the single-field (adiabatic) channel ----------
    ns_cases = {"Case A (stiff contraction)": 1 + 3.0, "Case B (radiation contraction)": 1 + 2.0,
                "Case C c=4 (single-field ekpyrotic)": 1 + 16.0 / 7.0, "Case C c=6 (single-field ekpyrotic)": 1 + 36.0 / 17.0}
    for lab, ns in ns_cases.items():
        for olab, (o, sg) in (("Planck 2018", OBS["ns_planck"]), ("P-ACT-LB 2025", OBS["ns_pact"])):
            z = (ns - o) / sg
            row("3", f"n_s [{olab}] {lab}", "%.4f" % ns, "%.4f +/- %.4f" % (o, sg), "%+.0f" % z, "FALSIFIED",
                "n_s - 1 = 3 - 2|q - 1/2|, q = p/(1-p): exact power-law Mukhanov-Sasaki index of the contracting phase")
    for olab, (o, sg) in (("Planck 2018", OBS["alphas_planck"]), ("P-ACT-LB 2025", OBS["alphas_pact"])):
        z = (0.0 - o) / sg
        row("3", f"alpha_s [{olab}] (exact power law)", "0", "%.4f +/- %.4f" % (o, sg), "%+.2f" % z, "PASS (moot)",
            "irrelevant once n_s is falsified")
    row("3", "ln(1e10 A_s) at k* = 0.05/Mpc", "~ ln(1e10 P(k_B) (k*/k_B)^(n_s-1)) << 3", "3.044 +/- 0.014", "n/a", "FALSIFIED",
        "blue spectrum normalised at the bounce scale k_B ~ 1e25/Mpc gives P(k*) ~ 1e-50")
    row("3", "r_0.05 [BK18]", "O(1-10) x tiny (same blue index)", "< 0.036 / < 0.035", "n/a", "MOOT",
        "both P_T and P_zeta are ~1e-50 at k*; r is not the discriminating observable")
    row("3", "f_NL^local [Planck 2018 IX]", "not predicted (no CMB-scale signal)", "-0.9 +/- 5.1", "n/a", "MOOT", "")
    row("3", "Two-field entropic module (Phase 3 M2a: n_s = 0.9743 fit, alpha_s = 0, f_NL = -1.25)", "not derivable here", "-",
        "-", "CONDITIONAL / INCOMPATIBLE",
        "requires an ekpyrotic contraction every cycle; Case C shows the pure exponential potential traps the closed polymer BIX at Planck density")
    # ---------- 4.5 Cross-cycle non-identicality & strings ----------
    for gam in (0.2375, 0.274):
        rc = gamma_params(gam)["rho_c"]
        T_b = (30 * rc / (math.pi**2 * G_STAR_SM))**0.25 * E_PL_GEV
        for lab, Tc in (("EW (159.5 GeV)", 159.5), ("GUT (1e16 GeV)", 1e16)):
            row("2/3", f"T_bounce/T_c [{lab}, gamma={gam}]", "%.2e" % (T_b / Tc), ">= 4 (Step 5A V4b: trace < 1e-2 dphi_IR)", "n/a",
                "PASS", "T_bounce = %.2e GeV for a radiation-dominated K-type bounce" % T_b)
    vmax_pta = math.sqrt(OBS["Gmu_pta"] / math.pi) * E_PL_GEV
    row("3", "G mu [NANOGrav 15-yr]", "0 (no stable strings in SM; T_b > v restores symmetry each cycle)", "<~ 1e-10", "n/a", "PASS",
        "any post-bounce U(1) must have v <= %.2e GeV" % vmax_pta)
    out["rows"] = rows
    return out


def floq_prec_job(a):
    Mr, rt, sc = a
    t0 = time.time()
    try:
        f = isotropic_cycle_floquet(MODELS["K"], GAMMA_MAIN, Mr, 0.0, rtol=rt, atol=rt / 10, scale_M_atol=sc)
        out = dict(Mr=Mr, rtol=rt, scaled=sc, trace=f["trace"], det=f["det"], mu=f["mu_per_cycle"], ok=True)
    except Exception as exc:
        out = dict(Mr=Mr, rtol=rt, scaled=sc, ok=False, error=repr(exc)[:200])
    out["dt"] = time.time() - t0
    return out


def longrun_job(a):
    Mr, Om, k, d, nb = a
    cfg = case_config("Blong", "K", Mr=Mr, pchi=300.0, nb=nb, N=1, seed=7, om_lo=Om, om_hi=Om, beta_amp=0.5 * math.sqrt(Om))
    gp = gamma_params(GAMMA_MAIN)
    P0 = (GAMMA_MAIN, gp["lam"], Mr, 0.0, 4.0)
    y0, P = make_ic(MODELS["K"], P0, *draw_ic(cfg, k))
    t0 = time.time()
    r = integrate(MODELS["K"], P, y0, d, nb, max_steps=400000)
    Pa = list(P); Pa[5] = 0.0
    bs = [event_record(MODELS["K"], Pa, e[1], e[3]) for e in r["events"] if e[2] == "bounce"]
    return dict(Mr=Mr, Om0=Om, k=k, direction=d, status=r["status"], ln_fshear=[math.log(max(b_["f_shear"], 1e-300)) for b_ in bs],
                ln_vmin=[math.log(b_["V"]) for b_ in bs], absbeta=[math.hypot(b_["beta_p"], b_["beta_m"]) for b_ in bs], dt=time.time() - t0)


def linearity_test():
    """Same initial direction (seed 5, k = 0..2) at amplitudes Omega_shear0 = 1e-14..1e-8 (M_r = 1e5, p_chi = 300 and 0):
    in the linear regime f_shear/Omega and |beta|/sqrt(Omega) must coincide; the bounce at which they separate measures the
    nonlinear onset amplitude (separation earlier at LARGER amplitude = nonlinearity, not precision)."""
    V("\n=== LINEARITY TEST (K-type, 6 bounces forward; M_r = 1e5 and 1e12) ===")
    gp = gamma_params(GAMMA_MAIN)
    out = []
    for Mr, amps in ((1e5, (1e-14, 1e-12, 1e-10, 1e-8)), (1e12, (1e-18, 1e-16, 1e-14, 1e-12))):
        for pchi in (300.0, 0.0):
            for k in range(3):
                for Om in amps:
                    cfg = case_config("lin", "K", Mr=Mr, pchi=pchi, nb=6, N=1, seed=5, om_lo=Om, om_hi=Om, beta_amp=0.5 * math.sqrt(Om))
                    P0 = (GAMMA_MAIN, gp["lam"], Mr, 0.0, 4.0)
                    y0, P = make_ic(MODELS["K"], P0, *draw_ic(cfg, k))
                    r = integrate(MODELS["K"], P, y0, +1, 6, max_steps=100000)
                    Pa = list(P); Pa[5] = 0.0
                    recs = [event_record(MODELS["K"], Pa, e[1], e[3]) for e in r["events"] if e[2] == "bounce"]
                    o = dict(Mr=Mr, pchi=pchi, k=k, Om0=Om, status=r["status"], f_over_Om=[x["f_shear"] / Om for x in recs],
                             beta=[math.hypot(x["beta_p"], x["beta_m"]) for x in recs])
                    out.append(o)
                    V(f"  M_r={Mr:.0e} p_chi={pchi:g} k={k} Omega0={Om:.0e}: f_shear/Omega0 = " + " ".join(f"{v:.3g}" for v in o["f_over_Om"])
                      + " | |beta| = " + " ".join(f"{v:.1e}" for v in o["beta"]))
    # onset amplitude: first (bounce, amplitude) at which f/Omega deviates by > 2% from the smallest-amplitude reference
    onset = {}
    for Mr in (1e5, 1e12):
        devs = []
        for pchi in (300.0, 0.0):
            for k in range(3):
                rows = sorted([o for o in out if o["Mr"] == Mr and o["pchi"] == pchi and o["k"] == k], key=lambda o: o["Om0"])
                ref = rows[0]["f_over_Om"]
                for o in rows[1:]:
                    for i, (a_, b_) in enumerate(zip(o["f_over_Om"], ref)):
                        if abs(a_ / b_ - 1) > 0.02:
                            devs.append(o["beta"][i]); break
        onset[Mr] = dict(median_beta_at_2pct_deviation=float(np.median(devs)), min=float(min(devs)), max=float(max(devs)), n=len(devs))
    expo = math.log10(onset[1e12]["median_beta_at_2pct_deviation"] / onset[1e5]["median_beta_at_2pct_deviation"]) / 7.0
    V(f"  nonlinear onset |beta_nl| (2% deviation): M_r=1e5: {onset[1e5]['median_beta_at_2pct_deviation']:.2e}, "
      f"M_r=1e12: {onset[1e12]['median_beta_at_2pct_deviation']:.2e}  => |beta_nl| ~ M_r^{expo:.3f} (two-point)")
    out.append(dict(onset=onset, exponent=expo))
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / "M6_linearity_test.json").write_text(json.dumps(to_json(out), indent=1))
    (RES_DIR / "M6_linearity_test_log.txt").write_text("\n".join(LOG) + "\n")


def linear_longrun_test(workers):
    """Does tiny anisotropy grow without bound (Janus) or oscillate as the elliptic Floquet map predicts?"""
    import multiprocessing as mp
    V("\n=== LINEAR-REGIME LONG RUN (K-type, 30 bounces each way, Omega_shear0 = 1e-8) ===")
    tasks = [(M, 1e-8, k, d, 30) for M in (1e5, 1e8) for k in range(3) for d in (1, -1)]
    with mp.get_context("fork").Pool(workers) as pool:
        out = pool.map(longrun_job, tasks, chunksize=1)
    for o in out:
        lf = o["ln_fshear"]
        V(f"  M_r={o['Mr']:.0e} k={o['k']} dir={o['direction']:+d} {o['status']}: ln f_shear(bounce n) = "
          + " ".join(f"{v:.1f}" for v in lf) + f" | max |beta| = {max(o['absbeta']) if o['absbeta'] else float('nan'):.2e}")
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / "M6_linear_longrun.json").write_text(json.dumps(to_json(out), indent=1))
    (RES_DIR / "M6_linear_longrun_log.txt").write_text("\n".join(LOG) + "\n")


def floquet_precision_test(workers):
    """Is the erratic high-M_r Floquet trace physical or precision loss?  Recompute tr M (K-type, gamma = 0.2375) with
    (i) the production setting, (ii) natural-scale atol on the d h_- row of M, (iii) (ii) with rtol 1e-13."""
    import multiprocessing as mp
    V("\n=== FLOQUET PRECISION TEST (K-type, gamma=0.2375, pure radiation) ===")
    tasks = [(M, rt, sc) for M in (1e10, 1e12, 1e14, 1e16, 1e20, 1e24, 1e28) for rt, sc in ((1e-12, False), (1e-12, True), (1e-13, True))]
    with mp.get_context("fork").Pool(workers) as pool:
        out = pool.map(floq_prec_job, tasks, chunksize=1)
    for o in out:
        V(f"  M_r={o['Mr']:.0e} rtol={o['rtol']:.0e} scaled_M_atol={o['scaled']}: "
          + (f"tr = {o['trace']:+.9f}, 2-tr = {2-o['trace']:+.3e}, det = {o['det']:.9f}" if o["ok"] else "ERR " + o["error"][:100]))
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / "M6_floquet_precision.json").write_text(json.dumps(to_json(out), indent=1))
    (RES_DIR / "M6_floquet_precision_log.txt").write_text("\n".join(LOG) + "\n")


# =====================================================================================================
# MAIN
# =====================================================================================================
def to_json(o):
    if isinstance(o, dict):
        return {str(k): to_json(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_json(v) for v in o]
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return v if math.isfinite(v) else str(v)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def save(res):
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / "M6_results.json").write_text(json.dumps(to_json(res), indent=1))
    (RES_DIR / "M6_log.txt").write_text("\n".join(LOG) + "\n")


def main():
    import multiprocessing as mp
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2)))
    ap.add_argument("--skip-coordinate-check", action="store_true")
    ap.add_argument("--smoke", action="store_true", help="tiny end-to-end test of every section")
    ap.add_argument("--floquet-precision", action="store_true", help="precision test of the high-M_r Floquet traces only")
    ap.add_argument("--resume", action="store_true", help="reuse finished sections of results/M6_results.json")
    ap.add_argument("--linear-longrun", action="store_true", help="30-bounce runs at tiny anisotropy vs the Floquet prediction")
    ap.add_argument("--linearity-test", action="store_true", help="same IC at Omega_shear0 = 1e-14 ... 1e-8: nonlinear onset")
    ap.add_argument("--observations-only", action="store_true", help="recompute Part 4 from results/M6_results.json")
    args = ap.parse_args()
    fast = args.fast or args.smoke
    smoke = args.smoke
    if args.observations_only:
        res = json.loads((RES_DIR / "M6_results.json").read_text())
        lines = (RES_DIR / "M6_log.txt").read_text().splitlines()
        cut = next((i for i, l in enumerate(lines) if "=== PART 4" in l), len(lines))
        LOG.extend(lines[:cut])
        while LOG and not LOG[-1].strip():
            LOG.pop()
        res["observations"] = obs_confrontation(res)
        V("[Part 4 recomputed from results/M6_results.json with --observations-only]")
        save(res)
        return
    V(f"M6 OH-7 Macroscopic Janus polymer Bianchi IX | SymPy {sp.__version__} | NumPy {np.__version__} | mode={'fast' if fast else 'production'}")
    res = dict(meta=dict(mode="fast" if fast else "production", sympy=sp.__version__, numpy=np.__version__, workers=args.workers,
                         gamma_main=GAMMA_MAIN, rtol=1e-12, atol=1e-13))
    V("\n=== PART 1: SYMBOLIC DERIVATION FROM THE METRIC ===")
    S = derive_symbolic()
    B = polymerise_and_build(S)
    for sc in ("K", "A"):
        MODELS[sc] = Model(B, S, sc)
        MODELS[sc].build_jacobian()
    for gam in (0.2375, 0.274):
        gp = gamma_params(gam)
        V(f"  gamma={gam}: Delta = {gp['Delta']:.4f} l_Pl^2, lambda = {gp['lam']:.4f}, rho_c = {gp['rho_c']:.4f} rho_Pl"
          f" = {64*math.pi**2*gp['rho_c']:.2f} M_Pl^4")
    assert abs(gamma_params(0.2375)["rho_c"] - math.sqrt(3) / (32 * math.pi**2 * 0.2375**3)) < 1e-14
    prev = {}
    if args.resume and (RES_DIR / "M6_results.json").exists():
        prev = json.loads((RES_DIR / "M6_results.json").read_text())
        V(f"  [resume] reusing: floquet={len(prev.get('floquet', []))}, ensembles={list(prev.get('ensembles', {}).keys())}, "
          f"threshold={list(prev.get('threshold', {}).keys())}")
    res["part1"] = dict(log=list(LOG))
    if args.floquet_precision:
        return floquet_precision_test(args.workers)
    if args.linear_longrun:
        return linear_longrun_test(args.workers)
    if args.linearity_test:
        return linearity_test()
    save(res)
    ctx = mp.get_context("fork")
    with ctx.Pool(args.workers) as pool:
        coord = None if (fast or args.skip_coordinate_check) else pool.apply_async(coordinate_crosscheck)
        # ---------------- Floquet sweep ----------------
        V("\n=== PART 2a/3: FLOQUET MONODROMY OF THE ISOTROPIC POLYMER CYCLE (linear Janus criterion) ===")
        if smoke:
            tasks = [("K", 0.2375, 1e5, 0.0, 1), ("A", 0.2375, 1e5, 0.0, 2)]
        elif fast:
            tasks = [("K", 0.2375, m, 0.0, 1) for m in (1e2, 1e5, 1e8, 1e12)] + [("A", 0.2375, 1e5, 0.0, 2), ("K", 0.2375, 0.0, 300.0, 1)]
        else:
            tasks = [("K", 0.2375, 10 ** (k / 2), 0.0, 1) for k in range(4, 61)]
            tasks += [("K", 0.274, 10.0**k, 0.0, 1) for k in range(2, 31)]
            tasks += [("A", g, 10.0**k, 0.0, 2) for g in (0.2375, 0.274) for k in range(2, 15)]
            tasks += [(sc, g, 0.0, 300.0, nc) for sc, nc in (("K", 1), ("A", 2)) for g in (0.2375, 0.274)]
        fl = list(prev.get("floquet", [])) if len(prev.get("floquet", [])) == len(tasks) else []
        for f in ([] if fl else pool.imap_unordered(floq_job, tasks, chunksize=1)):
            fl.append(f)
            res["floquet"] = fl
            if len(fl) % 8 == 0:
                save(res)
        fl.sort(key=lambda q: (q["scheme"], q["gamma"], q["pchi"], q["Mr"]))
        res["floquet"] = fl
        for f in fl:
            if f["ok"]:
                V(f"  {f['scheme']} gamma={f['gamma']} M_r={f['Mr']:.2e} p_chi={f['pchi']:.0f}: tr M = {f['trace']:+.6f}, det = {f['det']:.8f},"
                  f" mu/cycle = {f['mu_per_cycle']:.4f}, {'HYPERBOLIC' if f['hyperbolic'] else 'elliptic'}, a_max/a_b = {f['a_max']/f['a_bounce']:.4g},"
                  f" R_b^-1/2 = {f['curv_radius_bounce']:.4f} l_Pl, T_cyc = {f['T_cyc']:.4g}")
            else:
                V(f"  {f['scheme']} gamma={f['gamma']} M_r={f['Mr']:.2e}: NOT COMPUTED ({f['error'][:120]})")
        save(res)
        # ---------------- Ensembles ----------------
        N = 2 if smoke else (6 if fast else 40)
        nbA, nbo = (3, 3) if smoke else ((4, 4) if fast else (8, 6))
        cfgs = []
        for sc in ("K", "A"):
            cfgs.append(case_config("A", sc, Mr=0.0, pchi=300.0, nb=nbA, N=N, seed=1))
            for i, M in enumerate((1e2, 1e5, 1e8, 1e12)):
                cfgs.append(case_config(f"B{i+1}", sc, Mr=M, pchi=300.0, nb=nbo, N=N, seed=2))
            for c_ in (4.0, 6.0):
                cfgs.append(case_config(f"C{int(c_)}", sc, Mr=1e5, U0=1.0, cc=c_, nb=nbo, N=N, seed=3, scalar_random=True))
            for j, dS in enumerate((0.0, 1e-3, 1e-2, 1e-1)):
                cfgs.append(case_config(f"D{j}", sc, Mr=1e5, pchi=3e4, entropy=dS, nb=nbo, N=N, seed=4))
        if smoke:
            cfgs = [c for c in cfgs if (c["scheme"], c["name"]) in (("K", "A"), ("K", "B2"), ("K", "C4"), ("K", "D1"), ("A", "A"), ("A", "B2"))]
        res["ensembles"], res["ensemble_rows"] = {}, {}
        V("\n=== PART 2b: ENSEMBLES (forward + backward, Janus classification, exact BGV quadratures) ===")
        for cfg in cfgs:
            key = f"{cfg['scheme']}:{cfg['name']}"
            if key in prev.get("ensembles", {}) and key in prev.get("ensemble_rows", {}):
                summ, rows = prev["ensembles"][key], prev["ensemble_rows"][key]
                summ["resumed"] = True
            else:
                summ, rows = run_ensemble(pool, cfg)
            res["ensembles"][key] = summ; res["ensemble_rows"][key] = rows
            V(f"  {key:6s} M_r={cfg['Mr']:.0e} U0={cfg['U0']} c={cfg['cc']} dS/S={cfg['entropy']}: Janus {summ['janus_count']}/{summ['n_complete']}"
              f" = {summ['janus_fraction']:.3f} CI95 [{summ['janus_CI95'][0]:.3f},{summ['janus_CI95'][1]:.3f}] | v_max-Janus {summ['janus_vmax_fraction']:.3f}"
              f" | slope ln v_min fwd/bwd {summ['median_slope_lnvmin_fwd']:+.3f}/{summ['median_slope_lnvmin_bwd']:+.3f}"
              f" | ln v_max {summ['median_slope_lnvmax_fwd']:+.3f}/{summ['median_slope_lnvmax_bwd']:+.3f}"
              f" | f_shear,b {summ['median_fshear_bounce_first']:.3g} -> {summ['median_fshear_bounce_last_fwd']:.3g}/{summ['median_fshear_bounce_last_bwd']:.3g}"
              f" | amp {summ['median_amp_first']:.2f} -> {summ['median_amp_last_fwd']:.2f}/{summ['median_amp_last_bwd']:.2f}"
              f" | BGV {summ['BGV_class_counts']} H_av(past) {summ['median_Hav_past_at_last_recollapse']:+.2e}"
              f" | maxC {summ['maxC_max']:.1e} (>1e-11: {summ['n_maxC_above_1e11']}, reruns {summ['n_reruns']}) | status {summ['status_counts']} | {summ['wall_seconds']:.0f}s")
            save(res)
        # ---------------- amplitude threshold scan ----------------
        V("\n=== PART 3b: FINITE-AMPLITUDE THRESHOLD OF JANUS (K-type, Case B) ===")
        res["threshold"] = {}
        amps = (1e-4,) if smoke else ((1e-6, 1e-4) if fast else (1e-12, 1e-8, 1e-6, 1e-4))
        Ms = (1e5,) if fast else (1e2, 1e5, 1e8, 1e12)
        for M in Ms:
            for Om in amps:
                cfg = case_config(f"Bthr_{M:.0e}_{Om:.0e}", "K", Mr=M, pchi=300.0, nb=nbo, N=N, seed=5, om_lo=Om, om_hi=Om,
                                  beta_amp=0.5 * math.sqrt(Om))
                if cfg["name"] in prev.get("threshold", {}):
                    summ = prev["threshold"][cfg["name"]]
                else:
                    summ, rows = run_ensemble(pool, cfg)
                res["threshold"][cfg["name"]] = summ
                V(f"  M_r={M:.0e} Omega_shear0={Om:.0e} |beta|<={0.5*math.sqrt(Om):.1e}: Janus {summ['janus_count']}/{summ['n_complete']}"
                  f" = {summ['janus_fraction']:.3f} | slope ln v_min fwd/bwd {summ['median_slope_lnvmin_fwd']:+.4f}/{summ['median_slope_lnvmin_bwd']:+.4f}"
                  f" | f_shear,b {summ['median_fshear_bounce_first']:.2e} -> {summ['median_fshear_bounce_last_fwd']:.2e} | maxC {summ['maxC_max']:.1e}")
                save(res)
        # ---------------- convergence ----------------
        V("\n=== PART 5: CONVERGENCE & INDEPENDENT CROSS-CHECKS ===")
        nconv = 1 if smoke else (2 if fast else 6)
        ccfg = {c["scheme"] + ":" + c["name"]: c for c in cfgs}
        jobs = []
        for key in (("K:A", "K:C4") if smoke else ("K:A", "K:B2", "K:C4", "A:B2")):
            for k in range(nconv):
                jobs.append((ccfg[key], k, "horizon")); jobs.append((ccfg[key], k, "tol2x"))
                if k < (1 if fast else 3):
                    jobs.append((ccfg[key], k, "radau"))
        conv = pool.map(conv_job, jobs, chunksize=1)
        res["convergence"] = conv
        for c in conv:
            V(f"  {c['scheme']}:{c['case']} k={c['k']} {c['mode']:7s}: rel diff v_min per bounce = "
              + ", ".join(f"{d:.1e}" for d in c.get("rel_diff_vmin", [])) + f" | maxC base {c['base_maxC']:.1e}")
        # ensemble-level 2x tolerance refinement
        res["ensemble_tol2x"] = {}
        for key in (("K:A", "K:B2", "K:C4") if not fast else ("K:A",)):
            if key not in ccfg:
                continue
            c2 = dict(ccfg[key]); c2["rtol"], c2["atol"] = 5e-13, 5e-14
            summ, _ = run_ensemble(pool, c2)
            base = res["ensembles"][key]
            res["ensemble_tol2x"][key] = summ
            V(f"  ENSEMBLE {key}: Janus fraction {base['janus_fraction']:.3f} (rtol 1e-12) vs {summ['janus_fraction']:.3f} (rtol 5e-13);"
              f" median slope bwd {base['median_slope_lnvmin_bwd']:+.3f} vs {summ['median_slope_lnvmin_bwd']:+.3f}")
        save(res)
        if coord is not None:
            V("  waiting for the 4D coordinate-basis cross-check of G_00 ...")
            cc_ = coord.get()
            res["coordinate_crosscheck"] = cc_
            assert cc_["zero"]
            V(f"[M6-X0 VERIFIED] Independent coordinate-basis (Christoffel/Ricci, rational chart) G_00 == Cartan result: residual = 0 ({cc_['seconds']:.0f} s).")
    res["observations"] = obs_confrontation(res)
    res["meta"]["runtime_s"] = time.time() - T_START
    save(res)
    V(f"\nDone in {time.time() - T_START:.0f} s. Results: {RES_DIR / 'M6_results.json'}")


if __name__ == "__main__":
    main()
