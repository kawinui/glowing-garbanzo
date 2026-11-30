#!/usr/bin/env python3
"""
M7 — OH-9 Deep Dive: Non-linear Gravitational Waves, Semiclassical Back-Reaction and Multi-Cycle GW
Accumulation at the Bounce Scale (Phase 3B, Mission 2; links OH-9 / BBN / P-ACT-LB N_eff with OH-7)
====================================================================================================
Units: reduced Planck mass M = M_Pl,red = 1/sqrt(8 pi G) kept explicit symbolically; numerics use the
bounce-shape units  H_cl = 1, a_b = 1  (H_cl^2 = rho_c / (3 M^2), k_B = a_b H_cl), in which the tensor mode
equation of a flat bounce is scale-free.  All dependence on the bounce energy E_B = rho_c^{1/4} enters through
    eps = H_cl^2 / M^2 = (E_B / M)^4 / 3,
exactly (no back-reaction) or through the self-consistent iteration of Part 2 (with back-reaction).

  Part 1  SymPy: tensor action -> Mukhanov-Sasaki, P_T normalisation (2 polarisations), exact LQC backgrounds,
          Stokes singularity in closed form, Bogoliubov identities; DOP853 exact spectra |beta_k|^2 on 4 backgrounds
  Part 2  4th-order adiabatic (Parker-Fulling) regularisation of rho, p; conservation, trace, mu_R ambiguity;
          self-consistent back-reaction (Picard iteration) vs E_B
  Part 3  Isaacson / non-linearity measure, E_B,max^pert, graviton thermalisation audit and equilibrium ceiling
  Part 4  Multi-cycle: decohered stimulated amplification (exact recursion), coherent Floquet bands,
          squeezing entropy per bounce, n_max(E_B), E_B,max(m)
  Part 5  Observational confrontation (OBSERVATIONAL_BENCHMARKS_2026.md), detector bands, convergence & Radau

Usage:  python M7_OH9_nonlinear_gw_bounce_backreaction.py [--fast] [--workers N]
Outputs: results/M7_results.json, results/M7_log.txt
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
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
RES_DIR = HERE / "results"
T_START = time.time()
LOG = []


def V(msg):
    print(msg, flush=True)
    LOG.append(msg)


# =====================================================================================================
# PART 1a — SYMBOLIC DERIVATIONS
# =====================================================================================================
def derive_symbolic():
    S = {}
    t, k, M = sp.symbols("t k M", positive=True)
    a = sp.Function("a", positive=True)(t)
    h = sp.Function("h")(t)
    H = sp.diff(a, t) / a
    # --- (S1) tensor action, per polarisation lambda with e^l_ij e^l'_ij = 2 delta:  S = (M^2/8) int a^3 (hdot_ij^2 - (d h_ij)^2/a^2)
    L_lam = (M**2 / 4) * a**3 * (sp.diff(h, t)**2 - k**2 * h**2 / a**2)
    EL = sp.diff(L_lam, h) - sp.diff(sp.diff(L_lam, sp.diff(h, t)), t)
    eq_h = sp.diff(h, t, 2) + 3 * H * sp.diff(h, t) + k**2 / a**2 * h
    assert sp.simplify(EL + (M**2 / 2) * a**3 * eq_h) == 0
    V("[M7-S1 VERIFIED] Tensor action (e.e = 2) per polarisation: L = (M^2/4) a^3 (hdot^2 - k^2 h^2/a^2) => hddot + 3H hdot + k^2/a^2 h = 0.")
    # canonical variable mu = M a h / sqrt2 ; conformal time d/dtau = a d/dt
    mu = M * a * h / sp.sqrt(2)
    dtau = lambda f: a * sp.diff(f, t)
    app_over_a = sp.simplify(dtau(dtau(a)) / a)
    ms = dtau(dtau(mu)) + (k**2 - app_over_a) * mu
    ms_on_shell = sp.simplify(ms.subs(sp.diff(h, t, 2), sp.solve(eq_h, sp.diff(h, t, 2))[0]))
    assert ms_on_shell == 0
    assert sp.simplify(app_over_a - a**2 * (2 * H**2 + sp.diff(H, t))) == 0
    V("[M7-S1 VERIFIED] mu = M a h/sqrt2 obeys mu'' + (k^2 - a''/a) mu = 0 exactly on-shell; a''/a = a^2 (2H^2 + Hdot).")
    # --- P_T normalisation: P_T(k) = d<h_ij h^ij>/dlnk = 2 * sum_lambda (k^3/2pi^2)|h_lambda|^2 = (4 k^3/(pi^2 M^2 a^2)) |mu|^2
    tau, Hd = sp.symbols("tau H_dS", real=True)
    mu_ds = sp.exp(-sp.I * k * tau) / sp.sqrt(2 * k) * (1 - sp.I / (k * tau))
    a_ds = -1 / (Hd * tau)
    absmu2 = sp.simplify(sp.expand(mu_ds * sp.conjugate(mu_ds)))
    PT = sp.simplify(4 * k**3 / (sp.pi**2 * M**2 * a_ds**2) * absmu2)
    PT_lim = sp.limit(PT, tau, 0)
    assert sp.simplify(PT_lim - 2 * Hd**2 / (sp.pi**2 * M**2)) == 0
    PT_user = sp.limit(sp.simplify(2 * k**3 / (sp.pi**2 * M**2 * a_ds**2) * absmu2), tau, 0)
    V(f"[M7-S1 VERIFIED] P_T = (4 k^3/(pi^2 M^2 a^2))|mu_k|^2 (two polarisations, unit-Wronskian mu) -> de Sitter {PT_lim} (standard, r = 16 eps).")
    V(f"  NOTE: the mission text's coefficient 2 would give {PT_user} in de Sitter (= sum over polarisations without e.e = 2); the standard 4 is used.")
    # --- Wronskian / Bogoliubov identities: mu = A f + B f*,  f f*' - f* f' = i
    A, B = sp.symbols("A B")
    f, fp = sp.symbols("f fp")
    fc, fpc = sp.symbols("fc fpc")
    muv = A * f + B * fc
    mupv = A * fp + B * fpc
    beta_expr = sp.I * (muv * fp - mupv * f)
    alpha_expr = -sp.I * (muv * fpc - mupv * fc)
    W_ffc = sp.Symbol("Wf")   # f fpc - fc fp
    beta_red = sp.simplify(sp.expand(beta_expr).subs(f * fpc, W_ffc + fc * fp))
    alpha_red = sp.simplify(sp.expand(alpha_expr).subs(fc * fp, f * fpc - W_ffc))
    assert sp.simplify(beta_red.subs(W_ffc, sp.I) - B) == 0 and sp.simplify(alpha_red.subs(W_ffc, sp.I) - A) == 0
    V("[M7-S1 VERIFIED] Bogoliubov projections with W[f,f*] = i:  alpha = -i(mu f*' - mu' f*),  beta = i(mu f' - mu' f).")
    # --- LQC flat bounce backgrounds, any constant w:  a = a_b (1 + C t^2)^{1/(3(1+w))}, rho = rho_c/(1+C t^2), C = (3/4)(1+w)^2 rho_c/M^2
    w, rc, ab = sp.symbols("w rho_c a_b", positive=True)
    for wv in (sp.Rational(1, 3), sp.Integer(1)):
        C = sp.Rational(3, 4) * (1 + wv)**2 * rc / M**2
        aa = ab * (1 + C * t**2)**(1 / (3 * (1 + wv)))
        rho = rc / (1 + C * t**2)
        HH = sp.simplify(sp.diff(aa, t) / aa)
        assert sp.simplify(HH**2 - rho / (3 * M**2) * (1 - rho / rc)) == 0
        assert sp.simplify(sp.diff(HH, t) + (rho + wv * rho) / (2 * M**2) * (1 - 2 * rho / rc)) == 0
        assert sp.simplify(sp.diff(rho, t) + 3 * HH * (1 + wv) * rho) == 0
        assert sp.simplify((aa**4 * rho).subs(t, 0) - ab**4 * rc) == 0 if wv == sp.Rational(1, 3) else True
    V("[M7-S1 VERIFIED] BG-1 (w=1/3) and BG-2 (w=1): a = a_b(1+Ct^2)^{1/(3(1+w))}, rho = rho_c/(1+Ct^2) solve H^2 = (rho/3M^2)(1-rho/rho_c),")
    V("                 Raychaudhuri and continuity exactly; H_max = H_cl/2 for every w (max of rho(1-rho/rho_c) at rho_c/2).")
    Hcl = sp.Symbol("H_cl", positive=True)
    tB = sp.Symbol("t_B", positive=True)
    a_bg1 = (1 + 4 * Hcl**2 * t**2)**sp.Rational(1, 4)       # C = (4/3) rho_c/M^2 = 4 H_cl^2
    a_bg4 = (1 + t**2 / tB**2)**sp.Rational(1, 4)            # DHOST Ia (Phase 3 M2a)
    assert sp.simplify(a_bg4.subs(tB, 1 / (2 * Hcl)) - a_bg1) == 0
    V("[M7-S1 VERIFIED] BG-4 (DHOST Ia, a = (1+t^2/t_B^2)^{1/4}, c_T = 1, alpha_M = 0) == BG-1 with t_B = 1/(2 H_cl):")
    V("                 identical tensor mode equation => identical |beta_k|^2(k/k_B); BG-4 differs only in allowing any E_B (rho_eff not fixed by gamma).")
    # radiation (a''/a for BG-1 in units H_cl = 1, a_b = 1)
    tt = sp.Symbol("t", real=True)
    a1 = (1 + 4 * tt**2)**sp.Rational(1, 4)
    H1 = sp.diff(a1, tt) / a1
    V1 = sp.simplify(a1**2 * (2 * H1**2 + sp.diff(H1, tt)))
    assert sp.simplify(V1 - 2 / (1 + 4 * tt**2)**sp.Rational(3, 2)) == 0
    V(f"[M7-S1 VERIFIED] BG-1 conformal potential a''/a = {V1}  (decays as tau^-6: radiation is conformally trivial away from the bounce).")
    S["V_bg1"] = V1
    # --- Stokes singularity: complex zero of a(t) at t_s = i/sqrt(C) -> conformal tau_s; near it a ~ (tau - tau_s)^q, q = 1/(3w+2)
    u = sp.Symbol("u", positive=True)
    stokes = {}
    for name, wv in (("BG-1", sp.Rational(1, 3)), ("BG-2", sp.Integer(1))):
        p_exp = 1 / (3 * (1 + wv))
        # tau_s = int_0^{i/sqrtC} dt / a(t) = (i/(a_b sqrtC)) int_0^1 (1-u^2)^{-p} du
        I_u = sp.simplify(sp.integrate((1 - u**2)**(-p_exp), (u, 0, 1)))
        I_closed = sp.gamma(sp.Rational(1, 2)) * sp.gamma(1 - p_exp) / (2 * sp.gamma(sp.Rational(3, 2) - p_exp))
        assert abs(float(I_u) - float(I_closed)) < 1e-14
        q = 1 / (3 * wv + 2)
        assert sp.simplify(q - p_exp / (1 - p_exp)) == 0
        sqrtC_over_Hcl = sp.sqrt(sp.Rational(3, 4) * (1 + wv)**2 * 3)      # sqrt(C)/H_cl with rho_c = 3 M^2 H_cl^2
        Im_tau_s_kB = I_closed / sqrtC_over_Hcl                          # Im(tau_s) * k_B   (k_B = a_b H_cl)
        kappa = sp.nsimplify(4) * Im_tau_s_kB
        A_uv = 4 * sp.cos(sp.pi * (q - sp.Rational(1, 2)))**2
        stokes[name] = dict(q=str(q), pole_coeff=str(q * (q - 1)), Im_tau_s_kB=float(Im_tau_s_kB), kappa_exact=float(kappa),
                            kappa_closed=str(sp.simplify(kappa)), A_uv_pred=float(A_uv))
        V(f"[M7-S1 VERIFIED] Stokes ({name}): a(t) = 0 at t_s = i/sqrt(C); near tau_s  a ~ (tau-tau_s)^{q},  a''/a ~ {q*(q-1)}/(tau-tau_s)^2;")
        V(f"                 Im(tau_s) k_B = {float(Im_tau_s_kB):.10f} => kappa_stokes = 4 Im(tau_s) k_B = {sp.simplify(kappa)} = {float(kappa):.10f}")
    S["stokes"] = stokes
    # --- IR limit (k -> 0) from the two exact zero modes mu_1 = a, mu_2 = a int_0^tau dtau'/a^2 (radiation asymptotics a ~ |tau| + c):
    # transfer matrix of the asymptotic free solutions T = [[2cD-1, 2c(cD-1)], [2D, 2cD-1]] (det = 1) => |beta_k|^2 -> D^2 (k_B/k)^2,
    # D = int_0^inf dtau/a^2 = int_0^inf dt/a^3
    cc, DD = sp.symbols("c D", positive=True)
    Tm = sp.Matrix([[2 * cc * DD - 1, 2 * cc * (cc * DD - 1)], [2 * DD, 2 * cc * DD - 1]])
    assert sp.simplify(Tm.det() - 1) == 0
    assert sp.simplify(Tm * sp.Matrix([cc, -1]) - sp.Matrix([cc, 1])) == sp.zeros(2, 1)
    assert sp.simplify(Tm * sp.Matrix([1 - cc * DD, DD]) - sp.Matrix([cc * DD - 1, DD])) == sp.zeros(2, 1)
    D_bg1 = sp.integrate((1 + 4 * tt**2)**sp.Rational(-3, 4), (tt, 0, sp.oo))
    D_closed = sp.sqrt(sp.pi) * sp.gamma(sp.Rational(1, 4)) / (4 * sp.gamma(sp.Rational(3, 4)))
    assert abs(float(D_bg1) - float(D_closed)) < 1e-13
    S["IR_bg1"] = dict(D_closed=str(D_closed), D=float(D_closed), n_x2_limit=float(D_closed**2))
    V(f"[M7-S1 VERIFIED] IR limit (BG-1): transfer matrix of the zero modes (det = 1) => |beta_k|^2 -> D^2 (k_B/k)^2,")
    V(f"                 D = int_0^inf dt/a^3 = {D_closed} = {float(D_closed):.10f};  D^2 = {float(D_closed**2):.10f}")
    # --- Energy / Omega bookkeeping (radiation out-region):
    # quanta: rho_GW = (1/(pi^2 a^4)) int k^3 n_k dk ; Isaacson rho = (M^2/4)<hdot_ij hdot_ij>; Omega_GW(k) = P_T^prim/24
    x, nk, eps = sp.symbols("x n_k epsilon", positive=True)
    Omega_k = eps * x**4 * nk / (3 * sp.pi**2)            # per ln k, in units k_B = a_b H_cl, a^4 rho_rad = rho_c a_b^4 = 3/eps
    PTprim = 8 * eps * x**4 * nk / sp.pi**2
    assert sp.simplify(Omega_k - PTprim / 24) == 0
    # Isaacson check: classical standing wave h = h0 (a_k/a) sin(k tau) in radiation (a''/a = 0): per ln k energy from quanta vs Isaacson
    h0, ak, aa_, kk = sp.symbols("h0 a_k a kk", positive=True)
    rho_isaacson = (M**2 / 4) * (kk / aa_)**2 * (h0**2 * (ak / aa_)**2 / 2)         # (M^2/4)<hdot^2> per ln k (<h_ij h_ij>/dlnk = P)
    rho_quanta = kk**4 * nk / (sp.pi**2 * aa_**4)
    h0_sq = sp.solve(sp.Eq(rho_isaacson, rho_quanta), h0**2)[0]
    V(f"[M7-S1 VERIFIED] Omega_GW(k) per ln k = eps x^4 n_k/(3 pi^2) = P_T^prim/24 with P_T^prim = (8 eps/pi^2) x^4 n_k  (x = k/k_B, radiation era);")
    V(f"                 Isaacson (M^2/4)<hdot^2> = quanta k^4 n/(pi^2 a^4)  <=>  P_prim = h0^2 = {sp.simplify(h0_sq)} (with a_k = a_b k_B/k => (8/pi^2)(H_cl/M)^2 x^4 n).")
    S["t"] = tt
    return S


def derive_adiabatic():
    """4th-order adiabatic (WKB) expansion of the tensor mode energy and pressure integrands.
    mode: mu'' + (k^2 - V) mu = 0 with V = a''/a = Hc' + Hc^2 (Hc = a'/a, ' = d/dtau);
    WKB mu = exp(-i int W)/sqrt(2W) with W^2 = k^2 - V - (1/2)[W''/W - (3/2)(W'/W)^2] (exact for this ansatz);
    rho integrand I_rho = |mu' - Hc mu|^2 + k^2|mu|^2,  p integrand I_p = |mu' - Hc mu|^2 - k^2|mu|^2/3,
    rho = (1/(2 pi^2 a^4)) int k^2 I_rho dk (two polarisations), same for p.
    Hc and its tau-derivatives are independent symbols H0..H5 (adiabatic order n for H_{n-1}); D is d/dtau."""
    k, e = sp.symbols("k varepsilon", positive=True)
    Hs = sp.symbols("H0:7", real=True)

    def D(expr):          # d/dtau on polynomials/rationals in H0..H5 (each derivative raises the adiabatic order by 1)
        return sum(sp.diff(expr, Hs[i]) * Hs[i + 1] for i in range(6))
    # adiabatic scaling: H_n -> e^{n+1} H_n
    scal = {Hs[i]: e**(i + 1) * Hs[i] for i in range(7)}
    Vv = Hs[1] + Hs[0]**2                                     # a''/a (order 2)
    W4 = sp.Symbol("W_4")
    Wt = k - Vv / (2 * k) + W4                                # ansatz, W_4 of order 4
    lhs = Wt**2
    rhs = k**2 - Vv - sp.Rational(1, 2) * (D(D(Wt)) / Wt - sp.Rational(3, 2) * (D(Wt) / Wt)**2)
    # order-4 part (W_4 itself is order 4, its derivatives order >= 5)
    resid = sp.series(sp.expand((lhs - rhs).subs(scal).subs(W4, e**4 * W4)), e, 0, 5).removeO()
    W4sol = sp.simplify(sp.solve(resid.coeff(e, 4), W4)[0])
    assert sp.simplify(resid.coeff(e, 2)) == 0
    Vpp = D(D(Vv))
    assert sp.simplify(W4sol - (Vpp - Vv**2) / (8 * k**3)) == 0
    Wad = k - Vv / (2 * k) + W4sol
    Wp = D(Wad)
    Irho = (Wad**2 + (Wp / (2 * Wad) + Hs[0])**2 + k**2) / (2 * Wad)
    Ip = (Wad**2 + (Wp / (2 * Wad) + Hs[0])**2 - k**2 / 3) / (2 * Wad)
    Er = sp.series(Irho.subs(scal), e, 0, 5).removeO()
    Ep = sp.series(Ip.subs(scal), e, 0, 5).removeO()
    for E_ in (Er, Ep):
        assert sp.simplify(E_.coeff(e, 1)) == 0 and sp.simplify(E_.coeff(e, 3)) == 0
    E0r, E2r, E4r = [sp.factor(sp.simplify(Er.coeff(e, n))) for n in (0, 2, 4)]
    E0p, E2p, E4p = [sp.factor(sp.simplify(Ep.coeff(e, n))) for n in (0, 2, 4)]
    # check 1: radiation a = c tau: Hc = 1/tau => exact mode e^{-ik tau}/sqrt(2k): I_rho = k + 1/(2k tau^2), I_p = k/3 + 1/(2 k tau^2)
    tau = sp.Symbol("tau", positive=True)
    rad = {Hs[0]: 1 / tau, Hs[1]: -1 / tau**2, Hs[2]: 2 / tau**3, Hs[3]: -6 / tau**4, Hs[4]: 24 / tau**5, Hs[5]: -120 / tau**6, Hs[6]: 720 / tau**7}
    assert sp.simplify(E0r.subs(rad) + E2r.subs(rad) - (k + 1 / (2 * k * tau**2))) == 0 and sp.simplify(E4r.subs(rad)) == 0
    assert sp.simplify(E0p.subs(rad) + E2p.subs(rad) - (k / 3 + 1 / (2 * k * tau**2))) == 0 and sp.simplify(E4p.subs(rad)) == 0
    # check 2: de Sitter a = -1/(H tau) (tau < 0): Hc = -1/tau ; exact Bunch-Davies mode; difference must be O(k^-5)
    T = sp.Symbol("T", positive=True)              # tau = -T
    dS = {Hs[0]: 1 / T, Hs[1]: 1 / T**2, Hs[2]: 2 / T**3, Hs[3]: 6 / T**4, Hs[4]: 24 / T**5, Hs[5]: 120 / T**6, Hs[6]: 720 / T**7}
    # exact: mu = e^{ikT}(1 + i/(kT))/sqrt(2k) (tau = -T), d/dtau = -d/dT ; Hc = a'/a = -1/tau = 1/T
    kk = k
    mu_r = sp.cos(kk * T) - sp.sin(kk * T) / (kk * T)          # Re of sqrt(2k) mu
    mu_i = sp.sin(kk * T) + sp.cos(kk * T) / (kk * T)          # Im
    dmu_r = -sp.diff(mu_r, T); dmu_i = -sp.diff(mu_i, T)        # d/dtau
    Hc_ds = 1 / T
    I_ex = sp.simplify(((dmu_r - Hc_ds * mu_r)**2 + (dmu_i - Hc_ds * mu_i)**2 + kk**2 * (mu_r**2 + mu_i**2)) / (2 * kk))
    Ip_ex = sp.simplify(((dmu_r - Hc_ds * mu_r)**2 + (dmu_i - Hc_ds * mu_i)**2 - kk**2 * (mu_r**2 + mu_i**2) / 3) / (2 * kk))
    for I_e, (E0_, E2_, E4_) in ((I_ex, (E0r, E2r, E4r)), (Ip_ex, (E0p, E2p, E4p))):
        dif = sp.simplify(I_e - (E0_ + E2_ + E4_).subs(dS))
        s_ = sp.Symbol("s", positive=True)
        ser = sp.series(sp.simplify(dif.subs(kk, 1 / s_)), s_, 0, 5).removeO()
        assert sp.simplify(ser) == 0          # all terms through k^-4 cancel => remainder O(k^-5)
    # per-mode conservation: exact modes obey I_rho' = Hc (I_rho - 3 I_p)  [(a^4 rho)' = a^4 Hc (rho - 3p)]; check order by order
    for n_, (Er_, Ep_) in enumerate(((E0r, E0p), (E2r, E2p), (E4r, E4p))):
        assert sp.simplify(D(Er_) - Hs[0] * (Er_ - 3 * Ep_)) == 0, f"adiabatic order {2*n_} not conserved"
    V("[M7-S2 VERIFIED] each adiabatic order is separately conserved: E_n' = Hc (E_n - 3 E_n^p) for n = 0, 2, 4 (residual 0)")
    V(f"[M7-S2 VERIFIED] 4th-order WKB derived from the exact WKB recursion: W = k - V/(2k) + (V'' - V^2)/(8 k^3), V = a''/a.")
    V(f"  E_rho: E_0 = {E0r}, E_2 = {E2r}, E_4 = {E4r}")
    V(f"  E_p  : E_0 = {E0p}, E_2 = {E2p}, E_4 = {E4p}")
    V("[M7-S2 VERIFIED] radiation (a''=0): E_0+E_2 reproduce the exact mode identically, E_4 = 0 (rho and p);")
    V("                 de Sitter Bunch-Davies mode: I - (E_0+E_2+E_4) = O(k^-5) for rho and p => int k^2 dk UV-convergent.")
    return dict(k=k, Hs=Hs, E0r=E0r, E2r=E2r, E4r=E4r, E0p=E0p, E2p=E2p, E4p=E4p, W4=W4sol, Vv=Vv)


# =====================================================================================================
# PART 1b — BACKGROUNDS (units H_cl = 1, a_b = 1; r = rho/rho_c; H^2 = r(1-r); Hdot = -(3/2)(rho+p)/rho_c (1-2r))
# =====================================================================================================
W_EK = sp.Rational(13, 3)          # c = 4 ekpyrosis: w = c^2/3 - 1


def _conformal_from_H(Hfun_list):
    """Given numeric callables for a, H, Hdot, Hddot, Hdddot (cosmic time), return conformal Hc^(n), n = 0..3:
    Hc = aH, Hc' = a^2 (H^2 + Hdot), Hc'' = a^3 (2H(H^2+Hdot) + 2H Hdot + Hddot),
    Hc''' = a d/dt[Hc''] (derived symbolically below)."""
    return Hfun_list


def _build_conformal_derivs():
    """Symbolic: conformal derivatives of Hc = a'/a in terms of cosmic-time H and its derivatives."""
    t = sp.Symbol("t", real=True)
    a = sp.Function("a", positive=True)(t)
    Hf = sp.Function("H")(t)
    Hn = sp.symbols("h0:6", real=True)            # H, Hdot, Hddot, ...
    A_ = sp.Symbol("A_", positive=True)
    sub_back = {sp.Derivative(Hf, (t, n)): Hn[n] for n in range(5, 0, -1)}
    sub_back[Hf] = Hn[0]
    Hc = a * Hf
    outs = [Hc]
    cur = Hc
    for n in range(4):
        cur = a * sp.diff(cur, t)
        cur = cur.subs(sp.Derivative(a, t), a * Hf)
        outs.append(sp.expand(cur))
    res = []
    for o in outs:
        o2 = o
        for n in range(5, 0, -1):
            o2 = o2.subs(sp.Derivative(Hf, (t, n)), Hn[n])
        o2 = o2.subs(Hf, Hn[0]).subs(a, A_)
        res.append(sp.simplify(o2))
    # check against direct formula for Hc' = a^2 (H^2 + Hdot)
    assert sp.simplify(res[1] - A_**2 * (Hn[0]**2 + Hn[1])) == 0
    f = sp.lambdify([A_] + list(Hn[:5]), res, modules="math")
    return f, res


CONF_DERIVS, CONF_EXPR = _build_conformal_derivs()


class AnalyticBG:
    """Exact LQC flat bounce for constant w: a = (1 + C t^2)^{1/(3(1+w))}, C = (9/4)(1+w)^2 H_cl^2 (H_cl = 1)."""

    def __init__(self, name, w):
        self.name, self.w = name, w
        t = sp.Symbol("t", real=True)
        w_ = sp.nsimplify(w)
        C = sp.Rational(9, 4) * (1 + w_)**2
        a = (1 + C * t**2)**(1 / (3 * (1 + w_)))
        H = sp.diff(a, t) / a
        Hd = [sp.simplify(sp.diff(H, t, n)) for n in range(5)]
        self.C = float(C)
        self.p = float(1 / (3 * (1 + w_)))
        self._aH = sp.lambdify(t, [a] + Hd, modules="math")
        self.t_scale = 1.0 / math.sqrt(self.C)

    def state(self, t):
        v = self._aH(t)
        return v[0], v[1:]            # a, [H, Hdot, Hddot, Hdddot, H4]

    def aH(self, t):
        u = 1.0 + self.C * t * t
        return u**self.p, 2.0 * self.p * self.C * t / u

    def joint(self):
        return False


BG_ATOL = [1e-14, 1e-30, 1e-14]      # (ln a, H, ln r)


class NumericBG:
    """LQC effective background with time-dependent w(t) and optional external conserved fluid (r_x, p_x)(t):
    Adot = H, Hdot = -(3/2)[(1+w) r + r_x + p_x](1 - 2(r + r_x)), rdot = -3H(1+w) r, constraint H^2 = R(1-R), R = r + r_x.
    State (A = ln a, H, L = ln r): r falls like a^{-16} in the ekpyrotic phase, so a linear r variable loses all precision
    below atol (H then freezes and ln a runs away). Solved from the bounce t = 0 (H = 0, R = 1) both ways with DOP853
    rtol 1e-13, atol (1e-14, 1e-30, 1e-14); higher derivatives of H symbolic."""

    def __init__(self, name, w_expr_t, t_sym, ext=None, T=1e12, rtol=1e-13):
        self.name = name
        self.ext = ext
        t = t_sym
        Asym, Hsym, rsym = sp.symbols("A_s H_s L_s", real=True)      # rsym is L = ln r
        rx, px, rxd, pxd, rxdd, pxdd = sp.symbols("rx px rxd pxd rxdd pxdd", real=True)
        w = w_expr_t
        er = sp.exp(rsym)
        Hdot = -sp.Rational(3, 2) * ((1 + w) * er + rx + px) * (1 - 2 * (er + rx))
        rdot = -3 * Hsym * (1 + w)
        derivs = {Asym: Hsym, Hsym: Hdot, rsym: rdot, rx: rxd, px: pxd, rxd: rxdd, pxd: pxdd}

        def Dt(e):
            return sp.diff(e, t) + sum(sp.diff(e, s_) * d for s_, d in derivs.items() if s_ in (Asym, Hsym, rsym, rx, px, rxd, pxd))
        Hdd = Dt(Hdot)
        Hddd = Dt(Hdd)
        args = [t, Asym, Hsym, rsym, rx, px, rxd, pxd, rxdd, pxdd]
        self._rhs_full = sp.lambdify(args, [Hsym, Hdot, rdot], modules="math")
        self._hd_full = sp.lambdify(args, [Hdot, Hdd, Hddd], modules="math")
        # far from the switch (|t| > 40 t_w) w(t) is constant to < 1e-34: use the exact saturated limits (avoids cosh overflow)
        self.t_sat = None
        if w.has(sp.tanh):
            tw = [a_ for a_ in w.atoms(sp.tanh)][0].args[0]
            t_w = float(1 / sp.diff(tw, t))
            self.t_sat = 40 * t_w
            asym = {}
            for sgn in (+1, -1):
                w_lim = sp.limit(w, t, sgn * sp.oo)
                Hdot_l = -sp.Rational(3, 2) * ((1 + w_lim) * er + rx + px) * (1 - 2 * (er + rx))
                rdot_l = -3 * Hsym * (1 + w_lim)
                der_l = {Asym: Hsym, Hsym: Hdot_l, rsym: rdot_l, rx: rxd, px: pxd, rxd: rxdd, pxd: pxdd}

                def Dl(e, der_l=der_l):
                    return sum(sp.diff(e, s_) * d for s_, d in der_l.items())
                Hdd_l = Dl(Hdot_l); Hddd_l = Dl(Hdd_l)
                asym[sgn] = (sp.lambdify(args, [Hsym, Hdot_l, rdot_l], modules="math"), sp.lambdify(args, [Hdot_l, Hdd_l, Hddd_l], modules="math"))
            self._asym = asym
        self.t_scale = 0.25
        # Region I (|t| <= t_sw): free evolution of (A, H, L) through the bounce.  Region II (|t| > t_sw): the constraint
        # H = sgn(t) sqrt(R(1-R)) is imposed and only (A, L) are evolved.  Reason: delta = H^2 - R(1-R) is an exact
        # first integral of the free system, so the O(1e-14) round-off in delta acts like a cosmological constant and
        # freezes H once H^2 < 1e-13 (observed at t ~ 1e7); in region II delta = 0 identically.
        self.t_sw = max(12.0, 1.2 * self.t_sat) if self.t_sat is not None else 12.0
        rx0 = ext["r"](0.0) if ext else 0.0
        y0 = [0.0, 0.0, math.log(1.0 - rx0)]
        self.sols, self.sols2 = [], []
        for T_ in (T, -T):
            sg = 1.0 if T_ > 0 else -1.0
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                s1 = solve_ivp(self.fun, (0.0, sg * self.t_sw), y0, method="DOP853", rtol=rtol, atol=BG_ATOL, dense_output=True)
                assert s1.success, s1.message
                y1 = s1.y[:, -1]
                s2 = solve_ivp(lambda tt, yy, sg=sg: self.fun2(tt, yy, sg), (sg * self.t_sw, T_), [y1[0], y1[2]], method="DOP853",
                               rtol=rtol, atol=[BG_ATOL[0], BG_ATOL[2]], dense_output=True)
                assert s2.success, s2.message
            self.sols.append(s1)
            self.sols2.append(s2)
        self.T = T

    def H_constraint(self, t, L, sg, A=None):
        R = math.exp(L) + self._ext(t, A)[0]
        return sg * math.sqrt(max(R * (1.0 - R), 0.0))

    def fun2(self, t, y, sg):
        H = self.H_constraint(t, y[1], sg, y[0])
        d = self._rhs(t, y[0], H, y[1], *self._ext(t, y[0]))
        return [d[0], d[2]]

    def _ext(self, t, A=None, H=None, Hdot=None):
        """external (GW) fluid r_x = rho_x/rho_c, p_x and t-derivatives. Inside the window |t| <= T_w: splines of the
        renormalised stress tensor; t < -T_w: 0 (in-vacuum); t > T_w: free radiation r_x = K e^{-4A}, p_x = r_x/3."""
        if not self.ext:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        e = self.ext
        if t < -e["T_w"]:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        if t <= e["T_w"]:
            return e["r"](t), e["p"](t), e["r"](t, 1), e["p"](t, 1), e["r"](t, 2), e["p"](t, 2)
        rx = e["K"] * math.exp(-4 * A)
        if H is None:
            return rx, rx / 3, 0.0, 0.0, 0.0, 0.0
        rxd = -4 * H * rx
        rxdd = (-4 * (Hdot if Hdot is not None else 0.0) + 16 * H * H) * rx
        return rx, rx / 3, rxd, rxd / 3, rxdd, rxdd / 3

    def _rhs(self, t, *a_):
        if self.t_sat is not None and abs(t) > self.t_sat:
            return self._asym[1 if t > 0 else -1][0](t, *a_)
        return self._rhs_full(t, *a_)

    def _hd(self, t, *a_):
        if self.t_sat is not None and abs(t) > self.t_sat:
            return self._asym[1 if t > 0 else -1][1](t, *a_)
        return self._hd_full(t, *a_)

    def fun(self, t, y):
        return self._rhs(t, y[0], y[1], y[2], *self._ext(t, y[0]))

    def bg_at(self, t):
        j = 0 if t >= 0 else 1
        if abs(t) <= self.t_sw:
            return self.sols[j].sol(t)
        A, L = self.sols2[j].sol(t)
        return np.array([A, self.H_constraint(t, L, 1.0 if t >= 0 else -1.0, A), L])

    def state(self, t, y=None):
        if y is None:
            y = self.bg_at(t)
        e0 = self._ext(t, y[0])
        Hdot = self._rhs(t, y[0], y[1], y[2], *e0)[1]
        hd = self._hd(t, y[0], y[1], y[2], *self._ext(t, y[0], y[1], Hdot))
        return math.exp(y[0]), [y[1], hd[0], hd[1], hd[2], 0.0]

    def joint(self):
        return False

    def aH(self, t):
        y = self.bg_at(t)
        return math.exp(y[0]), y[1]

    def constraint(self, t):
        y = self.bg_at(t)
        R = math.exp(y[2]) + self._ext(t, y[0])[0]
        return y[1]**2 - R * (1 - R)


def make_bg3(t_w=0.25):
    t = sp.Symbol("t", real=True)
    w = sp.Rational(1, 3) + (W_EK - sp.Rational(1, 3)) * (1 - sp.tanh(t / t_w)) / 2
    return NumericBG(f"BG-3 (ekpyrotic c=4 -> radiation, t_w={t_w})", w, t)


# =====================================================================================================
# PART 1c — MODE SOLVER: cosmic time, 4th-order WKB in/out matching, Bogoliubov projection, Wronskian
# =====================================================================================================
def conf_quantities(bg, t, y=None):
    if isinstance(bg, NumericBG):
        a, Hl = bg.state(t, y)
    else:
        a, Hl = bg.state(t)
    Hc = CONF_DERIVS(a, *Hl)
    V_ = Hc[1] + Hc[0]**2                          # a''/a
    Vp = Hc[2] + 2 * Hc[0] * Hc[1]
    Vpp = Hc[3] + 2 * Hc[1]**2 + 2 * Hc[0] * Hc[2]
    return a, Hl[0], Hc, V_, Vp, Vpp


def wkb_mode(k, V_, Vp, Vpp, order=4):
    W = k - V_ / (2 * k) + ((Vpp - V_**2) / (8 * k**3) if order >= 4 else 0.0)
    Wp = -Vp / (2 * k)
    f = 1.0 / math.sqrt(2 * W)
    fp = (-1j * W - Wp / (2 * W)) * f
    return f, fp


def matching_time(bg, k, eta, side):
    """Smallest |t| >= 4 t_scale (on a log grid) with |V|/k^2 <= eta and |V''-V^2|/(8k^4) <= eta (adiabatic tail)."""
    tgrid = np.geomspace(4 * bg.t_scale, 1e12, 600)
    for tt in tgrid:
        t_ = side * tt
        if isinstance(bg, NumericBG) and abs(t_) > bg.T:
            break
        _, _, _, V_, Vp, Vpp = conf_quantities(bg, t_)
        if abs(V_) / k**2 <= eta and abs(Vpp - V_**2) / (8 * k**4) <= eta and abs(Vp) / (2 * k**3) <= eta:
            return t_
    raise RuntimeError(f"no matching time for k={k} on {bg.name}")


def solve_mode(bg, k, rtol=1e-12, atol=1e-13, method="DOP853", eta=1e-6, dense=False, t_eval=None, t_cover=None, t_match=None):
    if t_match is not None:                 # fixed matching times (back-reaction iterations: no discrete jumps between iterates)
        t_in, t_out = t_match
    else:
        t_in = matching_time(bg, k, eta, -1)
        t_out = matching_time(bg, k, eta, +1)
    if t_cover is not None:                 # make [t_in, t_out] contain the stress-tensor window
        t_in, t_out = min(t_in, -1.2 * t_cover), max(t_out, 1.2 * t_cover)
    joint = False                    # numeric backgrounds are used through their dense output (constraint-exact region II)
    yb_in = None
    a, H, _, V_, Vp, Vpp = conf_quantities(bg, t_in, yb_in)
    f, fp = wkb_mode(k, V_, Vp, Vpp)
    hh = f / a
    hd = fp / a**2 - H * hh
    y0 = [hh.real, hh.imag, hd.real, hd.imag]
    if joint:
        y0 = list(yb_in) + y0
        o = 3

        def fun(tt, y):
            bgd = bg._rhs(tt, y[0], y[1], y[2], *bg._ext(tt))
            aa = math.exp(y[0]); HH = y[1]
            c = k * k / (aa * aa)
            return bgd + [y[5], y[6], -3 * HH * y[5] - c * y[3], -3 * HH * y[6] - c * y[4]]
    else:
        o = 0
        stf = bg.aH

        def fun(tt, y):
            aa, HH = stf(tt)
            c = k * k / (aa * aa)
            return [y[2], y[3], -3 * HH * y[2] - c * y[0], -3 * HH * y[3] - c * y[1]]
    jac = None
    if method == "Radau":
        def jac(tt, y):
            if joint:
                eps_ = 1e-8
                J = np.zeros((7, 7)); f0 = np.array(fun(tt, y))
                for j in range(7):
                    yy = np.array(y, float); dy = eps_ * max(1.0, abs(yy[j])); yy[j] += dy
                    J[:, j] = (np.array(fun(tt, yy)) - f0) / dy
                return J
            aa, HH = bg.aH(tt); c = k * k / (aa * aa)
            return np.array([[0, 0, 1, 0], [0, 0, 0, 1], [-c, 0, -3 * HH, 0], [0, -c, 0, -3 * HH]], float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        atol_v = (BG_ATOL + [atol] * 4) if joint else atol
        te = None
        if t_eval is not None:
            te = np.append(np.asarray(t_eval)[(np.asarray(t_eval) > t_in) & (np.asarray(t_eval) < t_out)], t_out)
        sol = solve_ivp(fun, (t_in, t_out), y0, method=method, rtol=rtol, atol=atol_v, jac=jac, dense_output=dense, t_eval=te)
    assert sol.status == 0, sol.message
    yend = sol.y[:, -1]
    a_o, H_o, _, V_o, Vp_o, Vpp_o = conf_quantities(bg, t_out, yend[:3] if joint else None)
    hh = yend[o] + 1j * yend[o + 1]; hd = yend[o + 2] + 1j * yend[o + 3]
    mu = a_o * hh
    mup = a_o**2 * (H_o * hh + hd)
    f, fp = wkb_mode(k, V_o, Vp_o, Vpp_o)
    beta = 1j * (mu * fp - mup * f)
    alpha = -1j * (mu * np.conj(fp) - mup * np.conj(f))
    # Wronskian along the stored samples: a^3 (h hdot* - h* hdot) = i
    Ws = []
    for j in range(sol.y.shape[1]):
        yy = sol.y[:, j]
        if joint:
            aa = math.exp(yy[0])
        else:
            aa = bg.aH(sol.t[j])[0]
        h_ = yy[o] + 1j * yy[o + 1]; d_ = yy[o + 2] + 1j * yy[o + 3]
        Ws.append(abs(aa**3 * (h_ * np.conj(d_) - np.conj(h_) * d_) - 1j))
    if t_eval is not None:
        o_ = o
        hh_ = sol.y[o_, :-1] + 1j * sol.y[o_ + 1, :-1]; hd_ = sol.y[o_ + 2, :-1] + 1j * sol.y[o_ + 3, :-1]
        aa_ = np.array([bg.aH(tq)[0] for tq in sol.t[:-1]])
        K1 = aa_**4 * np.abs(hd_)**2; K2 = k * k * aa_**2 * np.abs(hh_)**2
        stress = dict(t=sol.t[:-1].copy(), I_rho=K1 + K2, I_p=K1 - K2 / 3.0)
    else:
        stress = None
    return dict(k=k, alpha=complex(alpha), beta=complex(beta), n=float(abs(beta)**2), stress=stress, norm_err=float(abs(abs(alpha)**2 - abs(beta)**2 - 1) / (1 + 2 * abs(beta)**2)),
                wronskian_err=float(max(Ws)), t_in=t_in, t_out=t_out, nsteps=int(sol.t.size), sol=sol if dense else None, offset=o)


def solve_mode_conformal(bg, k, rtol=1e-12, atol=1e-13, eta=1e-6):
    """Independent cross-check: integrate mu'' + (k^2 - a''/a) mu = 0 in conformal time tau, carrying t(tau) (dt/dtau = a)
    and evaluating a''/a = a^2(2H^2 + Hdot) from t; stop at t = t_out with an event; Wronskian mu mu*' - mu* mu' = i."""
    t_in = matching_time(bg, k, eta, -1)
    t_out = matching_time(bg, k, eta, +1)
    _, _, _, V_, Vp, Vpp = conf_quantities(bg, t_in)
    f, fp = wkb_mode(k, V_, Vp, Vpp)

    def fun(tau, y):
        a, Hl = bg.state(y[0])
        Vt = a * a * (2 * Hl[0]**2 + Hl[1])
        c = k * k - Vt
        return [a, y[3], y[4], -c * y[1], -c * y[2]]

    def ev(tau, y):
        return y[0] - t_out
    ev.terminal = True
    ev.direction = 1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = solve_ivp(fun, (0.0, 1e14), [t_in, f.real, f.imag, fp.real, fp.imag], method="DOP853", rtol=rtol,
                        atol=[1e-12 * abs(t_in), atol, atol, atol, atol], events=ev)
    assert sol.status == 1, "conformal solve did not reach t_out"
    y = sol.y_events[0][0]
    mu = y[1] + 1j * y[2]; mup = y[3] + 1j * y[4]
    _, _, _, V_o, Vp_o, Vpp_o = conf_quantities(bg, t_out)
    fo, fpo = wkb_mode(k, V_o, Vp_o, Vpp_o)
    beta = 1j * (mu * fpo - mup * fo)
    Ws = [abs((sol.y[1, j] + 1j * sol.y[2, j]) * (sol.y[3, j] - 1j * sol.y[4, j]) - (sol.y[1, j] - 1j * sol.y[2, j]) * (sol.y[3, j] + 1j * sol.y[4, j]) - 1j)
          for j in range(sol.y.shape[1])]
    return dict(k=k, n=float(abs(beta)**2), wronskian_err=float(max(Ws)), tau_span=float(sol.t_events[0][0]))


# =====================================================================================================
# PHYSICAL CONSTANTS AND OBSERVATIONAL INPUTS (OBSERVATIONAL_BENCHMARKS_2026.md)
# =====================================================================================================
M_GEV = 1.220890e19 / math.sqrt(8 * math.pi)        # reduced Planck mass [GeV]
G_STAR = 106.75
GS0, G0 = 3.909, 3.363
G_DIL = (G_STAR / G0) * (GS0 / G_STAR)**(4.0 / 3.0)   # same convention as M6 (0.3857)
OR0H2 = 4.181e-5
OM_PER_DNEFF = 5.6e-6                                  # Omega_GW h^2 per unit Delta N_eff
OBS = dict(Neff_SM=3.044, Neff_planck=(2.99, 0.17), Neff_pact=(2.86, 0.13), dNeff_bbn=0.22, r_bk18=0.036, r_bk18_comb=0.035,
           As=2.10e-9, k_star_Mpc=0.05)
OBS["dNeff_pact2s"] = OBS["Neff_pact"][0] + 2 * OBS["Neff_pact"][1] - OBS["Neff_SM"]
OBS["OmGW_bbn"] = OM_PER_DNEFF * OBS["dNeff_bbn"]
GEV_TO_HZ = 1.519267e24
T0_GEV = 2.7255 * 8.617333e-14
MPC_GEV = 1.0 / (3.085678e22 * 5.067731e15)            # 1 Mpc^-1 in GeV  (1 GeV^-1 = 1.97327e-16 m)
# detector reference sensitivities (INPUT, NOT in OBSERVATIONAL_BENCHMARKS_2026.md): power-law-integrated curves
DETECTORS = {"LISA (3 mHz)": dict(f=3e-3, Omh2=1e-13, ref="LISA L3 PLS ~1e-13 (Caprini et al. 2016/2019)"),
             "ET (100 Hz)": dict(f=100.0, Omh2=1e-12, ref="ET-D PLS ~1e-12 (ET design report 2020)"),
             "LVK O3 (25 Hz)": dict(f=25.0, Omh2=1.2e-8, ref="LVK O3 isotropic bound Omega<5.8e-9 (h=0.68 -> 2.7e-9 h^2; conservative 1.2e-8)"),
             "HFGW (1 MHz)": dict(f=1e6, Omh2=1e20, ref="no competitive bound: proposals reach Omega >> 1 at MHz"),
             "HFGW (1 GHz)": dict(f=1e9, Omh2=1e25, ref="no competitive bound at GHz (Aggarwal et al. 2021 review)")}


def lqc_eps(gamma):
    """LQC: rho_c = sqrt3/(32 pi^2 gamma^3) m_Pl^4 = (2 sqrt3/gamma^3) M^4;  eps = H_cl^2/M^2 = rho_c/(3 M^4)."""
    rc = 2 * math.sqrt(3) / gamma**3
    return dict(gamma=gamma, rho_c_M4=rc, eps=rc / 3, E_B_GeV=rc**0.25 * M_GEV)


def eps_of_EB(E_B):
    return (E_B / M_GEV)**4 / 3.0


def EB_of_eps(eps):
    return M_GEV * (3.0 * eps)**0.25


LQC = {"0.2375": lqc_eps(0.2375), "0.274": lqc_eps(0.274)}


# =====================================================================================================
# PART 1d — SPECTRA ON THE N_k LOG GRID, STOKES FIT, EXACT vs SHARP CUT-OFF
# =====================================================================================================
_BG = {}


def _mode_worker(job):
    name, k, kw, conf = job
    if conf:
        return solve_mode_conformal(_BG[name], k, **kw)
    r = solve_mode(_BG[name], k, **kw)
    r.pop("sol", None)
    r["alpha"] = [r["alpha"].real, r["alpha"].imag]
    r["beta"] = [r["beta"].real, r["beta"].imag]
    return r


def run_modes(name, xs, workers, conf=False, per_job=None, **kw):
    jobs = [(name, float(x), dict(kw, **(per_job[i] if per_job else {})), conf) for i, x in enumerate(xs)]
    if workers > 1 and len(jobs) > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(workers) as pool:
            return pool.map(_mode_worker, jobs, chunksize=1)
    return [_mode_worker(j) for j in jobs]


def xgrid(N, xmax, xmin=1e-4):
    return np.geomspace(xmin, xmax, N)


def log_integral(x, y):
    """int y dx on a log grid via Simpson in ln x."""
    from scipy.integrate import simpson
    return float(simpson(np.asarray(y) * np.asarray(x), x=np.log(x)))


def spectrum_summary(xs, ns, R_rad=1.0):
    """I3 = int x^3 n dx (+ IR power-law tail), max x^4 n, Omega_GW,b/eps = I3/(3 pi^2 R_rad); IR slope d ln n/d ln x."""
    xs = np.asarray(xs); ns = np.asarray(ns)
    s_ir = float(np.polyfit(np.log(xs[:6]), np.log(ns[:6]), 1)[0])
    tail = xs[0]**4 * ns[0] / (4 + s_ir) if 4 + s_ir > 0 else float("inf")
    I3 = log_integral(xs, xs**3 * ns) + tail
    j = int(np.argmax(xs**4 * ns))
    return dict(I3=I3, IR_slope=s_ir, IR_tail_frac=tail / I3, max_x4n=float(xs[j]**4 * ns[j]), x_peak=float(xs[j]),
                Omega_b_over_eps=I3 / (3 * math.pi**2 * R_rad), R_rad=R_rad)


def stokes_fit(xs, ns, lo=1e-18, hi=1e-3, xmin=2.0):
    xs = np.asarray(xs); ns = np.asarray(ns)
    m = (ns > lo) & (ns < hi) & (xs >= xmin)
    out = dict(n_points=int(m.sum()), window=[lo, hi])
    if m.sum() < 5:
        return out
    X, Y = xs[m], np.log(ns[m])
    c2 = np.polyfit(X, Y, 1)
    out.update(kappa_2par=float(-c2[0]), A_2par=float(math.exp(c2[1])))
    Am = np.vstack([np.ones_like(X), np.log(X), -X]).T
    c3 = np.linalg.lstsq(Am, Y, rcond=None)[0]
    out.update(kappa_3par=float(c3[2]), A_3par=float(math.exp(c3[0])), p_3par=float(c3[1]))
    # local slope on the last 6 points of the window (approaches kappa as x -> infinity)
    out["kappa_local_tail"] = float(-np.polyfit(X[-6:], Y[-6:], 1)[0])
    return out


def part1(P, workers, fast=False):
    V("\n=== PART 1: exact Bogoliubov spectra across smooth bounces ===")
    R = {}
    N = 48 if fast else 120
    xs = xgrid(N, 30.0)
    _BG["BG-1"] = AnalyticBG("BG-1 LQC radiation", 1.0 / 3.0)
    _BG["BG-2"] = AnalyticBG("BG-2 LQC stiff", 1.0)
    t0 = time.time()
    _BG["BG-3"] = make_bg3(0.25)
    V(f"  BG-3 background built in {time.time()-t0:.1f}s; constraint max |H^2 - R(1-R)| = "
      f"{max(abs(_BG['BG-3'].constraint(t)) for t in (-1e12, -1e6, -50, -5, -0.5, 0, 0.5, 5, 50, 1e6, 1e12)):.2e}")
    yb = _BG["BG-3"].bg_at(1e12)
    R_rad3 = math.exp(yb[2] + 4 * yb[0])
    V(f"  BG-3 late-time radiation normalisation rho_r a^4/(rho_c a_b^4) = {R_rad3:.10f}")
    nT_sharp = {"BG-1": 2.0, "BG-2": 3.0, "BG-3": 16.0 / 7.0, "BG-4": 2.0}       # M6 conventions (contracting-phase n_T)
    Rrad = {"BG-1": 1.0, "BG-2": 1.0, "BG-3": R_rad3, "BG-4": 1.0}
    for name in ("BG-1", "BG-2", "BG-3"):
        t0 = time.time()
        res = run_modes(name, xs, workers)
        ns = np.array([r["n"] for r in res])
        wabs = np.array([r["wronskian_err"] for r in res])
        wrel = wabs / (1 + 2 * ns)
        nerr = np.array([r["norm_err"] for r in res])
        summ = spectrum_summary(xs, ns, Rrad[name])
        st = stokes_fit(xs, ns)
        if name in P["stokes"]:
            st["kappa_exact"] = P["stokes"][name]["kappa_exact"]
            st["kappa_closed"] = P["stokes"][name]["kappa_closed"]
            st["A_uv_pred"] = P["stokes"][name]["A_uv_pred"]
            for key in ("kappa_2par", "kappa_3par", "kappa_local_tail"):
                if key in st:
                    st[key + "_reldev"] = st[key] / st["kappa_exact"] - 1
        R[name] = dict(x=xs.tolist(), n=ns.tolist(), wronskian_abs=wabs.tolist(), wronskian_rel=wrel.tolist(), norm_err=nerr.tolist(),
                       t_in=[r["t_in"] for r in res], t_out=[r["t_out"] for r in res], summary=summ, stokes=st,
                       nT_sharp=nT_sharp[name], wall_s=time.time() - t0)
        V(f"  {name}: N_k={N}  {time.time()-t0:.1f}s  max|W-i| = {wabs.max():.1e} (max rel {(wrel).max():.1e}; |W-i|<1e-10 for "
          f"{int((wabs < 1e-10).sum())}/{N}, rel<1e-10 for {int((wrel < 1e-10).sum())}/{N}); max norm err {nerr.max():.1e}")
        V(f"     I3 = int x^3 n dx = {summ['I3']:.6e} (IR tail {summ['IR_tail_frac']:.1e}), IR slope dln n/dln x = {summ['IR_slope']:.4f}, "
          f"max x^4 n = {summ['max_x4n']:.4e} at x = {summ['x_peak']:.3f}")
        if "kappa_2par" in st:
            V(f"     Stokes: kappa fit (2-par) = {st['kappa_2par']:.5f}, (3-par A x^p e^-kx) = {st['kappa_3par']:.5f}, tail-local = "
              f"{st['kappa_local_tail']:.5f}" + (f";  exact 4 Im(tau_s) k_B = {st['kappa_exact']:.6f}" if "kappa_exact" in st else ""))
    # BG-3 smoothness sensitivity (t_w)
    R["BG-3_tw"] = {}
    for tw in ((0.25,) if fast else (0.1, 1.0)):
        if tw == 0.25:
            continue
        nm = f"BG-3_tw{tw}"
        _BG[nm] = make_bg3(tw)
        yb = _BG[nm].bg_at(1e12)
        rr = math.exp(yb[2] + 4 * yb[0])
        res = run_modes(nm, xs, workers)
        ns = np.array([r["n"] for r in res])
        R["BG-3_tw"][str(tw)] = dict(n=ns.tolist(), summary=spectrum_summary(xs, ns, rr), stokes=stokes_fit(xs, ns),
                                     wronskian_rel_max=float(max(r["wronskian_err"] / (1 + 2 * r["n"]) for r in res)))
        V(f"  BG-3 t_w = {tw}: I3 = {R['BG-3_tw'][str(tw)]['summary']['I3']:.4e}, max x^4 n = {R['BG-3_tw'][str(tw)]['summary']['max_x4n']:.4e}, "
          f"kappa fit = {R['BG-3_tw'][str(tw)]['stokes'].get('kappa_2par', float('nan')):.4f}")
    # BG-4: DHOST Ia a = (1 + t^2/t_B^2)^{1/4}, t_B = 1/(2 H_cl): solved independently in CONFORMAL time
    _BG["BG-4"] = AnalyticBG("BG-4 DHOST Ia (t_B = 1/2)", 1.0 / 3.0)
    assert abs(_BG["BG-4"].C - 1.0 / 0.5**2) < 1e-15
    t0 = time.time()
    res = run_modes("BG-4", xs, workers, conf=True)
    ns4 = np.array([r["n"] for r in res])
    w4 = np.array([r["wronskian_err"] for r in res])
    n1 = np.array(R["BG-1"]["n"])
    rel = np.abs(ns4 / n1 - 1)
    mask = n1 > 1e-18
    R["BG-4"] = dict(x=xs.tolist(), n=ns4.tolist(), wronskian_abs=w4.tolist(), wronskian_rel=(w4 / (1 + 2 * ns4)).tolist(),
                     summary=spectrum_summary(xs, ns4, 1.0), stokes=stokes_fit(xs, ns4), nT_sharp=2.0,
                     conformal_vs_cosmic_maxrel=float(rel[mask].max()), conformal_vs_cosmic_maxrel_x_le_10=float(rel[xs <= 10].max()),
                     wall_s=time.time() - t0)
    V(f"  BG-4 (DHOST Ia, conformal-time solver): max rel |n_conf/n_cosmic(BG-1) - 1| = {rel[mask].max():.2e} (n>1e-18), "
      f"{rel[xs <= 10].max():.2e} (x<=10); max|W-i| {w4.max():.1e}")
    # BG-2 conformal cross-check on a subset
    sub = xs[::max(1, N // 12)]
    res = run_modes("BG-2", sub, workers, conf=True)
    n2 = np.interp(np.log(sub), np.log(xs), np.log(np.array(R["BG-2"]["n"])))
    r2 = np.abs(np.array([r["n"] for r in res]) / np.exp(n2) - 1)
    R["BG-2"]["conformal_check"] = dict(x=sub.tolist(), maxrel=float(r2[np.exp(n2) > 1e-18].max()))
    V(f"  BG-2 conformal-time cross-check ({len(sub)} k): max rel diff {R['BG-2']['conformal_check']['maxrel']:.2e}")
    # exact vs sharp cut-off; LQC values
    for name in ("BG-1", "BG-2", "BG-3", "BG-4"):
        s_ = R[name]["summary"]
        s_["exact_over_sharp"] = s_["Omega_b_over_eps"] / (1.0 / (48 * math.pi**2 * R[name]["nT_sharp"]))
        s_["PTprim_max_over_eps"] = 8 * s_["max_x4n"] / math.pi**2
        s_["eps_pert_PT_1e-2"] = 1e-2 / s_["PTprim_max_over_eps"]
        s_["EB_pert_PT_1e-2_GeV"] = EB_of_eps(s_["eps_pert_PT_1e-2"])
        s_["lqc"] = {}
        for g_, L_ in LQC.items():
            eps = L_["eps"]
            Om = OR0H2 * G_DIL * eps * s_["Omega_b_over_eps"]
            Om_sharp = OR0H2 * G_DIL * eps / (48 * math.pi**2 * R[name]["nT_sharp"])
            s_["lqc"][g_] = dict(eps=eps, OmGW_h2_exact=Om, OmGW_h2_sharp=Om_sharp, dNeff_exact=Om / OM_PER_DNEFF,
                                 PTprim_max=eps * s_["PTprim_max_over_eps"])
        V(f"  {name}: Omega_exact/Omega_sharp = {s_['exact_over_sharp']:.4f};  LQC g=0.2375: Omega_GW h^2 exact = "
          f"{s_['lqc']['0.2375']['OmGW_h2_exact']:.3e} (sharp {s_['lqc']['0.2375']['OmGW_h2_sharp']:.3e}), max P_T^prim = "
          f"{s_['lqc']['0.2375']['PTprim_max']:.2f};  E_B(max P_T<1e-2) = {s_['EB_pert_PT_1e-2_GeV']:.3e} GeV")
    # E_B sweep (BG-4 / DHOST: only E_B dependence is eps)
    sweep = []
    s4 = R["BG-4"]["summary"]
    for lg in np.arange(10, 19.01, 0.5):
        E = 10**lg
        eps = eps_of_EB(E)
        Om = OR0H2 * G_DIL * eps * s4["Omega_b_over_eps"]
        sweep.append(dict(log10_EB=float(lg), eps=eps, OmGW_h2=Om, dNeff=Om / OM_PER_DNEFF, PTprim_max=eps * s4["PTprim_max_over_eps"],
                          OmGW_h2_sharp=OR0H2 * G_DIL * eps / (96 * math.pi**2)))
    R["BG-4"]["EB_sweep"] = sweep
    return R


# =====================================================================================================
# PART 2 — 4th-ORDER ADIABATIC REGULARISATION, CONSERVATION, mu_R AMBIGUITY, SELF-CONSISTENT BACK-REACTION
# =====================================================================================================
ADIA = {}


def build_adiabatic_numeric(Ad):
    k = Ad["k"]; Hs = Ad["Hs"]
    E2rk = sp.simplify(Ad["E2r"] * k); E2pk = sp.simplify(Ad["E2p"] * k)
    e4r = sp.simplify(Ad["E4r"] * k**3); e4p = sp.simplify(Ad["E4p"] * k**3)
    for e_ in (E2rk, E2pk, e4r, e4p):
        assert k not in e_.free_symbols
    ADIA["f"] = sp.lambdify(list(Hs[:4]), [E2rk, E2pk, e4r, e4p], modules="math")
    ADIA["expr"] = dict(E2r_times_k=str(E2rk), E2p_times_k=str(E2pk), e4r=str(e4r), e4p=str(e4p))


def t_window(T_w, n=401, U=4.0):
    u = np.linspace(-U, U, n)
    return T_w * np.sinh(u) / math.sinh(U)


def stress_profile(name, xs, tgrid, workers, muRs=(0.1, 1.0, 10.0), rtol=1e-12, atol=1e-13, eta=1e-6, e4_fixed=None, t_match=None):
    """rho_ren(t), p_ren(t) in units H_cl^4 (rho/rho_c = eps rho~/3):
    rho~ = (1/(2 pi^2 a^4)) [ int_0^kmax k^2 (I_rho - E_0 - E_2) dk - e4(t) ln(kmax/mu_R) + UV tail ],  E_4 = e4/k^3,
    i.e. E_4 subtracted only for k > mu_R (the IR-log ambiguity = local R^2-type counterterm); tail ~ c6/(2 kmax^2)."""
    bg = _BG[name]
    T_w = float(np.max(np.abs(tgrid)))
    t0 = time.time()
    pj = [dict(t_match=tm) for tm in t_match] if t_match is not None else None
    res = run_modes(name, xs, workers, per_job=pj, t_eval=tgrid, t_cover=T_w, rtol=rtol, atol=atol, eta=eta)
    for r in res:
        assert r["stress"]["t"].size == tgrid.size and np.allclose(r["stress"]["t"], tgrid, rtol=0, atol=1e-12)
    Ir = np.array([r["stress"]["I_rho"] for r in res])          # [k, t]
    Ip = np.array([r["stress"]["I_p"] for r in res])
    ks = np.asarray(xs)[:, None]
    nT = tgrid.size
    a_ = np.zeros(nT); H_ = np.zeros(nT); e4r = np.zeros(nT); e4p = np.zeros(nT); E2rk = np.zeros(nT); E2pk = np.zeros(nT)
    for j, tq in enumerate(tgrid):
        a, Hl = bg.state(tq)
        Hc = CONF_DERIVS(a, *Hl[:5])
        f = ADIA["f"](*Hc[:4])
        a_[j], H_[j] = a, Hl[0]
        E2rk[j], E2pk[j], e4r[j], e4p[j] = f
    if e4_fixed is not None:          # reduction of order (Parker-Simon): local 4th-order terms from the zeroth-order background
        e4r, e4p = np.array(e4_fixed[0]), np.array(e4_fixed[1])
    gr = ks**2 * (Ir - ks - E2rk[None, :] / ks)
    gp = ks**2 * (Ip - ks / 3 - E2pk[None, :] / ks)
    from scipy.integrate import simpson
    lnk = np.log(xs)
    Jr = simpson(gr * ks, x=lnk, axis=0) + 0.5 * xs[0] * gr[0]     # IR piece ~ linear in k below k_min
    Jp = simpson(gp * ks, x=lnk, axis=0) + 0.5 * xs[0] * gp[0]
    kmax = xs[-1]
    # UV tail beyond kmax: remainder after E_4 ~ c6/k^3
    rr = (gr - e4r[None, :] / ks)[-5:] * ks[-5:]**3
    rp = (gp - e4p[None, :] / ks)[-5:] * ks[-5:]**3
    c6r = np.median(rr, axis=0); c6p = np.median(rp, axis=0)
    tail_r = c6r / (2 * kmax**2); tail_p = c6p / (2 * kmax**2)
    out = dict(t=tgrid, a=a_, H=H_, e4r=e4r, e4p=e4p, kmax=float(kmax), N_k=len(xs), wall_s=time.time() - t0,
               t_match=[(r["t_in"], r["t_out"]) for r in res],
               n=np.array([r["n"] for r in res]), wronskian_rel_max=float(max(r["wronskian_err"] / (1 + 2 * r["n"]) for r in res)))
    for mu in muRs:
        rho = (Jr - e4r * math.log(kmax / mu) + tail_r) / (2 * math.pi**2 * a_**4)
        prs = (Jp - e4p * math.log(kmax / mu) + tail_p) / (2 * math.pi**2 * a_**4)
        rho_nt = (Jr - e4r * math.log(kmax / mu)) / (2 * math.pi**2 * a_**4)
        p_nt = (Jp - e4p * math.log(kmax / mu)) / (2 * math.pi**2 * a_**4)
        out[f"rho_mu{mu}"] = rho; out[f"p_mu{mu}"] = prs; out[f"rhoNT_mu{mu}"] = rho_nt; out[f"pNT_mu{mu}"] = p_nt
    # conservation d(a^4 rho)/dt = a^4 H (rho - 3p)   (mu_R = 1; on the k-integral without the fitted UV tail, which is linear in the modes)
    rho1, p1 = out["rhoNT_mu1.0"], out["pNT_mu1.0"]
    sp_ = CubicSpline(tgrid, a_**4 * rho1)
    lhs = sp_(tgrid, 1); rhs = a_**4 * H_ * (rho1 - 3 * p1)
    inner = np.abs(tgrid) < 0.8 * T_w
    scale = np.max(np.abs(a_**4 * H_ * rho1)[inner]) + np.max(np.abs(rhs[inner]))
    out["conservation_maxrel"] = float(np.max(np.abs(lhs - rhs)[inner]) / scale)
    j0 = int(np.argmin(np.abs(tgrid)))
    out["rho0"] = {str(mu): float(out[f"rho_mu{mu}"][j0]) for mu in muRs}
    out["p0"] = {str(mu): float(out[f"p_mu{mu}"][j0]) for mu in muRs}
    out["tail_frac0"] = float(abs(tail_r[j0]) / max(abs(Jr[j0] - e4r[j0] * math.log(kmax)), 1e-300))
    out["e4r0"] = float(e4r[j0])
    out["trace0"] = {str(mu): float(-out[f"rho_mu{mu}"][j0] + 3 * out[f"p_mu{mu}"][j0]) for mu in muRs}
    out["late_a4rho"] = float(a_[-1]**4 * rho1[-1])
    jj = int(np.argmax(np.abs(lhs - rhs) * inner))
    out["conservation_worst_t"] = float(tgrid[jj])
    out["tail0"] = float(tail_r[j0] / (2 * math.pi**2 * a_[j0]**4))
    return out


def compact_profile(sp_out, T_show, n_show=81):
    """thin the profile to n_show points on |t| <= T_show (for the JSON)."""
    tg = sp_out["t"]
    ts = np.linspace(-T_show, T_show, n_show)
    o = dict(t=ts)
    for key in list(sp_out.keys()):
        if key.startswith("rho_mu") or key.startswith("p_mu"):
            o[key] = np.interp(ts, tg, sp_out[key])
    o["a"] = np.interp(ts, tg, sp_out["a"]); o["H"] = np.interp(ts, tg, sp_out["H"])
    return o


def lowpass(tgrid, y, sigma):
    """Gaussian low-pass of y(t) on the (non-uniform) window grid: removes frequencies omega >~ 1/sigma (Planck-frequency
    runaway solutions of semiclassical gravity; the perturbative solution is smooth on the bounce scale t_B = 1/2)."""
    if not sigma:
        return y
    tu = np.linspace(tgrid[0], tgrid[-1], 4001)
    yu = np.interp(tu, tgrid, y)
    dt = tu[1] - tu[0]
    m = int(5 * sigma / dt) + 1
    ker = np.exp(-0.5 * (np.arange(-m, m + 1) * dt / sigma)**2); ker /= ker.sum()
    ypad = np.concatenate([np.full(m, yu[0]), yu, np.full(m, yu[-1])])
    ys = np.convolve(ypad, ker, mode="same")[m:-m]
    return np.interp(tgrid, tu, ys)


def backreaction(eps, xs, tgrid, workers, tol=1e-8, max_iter=25, rho_first=None, base_w=sp.Rational(1, 3), rtol=1e-13, atol=1e-14,
                 sigma=None):
    """Picard iteration of H^2 = R(1-R), R = r_rad + r_GW (LQC effective, units rho_c, H_cl), r_GW = eps rho~_ren/3 (mu_R = k_B)."""
    tsym = sp.Symbol("t", real=True)
    T_w = float(np.max(np.abs(tgrid)))
    hist = []
    if rho_first is None:
        _BG["BR"] = NumericBG("BG-1 (no GW)", base_w, tsym)
        rho_first = stress_profile("BR", xs, tgrid, workers, muRs=(1.0,))
    prof = rho_first
    rx_old = lowpass(tgrid, eps * prof["rho_mu1.0"] / 3, sigma)
    px_old = lowpass(tgrid, eps * prof["p_mu1.0"] / 3, sigma)
    status = "not converged"
    lam = 1.0
    last_diff = None
    n_grow = 0
    for it in range(1, max_iter + 1):
        if rx_old[np.argmin(np.abs(tgrid))] >= 1.0:
            status = "NO BOUNCE: r_GW(0) >= 1 (GW energy alone exceeds rho_c at the bounce)"
            break
        K = float(rx_old[-1] * prof["a"][-1]**4)
        ext = dict(T_w=T_w, r=CubicSpline(tgrid, rx_old), p=CubicSpline(tgrid, px_old), K=K)
        try:
            _BG["BR"] = NumericBG(f"BG-1+GW (eps={eps:g}, it {it})", base_w, tsym, ext=ext)
            cmax = max(abs(_BG["BR"].constraint(tq)) for tq in (-T_w, -1, -0.1, 0.0, 0.1, 1, T_w, 1e3))
            prof = stress_profile("BR", xs, tgrid, workers, muRs=(1.0,), e4_fixed=(rho_first["e4r"], rho_first["e4p"]),
                                  t_match=rho_first["t_match"], rtol=rtol, atol=atol)
        except Exception as ex:  # noqa: BLE001
            status = f"FAILED at iteration {it}: {type(ex).__name__}: {str(ex)[:120]}"
            break
        rx_new = lowpass(tgrid, eps * prof["rho_mu1.0"] / 3, sigma)
        px_new = lowpass(tgrid, eps * prof["p_mu1.0"] / 3, sigma)
        diff = float(np.max(np.abs(rx_new - rx_old)))
        j0 = int(np.argmin(np.abs(tgrid)))
        hist.append(dict(it=it, max_abs_change_rGW=diff, t_of_max_change=float(tgrid[int(np.argmax(np.abs(rx_new - rx_old)))]),
                         rGW0=float(rx_new[j0]), constraint_max=float(cmax), mix=lam,
                         rGW_max=float(np.max(rx_new)), rGW_min=float(np.min(rx_new)), late_OmegaGW=float(rx_new[-1] / (rx_new[-1] + math.exp(_BG["BR"].bg_at(tgrid[-1])[2])))))
        V(f"    eps={eps:g} it {it}: max|d r_GW| = {diff:.3e} (t={hist[-1]['t_of_max_change']:+.3f}), r_GW(0) = {rx_new[j0]:+.6e}, late Omega_GW = {hist[-1]['late_OmegaGW']:.4e}, constraint {cmax:.1e}")
        if not np.all(np.isfinite(rx_new)):
            status = f"DIVERGED (non-finite) at iteration {it}"
            break
        if diff < tol:
            status = "CONVERGED"
            rx_old, px_old = rx_new, px_new
            break
        grow = last_diff is not None and diff > 1.2 * last_diff and diff > 1e-6
        n_grow = n_grow + 1 if grow else 0
        if grow:
            lam = max(lam * 0.5, 0.0625)
        if n_grow >= 4 or (hist and hist[-1]["rGW0"] >= 1.0):
            status = f"DIVERGED (Picard runaway with under-relaxation down to {lam}; r_GW(0) -> {hist[-1]['rGW0']:.3g})"
            break
        last_diff = diff
        rx_old = (1 - lam) * rx_old + lam * rx_new
        px_old = (1 - lam) * px_old + lam * px_new
    j0 = int(np.argmin(np.abs(tgrid)))
    return dict(eps=eps, E_B_GeV=EB_of_eps(eps), status=status, iterations=hist, sigma_lowpass=sigma,
                rGW0_first=float(eps * rho_first["rho_mu1.0"][j0] / 3), rGW0_final=float(rx_old[j0]),
                profile_final=dict(t=np.linspace(-5, 5, 41), rGW=np.interp(np.linspace(-5, 5, 41), tgrid, rx_old)))


# =====================================================================================================
# PART 3 — NON-LINEARITY (SymPy interaction scaling), ISAACSON MEASURE, GRAVITON THERMALISATION CEILING
# =====================================================================================================
def _ricci_scalar(g, X):
    gi = sp.simplify(g.inv())
    n = 4
    Gam = [[[sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(n)) / 2
             for k in range(n)] for j in range(n)] for i in range(n)]
    R = 0
    for j in range(n):
        for k in range(n):
            Ric = 0
            for i in range(n):
                Ric += sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k])
                for l in range(n):
                    Ric += Gam[i][i][l] * Gam[l][j][k] - Gam[i][k][l] * Gam[l][j][i]
            R += gi[j, k] * Ric
    return R


def derive_nonlinear():
    """Exact Einstein-Hilbert Lagrangian sqrt(-g) R for collinear plane gravitational waves on FLRW (fields depend on t, z):
    (a) one polarisation, g_ab = a^2 diag(e^{lam p}, e^{-lam p}): Euler-Lagrange equation is EXACTLY linear in p;
    (b) two polarisations (det gamma = 1): EL = lam^2 (wave op) + 0 * lam^3 + O(lam^4): the cubic vertex vanishes identically,
        the first self-interaction is quartic.  Generic (non-collinear) GR has a cubic vertex M^2 h (dh)^2, so the conservative
        non-linearity measure is eps_nl = h_rms = sqrt(P_T) (Isaacson ordering)."""
    t, x, y, z = sp.symbols("t x y z", real=True)
    lam = sp.Symbol("lambda", positive=True)
    X = [t, x, y, z]
    a = sp.Function("a", positive=True)(t)
    p = sp.Function("p")(t, z); c = sp.Function("c")(t, z)
    H = sp.diff(a, t) / a
    g1 = sp.diag(-1, a**2 * sp.exp(lam * p), a**2 * sp.exp(-lam * p), a**2)
    L1 = sp.simplify(sp.sqrt(-g1.det()) * _ricci_scalar(g1, X))
    EL1 = sp.simplify(sp.expand(sp.euler_equations(L1, [p], [t, z])[0].lhs))
    wave_p = sp.diff(p, t, 2) + 3 * H * sp.diff(p, t) - sp.diff(p, z, 2) / a**2
    assert sp.simplify(EL1 + lam**2 * a**3 * wave_p) == 0
    V("[M7-S3 VERIFIED] collinear single polarisation: EL[sqrt(-g)R] = -lam^2 a^3 (pddot + 3H pdot - p''/a^2) EXACTLY (no self-interaction).")
    g2 = sp.Matrix([[-1, 0, 0, 0], [0, a**2 * sp.exp(lam * p) * sp.cosh(lam * c), a**2 * sp.sinh(lam * c), 0],
                    [0, a**2 * sp.sinh(lam * c), a**2 * sp.exp(-lam * p) * sp.cosh(lam * c), 0], [0, 0, 0, a**2]])
    assert sp.simplify(g2.det() + a**6) == 0
    L2 = sp.simplify(sp.sqrt(a**6) * _ricci_scalar(g2, X))
    out = {}
    for fld, e in zip(("p", "c"), sp.euler_equations(L2, [p, c], [t, z])):
        ser = sp.series(sp.expand(e.lhs), lam, 0, 5).removeO()
        o2, o3, o4 = [sp.simplify(ser.coeff(lam, n)) for n in (2, 3, 4)]
        f_ = p if fld == "p" else c
        wave = sp.diff(f_, t, 2) + 3 * H * sp.diff(f_, t) - sp.diff(f_, z, 2) / a**2
        assert sp.simplify(o2 + a**3 * wave) == 0 and o3 == 0 and o4 != 0
        out[fld] = dict(order4=str(sp.factor(o4)))
    V("[M7-S3 VERIFIED] collinear two polarisations (det gamma = 1): EL = -lam^2 a^3 (wave) + 0 lam^3 + O(lam^4):")
    V("                 the CUBIC vertex vanishes identically; the first interaction is quartic, e.g. EL_c|_4 = " + out["c"]["order4"])
    V("                 => collinear eps_nl ~ h^2; generic non-collinear cubic vertex ~ M^2 h (dh)^2 => conservative eps_nl = h_rms = sqrt(P_T).")
    return out


def thermalisation(lqc, cs_band=(1.0 / (64 * math.pi), 1.0)):
    """Graviton thermalisation audit at the bounce. Radiation bath with g* = 106.75: rho = (pi^2/30) g* T^4.
    rates: Gamma_gg = c_s T^5/M^4 (graviton-graviton, s ~ T^2), Gamma_gX = c_s g* (zeta3/pi^2) T^5/M^4 (graviton + SM, n_X sigma v);
    GR decoupling Gamma = H_rad(T) = sqrt(pi^2 g*/90) T^2/M; at the bounce compare with H_cl (rate of the bounce) and
    count interactions N_int = int Gamma dt over the bounce (T(t) = T_b (1+4 t^2)^{-1/4}, t in units 1/H_cl)."""
    z3 = 1.2020569031595942
    res = {}
    dN_eq = (8.0 / 7.0) * (11.0 / 4.0)**(4.0 / 3.0) * (GS0 / G_STAR)**(4.0 / 3.0)
    dN_eq_literal = (8.0 / 7.0) * (GS0 / G_STAR)**(4.0 / 3.0)
    for g_, L_ in lqc.items():
        rc = L_["rho_c_M4"]
        Tb = (30 * rc / (math.pi**2 * G_STAR))**0.25          # units of M
        Hcl = math.sqrt(rc / 3.0)                             # units of M
        row = dict(T_b_over_M=Tb, T_b_GeV=Tb * M_GEV, H_cl_over_M=Hcl, trans_planckian=Tb > 1.0)
        for lab, cs in (("c_sigma_min", cs_band[0]), ("c_sigma_max", cs_band[1])):
            Ggg = cs * Tb**5
            GgX = cs * G_STAR * z3 / math.pi**2 * Tb**5
            # T_dec in GR radiation era (Gamma_gX = H)
            Tdec = (math.sqrt(math.pi**2 * G_STAR / 90) / (cs * G_STAR * z3 / math.pi**2))**(1.0 / 3.0)
            tt = np.linspace(-20, 20, 40001)
            Nint = float(np.trapezoid(GgX / Hcl * (1 + 4 * tt**2)**(-1.25), tt))
            row[lab] = dict(c_sigma=cs, Gamma_gg_over_Hcl=Ggg / Hcl, Gamma_gX_over_Hcl=GgX / Hcl, N_int_bounce=Nint,
                            T_dec_over_M=Tdec, T_dec_GeV=Tdec * M_GEV, thermalised=bool(Nint > 1.0))
        res[g_] = row
    pact = (OBS["Neff_SM"] + dN_eq - OBS["Neff_pact"][0]) / OBS["Neff_pact"][1]
    planck = (OBS["Neff_SM"] + dN_eq - OBS["Neff_planck"][0]) / OBS["Neff_planck"][1]
    V(f"  thermal graviton ceiling dN_eff^eq = (8/7)(11/4)^(4/3)(g*s0/g*)^(4/3) = {dN_eq:.4f}  (literal formula without (11/4)^(4/3): {dN_eq_literal:.4f})")
    V(f"     => N_eff = {OBS['Neff_SM'] + dN_eq:.3f}: Planck z = {planck:+.2f}, P-ACT-LB z = {pact:+.2f}")
    for g_, row in res.items():
        V(f"  gamma = {g_}: T_b = {row['T_b_over_M']:.3f} M = {row['T_b_GeV']:.2e} GeV (trans-Planckian: {row['trans_planckian']}); "
          f"N_int over bounce = {row['c_sigma_min']['N_int_bounce']:.2e} .. {row['c_sigma_max']['N_int_bounce']:.2e}; "
          f"T_dec = {row['c_sigma_max']['T_dec_GeV']:.2e} .. {row['c_sigma_min']['T_dec_GeV']:.2e} GeV")
    return dict(per_gamma=res, dNeff_eq=dN_eq, dNeff_eq_literal=dN_eq_literal, z_planck_eq=planck, z_pact_eq=pact)


# =====================================================================================================
# PART 4 — MULTI-CYCLE ACCUMULATION: decohered recursion, coherent Floquet bands, squeezing entropy, n_max(E_B)
# =====================================================================================================
def derive_multicycle():
    m = sp.Symbol("m", integer=True, positive=True)
    b2 = sp.Symbol("b2", positive=True)
    n_m = (sp.Integer(1) / 2) * ((1 + 2 * b2)**m - 1)
    assert sp.simplify(n_m.subs(m, m + 1) - ((1 + 2 * b2) * n_m + b2)) == 0 and sp.simplify(n_m.subs(m, 1) - b2) == 0
    V("[M7-S4 VERIFIED] decohered (stimulated) recursion n_{m+1} = (1+2|b|^2) n_m + |b|^2  <=>  n_m = [(1+2|b|^2)^m - 1]/2 (residual 0).")
    # one bounce = SU(1,1) matrix B = [[al, conj(be)],[be, conj(al)]] (|al|^2 - |be|^2 = 1); free evolution between bounces R(th) = diag(e^-ith, e^ith)
    ar, ai, br, bi, th = sp.symbols("a_r a_i b_r b_i theta", real=True)
    al = ar + sp.I * ai; be = br + sp.I * bi
    B = sp.Matrix([[al, sp.conjugate(be)], [be, sp.conjugate(al)]])
    Rth = sp.diag(sp.exp(-sp.I * th), sp.exp(sp.I * th))
    bm_r, bm_i, am_r, am_i = sp.symbols("bm_r bm_i am_r am_i", real=True)
    Bm = sp.Matrix([[am_r + sp.I * am_i, bm_r - sp.I * bm_i], [bm_r + sp.I * bm_i, am_r - sp.I * am_i]])
    Bn = B * Rth * Bm
    b_next2 = sp.expand(Bn[1, 0] * sp.conjugate(Bn[1, 0]))
    avg = sp.simplify(sp.integrate(b_next2, (th, 0, 2 * sp.pi)) / (2 * sp.pi))
    target = (ar**2 + ai**2) * (bm_r**2 + bm_i**2) + (br**2 + bi**2) * (am_r**2 + am_i**2)
    assert sp.simplify(avg - target) == 0
    # with |al|^2 = 1 + |be|^2 and |am|^2 = 1 + |bm|^2 this is (1+2|b|^2)|bm|^2 + |b|^2  (the decohered recursion)
    V("[M7-S4 VERIFIED] random-phase average of the coherent composition B R(theta) B_m reproduces the decohered recursion exactly.")
    # periodic identical cycles: T = B R(theta); T^m = U_{m-1}(x) T - U_{m-2}(x) 1 (Cayley-Hamilton, det T = 1, x = tr T/2 = Re(al e^{-i th}))
    alv, bev, thv = sp.Rational(3, 2), sp.sqrt(sp.Rational(5, 4)) * sp.exp(sp.I * sp.Rational(1, 3)), sp.Rational(7, 10)
    Bv = sp.Matrix([[alv, sp.conjugate(bev)], [bev, sp.conjugate(alv)]])
    T = Bv * sp.diag(sp.exp(-sp.I * thv), sp.exp(sp.I * thv))
    assert sp.simplify(T.det() - 1) == 0
    xv = sp.re(sp.expand(alv * sp.exp(-sp.I * thv)))
    for mm in range(2, 6):
        Tm = T**mm
        rhs = sp.chebyshevu(mm - 1, xv) * T - sp.chebyshevu(mm - 2, xv) * sp.eye(2)
        assert all(abs(complex(sp.N(e_, 30))) < 1e-25 for e_ in (Tm - rhs))
        assert abs(complex(sp.N(abs(Tm[1, 0])**2 - abs(bev)**2 * sp.chebyshevu(mm - 1, xv)**2, 30))) < 1e-25
    V("[M7-S4 VERIFIED] periodic identical cycles: T^m = U_{m-1}(x) T - U_{m-2}(x) 1, |beta_m|^2 = |beta|^2 U_{m-1}(x)^2, x = Re(alpha e^{-i theta})")
    V("                 => Floquet band |x| > 1: growth lambda^(2m), lambda = |x| + sqrt(x^2-1) <= |alpha| + |beta|; band fraction (2/pi) arccos(1/|alpha|).")
    return dict(n_m="[(1+2|b|^2)^m - 1]/2")


def multicycle(P1, thermo, fast=False):
    """Decohered + coherent accumulation over m identical cycles; squeezing entropy; n_max(E_B); E_B,max(m)."""
    out = {}
    bounds = {"BBN": OBS["dNeff_bbn"], "P-ACT 2sigma": OBS["dNeff_pact2s"]}
    ms_small = list(range(1, 51))
    ms_big = [100, 300, 1000, 10**4, 10**5, 10**6]
    for bgname in ("BG-1", "BG-2", "BG-3"):
        d = P1[bgname]
        xs = np.asarray(d["x"]); n1 = np.asarray(d["n"]); Rr = d["summary"]["R_rad"]
        lnq = np.log1p(2 * n1)
        res = {}
        for xir_lab, xir in (("x_IR=1e-4", 1e-4), ("x_IR=1e-2", 1e-2), ("x_IR=1", 1.0)):
            msk = xs >= xir * (1 - 1e-12)
            X = xs[msk]; LQ = lnq[msk]
            from scipy.integrate import simpson
            rows = []
            for m in ms_small + ms_big:
                # ln n_m = ln((q^m - 1)/2) ; I3_m = int x^3 n_m dx = int x^4 n_m dlnx  (log-sum-exp)
                mLQ = m * LQ
                lnn = np.where(mLQ > 30, mLQ - math.log(2.0), np.log(np.maximum(np.expm1(np.minimum(mLQ, 30.0)) / 2, 1e-300)))
                w = 4 * np.log(X) + lnn
                wmax = float(np.max(w))
                I3m = math.exp(wmax) * float(simpson(np.exp(w - wmax), x=np.log(X))) if wmax < 700 else None
                lnI3 = wmax + math.log(float(simpson(np.exp(w - wmax), x=np.log(X))))
                row = dict(m=m, log10_I3=lnI3 / math.log(10))
                # perturbativity after m cycles: max P_T = (8 eps/pi^2) max x^4 n_m < 1e-2
                ln_x4n_max = float(np.max(4 * np.log(X) + lnn))
                ln_eps_pert = math.log(1e-2 * math.pi**2 / 8) - ln_x4n_max
                row["log10_EBmax_pert"] = math.log10(M_GEV) + 0.25 * (math.log10(3.0) + ln_eps_pert / math.log(10))
                for bl, bv in bounds.items():
                    # dN = OR0H2 G_DIL eps I3/(3 pi^2 Rr)/OM_PER_DNEFF <= bv
                    ln_eps_max = math.log(bv * OM_PER_DNEFF * 3 * math.pi**2 * Rr / (OR0H2 * G_DIL)) - lnI3
                    row[f"log10_EBmax_{bl}"] = (math.log10(M_GEV) + 0.25 * (math.log10(3.0) + ln_eps_max / math.log(10)))
                rows.append(row)
            res[xir_lab] = rows
        out[bgname] = res
        r1 = res["x_IR=1e-4"]
        V(f"  {bgname}: E_B,max (BBN, x_IR=1e-4) for m = 1, 2, 3, 10, 50, 1000, 1e6 cycles: " +
          ", ".join(f"{10**r['log10_EBmax_BBN']:.2e}" if r['log10_EBmax_BBN'] > -300 else f"10^{r['log10_EBmax_BBN']:.0f}"
                    for r in r1 if r["m"] in (1, 2, 3, 10, 50, 1000, 10**6)) + " GeV")
    for bgname in ("BG-1", "BG-2", "BG-3"):
        for rows in out[bgname].values():
            for r in rows:
                r["log10_EBmax_all"] = min(r["log10_EBmax_BBN"], r["log10_EBmax_P-ACT 2sigma"], r["log10_EBmax_pert"])
    # n_max(E_B) (decohered, BG-1 main), for both IR cutoffs
    nmax = []
    for lg in np.arange(10, 19.01, 0.5):
        row = dict(log10_EB=float(lg))
        for xir_lab in ("x_IR=1e-4", "x_IR=1e-2", "x_IR=1"):
            for bl in bounds:
                ok = [r["m"] for r in out["BG-1"][xir_lab] if r[f"log10_EBmax_{bl}"] >= lg]
                row[f"nmax_{bl}_{xir_lab}"] = max(ok) if ok else 0
        nmax.append(row)
    out["nmax_vs_EB_BG1"] = nmax
    # E_B needed for >= 10, 1e3, 1e6 cycles (BG-1, BBN / P-ACT)
    need = {}
    for xir_lab in ("x_IR=1e-4", "x_IR=1e-2", "x_IR=1"):
        for bl in bounds:
            for m in (1, 10, 1000, 10**6):
                r = [r_ for r_ in out["BG-1"][xir_lab] if r_["m"] == m][0]
                need[f"{bl}|{xir_lab}|m={m}"] = r[f"log10_EBmax_{bl}"]
                need[f"all|{xir_lab}|m={m}"] = r["log10_EBmax_all"]
    out["log10_EBmax_needed_BG1"] = need
    # coherent (phase-preserving, strictly periodic) cycles: band structure per mode
    d = P1["BG-1"]; xs = np.asarray(d["x"]); n1 = np.asarray(d["n"])
    absal = np.sqrt(1 + n1); absbe = np.sqrt(n1)
    band_frac = (2 / math.pi) * np.arccos(1 / absal)
    lam_max = absal + absbe
    g_dec = np.log1p(2 * n1)
    g_coh_max = 2 * np.log(lam_max)
    # theta-averaged growth of <|beta|^2 U_{m-1}(x)^2> at m = 50 (x = |alpha| cos phi, phi uniform)
    phi = np.linspace(0, math.pi, 20001)
    m_c = 50
    g_coh_avg = []
    for A_, B2 in zip(absal, n1):
        xv = A_ * np.cos(phi)
        # U_{m-1}(x) via recursion in log-safe form
        U0 = np.zeros_like(xv); U1 = np.ones_like(xv)
        scale = np.zeros_like(xv)
        for _ in range(m_c - 1):
            U0, U1 = U1, 2 * xv * U1 - U0
            mx = np.maximum(np.abs(U1), np.abs(U0)); mx[mx == 0] = 1
            U0 /= mx; U1 /= mx; scale += np.log(mx)
        lnU2 = 2 * (np.log(np.abs(U1) + 1e-300) + scale)
        mm = lnU2.max()
        g_coh_avg.append((mm + math.log(np.mean(np.exp(lnU2 - mm)))) / m_c)
    g_coh_avg = np.array(g_coh_avg)
    j1 = int(np.argmin(np.abs(xs - 1.0)))
    out["coherent_BG1"] = dict(x=xs.tolist(), band_fraction=band_frac.tolist(), growth_decohered=g_dec.tolist(),
                               growth_coherent_max=g_coh_max.tolist(), growth_coherent_avg_m50=g_coh_avg.tolist(),
                               at_x1=dict(x=float(xs[j1]), n=float(n1[j1]), band_fraction=float(band_frac[j1]), g_dec=float(g_dec[j1]),
                                          g_coh_max=float(g_coh_max[j1]), g_coh_avg=float(g_coh_avg[j1])))
    V(f"  coherent cycles (BG-1, x = {xs[j1]:.3f}): band fraction {band_frac[j1]:.3f}; growth per cycle of n: decohered ln(1+2n) = {g_dec[j1]:.3f}, "
      f"coherent max 2 ln(|a|+|b|) = {g_coh_max[j1]:.3f}, coherent phase-averaged (m=50) = {g_coh_avg[j1]:.3f}")
    # squeezing (coarse-grained) entropy per bounce vs radiation entropy
    ent = {}
    for bgname in ("BG-1", "BG-2", "BG-3"):
        d = P1[bgname]; xs = np.asarray(d["x"]); n = np.asarray(d["n"]); Rr = d["summary"]["R_rad"]
        sig = np.where(n > 1e-300, (1 + n) * np.log1p(n) - n * np.log(np.maximum(n, 1e-300)), 0.0)
        from scipy.integrate import simpson
        sGW = float(simpson(xs**3 * sig, x=np.log(xs))) / math.pi**2        # a^3 s_GW, units k_B^3 (two polarisations)
        ent[bgname] = dict(a3_sGW=sGW, lqc={})
        for g_, L_ in LQC.items():
            eps = L_["eps"]
            Ta = (30 * Rr * (3.0 / eps) / (math.pi**2 * G_STAR))**0.25          # T a in units H_cl a_b
            srad = 2 * math.pi**2 / 45 * G_STAR * Ta**3
            ent[bgname]["lqc"][g_] = dict(dS_over_S=sGW / srad, T_a=Ta)
        # E_B scaling: dS/S propto eps^{3/4}
        ent[bgname]["dS_over_S_per_eps34"] = sGW / (2 * math.pi**2 / 45 * G_STAR * (30 * Rr * 3.0 / (math.pi**2 * G_STAR))**0.75)
        V(f"  {bgname}: squeezing entropy a^3 s_GW = {sGW:.4f} k_B^3; (dS/S)_GW per bounce: gamma=0.2375 -> {ent[bgname]['lqc']['0.2375']['dS_over_S']:.3f}, "
          f"gamma=0.274 -> {ent[bgname]['lqc']['0.274']['dS_over_S']:.3f}  (scales as eps^(3/4))")
    # Mission-1 sharp cut-off model, in occupation numbers: P_T = (eps/2pi^2)(k/k_c)^{n_T}, k_c = a_b H_max = k_B/2  =>  n = (1/(16 x^4)) (2x)^{n_T}, x < 1/2
    for bgname, nT in (("BG-1", 2.0), ("BG-2", 3.0), ("BG-3", 16.0 / 7.0)):
        xs = np.geomspace(1e-4, 0.5, 400)
        n = (2 * xs)**nT / (16 * xs**4)
        sig = (1 + n) * np.log1p(n) - n * np.log(n)
        from scipy.integrate import simpson
        sGW = float(simpson(xs**3 * sig, x=np.log(xs))) / math.pi**2
        Rr = P1[bgname]["summary"]["R_rad"]
        ent[bgname]["sharp"] = dict(a3_sGW=sGW, lqc={g_: dict(dS_over_S=sGW / (2 * math.pi**2 / 45 * G_STAR * (30 * Rr * (3.0 / L_["eps"]) / (math.pi**2 * G_STAR))**0.75))
                                                    for g_, L_ in LQC.items()}, n_at_cut=1.0, IR_nx2=float(n[0] * xs[0]**2))
    V(f"  sharp cut-off (M6) model: (dS/S)_GW per bounce at gamma=0.2375: BG-1 {ent['BG-1']['sharp']['lqc']['0.2375']['dS_over_S']:.3f}; "
      f"IR n x^2 = {ent['BG-1']['sharp']['IR_nx2']:.3f} (exact smooth bounce: 1.719)")
    out["entropy"] = ent
    return out


# =====================================================================================================
# PART 5 — OBSERVATIONAL CONFRONTATION
# =====================================================================================================
def status_z(z):
    return "PASS" if abs(z) < 2 else ("TENSION" if abs(z) < 3 else "FALSIFIED")


def spectrum_eval(d, x):
    """n(x) from the computed grid; IR power-law and UV Stokes extrapolation outside the grid."""
    xs = np.asarray(d["x"]); ns = np.asarray(d["n"])
    if xs[0] <= x <= xs[-1]:
        return float(np.exp(np.interp(math.log(x), np.log(xs), np.log(ns))))
    if x < xs[0]:
        return float(ns[0] * (x / xs[0])**d["summary"]["IR_slope"])
    st = d["stokes"]
    if "kappa_2par" in st:
        return float(ns[-1] * math.exp(-st["kappa_2par"] * (x - xs[-1])))
    return 0.0


def kB_today(E_B):
    """comoving bounce scale today: k_B/a_0 = H_cl (a_b/a_0), a_b/a_0 = (g*s0/g*)^{1/3} T0/T_b, T_b = E_B (30/(pi^2 g*))^{1/4}"""
    Tb = E_B * (30 / (math.pi**2 * G_STAR))**0.25
    Hcl = E_B**2 / (math.sqrt(3) * M_GEV)
    return Hcl * (GS0 / G_STAR)**(1.0 / 3.0) * T0_GEV / Tb      # GeV


def observations(P1, P2, P3, P4):
    rows = []
    cases = []
    for g_, L_ in LQC.items():
        for bgname in ("BG-1", "BG-2", "BG-3"):
            if bgname != "BG-1" and g_ != "0.2375":
                continue
            cases.append((f"LQC gamma={g_} [{bgname}]", bgname, L_["eps"], L_["E_B_GeV"]))
    for lg in (15, 16, 17, 18):
        cases.append((f"DHOST Ia E_B=1e{lg} GeV [BG-4]", "BG-4", eps_of_EB(10.0**lg), 10.0**lg))
    out = {}
    for lab, bgname, eps, EB in cases:
        d = P1[bgname]; s_ = d["summary"]
        Om = OR0H2 * G_DIL * eps * s_["Omega_b_over_eps"]
        dN = Om / OM_PER_DNEFF
        Neff = OBS["Neff_SM"] + dN
        zP = (Neff - OBS["Neff_planck"][0]) / OBS["Neff_planck"][1]
        zA = (Neff - OBS["Neff_pact"][0]) / OBS["Neff_pact"][1]
        kB0 = kB_today(EB)
        fB = kB0 * GEV_TO_HZ / (2 * math.pi)
        x_star = OBS["k_star_Mpc"] * MPC_GEV / kB0
        PT_star = 8 * eps / math.pi**2 * x_star**4 * spectrum_eval(d, x_star)
        r = PT_star / OBS["As"]
        det = {}
        for dn, dd in DETECTORS.items():
            xf = dd["f"] / fB
            Omf = OR0H2 * G_DIL * eps / (3 * math.pi**2 * s_["R_rad"]) * xf**4 * spectrum_eval(d, xf)
            det[dn] = dict(x=xf, OmGW_h2=Omf, sensitivity=dd["Omh2"], detectable=bool(Omf > dd["Omh2"]), ref=dd["ref"])
        o = dict(eps=eps, E_B_GeV=EB, OmGW_h2=Om, dNeff=dN, Neff=Neff, z_planck=zP, z_pact=zA, BBN_ratio=Om / OBS["OmGW_bbn"],
                 BBN_status="PASS" if Om <= OBS["OmGW_bbn"] else "FALSIFIED", planck_status=status_z(zP), pact_status=status_z(zA),
                 f_B_Hz=fB, f_peak_Hz=fB * s_["x_peak"], x_star=x_star, r_star=r, r_status="PASS" if r < OBS["r_bk18"] else "FALSIFIED",
                 PTprim_max=eps * s_["PTprim_max_over_eps"], detectors=det)
        out[lab] = o
        V(f"  {lab}: Omega_GW h^2 = {Om:.3e} (BBN x{Om / OBS['OmGW_bbn']:.2e} {o['BBN_status']}), dN_eff = {dN:.3e}, "
          f"z(Planck) = {zP:+.2f} {o['planck_status']}, z(P-ACT) = {zA:+.2f} {o['pact_status']}, f_peak = {o['f_peak_Hz']:.2e} Hz, r = {r:.1e}")
    th = P3["thermalisation"]
    for g_ in LQC:
        dN = th["dNeff_eq"]
        Neff = OBS["Neff_SM"] + dN
        zP = (Neff - OBS["Neff_planck"][0]) / OBS["Neff_planck"][1]; zA = (Neff - OBS["Neff_pact"][0]) / OBS["Neff_pact"][1]
        out[f"LQC gamma={g_} [thermalised ceiling, CONDITIONAL]"] = dict(eps=LQC[g_]["eps"], E_B_GeV=LQC[g_]["E_B_GeV"], OmGW_h2=dN * OM_PER_DNEFF, dNeff=dN,
                                                                         Neff=Neff, z_planck=zP, z_pact=zA, BBN_ratio=dN / OBS["dNeff_bbn"],
                                                                         BBN_status="PASS", planck_status=status_z(zP), pact_status=status_z(zA),
                                                                         condition="requires N_int >~ 1 at T_b > M (trans-Planckian scattering)")
    return out


# =====================================================================================================
# DRIVERS
# =====================================================================================================
BR_EPS = (0.01, 0.1, 0.5, 1.0, 2.0, 3.0, 10.0, LQC["0.274"]["eps"], LQC["0.2375"]["eps"])


def part2(P1, workers, fast=False):
    V("\n=== PART 2: 4th-order adiabatic regularisation and self-consistent back-reaction ===")
    R = {}
    T_w = 5.0
    tg = t_window(T_w, 401 if fast else 801)
    xs = xgrid(48 if fast else 120, 30.0)
    profiles = {}
    for name in ("BG-1", "BG-2", "BG-3"):
        o = stress_profile(name, xs, tg, workers, muRs=(0.1, 1.0, 10.0))
        profiles[name] = o
        j0 = int(np.argmin(np.abs(tg)))
        rho0 = o["rho0"]
        lq = {}
        for g_, L_ in LQC.items():
            lq[g_] = {mu: L_["eps"] * rho0[mu] / 3 for mu in rho0}
        rmax = max(abs(v) for v in rho0.values())
        eps_thr = 0.03 / abs(rho0["1.0"]); eps_thr_w = 0.03 / rmax
        a4 = o["a"]**4
        Om_t = (o["rho_mu1.0"] * a4)     # rho_GW/rho_bg = eps (a^4 rho~)/3 / (rho_r a^4/rho_c a_b^4) for the radiation-normalised cases
        R[name] = dict(rho0=rho0, p0=o["p0"], trace0=o["trace0"], e4r0=o["e4r0"], tail_frac0=o["tail_frac0"], conservation_maxrel=o["conservation_maxrel"],
                       conservation_worst_t=o["conservation_worst_t"], late_a4rho=o["late_a4rho"], I3_over_pi2=P1[name]["summary"]["I3"] / math.pi**2,
                       rhoGW_over_rhoc_0_LQC=lq, eps_threshold_1em2=eps_thr, EB_threshold_1em2_GeV=EB_of_eps(eps_thr),
                       eps_threshold_1em2_worst_muR=eps_thr_w, EB_threshold_1em2_worst_muR_GeV=EB_of_eps(eps_thr_w),
                       muR_log_coeff=o["e4r0"] / (2 * math.pi**2), wronskian_rel_max=o["wronskian_rel_max"],
                       profile=compact_profile(o, T_w), a4rho_max=float(np.max(Om_t)), a4rho_min=float(np.min(Om_t)))
        V(f"  {name}: rho~_ren(0) [mu_R = 0.1, 1, 10 k_B] = {rho0['0.1']:+.6f}, {rho0['1.0']:+.6f}, {rho0['10.0']:+.6f} H_cl^4  "
          f"(d rho~/d ln mu_R = e4/(2pi^2) = {o['e4r0'] / (2 * math.pi**2):.5f}); conservation {o['conservation_maxrel']:.1e}; UV tail {o['tail_frac0']:.1e}")
        V(f"     rho_GW^ren(0)/rho_c at LQC gamma=0.2375: {lq['0.2375']['0.1']:+.3f} / {lq['0.2375']['1.0']:+.3f} / {lq['0.2375']['10.0']:+.3f};  "
          f"gamma=0.274: {lq['0.274']['1.0']:+.3f};  |rho_GW/rho_c|(0) < 1e-2 needs E_B < {EB_of_eps(eps_thr):.3e} GeV (mu_R=k_B), < {EB_of_eps(eps_thr_w):.3e} (worst mu_R)")
        V(f"     late a^4 rho~ (t = 10 t_B) = {o['late_a4rho']:.5f} vs particle value I3/pi^2 = {P1[name]['summary']['I3'] / math.pi**2:.5f}")
    # dense k-grid control (BG-1): hybrid log + uniform dk = 0.01
    if not fast:
        xs_d = np.concatenate([np.geomspace(1e-4, 1.0, 80)[:-1], np.arange(1.0, 30.0001, 0.01)])
        od = stress_profile("BG-1", xs_d, tg, workers, muRs=(1.0,))
        R["BG-1"]["dense_k_control"] = dict(N_k=len(xs_d), rho0=od["rho0"]["1.0"], late_a4rho=od["late_a4rho"], conservation_maxrel=od["conservation_maxrel"])
        V(f"  BG-1 dense k-grid control (N_k = {len(xs_d)}): rho~(0) = {od['rho0']['1.0']:+.8f} (log grid {R['BG-1']['rho0']['1.0']:+.8f}); "
          f"late a^4 rho~ = {od['late_a4rho']:.5f}; conservation {od['conservation_maxrel']:.1e}")
    # self-consistent back-reaction (BG-1 base), reduction of order for the local 4th-order terms
    V("  back-reaction (Picard, reduction of order for e4; low-pass sigma = 0.05 = t_B/10 removes Planck-frequency runaways):")
    _BG["BG-1"] = _BG.get("BG-1") or AnalyticBG("BG-1 LQC radiation", 1.0 / 3.0)
    xs_b = xgrid(48 if fast else 120, 30.0)
    tg_b = t_window(T_w, 401)
    first = stress_profile("BG-1", xs_b, tg_b, workers, muRs=(1.0,), rtol=1e-13, atol=1e-14)
    br = {}
    eps_list = (0.1, 3.0) if fast else BR_EPS
    for eps in eps_list:
        t0 = time.time()
        r = backreaction(eps, xs_b, tg_b, workers, rho_first=first, max_iter=30, sigma=0.05)
        r["wall_s"] = time.time() - t0
        br[f"{eps:.6g}"] = r
        V(f"   eps = {eps:.6g} (E_B = {EB_of_eps(eps):.3e} GeV): {r['status']}; r_GW(0): first order {r['rGW0_first']:+.4e} -> self-consistent {r['rGW0_final']:+.4e}"
          f" ({len(r['iterations'])} it, {r['wall_s']:.0f}s)")
    # unfiltered Picard (to document the runaway)
    for eps in ((0.1,) if fast else (0.1, 0.5)):
        r = backreaction(eps, xs_b, tg_b, workers, rho_first=first, max_iter=30, sigma=None)
        br[f"{eps:.6g}|unfiltered"] = r
        V(f"   eps = {eps:.6g} unfiltered: {r['status']} ({len(r['iterations'])} it)")
    R["backreaction"] = br
    return R, profiles


def part3(P1, P2):
    V("\n=== PART 3: non-linearity, Isaacson measure and graviton thermalisation ===")
    S3 = derive_nonlinear()
    nl = {}
    for name in ("BG-1", "BG-2", "BG-3", "BG-4"):
        s_ = P1[name]["summary"]
        row = {"eps_pert_PT_1e-2": s_["eps_pert_PT_1e-2"], "EB_max_pert_GeV": s_["EB_pert_PT_1e-2_GeV"], "lqc": {}}
        for g_, L_ in LQC.items():
            eps = L_["eps"]
            row["lqc"][g_] = dict(H_cl_over_M=math.sqrt(eps), PT_max=eps * s_["PTprim_max_over_eps"], eps_nl=math.sqrt(eps * s_["PTprim_max_over_eps"]),
                                  h_rms=math.sqrt(8 * eps * s_["I3"] / math.pi**2), Omega_GW_after_bounce=eps * s_["Omega_b_over_eps"])
        nl[name] = row
        V(f"  {name}: LQC gamma=0.2375: H_cl/M = {row['lqc']['0.2375']['H_cl_over_M']:.2f}, max P_T = {row['lqc']['0.2375']['PT_max']:.1f}, "
          f"eps_nl = sqrt(max P_T) = {row['lqc']['0.2375']['eps_nl']:.2f}, h_rms = {row['lqc']['0.2375']['h_rms']:.2f}, "
          f"rho_GW/rho_rad after bounce = {row['lqc']['0.2375']['Omega_GW_after_bounce']:.2f};  E_B,max^pert (max P_T < 1e-2) = {row['EB_max_pert_GeV']:.3e} GeV")
    th = thermalisation(LQC)
    return dict(symbolic=S3, nonlinearity=nl, thermalisation=th)


def convergence(P1, P2, workers, fast=False):
    V("\n=== CONVERGENCE & CROSS-CHECKS ===")
    C = {}
    # Radau vs DOP853
    rad = {}
    for name in ("BG-1", "BG-2", "BG-3"):
        for x in (0.05, 1.0, 5.0):
            t0 = time.time()
            rD = solve_mode(_BG[name], x)
            rR = solve_mode(_BG[name], x, method="Radau")
            rad[f"{name}|x={x}"] = dict(n_DOP853=rD["n"], n_Radau=rR["n"], rel=abs(rR["n"] / rD["n"] - 1), wall_s=time.time() - t0)
            V(f"  Radau vs DOP853 {name} x={x}: n = {rD['n']:.12e} vs {rR['n']:.12e}  rel {abs(rR['n'] / rD['n'] - 1):.1e}")
    C["radau"] = rad
    # grid / k_max / rtol / eta convergence of I3 (Omega_GW^exact) and rho~(0)
    tg = t_window(5.0, 401)
    variants = [("N_k=120,kmax=30", 120, 30.0, {}), ("N_k=240,kmax=30", 240, 30.0, {}), ("N_k=120,kmax=20", 120, 20.0, {}),
                ("N_k=120,kmax=40", 120, 40.0, {}), ("N_k=120,kmax=30,rtol=1e-11", 120, 30.0, dict(rtol=1e-11, atol=1e-12)),
                ("N_k=120,kmax=30,eta=1e-7", 120, 30.0, dict(eta=1e-7))]
    if fast:
        variants = variants[:2]
    for name in ("BG-1", "BG-2", "BG-3"):
        rows = {}
        for lab, N, km, kw in variants:
            xs = xgrid(N, km)
            res = run_modes(name, xs, workers, **kw)
            ns = np.array([r["n"] for r in res])
            summ = spectrum_summary(xs, ns, P1[name]["summary"]["R_rad"])
            row = dict(I3=summ["I3"], max_x4n=summ["max_x4n"], wronskian_rel_max=float(max(r["wronskian_err"] / (1 + 2 * r["n"]) for r in res)))
            if name == "BG-1" or not fast:
                o = stress_profile(name, xs, tg, workers, muRs=(1.0,), **{k_: v for k_, v in kw.items() if k_ in ("rtol", "atol", "eta")})
                row["rho0"] = o["rho0"]["1.0"]
            rows[lab] = row
        base = rows["N_k=120,kmax=30"]
        for lab, row in rows.items():
            row["I3_rel"] = row["I3"] / base["I3"] - 1
            if "rho0" in row and "rho0" in base:
                row["rho0_rel"] = row["rho0"] / base["rho0"] - 1
        C[name] = rows
        V(f"  {name}: " + "; ".join(f"{lab}: dI3 {row['I3_rel']:+.1e}" + (f", drho0 {row['rho0_rel']:+.1e}" if 'rho0_rel' in row else "") for lab, row in rows.items()))
    # Wronskian summary over all Part-1 modes
    C["wronskian"] = {name: dict(abs_max=float(max(P1[name]["wronskian_abs"])), rel_max=float(max(P1[name]["wronskian_rel"])),
                                 n_abs_ok=int(sum(1 for w in P1[name]["wronskian_abs"] if w < 1e-10)), N=len(P1[name]["wronskian_abs"]))
                      for name in ("BG-1", "BG-2", "BG-3", "BG-4")}
    # IR closed form (BG-1)
    return C


# =====================================================================================================
# I/O
# =====================================================================================================
def to_json(o):
    if isinstance(o, dict):
        return {str(k): to_json(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [to_json(v) for v in o]
    if isinstance(o, np.ndarray):
        return to_json(o.tolist())
    if isinstance(o, complex):
        return [to_json(o.real), to_json(o.imag)]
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
    (RES_DIR / "M7_results.json").write_text(json.dumps(to_json(res), indent=1))
    (RES_DIR / "M7_log.txt").write_text("\n".join(LOG) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true", help="reduced grids (smoke test)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--resume", action="store_true", help="reuse finished sections of results/M7_results.json")
    args = ap.parse_args()
    res = {}
    if args.resume and (RES_DIR / "M7_results.json").exists():
        res = json.loads((RES_DIR / "M7_results.json").read_text())
        if (RES_DIR / "M7_log.txt").exists():
            LOG.extend((RES_DIR / "M7_log.txt").read_text().splitlines())       # keep the production log, append the resume pass
        V(f"\n[resume] sections present: {sorted(res.keys())}")
    V(f"M7 OH-9 deep dive — started {time.strftime('%Y-%m-%d %H:%M:%S')}  (fast={args.fast}, workers={args.workers})")
    V(f"LQC: gamma=0.2375 -> rho_c = {LQC['0.2375']['rho_c_M4']:.2f} M^4, eps = {LQC['0.2375']['eps']:.3f}, E_B = {LQC['0.2375']['E_B_GeV']:.3e} GeV;  "
      f"gamma=0.274 -> rho_c = {LQC['0.274']['rho_c_M4']:.2f} M^4, eps = {LQC['0.274']['eps']:.3f}, E_B = {LQC['0.274']['E_B_GeV']:.3e} GeV")
    S1 = derive_symbolic()
    Ad = derive_adiabatic()
    build_adiabatic_numeric(Ad)
    S4 = derive_multicycle()
    res["constants"] = dict(M_GeV=M_GEV, g_star=G_STAR, g_dil=G_DIL, Or0h2=OR0H2, Om_per_dNeff=OM_PER_DNEFF, OBS=OBS, LQC=LQC,
                            detectors=DETECTORS)
    res["symbolic"] = dict(stokes=S1["stokes"], IR_bg1=S1["IR_bg1"], adiabatic=ADIA["expr"], multicycle=S4)
    if "part1" not in res:
        res["part1"] = part1(S1, args.workers, args.fast)
        save(res)
    else:
        _BG["BG-1"] = AnalyticBG("BG-1 LQC radiation", 1.0 / 3.0)
        _BG["BG-2"] = AnalyticBG("BG-2 LQC stiff", 1.0)
        _BG["BG-3"] = make_bg3(0.25)
    P1 = res["part1"]
    ir = S1["IR_bg1"]["n_x2_limit"]
    xs1 = np.asarray(P1["BG-1"]["x"]); n1 = np.asarray(P1["BG-1"]["n"])
    ir_dev = float(abs(n1[0] * xs1[0]**2 / ir - 1))
    res["part1"]["BG-1"]["IR_closed_form_dev"] = ir_dev
    assert ir_dev < 1e-5, ir_dev          # WKB matching at eta = 1e-6 limits the IR modes to ~2e-6 (eta = 1e-7 check in convergence)
    V(f"[M7-P1 VERIFIED] BG-1 numerics reproduce the closed-form IR limit n x^2 -> D^2 = {ir:.10f} to {ir_dev:.1e}")
    for name, st in ((n_, P1[n_]["stokes"]) for n_ in ("BG-1", "BG-2")):
        dev = abs(st["kappa_local_tail"] / st["kappa_exact"] - 1)
        assert dev < 0.02, (name, dev)
        V(f"[M7-P1 VERIFIED] {name}: Stokes kappa from the UV tail {st['kappa_local_tail']:.5f} vs closed form {st['kappa_exact']:.5f} ({dev:.1e} < 2%)")
    if "part2" not in res:
        P2, _ = part2(P1, args.workers, args.fast)
        res["part2"] = P2
        save(res)
    if "br_reference" not in res["part2"]:
        # first-order r_GW(0) after the same low-pass projection used in the Picard loop (separates the filter's own effect
        # on the peak from the genuine back-reaction shift)
        _BG["BG-1"] = _BG.get("BG-1") or AnalyticBG("BG-1 LQC radiation", 1.0 / 3.0)
        tg_b = t_window(5.0, 401)
        first = stress_profile("BG-1", xgrid(48 if args.fast else 120, 30.0), tg_b, args.workers, muRs=(1.0,), rtol=1e-13, atol=1e-14)
        j0 = int(np.argmin(np.abs(tg_b)))
        rho_f = float(lowpass(tg_b, first["rho_mu1.0"], 0.05)[j0])
        res["part2"]["br_reference"] = dict(rho0_unfiltered=float(first["rho_mu1.0"][j0]), rho0_lowpass=rho_f)
        for key, r in res["part2"]["backreaction"].items():
            r["rGW0_first_lowpass"] = r["eps"] * rho_f / 3 if "unfiltered" not in key else r["rGW0_first"]
            r["backreaction_shift"] = r["rGW0_final"] / r["rGW0_first_lowpass"] - 1 if r["status"] == "CONVERGED" else None
        V(f"  back-reaction reference: rho~(0) = {first['rho_mu1.0'][j0]:+.6f} (unfiltered), {rho_f:+.6f} (low-pass sigma = 0.05)")
        save(res)
    if "part3" not in res:
        res["part3"] = part3(P1, res["part2"])
        save(res)
    if "part4" not in res:
        V("\n=== PART 4: multi-cycle accumulation ===")
        res["part4"] = multicycle(P1, res["part3"]["thermalisation"], args.fast)
        save(res)
    V("\n=== PART 5: observational confrontation ===")
    res["part5"] = observations(P1, res["part2"], res["part3"], res["part4"])
    save(res)
    if "convergence" not in res:
        res["convergence"] = convergence(P1, res["part2"], args.workers, args.fast)
        save(res)
    res["wall_resume_s" if args.resume and "wall_total_s" in res else "wall_total_s"] = time.time() - T_START
    V(f"\nM7 done in {time.time() - T_START:.0f}s")
    save(res)


if __name__ == "__main__":
    main()
