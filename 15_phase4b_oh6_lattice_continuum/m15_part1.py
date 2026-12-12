"""m15_part1.py -- Part 1: symbolic proofs (SymPy residual = 0), Watson Sigma to 30 digits,
counterterm function, external validations, and kernel tests 1A-1D.

(a) lattice <-> continuum map (beta_G, beta_H, beta_2, beta_4, beta_Y) <-> (g_3^2 a, x, y_bare, z)
    from the naive continuum limit of every term of the lattice action (incl. the U(1) link);
    KLRS form <-> DR16 form; DR16's printed beta_4 checked; mu_3 = g_3^2: ln 6/(a mu_3) = ln(3 beta_G/2).
(b) SM beta functions: KLRS 1-loop (hep-ph/9508379 eqs. run1-run4) == Buttazzo et al. 1-loop;
    the mu-dependence of KLRS Sec. 5 on-shell -> MS-bar relations reproduces the 1-loop running;
    Buttazzo 2-loop gauge coefficients == general two-loop formula (Machacek-Vaughn form as given in
    Luo-Wang-Xiao hep-ph/0211440 eq. (gague2) with the semi-simple substitution rules of their
    Sec. 6) evaluated with SM group invariants; ln mu_4D cancellation in g_3^2, h_3, lambda_3,
    nu~^2, g~_Y^2 (and the abelian g_3'^2 variant) to the computed order.
(c) two-loop lattice <-> MS-bar counterterm: mu_3 independence of y_bare (ln(6/a mu_3) against the
    3D running of m_3^2(mu_3) with f_2m), identity of the DR-side running (KLRS eq. bm32 + U(1)
    part) with the lattice f_2m; reconstruction of the printed numerical coefficients.
"""
import math
import time

import mpmath as mp
import numpy as np
import sympy as sp

import m15_kernel as K
import m15_lattice_map as LM


# =============================================================================== Watson Sigma
def watson_sigma(dps=40):
    """Sigma = (1/pi^2) int_{-pi/2}^{pi/2} d^3x / sum_i sin^2 x_i = 2 pi W' with
    W' = (1/pi^3) int_[0,pi]^3 d^3k/(3 - sum cos k_i) = W_s/3, where W_s is Watson's simple-cubic
    integral (1/pi^3) int d^3k/(1 - (1/3) sum cos k_i) = sqrt(6)/(32 pi^3) G(1/24)G(5/24)G(7/24)G(11/24)."""
    mp.mp.dps = dps
    W_s = mp.sqrt(6) / (32 * mp.pi ** 3) * mp.gamma(mp.mpf(1) / 24) * mp.gamma(mp.mpf(5) / 24) \
        * mp.gamma(mp.mpf(7) / 24) * mp.gamma(mp.mpf(11) / 24)
    S_gamma = 2 * mp.pi * W_s / 3

    # 1D reduction of the Brillouin-zone integral: (1/pi^2) int int dxdy/(a - cos x - cos y)
    # = (2/(pi a)) K(m), m = (2/a)^2, a = 3 - cos k; K(m) = pi/(2 agm(1, sqrt(1-m))) with
    # 1 - m = 2 sin^2(k/2) (5 - cos k)/a^2 evaluated without cancellation.
    def integrand(k):
        aa = 3 - mp.cos(k)
        one_m = 2 * mp.sin(k / 2) ** 2 * (5 - mp.cos(k)) / aa ** 2
        Kk = mp.pi / (2 * mp.agm(1, mp.sqrt(one_m)))
        return 2 / (mp.pi * aa) * Kk
    W_bz = mp.quad(integrand, [0, mp.pi / 64, mp.pi / 8, mp.pi / 2, mp.pi]) / mp.pi
    S_bz = 2 * mp.pi * W_bz
    # Bessel representation: Sigma = pi int_0^inf exp(-3t/2) I_0(t/2)^3 dt, quadrature on [0, T0]
    # plus the tail from the asymptotic series e^{-x} I_0(x) = (2 pi x)^{-1/2} sum_k a_k x^{-k},
    # a_k = ((2k-1)!!)^2/(k! 8^k):  f(t) = pi^{-3/2} t^{-3/2} sum_k b_k t^{-k}, b = (a_k 2^k)^{*3}
    T0, nk = 2000, 60
    head = mp.quad(lambda t: mp.exp(-1.5 * t) * mp.besseli(0, t / 2) ** 3, [0, 1, 10, 100, 500, T0])
    a = [mp.mpf(1)]
    for kk in range(1, nk):
        a.append(a[-1] * (2 * kk - 1) ** 2 / (8 * kk))
    c = [a[kk] * 2 ** kk for kk in range(nk)]
    c2 = [sum(c[i] * c[kk - i] for i in range(kk + 1)) for kk in range(nk)]
    b = [sum(c2[i] * c[kk - i] for i in range(kk + 1)) for kk in range(nk)]
    tail = sum(b[kk] * mp.mpf(T0) ** (-kk - mp.mpf(1) / 2) / (kk + mp.mpf(1) / 2) for kk in range(nk)) \
        / mp.pi ** mp.mpf(1.5)
    S_bessel = mp.pi * (head + tail)
    out = dict(Sigma_gamma=mp.nstr(S_gamma, 32), Sigma_BZ=mp.nstr(S_bz, 32),
               Sigma_bessel=mp.nstr(S_bessel, 32), Watson_Ws=mp.nstr(W_s, 32),
               diff_BZ=float(abs(S_bz - S_gamma)), diff_bessel=float(abs(S_bessel - S_gamma)),
               lit="3.17591153562522", diff_lit=float(abs(S_gamma - mp.mpf("3.17591153562522"))),
               module_value_diff=float(abs(S_gamma - LM.SIGMA)))
    mp.mp.dps = 15
    return out


# =============================================================================== (a) lattice map
def proof_lattice_map():
    a, g, gp, lam, m2, c, bG, bH, x, y, z = sp.symbols("a g gp lambda m2 c beta_G beta_H x y z", positive=True)
    res = {}
    # continuum: (D_i phi)^dag (D_i phi) + m^2 phi^dag phi + lam (phi^dag phi)^2 ; phi^dag phi = (c/a) R^2
    # naive discretisation: a^3 sum [ (1/a^2) sum_i (2 phi^dag phi - 2 Re phi^dag U phi(x+i)) + m^2 phi^dag phi
    #   + lam (phi^dag phi)^2 ] ;  with phi^dag phi = (c/a) R^2 and Re phi^dag U phi(x+i) = (c/a) hop
    hop_coef = sp.simplify(a ** 3 * (1 / a ** 2) * 2 * (c / a))            # coefficient of -hop
    R2_coef = sp.simplify(a ** 3 * ((1 / a ** 2) * 6 * (c / a) + m2 * (c / a)))
    R4_coef = sp.simplify(a ** 3 * lam * (c / a) ** 2)
    # identify beta_H = hop_coef, then beta_2, beta_4 in terms of beta_H, beta_G = 4/(g^2 a), x, y
    sub = {a: 4 / (bG * g ** 2), m2: y * g ** 4, lam: x * g ** 2, c: bH / 2}
    beta_H_der = sp.simplify(hop_coef.subs(sub))
    beta2_der = sp.simplify(R2_coef.subs(sub))
    beta4_der = sp.simplify(R4_coef.subs(sub))
    res["beta_H"] = str(sp.simplify(beta_H_der - bH))
    res["beta_2"] = str(sp.simplify(beta2_der - bH * (3 + 8 * y / bG ** 2)))
    res["beta_4"] = str(sp.simplify(beta4_der - x * bH ** 2 / bG))
    res["beta_4_DR16_printed_residual"] = str(sp.factor(sp.simplify(beta4_der - bH ** 2 / bG)))
    res["beta_4_at_bH_8_over_bG"] = str(sp.simplify(beta4_der.subs(bH, 8 / bG) - 64 * x / bG ** 3))
    # SU(2) plaquette: beta_G sum (1 - 1/2 Tr P) -> a^4 g^2/4 * (1/2) sum_{a} F^a_ij F^a_ij per plaquette
    # => beta_G a g^2 / 4 = 1  (continuum 1/4 F^a_ij F^a_ij summed over i<j gives 1/2 sum_{i<j})
    res["beta_G"] = str(sp.simplify((4 / (a * g ** 2)) * a * g ** 2 / 4 - 1))
    # U(1): alpha_i = a gp B_i/2, alpha_ij = a^2 gp F_ij / 2 ; beta_Y/2 alpha_ij^2 = a^3 (1/2) F_ij^2 (i<j)
    bY = sp.symbols("beta_Y", positive=True)
    eq = sp.Eq(bY / 2 * (a ** 2 * gp / 2) ** 2, a ** 3 * sp.Rational(1, 2))
    bY_sol = sp.solve(eq, bY)[0]
    res["beta_Y"] = str(sp.simplify(bY_sol.subs({a: 4 / (bG * g ** 2), gp: sp.sqrt(z) * g}) - bG / z))
    # KLRS form: hop beta_H^K, R^2 coefficient (1 - 2 beta_R), R^4 beta_R; rescale Phi -> s Phi, s^2 = 8/(bG bHK)
    bHK, bR, yb = sp.symbols("beta_HK beta_R y_b", positive=True)
    s2 = 8 / (bG * bHK)
    r1 = sp.simplify(bHK * s2 - 8 / bG)
    r2 = sp.simplify(bR * s2 ** 2 - (x * (8 / bG) ** 2 / bG).subs(bR, x * bHK ** 2 / bG)).subs(bR, x * bHK ** 2 / bG)
    ybK = bG ** 2 / 8 * (1 / bHK - 3 - 2 * x * bHK / bG)
    r3 = sp.simplify(((1 - 2 * bR) * s2).subs(bR, x * bHK ** 2 / bG) - (8 / bG) * (3 + 8 * ybK / bG ** 2))
    res["KLRS_hop"] = str(r1)
    res["KLRS_quartic"] = str(sp.simplify(r2))
    res["KLRS_mass"] = str(r3)
    # KLRS 1997 eq. (y): y_bare = beta_G^2/(8 beta_H)(1 - 2 beta_R - 3 beta_H)
    res["KLRS97_ybare"] = str(sp.simplify((bG ** 2 / (8 * bHK) * (1 - 2 * bR - 3 * bHK)).subs(bR, x * bHK ** 2 / bG) - ybK))
    # mu_3 = g_3^2 : 6/(a mu_3) = 3 beta_G / 2
    res["log_arg"] = str(sp.simplify((6 / (a * g ** 2)).subs(a, 4 / (bG * g ** 2)) - sp.Rational(3, 2) * bG))
    # reweighting coefficient d beta_2 / dy = 64/beta_G^3 at beta_H = 8/beta_G
    res["dS_dy"] = str(sp.simplify(sp.diff(bH * (3 + 8 * y / bG ** 2), y).subs(bH, 8 / bG) - 64 / bG ** 3))
    # order parameter: phi^dag phi/g^2 = (c/a) R^2/g^2 = R^2 for c = beta_H/2, beta_H = 8/beta_G
    res["phi2_norm"] = str(sp.simplify(((bH / 2) / a / g ** 2).subs({a: 4 / (bG * g ** 2), bH: 8 / bG}) - 1))
    # susceptibility normalisation: V_phys = (L a g^2)^3 = (4L/beta_G)^3 ; d<R^2>/dy = -a_rw V Var = -chi
    L = sp.symbols("L", positive=True)
    res["chi_FD"] = str(sp.simplify(64 / bG ** 3 * L ** 3 - (4 * L / bG) ** 3))
    zero = all(v == "0" for k, v in res.items() if k != "beta_4_DR16_printed_residual")
    return dict(residuals=res, all_zero=bool(zero))


# =============================================================================== (b) beta functions
def proof_beta_functions():
    g, gp, gS, gY, lam, nu2 = sp.symbols("g gp g_S g_Y lambda nu2", positive=True)
    pi = sp.pi
    res = {}
    # Buttazzo 1-loop in d/dln mu^2 with g1^2 = 5/3 gp^2 ; KLRS mu d/dmu = 2 d/dln mu^2 ; KLRS drops g'
    g1s, g2s, g3s, yts = sp.Rational(5, 3) * gp ** 2, g ** 2, gS ** 2, gY ** 2
    B_lam = (lam * (12 * lam + 6 * yts - sp.Rational(9, 2) * g2s - sp.Rational(9, 10) * g1s) - 3 * yts ** 2
             + sp.Rational(9, 16) * g2s ** 2 + sp.Rational(27, 400) * g1s ** 2 + sp.Rational(9, 40) * g2s * g1s) / (16 * pi ** 2)
    B_m2 = (6 * lam + 3 * yts - sp.Rational(9, 4) * g2s - sp.Rational(9, 20) * g1s) / (16 * pi ** 2)   # / m^2
    B_g2 = g2s ** 2 * sp.Rational(-19, 6) / (16 * pi ** 2)
    B_yt = yts * (sp.Rational(9, 2) * yts - 8 * g3s - sp.Rational(9, 4) * g2s - sp.Rational(17, 20) * g1s) / (16 * pi ** 2)
    nF, Ns = 3, 1
    K_nu = (-sp.Rational(9, 4) * g ** 2 + 6 * lam + 3 * gY ** 2) / (8 * pi ** 2)
    K_g2 = sp.Rational(8 * nF + Ns - 44, 6) * g ** 4 / (8 * pi ** 2)
    K_lam = (sp.Rational(9, 16) * g ** 4 - sp.Rational(9, 2) * lam * g ** 2 + 12 * lam ** 2 - 3 * gY ** 4 + 6 * lam * gY ** 2) / (8 * pi ** 2)
    K_gY = (sp.Rational(9, 2) * gY ** 4 - sp.Rational(9, 4) * g ** 2 * gY ** 2 - 8 * gS ** 2 * gY ** 2) / (8 * pi ** 2)
    res["run1_nu2"] = str(sp.simplify((2 * B_m2).subs(gp, 0) - K_nu))
    res["run2_g2"] = str(sp.simplify(2 * B_g2 - K_g2))
    res["run3_lam"] = str(sp.simplify((2 * B_lam).subs(gp, 0) - K_lam))
    res["run4_gY2"] = str(sp.simplify((2 * B_yt).subs(gp, 0) - K_gY))
    # mu-dependence of KLRS Sec. 5 relations (tree-level relations inside loops): d/dLw, Lw = ln(mu^2/mW^2)
    h, t, s2, g0 = sp.symbols("h t s2 g0", positive=True)
    k = g0 ** 2 / (16 * pi ** 2)
    dPH = sp.Rational(3, 8) * k * 2 * (h ** 2 + 2 * t ** 2 - 3)
    dPW = sp.Rational(3, 8) * k * 2 * (sp.Rational(16 * nF - 59, 9) - h ** 2 - 2 * t ** 2 - 6 / h ** 2 + 8 * t ** 4 / h ** 2)
    dSF = sp.Rational(3, 16) * k * 2 * (t ** 2 - h ** 2 - 6 / h ** 2 + 8 * t ** 4 / h ** 2 - sp.Rational(32, 3) * s2)
    ddg = k * (sp.Rational(4 * nF, 3) - sp.Rational(43, 6))
    tree = {lam: g0 ** 2 * h ** 2 / 8, gY: g0 * t / sp.sqrt(2), gS: g0 * sp.sqrt(s2), g: g0}
    # dlambda/dLw = (1/2) mu dlambda/dmu
    res["physMS_lambda"] = str(sp.simplify(g0 ** 2 / 8 * h ** 2 * (-dPW + ddg + dPH) - (K_lam / 2).subs(tree)))
    res["physMS_gY2"] = str(sp.simplify(g0 ** 2 / 2 * t ** 2 * (-dPW + ddg + 2 * dSF) - (K_gY / 2).subs(tree)))
    res["physMS_nu2"] = str(sp.simplify(dPH - (K_nu / 2).subs(tree)))
    res["fineq_g2"] = str(sp.simplify(g0 ** 2 * ddg - (K_g2 / 2).subs(tree)))
    # ---- 2-loop gauge from the general formula, SM invariants (Weyl fermions, kappa = 1/2)
    R = sp.Rational
    ferm = [(3, 2, R(1, 6)), (3, 1, R(-2, 3)), (3, 1, R(1, 3)), (1, 2, R(-1, 2)), (1, 1, R(1))]  # Q u^c d^c L e^c
    ngen = 3
    scal = [(1, 2, R(1, 2))]                       # one complex doublet (counts twice as real)
    CG = {1: 0, 2: 2, 3: 3}

    def T(kk, r):
        d3, d2, Y = r
        if kk == 1:
            return R(3, 5) * Y ** 2 * d3 * d2
        if kk == 2:
            return (R(1, 2) * d3) if d2 == 2 else 0
        return (R(1, 2) * d2) if d3 == 3 else 0

    def C(ll, r):
        d3, d2, Y = r
        if ll == 1:
            return R(3, 5) * Y ** 2
        if ll == 2:
            return R(3, 4) if d2 == 2 else 0
        return R(4, 3) if d3 == 3 else 0

    gs = {1: sp.Symbol("g1"), 2: sp.Symbol("g2"), 3: sp.Symbol("g3")}
    yt = sp.Symbol("yt")
    kap = R(1, 2)
    # Yukawa invariant Y_4^k = (1/d(G_k)) sum_j C^k(j) (Y Y^dag)_jj for the top Yukawa only:
    # Q components t,b (3 colours) each get |y_t|^2, u^c (3 colours) gets 2|y_t|^2
    dG = {1: 1, 2: 3, 3: 8}
    Y4 = {kk: (C(kk, ferm[0]) * 6 * yt ** 2 + C(kk, ferm[1]) * 3 * 2 * yt ** 2) / dG[kk] for kk in (1, 2, 3)}
    buttazzo_1l = {1: R(41, 10), 2: R(-19, 6), 3: R(-7)}
    buttazzo_2l = {1: R(199, 50) * gs[1] ** 2 + R(27, 10) * gs[2] ** 2 + R(44, 5) * gs[3] ** 2 - R(17, 10) * yt ** 2,
                   2: R(9, 10) * gs[1] ** 2 + R(35, 6) * gs[2] ** 2 + 12 * gs[3] ** 2 - R(3, 2) * yt ** 2,
                   3: R(11, 10) * gs[1] ** 2 + R(9, 2) * gs[2] ** 2 - 26 * gs[3] ** 2 - 2 * yt ** 2}
    for kk in (1, 2, 3):
        S2F = ngen * sum(T(kk, r) for r in ferm)
        S2S = 2 * sum(T(kk, r) for r in scal)
        b1 = -(R(11, 3) * CG[kk] - R(4, 3) * kap * S2F - R(1, 6) * S2S)      # beta(g) = b1 g^3/16pi^2
        CSF = {ll: ngen * sum(C(ll, r) * T(kk, r) for r in ferm) for ll in (1, 2, 3)}
        CSS = {ll: 2 * sum(C(ll, r) * T(kk, r) for r in scal) for ll in (1, 2, 3)}
        two = -(R(34, 3) * CG[kk] ** 2 * gs[kk] ** 2
                - kap * (4 * sum(gs[ll] ** 2 * CSF[ll] for ll in (1, 2, 3)) + R(20, 3) * CG[kk] * gs[kk] ** 2 * S2F)
                - (2 * sum(gs[ll] ** 2 * CSS[ll] for ll in (1, 2, 3)) + R(1, 3) * CG[kk] * gs[kk] ** 2 * S2S)) \
            - 2 * kap * Y4[kk]
        # d g^2/dln mu^2 = g beta(g): 1-loop b1 g^4/(4pi)^2, 2-loop two * g^4/(4pi)^4
        res["gauge1L_g%d" % kk] = str(sp.simplify(b1 - buttazzo_1l[kk]))
        res["gauge2L_g%d" % kk] = str(sp.expand(two - buttazzo_2l[kk]))
    # ---- ln mu_4D cancellation in the superheavy matching (tree-level relations inside loops)
    Lb, Lf = sp.symbols("L_b L_f")
    e = g ** 2 / (16 * pi ** 2)
    hh, tt, ss = 8 * lam / g ** 2, 2 * gY ** 2 / g ** 2, gS ** 2 / g ** 2
    # dL/dln mu = 2 for both; d coupling/dln mu = K_* above; keep terms to second order in couplings
    eps = sp.Symbol("epsilon")

    def dlnmu(expr, couplings):
        d = sp.diff(expr, Lb) * 2 + sp.diff(expr, Lf) * 2
        for sym, beta_ in couplings:
            d += sp.diff(expr, sym) * beta_
        return d

    betas = [(g, K_g2 / (2 * g)), (lam, K_lam), (gY, K_gY / (2 * gY)), (nu2, K_nu * nu2)]
    T_ = sp.Symbol("T", positive=True)
    g3sq = g ** 2 * T_ * (1 + e * (sp.Rational(44 - Ns, 6) * Lb - sp.Rational(4 * nF, 3) * Lf + sp.Rational(2, 3)))
    lam3 = lam * T_ * (1 - sp.Rational(3, 4) * e * ((6 / hh - 6 + 2 * hh) * Lb + (4 * tt - 8 * tt ** 2 / hh) * Lf - 4 / hh))
    nu2t = nu2 * (1 - sp.Rational(3, 4) * e * ((hh - 3) * Lb + 2 * tt * Lf))
    gY2t = T_ * gY ** 2 * (1 - sp.Rational(3, 8) * e * ((6 * tt - 6 - sp.Rational(64, 3) * ss) * Lf))
    h3 = g ** 2 * T_ / 4 * (1 + e * (sp.Rational(44 - Ns, 6) * Lb - sp.Rational(4 * nF, 3) * Lf))
    # power counting g, g_Y, g_S ~ eps, lambda ~ eps^2, nu2 ~ eps^0: the 1-loop matching is complete
    # through eps^order (4 for couplings x T, 2 for nu2); the eps^(order+2) remainder is of 2-loop
    # order (running inside the 1-loop correction) and is NOT expected to cancel with 1-loop matching:
    # it is recorded separately and is the analytic origin of the residual mu_4D dependence (Part 2).
    remainder = {}
    for name, ex, order in [("g3sq", g3sq, 4), ("lambda3", lam3, 4), ("nu2tilde", nu2t, 2), ("gY2tilde", gY2t, 4), ("h3", h3, 4)]:
        d = sp.expand(dlnmu(ex, betas))
        dd = sp.expand(d.subs({g: eps * g, gY: eps * gY, gS: eps * gS, lam: eps ** 2 * lam}))
        lead = sp.simplify(sum(dd.coeff(eps, n) for n in range(0, order + 1)))
        res["mu4D_" + name] = str(lead)
        remainder["mu4D_" + name + "_O(eps^%d)" % (order + 2)] = str(sp.factor(dd.coeff(eps, order + 2)))
    # abelian variant: g_3'^2 = g'^2 T [1 - g'^2/16pi^2 (Ns/6 L_b + 20 nF/9 L_f)], mu dg'^2/dmu = 41/6 g'^4/8pi^2
    gp3 = gp ** 2 * T_ * (1 - gp ** 2 / (16 * pi ** 2) * (sp.Rational(Ns, 6) * Lb + sp.Rational(20 * nF, 9) * Lf))
    d = sp.expand(sp.diff(gp3, Lb) * 2 + sp.diff(gp3, Lf) * 2 + sp.diff(gp3, gp) * (sp.Rational(41, 6) * gp ** 4 / (8 * pi ** 2)) / (2 * gp))
    dd = sp.expand(d.subs(gp, eps * gp))
    res["mu4D_gp3sq_variant"] = str(sp.simplify(sum(dd.coeff(eps, n) for n in range(0, 5))))
    zero = all(v == "0" for v in res.values())
    return dict(residuals=res, all_zero=bool(zero), two_loop_order_remainders=remainder)


# =============================================================================== (c) counterterms
def proof_counterterms():
    x, z, bG, mu3, g, a = sp.symbols("x z beta_G mu_3 g a", positive=True)
    Sg, zeta, Cc = sp.symbols("Sigma zeta C")
    pi = sp.pi
    f2 = sp.Rational(51, 16) - sp.Rational(9, 8) * z - sp.Rational(5, 16) * z ** 2 + 9 * x - 12 * x ** 2 + 3 * x * z
    yb = sp.Symbol("y_bare")
    # y(mu_3) = y_bare + Sigma bG/32pi (3+z+12x) + 1/16pi^2 [f2 (ln(6/(a mu_3)) + zeta) + C],  a = 4/(bG g^2)
    y_mu = yb + Sg * bG / (32 * pi) * (3 + z + 12 * x) + (f2 * (sp.log(6 / (a * mu3)) + zeta) + Cc) / (16 * pi ** 2)
    y_mu = y_mu.subs(a, 4 / (bG * g ** 2))
    res = {}
    # 3D running: m^2(mu) = m^2(mu') + f2 g^4/(16pi^2) ln(mu'/mu)  =>  y(mu_3) defined with g^4 units
    res["dy_dlnmu3_vs_3D_running"] = str(sp.simplify(sp.diff(y_mu, mu3) * mu3 + f2 / (16 * pi ** 2)))
    res["y_at_mu3_g2"] = str(sp.simplify(sp.expand_log(y_mu.subs(mu3, g ** 2), force=True)
                                         - sp.expand_log((yb + Sg * bG / (32 * pi) * (3 + z + 12 * x)
                                                          + (f2 * (sp.log(sp.Rational(3, 2) * bG) + zeta) + Cc) / (16 * pi ** 2)), force=True)))
    # DR side (KLRS eq. bm32 + U(1) part):  mbar^2(mu) contains (51/16 g^4 + 9 lam g^2 - 12 lam^2
    #   - 9/8 g^2 g'^2 - 5/16 g'^4 + 3 lam g'^2)(ln(3T/mu) + c)/16pi^2  -> mu dmbar^2/dmu = -f2 g^4/16pi^2
    lam, gp, T, c = sp.symbols("lambda gp T c", positive=True)
    fDR = sp.Rational(51, 16) * g ** 4 + 9 * lam * g ** 2 - 12 * lam ** 2 - sp.Rational(9, 8) * g ** 2 * gp ** 2 \
        - sp.Rational(5, 16) * gp ** 4 + 3 * lam * gp ** 2
    mDR = fDR * (sp.log(3 * T / mu3) + c) / (16 * pi ** 2)
    res["DR_running_equals_f2m"] = str(sp.simplify((sp.diff(mDR, mu3) * mu3
                                                    + f2.subs({x: lam / g ** 2, z: gp ** 2 / g ** 2}) * g ** 4 / (16 * pi ** 2))))
    # the combination (y_DR(mu_3) - y_latt(mu_3)) is mu_3 independent => y_bare is physical
    res["DR_minus_latt_mu3_independent"] = str(sp.simplify(sp.diff(mDR / g ** 4 - (y_mu - yb), mu3).subs({lam: x * g ** 2, gp: sp.sqrt(z) * g})))
    zero = all(v == "0" for v in res.values())
    # numerical reconstruction of the printed constants
    xs, zs = 0.3, 0.3
    num = dict(C_exact=LM.c_const(xs, zs), C_printed=LM.c_const_printed(xs, zs),
               C_coeffs_exact=[LM.c_const(0, 0), (LM.c_const(0, 1) - LM.c_const(0, -1)) / 2,
                               (LM.c_const(0, 1) + LM.c_const(0, -1)) / 2 - LM.c_const(0, 0),
                               LM.c_const(1, 0) - LM.c_const(0, 0),
                               LM.c_const(1, 1) - LM.c_const(1, 0) - LM.c_const(0, 1) + LM.c_const(0, 0)],
               C_coeffs_printed=[4.9941, -0.88600, 0.00932, 5.2153, 1.7384],
               pdp_combination=LM.ZETA + LM.SIGMA ** 2 / 4 - LM.DELTA, pdp_LR_printed=0.66796, pdp_DR16_printed=0.6678)
    num["C_coeff_maxdiff"] = max(abs(u - v) for u, v in zip(num["C_coeffs_exact"], num["C_coeffs_printed"]))
    return dict(residuals=res, all_zero=bool(zero), numeric=num)


# =============================================================================== external validations
def external_validations():
    """Feed published critical couplings through this map (z = 0 and z = 0.3)."""
    out = {}
    # KLRS hep-lat/9510020 Table (beta_H,c) for m_H* = 60 (x = 0.06444) and 70 GeV (x = 0.08970)
    d60 = [(5, 0.358495), (8, 0.3479735), (12, 0.3426840), (20, 0.3387418)]
    d70 = [(8, 0.3491523), (12, 0.3433841), (20, 0.3391279)]
    for lab, x, dat, lit, deg in [("x0.06444", 0.06444, d60, (-0.00146, 0.00035), 2), ("x0.08970", 0.08970, d70, (-0.01531, 0.00069), 1)]:
        bg = np.array([d[0] for d in dat], float)
        yc = np.array([LM.klrs_to_dr16(b, x, bh) + LM.y_counterterm(b, x, 0.0) for b, bh in dat])
        cf = np.polyfit(1 / bg, yc, deg)
        out[lab] = dict(beta_G=bg.tolist(), y_c=yc.tolist(), fit_deg=deg, y_c_cont=float(cf[-1]),
                        literature=lit, pull=float((cf[-1] - lit[0]) / lit[1]))
    # KLRS hep-lat/9612006 Table: x = 0.06444, z = 0.3, compact U(1) (gamma = 1 at beta_G = 5, 8)
    sig_c = 1.66290                      # Laine-Rajantie compact-U(1) term 1.66290/gamma^2 z^2/16pi^2
    rows = []
    for b, gam, bh, ylit in [(5, 1.0, 0.359863, 0.00199), (8, 1.0, 0.3489001, 0.00255), (16, 0.5, 0.3406899, 0.00489)]:
        y = LM.klrs_to_dr16(b, 0.06444, bh) + LM.y_counterterm(b, 0.06444, 0.3) + sig_c / gam ** 2 * 0.09 / (16 * math.pi ** 2)
        rows.append(dict(beta_G=b, gamma=gam, y_ours=y, y_lit=ylit, diff=y - ylit))
    out["KLRS97_z0.3"] = rows
    return out


# =============================================================================== kernel tests
def test_1A(L=4, seed=12345):
    rows = []
    for u1 in (False, True):
        lat = K.Lattice(L, seed, u1=u1)
        lat.hot(7, phi_sd=0.6, alpha_sd=0.4 if u1 else 0.0)
        ref = K.PyRef(lat)
        pars = LM.lattice_pars(8.0, 0.30, -0.10, 0.31, u1)
        mC, mP = lat.measure(1), np.array(ref.measure())
        V = lat.V
        def obs(m):
            return dict(action=K.action_from_sums(m, V, pars), R2=m[0] / V, P_G=m[3] / (3 * V), L_H=m[2] / (3 * V),
                        P_Y=m[4] / (3 * V), cosY=m[5] / (3 * V))
        d0 = {k: abs(obs(mC)[k] - obs(mP)[k]) for k in obs(mC)}
        U0, A0, P0 = lat.U.copy(), lat.A.copy(), lat.P.copy()
        for mode in (0, 1):
            lat.sweep(mode, pars, nthreads=4)
            ref.sweep(mode, pars)
        U, A, P, rng, CS = ref.arrays()
        mC2, mP2 = lat.measure(4), np.array(ref.measure())
        d1 = {k: abs(obs(mC2)[k] - obs(mP2)[k]) for k in obs(mC2)}
        rows.append(dict(u1=u1, L=L, before=d0, after_HB_OR=d1,
                         dU=float(np.max(np.abs(lat.U - U))), dA=float(np.max(np.abs(lat.A - A))),
                         dP=float(np.max(np.abs(lat.P - P))), dCS=float(np.max(np.abs(lat.CS - CS))),
                         rng_equal=bool(np.array_equal(lat.rng, rng)),
                         moved_U=float(np.max(np.abs(lat.U - U0))), moved_A=float(np.max(np.abs(lat.A - A0))),
                         moved_P=float(np.max(np.abs(lat.P - P0))),
                         maxdiff=float(max(max(d0.values()), max(d1.values()), np.max(np.abs(lat.U - U)),
                                           np.max(np.abs(lat.A - A)), np.max(np.abs(lat.P - P))))))
    return dict(rows=rows, pass_=all(r["maxdiff"] < 1e-13 and r["rng_equal"] and r["moved_U"] > 1e-3
                                     and r["moved_P"] > 1e-3 and (r["moved_A"] > 1e-3 or not r["u1"]) for r in rows))


def test_1B(x, z, y, L=8, n_therm=2000, n_meas=20000, n_or=4):
    import m15_stats as ST
    rows = []
    for u1 in (False, True):
        lat = K.Lattice(L, 4242 + int(u1), u1=u1)
        lat.hot(99 + int(u1), phi_sd=0.5, alpha_sd=0.3 if u1 else 0.0)
        pars = LM.lattice_pars(8.0, x, y, z, u1)
        lat.run(pars, n_therm, n_or, nthreads=1)
        ser = lat.run(pars, n_meas, n_or, nthreads=1)
        sd = K.sd_identity(ser, lat.V, pars)
        tau, dtau, W = ST.tau_int(sd)
        err = sd.std(ddof=1) * math.sqrt(2 * tau / len(sd))
        nb = 20
        ids, bl = ST.block_ids(len(sd), nb)
        jk = [sd[ids != b][ids[ids != b] >= 0].mean() for b in range(nb)]
        jerr = ST.jackknife(jk, sd.mean())
        rows.append(dict(u1=u1, L=L, y=y, x=x, z=z if u1 else 0.0, mean=float(sd.mean()), err_tau=float(err),
                         err_jk=float(jerr), block=int(bl), tau_int=tau, n_meas=n_meas,
                         dev_sigma=float((sd.mean() - 4.0) / max(err, jerr))))
    return dict(rows=rows, pass_=all(abs(r["dev_sigma"]) < 2.0 for r in rows))


def test_1B_hi(x, z, y, L=8, seeds=(11, 12, 13, 14), n_therm=2000, n_meas=50000, n_or_list=(4, 0)):
    """High-statistics robustness check of the Schwinger-Dyson identity: independent seeds, with and
    without overrelaxation (an exact algorithm must give 4 for every variant)."""
    import m15_stats as ST
    rows = []
    for u1 in (False, True):
        for n_or in n_or_list:
            means, errs = [], []
            for sd_ in seeds:
                lat = K.Lattice(L, 1000 * sd_ + 7 * int(u1) + n_or, u1=u1)
                lat.hot(sd_ + 31, phi_sd=0.5, alpha_sd=0.3 if u1 else 0.0)
                pars = LM.lattice_pars(8.0, x, y, z, u1)
                lat.run(pars, n_therm, n_or, nthreads=1)
                ser = lat.run(pars, n_meas, n_or, nthreads=1)
                sd = K.sd_identity(ser, lat.V, pars)
                tau, dtau, W = ST.tau_int(sd)
                means.append(float(sd.mean()))
                errs.append(float(sd.std(ddof=1) * math.sqrt(2 * tau / len(sd))))
            w = 1.0 / np.array(errs) ** 2
            m = float((np.array(means) * w).sum() / w.sum())
            e = float(1.0 / math.sqrt(w.sum()))
            chi2 = float((((np.array(means) - m) / np.array(errs)) ** 2).sum())
            rows.append(dict(u1=u1, n_or=n_or, L=L, means=means, errs=errs, mean=m, err=e,
                             dev_sigma=(m - 4.0) / e, chi2_between_seeds=chi2, n_seeds=len(seeds),
                             n_meas_each=n_meas))
    return dict(rows=rows, pass_=all(abs(r["dev_sigma"]) < 2.0 for r in rows))


def run_series(L, bG, x, y, z, u1, start, seed, n_therm, n_meas, n_or=4, phi0=1.5):
    lat = K.Lattice(L, seed, u1=u1)
    if start == "cold":
        lat.cold(phi0)
    else:
        lat.hot(seed ^ 0x5DEECE66D, phi_sd=0.3, alpha_sd=0.5 if u1 else 0.0)
    pars = LM.lattice_pars(bG, x, y, z, u1)
    th = lat.run(pars, n_therm, n_or, nthreads=1)
    t0 = time.time()
    ser = lat.run(pars, n_meas, n_or, nthreads=1)
    return th, ser, time.time() - t0, lat.V
