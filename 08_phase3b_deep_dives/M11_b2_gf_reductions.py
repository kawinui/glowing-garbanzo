#!/usr/bin/env python3
"""
M11 helper — exact SymPy reductions for pathway B2 (0-DOF extended cuscuton G4 = f(phi_c, X_c), A4 = 6 f_X^2/f, + canonical Phi) and for the
generalised family GF (GR + 0-DOF phi_c [P(phi_c, X_c, Phi, X_Phi) + Q(phi_c, X_c) box phi_c]), in phi_c-unitary gauge (phi_c = t, X_c = -1/N^2,
y = 1 - 1/N^2, delta Phi = chi), one real Fourier mode, quadratic order.
  b2_lagrangian -> b2_background (Friedmann/Raychaudhuri solved for P0, P1; DHOST degeneracy det = 0, beta = -f1/f0)
  -> b2_unitary (zeta = zeta~ - (f1/f0) alpha; alpha, psi auxiliary; (zeta~', chi') kinetic matrix, its determinant)
  -> b2_zero_dof (det K = 0 for all k fixes P_yy = p2: the exact 0-DOF (extended-cuscuton) condition; dynamical Z = zeta~ - lam chi)
  gf_lagrangian -> gf_reduce (background, 0-DOF c200, Z, chi auxiliary eliminated exactly) -> gf_limits (H -> 0 leading terms, q -> 0, inf)
All functions are pure (inputs -> dict); M11 caches their outputs in results/M11_cache.
"""
import importlib.util
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
if "m10" in sys.modules:
    M10 = sys.modules["m10"]
else:
    _s = importlib.util.spec_from_file_location("m10", str(HERE / "M10_OH10_cuscuton_bounce_full_audit.py"))
    M10 = importlib.util.module_from_spec(_s); sys.modules["m10"] = M10; _s.loader.exec_module(M10)
sp = M10.sp; t = M10.t; A_ = M10.A_; HH = M10.HH; EL = M10.EL
NO = 3


# ------------------------------------------------------------------------------------------------------------- generic tools
def eliminate_aux(Lc, ch, Zf, red, simp=sp.cancel):
    """L quadratic in (Z, Z', chi, chi') with the chi'^2 and chi' Z' coefficients identically zero (asserted): chi is auxiliary.
    After IBP of chi chi' and chi' Z:  L = L|_{chi=0} + M chi^2 + chi J  =>  L_Z = L|_{chi=0} - J^2/(4 M);  returns (A, B, C, M) of
    L_Z = A Z'^2 + B Z Z' + C Z^2."""
    W1, Z1, W0, Z0 = sp.symbols("W1_ Z1_ W0_ Z0_")
    Ls = sp.expand(Lc.subs(sp.diff(ch, t), W1).subs(sp.diff(Zf, t), Z1).subs(ch, W0).subs(Zf, Z0))
    P = sp.Poly(Ls, W1, Z1, W0, Z0)
    co = {m: c for m, c in zip(P.monoms(), P.coeffs())}
    get = lambda m: co.get(m, sp.Integer(0))
    for m in ((2, 0, 0, 0), (1, 1, 0, 0)):
        z = simp(get(m))
        assert z == 0, ("chi kinetic term survives", m, z)
    m0 = get((0, 0, 2, 0)); c1 = get((1, 0, 1, 0)); c2 = get((0, 0, 1, 1)); c3 = get((0, 1, 1, 0)); c4 = get((1, 0, 0, 1))
    M = red(m0 - sp.diff(c1, t) / 2)
    J0 = red(c2 - sp.diff(c4, t)); J1 = red(c3 - c4)
    Lz0 = sum(c * W1**m[0] * Z1**m[1] * W0**m[2] * Z0**m[3] for m, c in co.items() if m[0] == 0 and m[2] == 0)
    A = sp.expand(Lz0.coeff(Z1, 2) - J1**2 / (4 * M))
    B = sp.expand(Lz0.coeff(Z1, 1).coeff(Z0, 1) - 2 * J0 * J1 / (4 * M))
    C = sp.expand(Lz0.coeff(Z0, 2) - J0**2 / (4 * M))
    return A, B, C, M


def low(E, x):
    """exact x -> 0 limit of a rational function through the lowest-order nonzero coefficients of numerator and denominator."""
    num, den = sp.fraction(sp.together(E))
    out = []
    for part in (num, den):
        pp = sp.Poly(sp.expand(part), x)
        for (deg,), c in sorted(pp.terms(), key=lambda z: z[0][0]):
            cs = sp.factor(sp.cancel(c))
            if cs != 0:
                out.append((deg, cs)); break
    (dn, cn), (dd, cd) = out
    assert dn >= dd, (dn, dd)
    return sp.factor(sp.cancel(cn / cd)) if dn == dd else sp.Integer(0)


def _fourier_L2(lag, fields):
    x, k, e = sp.Symbol("x", real=True), sp.Symbol("k", real=True), sp.Symbol("epsilon", real=True)
    al, ps, ze, ch = fields
    cx = sp.cos(k * x)
    L = lag(1 + e * al * cx, e * ps * cx, e * ze * cx, e * ch * cx)
    L2 = sp.expand(sp.diff(L, e, 2).subs(e, 0) / 2)
    L2 = sp.expand(L2.subs({cx**2: sp.Rational(1, 2), sp.sin(k * x)**2: sp.Rational(1, 2)}).subs({cx * sp.sin(k * x): 0}))
    return sp.expand(L2.subs(sp.sin(k * x), 0).subs(cx, 0)), k


def _adm_pieces(N, psi_, zeta_):
    x = sp.Symbol("x", real=True)
    h = A_**2 * sp.exp(2 * zeta_)
    Ni = sp.diff(psi_, x); Nup = Ni / h
    dz = sp.diff(zeta_, x)
    R3 = -(4 * sp.diff(zeta_, x, 2) + 2 * dz**2) / h
    DNxx = sp.diff(Ni, x) - dz * Ni; DNyy = dz * Ni; DNzz = dz * Ni
    hdot = sp.diff(h, t)
    Exx = (hdot - 2 * DNxx) / 2; Eyy = (hdot - 2 * DNyy) / 2; Ezz = (hdot - 2 * DNzz) / 2
    K = (Exx + Eyy + Ezz) / (h * N); KK = (Exx**2 + Eyy**2 + Ezz**2) / (h**2 * N**2)
    return x, h, Nup, R3, K, KK, N * h**sp.Rational(3, 2)


# ------------------------------------------------------------------------------------------------------------- B2
def b2_functions():
    fn = [sp.Function(f"f{i}")(t) for i in range(NO)]; pn = [sp.Function(f"p{i}")(t) for i in range(NO)]
    qn = [sp.Function(f"q{i}")(t) for i in range(NO)]; Vn = [sp.Function(f"V{i}")(t) for i in range(NO)]
    return fn, pn, qn, Vn, sp.Function("PH")(t), sp.Function("Hd")(t)


def b2_lagrangian():
    """sqrt(-g) L in phi_c-unitary gauge: f(phi_c, X) R + 6 f_X^2/f L4 + P + Q box phi_c (M8's covariantly verified ADM form of DHOST Ia with
    A1 = A2 = A3 = A5 = 0, A4 = 6 f_X^2/f: c_T = 1, alpha_H + 2 beta_1 = 0) + canonical Phi; f, P, Q = sum_i (.)_i y^i."""
    T0 = time.time()
    s_ = sp.Symbol("s_", real=True)
    fn, pn, qn, Vn, PH, _ = b2_functions()
    fields = [sp.Function(n)(t) for n in ("al", "ps", "ze", "ch")]

    def lag(N, psi_, zeta_, chi_):
        A = 1 / N
        y = 1 - A**2
        f = sum(fn[i] * y**i for i in range(NO)); fX = sum(i * fn[i] * y**(i - 1) for i in range(1, NO)); ft = sum(sp.diff(fn[i], t) * y**i for i in range(NO))
        P = sum(pn[i] * y**i for i in range(NO)); Q = sum(qn[i] * y**i for i in range(NO))
        F = sum(qn[i] * sp.integrate((1 - s_**2)**i, (s_, 0, A)) for i in range(NO)); Ft = sum(sp.diff(qn[i], t) * sp.integrate((1 - s_**2)**i, (s_, 0, A)) for i in range(NO))
        x, h, Nup, R3, K, KK, sqrtg = _adm_pieces(N, psi_, zeta_)
        Vv = (sp.diff(A, t) - Nup * sp.diff(A, x)) / N
        Yv = sp.diff(sp.log(N), x)**2 / h
        Lc = sqrtg * (P - Q * A * K + F * K + A * Ft + f * (R3 + KK - K**2) - 2 * A * K * ft + 4 * A * Vv * K * fX + 4 * A**2 * fX * Yv
                      + 6 * fX**2 / f * (A**4 * Yv - A**2 * Vv**2))
        Vpot = sum(Vn[i] * chi_**i / sp.factorial(i) for i in range(NO))
        LPhi = sqrtg * ((PH + sp.diff(chi_, t) - Nup * sp.diff(chi_, x))**2 / (2 * N**2) - sp.diff(chi_, x)**2 / (2 * h) - Vpot)
        return Lc + LPhi
    Nb, ab = sp.Function("Nb")(t), sp.Function("ab")(t)
    Lb = lag(Nb, sp.Integer(0), sp.Integer(0), sp.Integer(0)).subs(A_, ab)
    EN = sp.simplify(EL(Lb, Nb).subs({Nb: 1, ab: A_}).doit())
    Ea = sp.simplify(EL(Lb, ab).subs({Nb: 1, ab: A_}).doit())
    L2, k = _fourier_L2(lag, fields)
    return dict(EN=EN, Ea=Ea, L2=L2, wall=time.time() - T0)


def b2_background(d):
    """Friedmann/Raychaudhuri -> P0 (with V0), P1; Phi-EOM -> V1; DHOST degeneracy of the (alpha', zeta') kinetic matrix."""
    fn, pn, qn, Vn, PH, Hd = b2_functions()
    al, ze = sp.Function("al")(t), sp.Function("ze")(t)
    add_ = lambda E: E.subs(sp.diff(A_, t, 2), A_ * (Hd + HH**2)).doit()
    U = sp.Symbol("Usym")
    Us = sp.solve(sp.expand(add_(d["Ea"]).subs(pn[0], U + Vn[0])), U)[0]
    p1s = sp.solve(sp.expand(add_(d["EN"]).subs(pn[0], Us + Vn[0])), pn[1])[0]
    V1s = -(sp.diff(PH, t) + 3 * HH * PH)

    def bg(E):
        E = E.subs(pn[0], Us + Vn[0]).subs(pn[1], p1s).subs(Vn[1], V1s).doit()
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        return sp.expand(E.doit())
    L2b = bg(d["L2"])
    ad, zd = sp.diff(al, t), sp.diff(ze, t)
    Kaa = L2b.coeff(ad, 2); Kzz = L2b.coeff(zd, 2); Kaz = sp.expand(L2b.coeff(ad).coeff(zd)) / 2
    deg = sp.simplify(Kaa * Kzz - Kaz**2)
    assert deg == 0, "DHOST degeneracy fails"
    beta = sp.simplify(-Kaz / Kzz)
    assert sp.simplify(beta + fn[1] / fn[0]) == 0
    return dict(L2b=L2b, beta=beta, Us=Us, p1s=p1s, Kaa=sp.factor(Kaa), Kzz=sp.factor(Kzz), Kaz=sp.factor(Kaz))


def b2_unitary(dbg, mode="B2"):
    """zeta = zeta~ - (f1/f0) alpha (removes alpha'), alpha, psi auxiliary; kinetic matrix of (zeta~', chi') and its determinant."""
    fn, pn, qn, Vn, PH, Hd = b2_functions()
    al, ps, ze, ch = [sp.Function(n)(t) for n in ("al", "ps", "ze", "ch")]
    L2b = dbg["L2b"]
    lim = {}
    if mode == "C1":
        lim = {fn[1]: 0, fn[2]: 0, qn[1]: 0, qn[2]: 0}
        L2b = sp.expand(L2b.subs(lim).subs(fn[0], sp.Rational(1, 2)).doit()); lim[fn[0]] = sp.Rational(1, 2)
    elif mode == "G4phi":
        lim = {fn[1]: 0, fn[2]: 0}
        L2b = sp.expand(L2b.subs(lim).doit())
    f0, f1 = fn[0].subs(lim), fn[1].subs(lim)
    zt = sp.Function("zt")(t)

    def red(E):
        E = E.doit()
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        return sp.expand(E.doit())
    L2 = red(L2b.subs(ze, zt - (f1 / f0) * al))
    eqs = {q: red(EL(L2, q)) for q in (al, ps)}
    for q, E in eqs.items():
        assert not [d_ for d_ in E.atoms(sp.Derivative) if d_.expr in (al, ps)], q
    X = sp.symbols("AL PS")
    sub = {al: X[0], ps: X[1]}
    M = sp.simplify(sp.Matrix([[sp.expand(eqs[q].subs(sub)).coeff(v) for v in X] for q in (al, ps)]))
    assert sp.simplify(M - M.T) == sp.zeros(2, 2)
    J = sp.Matrix([sp.expand(eqs[q].subs(sub).subs({v: 0 for v in X})) for q in (al, ps)])
    D = sp.factor(M.det())
    L0 = red(L2.subs({al: 0, ps: 0}))
    quad = sp.expand((J.T * M.adjugate() * J)[0])
    zd, cd = sp.diff(zt, t), sp.diff(ch, t)
    Zs, Cs, Z1s, C1s = sp.symbols("Zs Cs Z1s C1s")
    tosy = lambda E: sp.expand(red(E).subs({zd: Z1s, cd: C1s}).subs({zt: Zs, ch: Cs}))
    L0s, qs = tosy(L0), tosy(quad)
    kin = lambda a_, b_: (sp.simplify(L0s.coeff(a_).coeff(b_) - qs.coeff(a_).coeff(b_) / (2 * D)) if a_ != b_
                          else sp.simplify(L0s.coeff(a_, 2) - qs.coeff(a_, 2) / (2 * D)))
    Kzz, Kcc, Kzc = kin(Z1s, Z1s), kin(C1s, C1s), kin(Z1s, C1s) / 2
    detK = sp.factor(sp.simplify(Kzz * Kcc - Kzc**2))
    return dict(L0s=L0s, qs=qs, D=D, Kzz=Kzz, Kcc=Kcc, Kzc=Kzc, detK=detK, lim=lim)


def b2_zero_dof(du, case="full"):
    """det K = 0 for every k  <=>  p2 = p2* (the exact extended-cuscuton 0-DOF condition); the dynamical combination Z = zeta~ - lam chi."""
    fn, pn, qn, Vn, PH, Hd = b2_functions()
    Zs, Cs, Z1s, C1s = sp.symbols("Zs Cs Z1s C1s")
    ex = {"G4phi": {fn[1]: 0, fn[2]: 0}, "G4phi_noQ": {fn[1]: 0, fn[2]: 0, qn[1]: 0, qn[2]: 0}, "fX_noQ": {qn[1]: 0, qn[2]: 0}}.get(case, {})
    V2s = -sp.diff(sp.diff(PH, t) + 3 * HH * PH, t) / PH

    def red(E):
        E = E.subs(ex).subs(Vn[2], V2s).doit()
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        return sp.expand(E.doit())
    L = red(sp.expand(du["L0s"] - du["qs"] / (2 * du["D"])))
    Kzz = L.coeff(Z1s, 2); Kcc = L.coeff(C1s, 2); Kzc = L.coeff(Z1s).coeff(C1s) / 2
    det = sp.factor(sp.simplify(Kzz * Kcc - Kzc**2))
    p2s = sp.solve(sp.numer(sp.together(det)), pn[2])[0]
    lam = sp.factor(sp.simplify((-Kcc / Kzc).subs(pn[2], p2s)))
    # rank-1 check: with p2 = p2*, the kinetic matrix is (Kcc) (lam Z1 + C1)^2-degenerate
    chk = sp.simplify((Kzz * Kcc - Kzc**2).subs(pn[2], p2s))
    assert chk == 0
    return dict(p2=sp.factor(p2s), lam=lam, case=case)


# ------------------------------------------------------------------------------------------------------------- GF (Einstein frame)
IDX = [(i, j, l) for i in range(3) for j in range(3) for l in range(3) if i + j + l <= 2]


def gf_functions():
    cf = {ijl: sp.Function("c%d%d%d" % ijl)(t) for ijl in IDX}
    qn = [sp.Function(f"q{i}")(t) for i in range(3)]
    return cf, qn, sp.Function("PH")(t), sp.Function("Hd")(t)


def gf_lagrangian():
    """S = int sqrt(-g)[R/2 + P(phi_c, X_c, Phi, X_Phi) + Q(phi_c, X_c) box phi_c], P = sum c_ijl y^i dX^j chi^l/(i! j! l!), dX = X_Phi + PH^2."""
    T0 = time.time()
    s_ = sp.Symbol("s_", real=True)
    cf, qn, PH, _ = gf_functions()
    fields = [sp.Function(n)(t) for n in ("al", "ps", "ze", "ch")]

    def lag(N, psi_, zeta_, chi_):
        A = 1 / N
        y = 1 - A**2
        x, h, Nup, R3, K, KK, sqrtg = _adm_pieces(N, psi_, zeta_)
        Q = sum(qn[i] * y**i for i in range(3))
        F = sum(qn[i] * sp.integrate((1 - s_**2)**i, (s_, 0, A)) for i in range(3)); Ft = sum(sp.diff(qn[i], t) * sp.integrate((1 - s_**2)**i, (s_, 0, A)) for i in range(3))
        XPhi = -(PH + sp.diff(chi_, t) - Nup * sp.diff(chi_, x))**2 / N**2 + sp.diff(chi_, x)**2 / h
        dX = XPhi + PH**2
        P = sum(cf[(i, j, l)] * y**i * dX**j * chi_**l / (sp.factorial(i) * sp.factorial(j) * sp.factorial(l)) for (i, j, l) in IDX)
        return sqrtg * ((R3 + KK - K**2) / 2 + P - Q * A * K + F * K + A * Ft)
    Nb, ab = sp.Function("Nb")(t), sp.Function("ab")(t)
    Lb = lag(Nb, sp.Integer(0), sp.Integer(0), sp.Integer(0)).subs(A_, ab)
    EN = sp.simplify(EL(Lb, Nb).subs({Nb: 1, ab: A_}).doit())
    Ea = sp.simplify(EL(Lb, ab).subs({Nb: 1, ab: A_}).doit())
    L2, k = _fourier_L2(lag, fields)
    chi0 = sp.Function("chi0")(t); e = sp.Symbol("epsilon", real=True)
    Lchi = sp.expand(sp.diff(lag(sp.Integer(1), sp.Integer(0), sp.Integer(0), e * chi0), e).subs(e, 0))
    Ephi = sp.simplify(EL(Lchi, chi0))
    return dict(EN=EN, Ea=Ea, L2=L2, Ephi=Ephi, wall=time.time() - T0)


GF_CASES = {
    "B1canon": "standard cuscuton + canonical Phi (M10 C1 check)",
    "B1": "P_c(phi_c, X_c) + P_Phi(phi_c, Phi, X_Phi): no X_c-Phi cross couplings, no braiding (contains B1, B1+K and the Einstein frame of B2 with f = f(phi_c))",
    "crosslite": "Einstein-frame image of B2 with f_X != 0 (c_Phi = 1): constant X_c X_Phi and X_c Phi cross couplings C110, C101, no braiding",
}


def gf_reduce(d, case="B1"):
    T0 = time.time()
    k = sp.Symbol("k", real=True)
    al, ps, ze, ch = [sp.Function(n)(t) for n in ("al", "ps", "ze", "ch")]
    cf, qn, PH, Hd = gf_functions()
    extra = {"B1": {cf[(1, 1, 0)]: 0, cf[(1, 0, 1)]: 0, qn[1]: 0, qn[2]: 0},
             "B1canon": {cf[(1, 1, 0)]: 0, cf[(1, 0, 1)]: 0, qn[1]: 0, qn[2]: 0, cf[(0, 2, 0)]: 0, cf[(0, 1, 1)]: 0, cf[(0, 1, 0)]: sp.Rational(-1, 2)},
             "crosslite": {qn[1]: 0, qn[2]: 0, qn[0]: 0, cf[(0, 2, 0)]: 0, cf[(0, 1, 1)]: 0, cf[(1, 1, 0)]: sp.Symbol("C110"),
                           cf[(1, 0, 1)]: sp.Symbol("C101"), cf[(0, 0, 2)]: sp.Symbol("C002")}}[case]
    add_ = lambda E: E.subs(sp.diff(A_, t, 2), A_ * (Hd + HH**2)).doit()
    c000s = sp.solve(add_(d["Ea"]), cf[(0, 0, 0)])[0]
    c100s = sp.solve(add_(d["EN"]).subs(cf[(0, 0, 0)], c000s), cf[(1, 0, 0)])[0]
    c001s = sp.solve(d["Ephi"], cf[(0, 0, 1)])[0]

    def red(E):
        E = E.subs(extra).doit()
        E = E.subs(cf[(0, 0, 0)], c000s.subs(extra)).subs(cf[(1, 0, 0)], c100s.subs(extra)).subs(cf[(0, 0, 1)], c001s.subs(extra)).doit()
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        return sp.expand(E.doit())
    L2b = red(d["L2"])
    eqs = {q: red(EL(L2b, q)) for q in (al, ps)}
    for q, E in eqs.items():
        assert not [d_ for d_ in E.atoms(sp.Derivative) if d_.expr in (al, ps)], q
    X = sp.symbols("AL PS")
    sb = {al: X[0], ps: X[1]}
    M = sp.Matrix([[sp.expand(eqs[q].subs(sb)).coeff(v) for v in X] for q in (al, ps)])
    J = sp.Matrix([sp.expand(eqs[q].subs(sb).subs({v: 0 for v in X})) for q in (al, ps)])
    D = sp.factor(M.det())
    Lred = red(L2b.subs({al: 0, ps: 0})) - sp.expand((J.T * M.adjugate() * J)[0]) / (2 * D)
    Zs, Cs, Z1s, C1s = sp.symbols("Zs Cs Z1s C1s")
    Ls = sp.expand(red(Lred).subs({sp.diff(ze, t): Z1s, sp.diff(ch, t): C1s}).subs({ze: Zs, ch: Cs}))
    Kzz = Ls.coeff(Z1s, 2); Kcc = Ls.coeff(C1s, 2); Kzc = Ls.coeff(Z1s).coeff(C1s) / 2
    det = sp.factor(sp.simplify(Kzz * Kcc - Kzc**2))
    sol = sp.solve(sp.numer(sp.together(det)), cf[(2, 0, 0)])
    assert sol, "det K does not depend on P_yy"
    c200s = sol[0]
    lam = sp.factor(sp.simplify((-Kcc / Kzc).subs(cf[(2, 0, 0)], c200s)))
    Zf = sp.Function("Z")(t)
    Lf = Ls.subs(cf[(2, 0, 0)], c200s).subs({Z1s: sp.diff(ze, t), C1s: sp.diff(ch, t)}).subs({Zs: ze, Cs: ch})
    Lc = red(Lf.subs(ze, Zf + lam * ch))
    Ac, Bc, Cc, Mx = eliminate_aux(Lc, ch, Zf, red)
    Bd = red(sp.diff(Bc, t))
    Hs, q = sp.symbols("H q", real=True)

    def at(E):
        reps = {sp.diff(A_, t): A_ * Hs}
        for fobj in [*cf.values(), *qn, PH, Hd]:
            for n_ in range(1, 6):
                reps[sp.diff(fobj, t, n_)] = sp.Symbol(f"{fobj.func.__name__}_{n_}")
            reps[fobj] = sp.Symbol(f"{fobj.func.__name__}_0")
        return E.xreplace(reps).xreplace({k: q * A_})
    G = at(2 * Ac / A_**3); F = at(-2 * (Cc - Bd / 2) / (A_ * k**2))
    return dict(G=G, F=F, c200s=c200s, lam=lam, D=D, case=case, wall=time.time() - T0)


def gf_limits(R):
    """G_S, F_S at H -> 0 (leading terms), then c_s^2 for q -> infinity and q -> 0."""
    Hs, q = sp.symbols("H q", real=True)
    G0 = low(R["G"], Hs); F0 = low(R["F"], Hs)
    qq = sp.Symbol("qq", positive=True)
    r = sp.cancel((F0 / G0).subs(q, qq))
    return dict(G0=G0, F0=F0, uv=sp.factor(sp.limit(r, qq, sp.oo)), ir=sp.factor(sp.limit(r, qq, 0)))


# ------------------------------------------------------------------------------------------------------------- B2 (f_X != 0) image, Phi-comoving
def cross_image_phi_comoving():
    """Einstein-frame image of B2 with f_X != 0 (c_Phi~ = 1): GR + cuscuton + canonical Phi + C110 y_c dX_Phi + the 0-DOF compensator
    (Delta c200/2) y_c^2 = 2 C110^2 Pd^2 y_c^2 (Delta c200 = 4 C110^2 PH^2 from gf_reduce(case="crosslite") at c010 = -1/2), y_c = 1 + X_c,
    in Phi-comoving gauge (delta Phi = 0, phi_c = t + pi).  alpha, psi auxiliary -> (zeta', pi') kinetic matrix (rank 1 asserted) ->
    Z = zeta - lam pi, pi auxiliary -> G_S, F_S -> c_s^2 at H -> 0 (k -> 0, infinity)."""
    T0 = time.time()
    MU, PD = M10.MU, M10.PD
    x, k, e = sp.symbols("x k epsilon", real=True)
    C = sp.Symbol("C110", real=True)
    al, ps, ze, pi = [sp.Function(n)(t) for n in ("al", "ps", "ze", "pi")]
    cx = sp.cos(k * x)
    N = 1 + e * al * cx
    xs_, h, Nup, R3, K, KK, sqrtg = _adm_pieces(N, e * ps * cx, e * ze * cx)
    sqh = h**sp.Rational(3, 2)
    U = sp.Function("U")(t)
    PI = e * pi * cx
    u = 1 + sp.diff(PI, t) - Nup * sp.diff(PI, x)
    w = N**2 * sp.diff(PI, x)**2 / h
    yc = 1 - (u**2 - w) / N**2
    dXPhi = PD**2 * (1 - 1 / N**2)
    Vcn = lambda n: sp.diff(3 * MU * HH, t, n - 1)
    mu2f = sum(sp.diff(MU, t, n) * PI**n / sp.factorial(n) for n in range(3))
    L = (sqrtg * (R3 + KK - K**2) / 2 + sqh * (PD**2 / (2 * N) - N * U) - N * sqh * sum(Vcn(n) * PI**n / sp.factorial(n) for n in (1, 2))
         - sqh * mu2f * sp.sqrt(u**2 - w) + N * sqh * (C * yc * dXPhi + 2 * C**2 * PD**2 * yc**2))
    L2 = sp.expand(sp.diff(L, e, 2).subs(e, 0) / 2)
    L2 = sp.expand(L2.subs({cx**2: sp.Rational(1, 2), sp.sin(k * x)**2: sp.Rational(1, 2)}).subs({cx * sp.sin(k * x): 0}))
    L2 = sp.expand(L2.subs(sp.sin(k * x), 0).subs(cx, 0))
    Hd = (MU - PD**2) / 2

    def ared(E):
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        return sp.expand(E.doit())
    L2 = ared(L2.subs(U, 3 * HH**2 - PD**2 / 2).doit())
    eqs = {q: ared(EL(L2, q)) for q in (al, ps)}
    for q in (al, ps):
        assert not [d_ for d_ in eqs[q].atoms(sp.Derivative) if d_.expr in (al, ps)], q
    Xs = sp.symbols("AL PS"); sb = {al: Xs[0], ps: Xs[1]}
    M = sp.Matrix([[sp.expand(eqs[q].subs(sb)).coeff(v) for v in Xs] for q in (al, ps)])
    J = sp.Matrix([sp.expand(eqs[q].subs(sb).subs({v: 0 for v in Xs})) for q in (al, ps)])
    D = sp.factor(M.det())
    Lred = ared(L2.subs({al: 0, ps: 0}).doit()) - sp.expand((J.T * M.adjugate() * J)[0]) / (2 * D)
    Zs, Ps, Z1s, P1s = sp.symbols("Zs Ps Z1s P1s")
    Ls = sp.expand(ared(Lred).subs({sp.diff(ze, t): Z1s, sp.diff(pi, t): P1s}).subs({ze: Zs, pi: Ps}))
    Kzz = sp.simplify(Ls.coeff(Z1s, 2)); Kpp = sp.simplify(Ls.coeff(P1s, 2)); Kzp = sp.simplify(Ls.coeff(Z1s).coeff(P1s) / 2)
    detK = sp.factor(sp.simplify(Kzz * Kpp - Kzp**2))
    assert detK == 0, "cross-coupled image is not 0-DOF"
    lam = sp.factor(sp.simplify(-Kpp / Kzp))
    Zf = sp.Function("Z")(t)
    Lf = Ls.subs({Z1s: sp.diff(ze, t), P1s: sp.diff(pi, t)}).subs({Zs: ze, Ps: pi})
    Lc = ared(Lf.subs(ze, Zf + lam * pi))
    Ac, Bc, Cc, Mx = eliminate_aux(Lc, pi, Zf, ared)
    GS = sp.factor(sp.simplify(2 * Ac / A_**3)); FS = sp.simplify(ared(-2 * (Cc - sp.diff(Bc, t) / 2) / (A_ * k**2)))
    Hs, q, P, m, Pdt, mdt = sp.symbols("H q P m Pdot mdot", real=True)

    def tos(E):
        E = ared(E)
        E = E.subs({sp.diff(PD, t, 2): sp.Symbol("Pddot"), sp.diff(MU, t, 2): sp.Symbol("mddot")}).subs({sp.diff(PD, t): Pdt, sp.diff(MU, t): mdt})
        return sp.factor(sp.simplify(E.subs(sp.diff(A_, t), A_ * Hs).subs({PD: P, MU: m}).subs(k, q * A_)))
    G1, F1 = tos(GS), tos(FS)
    Hd_ = sp.Symbol("Hdot", positive=True)
    G0 = low(G1, Hs); F0 = low(F1, Hs)
    qq = sp.Symbol("qq", positive=True)
    r = sp.cancel((F0 / G0).subs({m: P**2 + 2 * Hd_}).subs(q, qq))
    uv = sp.factor(sp.limit(r, qq, sp.oo)); ir = sp.factor(sp.limit(r, qq, 0))
    return dict(Kzz=Kzz, Kpp=Kpp, Kzp=Kzp, detK=detK, lam=lam, aux_det=D, GS=G1, FS=F1, G0=G0, F0=F0, uv=uv, ir=ir,
                uv_minus_1=sp.factor(sp.simplify(uv - 1)), wall=time.time() - T0)


# ------------------------------------------------------------------------------------------------------------- B2 (f_X != 0) image: exact-jet scan
def cross_image_scan(LOGF=print):
    """Einstein-frame image of B2 with f_X != 0 (c_Phi~ = 1): GR + cuscuton + canonical Phi + C110 y_c dX_Phi + the exact 0-DOF compensator
    2 C110^2 Pd^2 y_c^2 (Phi-comoving gauge).  alpha, psi eliminated exactly; rank-1 (zeta', pi') kinetic matrix asserted; Z = zeta - lam pi;
    pi eliminated through the quadratic-form coefficients (no global expansion); G_S, F_S evaluated at an instant with EXACT rational background
    jets (a(0) = 1, a'(0) = H, a^(n) from Hdot = (mu2 - Pd^2)/2) at 120 digits, H = 1e-40 << 1/q; scan of C110 over [-3, 3] for 4 backgrounds."""
    import random
    T0 = time.time()
    MU, PD = M10.MU, M10.PD

    x, k, e = sp.symbols("x k epsilon", real=True)
    C = sp.Symbol("C110", real=True)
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
    U = sp.Function("U")(t)
    Vcn = lambda n: sp.diff(3 * MU * HH, t, n - 1)
    u = 1 + sp.diff(PI, t) - Nup * sp.diff(PI, x)
    w = N**2 * sp.diff(PI, x)**2 / h
    Xc = -(u**2 - w) / N**2
    yc = 1 + Xc
    dXPhi = PD**2 * (1 - 1 / N**2)                       # X_Phi + Pd^2 (delta Phi = 0)
    mu2f = sum(sp.diff(MU, t, n) * PI**n / sp.factorial(n) for n in range(3))
    L = (sp.Rational(1, 2) * (N * sqh * R3 + sqh * (EE - E2) / N) + sqh * (PD**2 / (2 * N) - N * U)
         - N * sqh * sum(Vcn(n) * PI**n / sp.factorial(n) for n in (1, 2)) - sqh * mu2f * sp.sqrt(u**2 - w)
         + N * sqh * (C * yc * dXPhi + 2 * C**2 * PD**2 * yc**2))
    L2 = sp.expand(sp.diff(L, e, 2).subs(e, 0) / 2)
    L2 = sp.expand(L2.subs({cx**2: sp.Rational(1, 2), sp.sin(k * x)**2: sp.Rational(1, 2)}).subs({cx * sp.sin(k * x): 0}))
    L2 = sp.expand(L2.subs(sp.sin(k * x), 0).subs(cx, 0))
    Hd = (MU - PD**2) / 2
    L2 = sp.expand(L2.subs(U, 3 * HH**2 - PD**2 / 2).doit())
    # background: the cross terms are quadratic in first-order quantities (y_c = dX_Phi = 0 on the background) => background unchanged
    def ared(E):
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        return sp.expand(E.doit())
    L2 = ared(L2)
    pid = sp.diff(pi, t)
    LOGF(f"pi'^2 coefficient in L2: {sp.factor(L2.coeff(pid, 2))};  pi' alpha: {sp.factor(L2.coeff(pid).coeff(al))}")
    eqs = {q: ared(EL(L2, q)) for q in (al, ps, pi)}
    bad = {str(q): sorted({str(d_) for d_ in E.atoms(sp.Derivative) if d_.expr in (al, ps, pi)}) for q, E in eqs.items()}
    LOGF(f"derivatives of constrained fields in their EL equations: {bad}")

    # ---- alpha, psi auxiliary; (zeta', pi') kinetic matrix; then FAST pi elimination by coefficient differentiation (no global expand)
    import random
    for q in (al, ps):
        assert not [d_ for d_ in eqs[q].atoms(sp.Derivative) if d_.expr in (al, ps)], q
    Xs = sp.symbols("AL PS"); sb = {al: Xs[0], ps: Xs[1]}
    M = sp.Matrix([[sp.expand(eqs[q].subs(sb)).coeff(v) for v in Xs] for q in (al, ps)])
    J = sp.Matrix([sp.expand(eqs[q].subs(sb).subs({v: 0 for v in Xs})) for q in (al, ps)])
    D = sp.factor(M.det())
    Lred = ared(L2.subs({al: 0, ps: 0}).doit()) - sp.expand((J.T * M.adjugate() * J)[0]) / (2 * D)
    Zs, Ps, Z1s, P1s = sp.symbols("Zs Ps Z1s P1s")
    Ls = sp.expand(ared(Lred).subs({sp.diff(ze, t): Z1s, sp.diff(pi, t): P1s}).subs({ze: Zs, pi: Ps}))
    assert not [d_ for d_ in Ls.atoms(sp.Derivative) if d_.expr in (ze, pi)]
    co = {}
    for (u_, v_) in ((Z1s, Z1s), (Z1s, P1s), (P1s, P1s), (Zs, Z1s), (Zs, P1s), (Ps, Z1s), (Ps, P1s), (Zs, Zs), (Zs, Ps), (Ps, Ps)):
        c_ = sp.diff(Ls, u_, v_).subs({Zs: 0, Ps: 0, Z1s: 0, P1s: 0})
        co[(u_, v_)] = sp.together(c_ / 2 if u_ == v_ else c_)
    Kzz, Kzp, Kpp = co[(Z1s, Z1s)], co[(Z1s, P1s)] / 2, co[(P1s, P1s)]
    assert sp.simplify(Kzz * Kpp - Kzp**2) == 0
    lam = sp.factor(sp.simplify(-Kpp / Kzp))

    # zeta = Z + lam pi:  zeta' = Z' + lam pi' + lam' pi;  collect the quadratic form in (Z, Z', pi, pi') symbolically
    Z0, Z1, W0, W1 = sp.symbols("Z0 Z1 W0 W1")
    lamd = sp.diff(lam, t)
    zeta0 = Z0 + lam * W0; zeta1 = Z1 + lam * W1 + lamd * W0
    Q = (co[(Z1s, Z1s)] * zeta1**2 + co[(Z1s, P1s)] * zeta1 * W1 + co[(P1s, P1s)] * W1**2 + co[(Zs, Z1s)] * zeta0 * zeta1 + co[(Zs, P1s)] * zeta0 * W1
         + co[(Ps, Z1s)] * W0 * zeta1 + co[(Ps, P1s)] * W0 * W1 + co[(Zs, Zs)] * zeta0**2 + co[(Zs, Ps)] * zeta0 * W0 + co[(Ps, Ps)] * W0**2)
    def cf(m):
        e = Q
        for s_, n_ in zip((W1, Z1, W0, Z0), m):
            if n_:
                e = sp.diff(e, s_, n_) / sp.factorial(n_)
        return e.subs({W1: 0, Z1: 0, W0: 0, Z0: 0})
    cWW = cf((2, 0, 0, 0)); cWZ1 = cf((1, 1, 0, 0))
    m0 = cf((0, 0, 2, 0)); c1 = cf((1, 0, 1, 0)); c2 = cf((0, 0, 1, 1)); c3 = cf((0, 1, 1, 0)); c4 = cf((1, 0, 0, 1))
    dt_ = lambda e: sp.diff(e, t)          # no expansion; a^(n) handled by exact jets at the instant
    Mx = m0 - dt_(c1) / 2; J0 = c2 - dt_(c4); J1 = c3 - c4
    A = cf((0, 2, 0, 0)) - J1**2 / (4 * Mx)
    Bq = cf((0, 1, 0, 1)) - 2 * J0 * J1 / (4 * Mx)
    Cq = cf((0, 0, 0, 2)) - J0**2 / (4 * Mx)
    Bd = dt_(Bq)

    # instant t = 0 with exact rational jets (a(0) = 1, a'(0) = H symbolic, C110 symbolic)
    Hs, q = sp.symbols("H q", real=True)
    def jets(seed):
        rng = random.Random(seed)
        R = lambda lo, hi: sp.Rational(rng.randint(lo, hi), rng.randint(3, 9))
        p = [R(2, 9)] + [R(-9, 9) for _ in range(7)]
        m = [p[0]**2 + R(1, 9)] + [R(-9, 9) for _ in range(7)]          # mu2 > Pd^2 (Hdot > 0 at the instant)
        rep = {}
        for n in range(7, 0, -1):
            rep[sp.diff(PD, t, n)] = p[n]; rep[sp.diff(MU, t, n)] = m[n]
        rep[PD] = p[0]; rep[MU] = m[0]
        return rep, p, m


    import mpmath as mpm
    import numpy as np
    mpm.mp.dps = 120
    Csym = sp.Symbol("C110", real=True)
    summary = {}
    for seed in (1, 2, 3, 4):
        rep, p, m = jets(seed)
        tt = sp.Symbol("tt")
        Pp = sum(p[n] * tt**n / sp.factorial(n) for n in range(8)); Mp = sum(m[n] * tt**n / sp.factorial(n) for n in range(8))
        Hser = Hs + sp.integrate((Mp - Pp**2) / 2, (tt, 0, tt))
        aser = sp.series(sp.exp(sp.integrate(Hser, (tt, 0, tt))), tt, 0, 8).removeO()
        ajet = {sp.diff(A_, t, n): sp.diff(aser, tt, n).subs(tt, 0) for n in range(7, 0, -1)}
        at = lambda E: E.xreplace(ajet).xreplace(rep).xreplace({A_: 1}).xreplace({k: q})
        fG = sp.lambdify((Hs, q, Csym), at(2 * A), "mpmath"); fF = sp.lambdify((Hs, q, Csym), at(-2 * (Cq - Bd / 2) / k**2), "mpmath")
        Hd0 = (m[0] - p[0]**2) / 2
        H0 = mpm.mpf("1e-40"); qUV, qIR, qmid = mpm.mpf("1e10"), mpm.mpf("1e-12"), mpm.mpf(1)
        rows = []
        for Cn in np.concatenate([np.linspace(-3, 3, 601), np.geomspace(1e-3, 0.1, 21), -np.geomspace(1e-3, 0.1, 21)]):
            Cm = mpm.mpf(float(Cn))
            if abs(4 * Cm + 1) < mpm.mpf("1e-6"):
                continue
            gU, fU = fG(H0, qUV, Cm), fF(H0, qUV, Cm); gI, fI = fG(H0, qIR, Cm), fF(H0, qIR, Cm); gM, fM = fG(H0, qmid, Cm), fF(H0, qmid, Cm)
            rows.append((float(Cn), float(fU / gU), float(gU > 0), float(gI > 0), float(fI > 0), float(gM > 0), float(fM > 0)))
        R = np.array(rows)
        healthy = (R[:, 2] > 0) & (R[:, 3] > 0) & (R[:, 4] > 0) & (R[:, 5] > 0) & (R[:, 6] > 0)
        sub = healthy & (R[:, 1] <= 1)
        summary[seed] = dict(Pd=str(p[0]), Hdot=str(Hd0), n=len(R), n_healthy=int(healthy.sum()), min_cs2_UV_healthy=float(R[healthy, 1].min()) if healthy.any() else None,
                             n_subluminal_healthy=int(sub.sum()), C_range_healthy=[float(R[healthy, 0].min()), float(R[healthy, 0].max())] if healthy.any() else None)
        LOGF(f"seed {seed}: Pd = {p[0]}, Hdot = {Hd0}: {len(R)} values of C110 in [-3, 3]; healthy (G_S, F_S > 0 at q = 1e-12, 1, 1e10): {int(healthy.sum())}; "
              f"min c_s^2(UV) over healthy = {summary[seed]['min_cs2_UV_healthy']}; healthy AND c_s^2(UV) <= 1: {int(sub.sum())}")
    return dict(summary=summary, lam=str(lam), wall=time.time() - T0)

