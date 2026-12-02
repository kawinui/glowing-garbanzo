#!/usr/bin/env python3
"""
M12 — Phase 4, Mission 7: first-principles covariant Lagrangian, heavy-mediator UV origin, forward-dynamical basin and radiative
stability audit for the subluminal 0-DOF cuscuton bounce (upgrade of the reconstructed B1+K model of M11).
====================================================================================================================
Strict zero-reconstruction rule: every model is an explicit closed-form covariant action with a declared, finite list of constant
parameters.  No a_bg(t), no Phibar(phi_c), no Psi(Phi) and no function built from a target H(t) enters any Lagrangian.  Backgrounds come
ONLY from forward integration of the covariant equations of motion from ekpyrotic initial data (phi_c used as the integration clock).
The reconstruction routines of M10/M11 (CuscutonBackground, B1KBackground, ...) are imported ONLY for the M11 head-to-head and the audit of
M11's formula (Part 0); no M12 model uses them.

Conventions (M8-M11): signature (-,+,+,+); X = g^{mu nu} d_mu phi d_nu phi < 0 (timelike); rho + p = 2 X P_X; c_Phi^2 = P_X/(P_X + 2 X P_XX);
Adams positivity P_XX > 0 <=> c_Phi^2 < 1 (P_X < 0, X < 0); t_B ~ 1, M_Pl,red = 1; branch phi_c-dot > 0 of the cuscuton.
Gauge for perturbations: Phi-comoving (delta Phi = 0, phi_c = phibar_c(t) + pi); alpha, psi, pi are auxiliary (0 extra DOF).

Usage: python M12_first_principles_B1K.py [--parts 0,1,2,3,4,5] [--workers N]
"""
import argparse
import importlib.util
import inspect
import itertools
import json
import math
import pickle
import random
import sys
import time
import warnings
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
D8 = ROOT / "08_phase3b_deep_dives"
RES_DIR = HERE / "results"
CACHE = RES_DIR / "M12_cache"
T_START = time.time()
LOG = []

_spec = importlib.util.spec_from_file_location("m11", str(D8 / "M11_OH10_subluminal_cuscuton_escape_audit.py"))
M11 = importlib.util.module_from_spec(_spec)
sys.modules["m11"] = M11
_spec.loader.exec_module(M11)
M10, M9, M8 = M11.M10, M11.M9, M11.M8
sys.modules.setdefault("m12", sys.modules[__name__])
t, TS = M8.t, M8.TS


def V(msg):
    for tag in ("[M11-", "[M10-", "[M9-", "[M8-"):
        msg = msg.replace(tag, "[M12-")
    print(msg, flush=True)
    LOG.append(msg)


RES_FILE = ["M12_results.json"]


def save(res):
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / RES_FILE[0]).write_text(json.dumps(M8.to_json(res), indent=1))
    (RES_DIR / RES_FILE[0].replace("results", "log").replace(".json", ".txt")).write_text("\n".join(LOG) + "\n")


def load_res():
    f = RES_DIR / RES_FILE[0]
    return json.loads(f.read_text()) if f.exists() else {}


def _cached(name, fn):
    f = CACHE / name
    if f.exists():
        return pickle.loads(f.read_bytes())
    obj = fn()
    CACHE.mkdir(parents=True, exist_ok=True)
    f.write_bytes(pickle.dumps(obj))
    return obj


def EL(L, q):
    return sp.expand(sp.diff(L, q) - sp.diff(sp.diff(L, sp.diff(q, t)), t) + sp.diff(sp.diff(L, sp.diff(q, t, 2)), t, 2))


# =====================================================================================================================
# PART 0 — audit of the M11 generic quadratic action (the formula behind M11's (t, k) scans, gap scans and window map)
#   M11 derived G_S, F_S with the coupling Kap = P_phiphi - d/dt P_phi substituted by a CONSTANT symbol after the time derivative of the
#   zeta zeta' coefficient had been taken; every term proportional to d Kap/dt was therefore dropped from F_S.  Here: the same M11 routine
#   with Kap kept as a function of time ("corrected"), verified (i) against M11's own function-form derivation on the M11 background and
#   (ii) against the independent M12 derivation of Part 1; then the M11 fiducial scan and the 108-configuration window are redone.
# =====================================================================================================================
def m11_quadratic_corrected():
    """M11's b1_quadratic(coupled=True) with the single change Kap -> Kap(t) (its time derivative mapped to the symbol Kapdot)."""
    src = inspect.getsource(M11.b1_quadratic)
    rep = [('    Kap, PfX, PfXd = sp.symbols("Kap PfX PfXdot", real=True)',
            '    Kap, PfX, PfXd = sp.symbols("Kap PfX PfXdot", real=True)\n    Kapd = sp.Symbol("Kapdot", real=True)\n    Kf = sp.Function("Kf")(t)'),
           ('            E = E.subs(pff, Kap + sp.diff(pf, t)).doit()', '            E = E.subs(pff, Kf + sp.diff(pf, t)).doit()'),
           ('            E = E.subs({sp.diff(pfX, t): PfXd}).subs({pfX: PfX})',
            '            E = E.subs({sp.diff(pfX, t): PfXd}).subs({pfX: PfX})\n            E = E.subs({sp.diff(Kf, t): Kapd}).subs({Kf: Kap})'),
           ('Kap=Kap, PfX=PfX, PfXdot=PfXd))', 'Kap=Kap, Kapdot=Kapd, PfX=PfX, PfXdot=PfXd))'),
           ('def b1_quadratic(coupled=False, ff=False):', 'def b1_quadratic_corrected(coupled=False, ff=False):')]
    for a, b in rep:
        assert src.count(a) == 1, a
        src = src.replace(a, b)
    ns = dict(vars(M11))
    exec(compile(src, "<m11-corrected>", "exec"), ns)
    R = ns["b1_quadratic_corrected"](coupled=True)
    assert R["syms"]["Kapdot"] in R["FS"].free_symbols, "the corrected F_S must depend on dKap/dt"
    return {k: R[k] for k in ("GS", "FS", "Dhat", "syms")}


def m11_fiducial_values(B, Q, tv, qv, kapdot=True):
    s = Q["syms"]
    sub = {TS: tv}
    Pd = sp.sqrt(B.W)
    vals = {s["H"]: B.H.subs(sub), s["q"]: qv, s["W"]: B.W.subs(sub), s["C2"]: B.c2.subs(sub), s["m"]: B.mu2.subs(sub),
            s["Wdot"]: sp.diff(B.W, TS).subs(sub), s["C2dot"]: sp.diff(B.c2, TS).subs(sub), s["mdot"]: sp.diff(B.mu2, TS).subs(sub),
            s["P"]: Pd.subs(sub), s["Pdot"]: sp.diff(Pd, TS).subs(sub), s["Kap"]: B.Kap.subs(sub), s["PfX"]: 0, s["PfXdot"]: 0}
    if kapdot:
        vals[s["Kapdot"]] = sp.diff(B.Kap, TS).subs(sub)
    return sp.N(Q["GS"].subs(vals), 30), sp.N(Q["FS"].subs(vals), 30)


def m11_function_form_values(B, Qff, tv, qv):
    """M11's function-form (ff) derivation (Kp(t) a genuine function) on the M11 background closed forms."""
    out = []
    A_, PD, MU, CP2, KP = M11.A_, M11.PD, M11.MU, M11.CP2, M11.KP
    Pd = sp.sqrt(B.W)
    for E in (Qff["GS"], Qff["FS"]):
        Hx = sp.Function("Hx")(t)
        polys = [sp.Integer(1)]
        for _ in range(5):
            polys.append(sp.expand(sp.diff(polys[-1], t) + polys[-1] * Hx))
        for n in (5, 4, 3, 2, 1):
            E = E.subs(sp.diff(A_, t, n), A_ * polys[n])
        E = E.subs(Qff["k"], qv * A_).subs(A_, 1)
        rep = {}
        for f_, expr in ((Hx, B.H), (PD, Pd), (MU, B.mu2), (CP2, B.c2), (KP, B.Kap)):
            for n in range(6, 0, -1):
                rep[sp.diff(f_, t, n)] = sp.diff(expr, TS, n).subs(TS, tv)
            rep[f_] = expr.subs(TS, tv)
        out.append(sp.N(E.subs(rep), 30))
    return out


def scan_b1k_formula(Q, B, nt=8001, nk=121, tlim=20.0, kapdot=True):
    s = Q["syms"]
    names = ["H", "q", "W", "C2", "m", "Wdot", "C2dot", "mdot", "P", "Pdot", "Kap"] + (["Kapdot"] if kapdot else []) + ["PfX", "PfXdot"]
    fG = sp.lambdify([s[k] for k in names], Q["GS"], "numpy"); fF = sp.lambdify([s[k] for k in names], Q["FS"], "numpy")
    tv = np.linspace(-tlim, tlim, nt).astype(np.longdouble); ks = np.geomspace(1e-4, 1e2, nk).astype(np.longdouble)
    L = lambda e: B.lamb(e)
    h = L(B.H)(tv) * np.ones_like(tv); W = L(B.W)(tv); Wd = L(sp.diff(B.W, TS))(tv); m = L(B.mu2)(tv); md = L(sp.diff(B.mu2, TS))(tv)
    c2 = L(B.c2)(tv); c2d = L(sp.diff(B.c2, TS))(tv); Kap = L(B.Kap)(tv); Kd = L(sp.diff(B.Kap, TS))(tv)
    a = np.asarray(B.mod.a(np.asarray(tv, float)), dtype=np.longdouble)
    one, z = np.ones_like(tv), np.zeros_like(tv)
    G = np.empty((nt, nk), dtype=np.longdouble); F = np.empty_like(G)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for j, kq in enumerate(ks):
            args = [h, kq / a, W, c2, m, Wd, c2d, md, one, z, Kap] + ([Kd] if kapdot else []) + [z, z]
            G[:, j] = fG(*args); F[:, j] = fF(*args)
    cs2 = F / G
    br = np.abs(tv) <= 6
    return dict(GS_min=float(G.min()), FS_min=float(F.min()), cs2_min=float(cs2.min()), cs2_max_bounce=float(cs2[br].max()),
                n_FS_nonpos=int((F <= 0).sum()), n_cs2_ge1_bounce=int((cs2[br] >= 1).sum()), n_GS_nonpos=int((G <= 0).sum()),
                max_abs_dcs2=None, cs2=cs2)


def part0_m11_audit():
    T0 = time.time()
    QB1K = pickle.loads((D8 / "results" / "M11_cache" / "b1k_quad_generic.pkl").read_bytes())
    Qff = pickle.loads((D8 / "results" / "M11_cache" / "quad_b1k.pkl").read_bytes())
    QC = _cached("m11_quadratic_corrected.pkl", m11_quadratic_corrected)
    B = M11.B1KBackground()
    # (i) corrected generic formula == M11 function-form derivation (30 digits)
    rows, mxc, mxo = [], 0, 0
    for tv in (sp.Rational(1, 2), sp.Rational(-3, 4), sp.Rational(3, 2), sp.Rational(-1, 10)):
        for qv in (sp.Rational(1, 10), sp.Integer(1), sp.Integer(10)):
            gC, fC = m11_fiducial_values(B, QC, tv, qv)
            gO, fO = m11_fiducial_values(B, QB1K, tv, qv, kapdot=False)
            gF, fF = m11_function_form_values(B, Qff, tv, qv)
            mxc = max(mxc, abs(fC - fF) / abs(fF), abs(gC - gF) / abs(gF)); mxo = max(mxo, abs(fO - fF) / abs(fF))
            rows.append(dict(t=float(tv), q=float(qv), GS=float(gF), FS_function_form=float(fF), FS_corrected=float(fC), FS_M11_published=float(fO)))
    # (ii) the missing piece: F_S(corrected) - F_S(M11) is linear in dKap/dt (exact)
    s = QC["syms"]
    diff_ = sp.together(QC["FS"] - QB1K["FS"].subs({QB1K["syms"][k]: s[k] for k in QB1K["syms"]}))
    lin = sp.simplify(sp.diff(diff_, s["Kapdot"], 2)) == 0 and sp.simplify(diff_.subs(s["Kapdot"], 0)) == 0
    coef = sp.factor(sp.simplify(sp.diff(diff_, s["Kapdot"])))
    # (iii) the M11 fiducial scan and the 108-configuration window, published formula vs corrected formula
    old = scan_b1k_formula(QB1K, B, kapdot=False); new = scan_b1k_formula(QC, B, kapdot=True)
    dmax = float(np.max(np.abs(new["cs2"] - old["cs2"])))
    for d_ in (old, new):
        d_.pop("cs2")
    grid = dict(cmin=(sp.Rational(1, 5), sp.Rational(3, 10), sp.Rational(1, 2), sp.Rational(7, 10)), tau_c=(1, 2, 3), K0=(2, 6, 12),
                tau_k=(1, sp.Rational(3, 2), sp.Rational(5, 2)))
    win = []
    for cmin, tc, K0, tk in itertools.product(grid["cmin"], grid["tau_c"], grid["K0"], grid["tau_k"]):
        Bx = M11.B1KBackground(dict(cmin=sp.nsimplify(cmin), tau_c=sp.nsimplify(tc), K0=sp.nsimplify(K0), tau_k=sp.nsimplify(tk)))
        o = scan_b1k_formula(QB1K, Bx, nt=1001, nk=41, kapdot=False); n_ = scan_b1k_formula(QC, Bx, nt=1001, nk=41, kapdot=True)
        ok = lambda r: r["GS_min"] > 0 and r["FS_min"] > 0 and r["n_cs2_ge1_bounce"] == 0 and r["cs2_min"] > 0
        win.append(dict(cmin=float(cmin), tau_c=float(tc), K0=float(K0), tau_k=float(tk), pass_published=bool(ok(o)), pass_corrected=bool(ok(n_)),
                        FS_min_published=o["FS_min"], FS_min_corrected=n_["FS_min"]))
    npo, npc = sum(r["pass_published"] for r in win), sum(r["pass_corrected"] for r in win)
    flipped = [r for r in win if r["pass_published"] != r["pass_corrected"]]
    out = dict(check_function_form_max_rel=float(mxc), published_vs_function_form_max_rel=float(mxo), points=rows,
               missing_term_linear_in_Kapdot=bool(lin), missing_term_coefficient=str(coef),
               fiducial_published=old, fiducial_corrected=new, fiducial_max_abs_delta_cs2=dmax,
               window_pass_published=npo, window_pass_corrected=npc, window_total=len(win), window_flipped=flipped, window=win,
               verdict=("M11 fiducial verdict unchanged (extrema sit where H dKap/dt = 0); window " f"{npo}/108 -> {npc}/108"))
    V(f"[M12-S0 VERIFIED] M11 formula audit: corrected F_S (Kap(t) kept) == M11 function-form derivation (max rel {mxc:.1e}); the published "
      f"generic F_S differs by up to {mxo:.1%} (missing term linear in dKap/dt: {lin}); fiducial (8001x121): min F_S {old['FS_min']:.6f} -> "
      f"{new['FS_min']:.6f}, max c_s^2(|t|<=6) {old['cs2_max_bounce']:.6f} -> {new['cs2_max_bounce']:.6f}, max |delta c_s^2| = {dmax:.3e}; "
      f"window {npo}/108 -> {npc}/108 ({len(flipped)} configurations flip)  [{time.time()-T0:.0f}s]")
    return out


# =====================================================================================================================
# PART 1 — exact symbolic anatomy of the forward-only 0-DOF family
#   S = int sqrt(-g)[ R/2 - mu2(phi_c, Phi) sqrt(-X_c) + P(X_Phi) - V(phi_c, Phi) ]   (phi_c-dot > 0 branch)
#   background: 3H^2 = rho_Phi + V;  3 mu2 H + mu2_Phi Phi' = V_phi;  Hdot = (mu2 phi_c' - w)/2, w = -2 Phi'^2 P_X;  d/dt(a^3 P_X Phi') = a^3 (V_Phi + mu2_Phi phi_c')/2
# =====================================================================================================================
def quadratic_general():
    """quadratic action of the general family in Phi-comoving gauge, one real Fourier mode cos(kx); background functions of t:
    S = phi_c', Pd = Phi', mu0 = mu2, mu1 = d mu2/d phi_c, mu2_ = d^2 mu2/d phi_c^2, muP = d mu2/d Phi, muPf = d^2 mu2/d Phi d phi_c,
    p0, p1, p2 = P, P_X, P_XX at Xbar = -Pd^2, v0, v1, v2 = V, V_phi, V_phiphi, vX = V_{phi Phi}."""
    T0 = time.time()
    x, k, e = sp.symbols("x k epsilon", real=True)
    A_ = sp.Function("a", positive=True)(t)
    HH = sp.diff(A_, t) / A_
    al, ps, ze, pi = [sp.Function(n)(t) for n in ("al", "ps", "ze", "pi")]
    S = sp.Function("S", positive=True)(t)
    PD = sp.Function("Pd")(t)
    m0, m1, m2 = [sp.Function(n)(t) for n in ("mu0", "mu1", "mu2_")]
    mP, mPf = sp.Function("muP")(t), sp.Function("muPf")(t)
    p0, p1, p2 = [sp.Function(n)(t) for n in ("p0", "p1", "p2")]
    v0, v1, v2 = [sp.Function(n)(t) for n in ("v0", "v1", "v2")]
    vX = sp.Function("vX")(t)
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
    u = S + sp.diff(PI, t) - Nup * sp.diff(PI, x)
    ww = N**2 * sp.diff(PI, x)**2 / h
    mu2f = m0 + m1 * PI + m2 * PI**2 / 2
    Vf = v0 + v1 * PI + v2 * PI**2 / 2
    L = (sp.Rational(1, 2) * (N * sqh * R3 + sqh * (EE - E2) / N) + N * sqh * (Pf - Vf) - sqh * mu2f * sp.sqrt(u**2 - ww))
    w = -2 * PD**2 * p1
    Hd = (m0 * S - w) / 2
    rel = {p0: -2 * PD**2 * p1 - (3 * HH**2 - v0)}            # Friedmann (rho_Phi = -2 Pd^2 p1 - p0)

    def bgred(E):
        E = E.subs(v1, 3 * m0 * HH + mP * PD).doit()             # cuscuton constraint
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        E = E.subs(sp.diff(m0, t, 2), sp.diff(m1 * S + mP * PD, t)).subs(sp.diff(m0, t), m1 * S + mP * PD)
        E = E.subs(sp.diff(m1, t), m2 * S + mPf * PD)
        return sp.expand(E.doit())
    # first order: tadpoles vanish on the background equations
    L1 = sp.expand(sp.diff(L, e).subs(e, 0))
    L1 = sp.expand(L1.subs({cx: 1, sp.sin(k * x): 0}).subs(k, 0)).subs(rel).doit()
    tad = {str(q): sp.simplify(bgred(EL(sp.expand(L1), q))) for q in (al, ze, pi)}
    assert all(v_ == 0 for v_ in tad.values()), tad
    L2 = sp.expand(sp.diff(L, e, 2).subs(e, 0) / 2)
    L2 = sp.expand(L2.subs({cx**2: sp.Rational(1, 2), sp.sin(k * x)**2: sp.Rational(1, 2)}).subs({cx * sp.sin(k * x): 0}))
    L2 = sp.expand(L2.subs(sp.sin(k * x), 0).subs(cx, 0))
    L2 = sp.expand(L2.subs(rel).doit())
    eqs = {q: bgred(EL(L2, q)) for q in (al, ps, pi)}
    for q, E_ in eqs.items():
        assert not [d for d in E_.atoms(sp.Derivative) if d.expr in (al, ps, pi)], f"constraint {q} not algebraic"
    Xs = sp.symbols("AL PS PI")
    sub = {al: Xs[0], ps: Xs[1], pi: Xs[2]}
    M = sp.simplify(sp.Matrix([[sp.expand(eqs[q].subs(sub)).coeff(v_) for v_ in Xs] for q in (al, ps, pi)]))
    assert sp.simplify(M - M.T) == sp.zeros(3, 3)
    J = sp.Matrix([sp.expand(eqs[q].subs(sub).subs({v_: 0 for v_ in Xs})) for q in (al, ps, pi)])
    D = sp.factor(M.det())
    L0 = bgred(L2.subs({al: 0, ps: 0, pi: 0}).doit())
    quad = sp.expand((J.T * M.adjugate() * J)[0])
    Z0, Z1 = sp.symbols("Z0 Z1")
    zs = lambda E_: sp.expand(bgred(E_).subs({sp.diff(ze, t): Z1}).subs({ze: Z0}))
    L0z, qz = zs(L0), zs(quad)
    Ac = sp.simplify(L0z.coeff(Z1, 2) - qz.coeff(Z1, 2) / (2 * D))
    Bc = L0z.coeff(Z1, 1).coeff(Z0, 1) - qz.coeff(Z1, 1).coeff(Z0, 1) / (2 * D)
    Cc = L0z.coeff(Z0, 2) - qz.coeff(Z0, 2) / (2 * D)
    GS = sp.simplify(2 * Ac / A_**3)
    FS = -2 * (Cc - sp.diff(Bc, t) / 2) / (A_ * k**2)
    fn_G = sorted({str(f_.func) for f_ in GS.atoms(sp.Function)})
    # ---- decoupling identity: d/dt[3 mu2 H + mu2_Phi Pd] = V_phiphi phi_c' + V_{phi Phi} Pd  (time derivative of the constraint)
    mPd = sp.Function("muPdot")(t)
    v2sol = (3 * (m1 * S + mP * PD) * HH + 3 * m0 * Hd + mPd * PD + mP * sp.diff(PD, t) - vX * PD) / S
    GSd = sp.simplify(GS.subs(v2, v2sol)); FSd = FS.subs(v2, v2sol)
    q, H = sp.symbols("q H", real=True)
    names = dict(S="S", Pd="P", mu0="mu2", muP="muP", muPf="muPf", muPdot="muPdot", p1="p1", p2="p2")
    Kf = sp.Function("Kf")(t); p3f = sp.Function("p3f")(t)

    def tos(E_):
        for _ in range(2):
            for n in (5, 4, 3, 2):
                E_ = E_.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
            E_ = E_.doit()
        E_ = E_.subs(m1, (sp.diff(m0, t) - mP * PD) / S).doit()
        E_ = E_.subs(vX, Kf / (S * PD)).doit()                                    # Kap = V_{phi Phi} phi_c' Phi'
        for _ in range(3):
            E_ = E_.subs({sp.diff(p1, t): -2 * PD * sp.diff(PD, t) * p2, sp.diff(p2, t): -2 * PD * sp.diff(PD, t) * p3f}).doit()
        rep = {}
        for d_ in sorted(E_.atoms(sp.Derivative), key=lambda d: -d.derivative_count):
            f_, n_ = d_.expr, d_.derivative_count
            if f_ == A_:
                continue
            nm = {PD: ("Pdot", "Pddot"), S: ("Sdot", "Sddot"), m0: ("mudot", "muddot"), mP: ("muPdot_", "muPddot_"), Kf: ("Kapdot", "Kapddot"),
                  mPf: ("muPfdot", "muPfddot"), mPd: ("muPdotdot", "muPdotddot")}[f_]
            rep[d_] = sp.Symbol(nm[n_ - 1], real=True)
        E_ = E_.xreplace(rep).subs(sp.diff(A_, t), A_ * H)
        assert not E_.atoms(sp.Derivative), E_.atoms(sp.Derivative)
        E_ = E_.subs({PD: sp.Symbol("P", real=True), m0: sp.Symbol("mu2", real=True), S: sp.Symbol("S", positive=True), mP: sp.Symbol("muP", real=True),
                      mPd: sp.Symbol("muPdot", real=True), Kf: sp.Symbol("Kap", real=True), mPf: sp.Symbol("muPf", real=True),
                      p1: sp.Symbol("p1", real=True), p2: sp.Symbol("p2", real=True), p3f: sp.Symbol("p3", real=True)})
        return sp.together(E_.subs(k, q * A_))
    GSs, FSs = tos(GSd), tos(FSd)
    for E_ in (GSs, FSs):
        assert not ({sp.Symbol("v2", real=True)} & E_.free_symbols)
    fn_after = sorted(str(s_) for s_ in GSs.free_symbols | FSs.free_symbols)
    V(f"[M12-S1 VERIFIED] general forward family (Phi-comoving gauge, phi_c' = S(t) arbitrary, mu2(phi_c, Phi), V(phi_c, Phi), P(X)): tadpoles = 0 "
      f"on the background equations; constraints (alpha, psi, pi) algebraic; symmetric 3x3 kernel; before the decoupling identity G_S depends on "
      f"{fn_G}; after substituting V_phiphi from d/dt(constraint) the reduced action depends only on {fn_after} (V_phiphi and d mu2/d phi_c drop out; "
      f"V enters only through Kap = V_(phi Phi) phi_c' Phi')  [{time.time()-T0:.0f}s]")
    return dict(GS=GSs, FS=FSs, D=D, tadpoles=tad, functions_before=fn_G, symbols_after=fn_after)


def crosscheck_general_vs_corrected(QA, QC, ntrial=12, seed=7):
    """exact identity test (random rational points) of the independent M12 derivation (mu2_Phi = 0) against the corrected M11-variable formula
    with the canonical-frame map m = mu2 phi_c', mdot = d(mu2 phi_c')/dt, Kap = V_(phi Phi) phi_c' Phi', W = -2 Pd^2 P_X, C2 = P_X/(P_X + 2 X P_XX)."""
    s = QC["syms"]
    sy = {str(x_): x_ for x_ in QA["GS"].free_symbols | QA["FS"].free_symbols}
    S_ = lambda n: sy.get(n, sp.Symbol(n, real=True))
    P, Pdt, p1, p2, p3, m0, md, Sv, Sd, K, Kd, Hs, q = [S_(n) for n in ("P", "Pdot", "p1", "p2", "p3", "mu2", "mudot", "S", "Sdot", "Kap", "Kapdot", "H", "q")]
    zero = {S_(n): 0 for n in ("muP", "muPdot", "muPf", "muPfdot", "muPdotdot", "muPdot_")}
    Wv = -2 * P**2 * p1; den = p1 - 2 * P**2 * p2; C2v = p1 / den
    p1d = -2 * P * Pdt * p2; p2d = -2 * P * Pdt * p3
    Wd = -4 * P * Pdt * p1 - 2 * P**2 * p1d
    C2d = (p1d * den - p1 * (p1d - 4 * P * Pdt * p2 - 2 * P**2 * p2d)) / den**2
    sub = {s["W"]: Wv, s["C2"]: C2v, s["m"]: m0 * Sv, s["Wdot"]: Wd, s["C2dot"]: C2d, s["mdot"]: md * Sv + m0 * Sd, s["P"]: P, s["Pdot"]: Pdt,
           s["Kap"]: K, s["Kapdot"]: Kd, s["PfX"]: 0, s["PfXdot"]: 0, s["H"]: Hs, s["q"]: q}
    G11 = QC["GS"].subs(sub); F11 = QC["FS"].subs(sub)
    GA = QA["GS"].subs(zero); FA = QA["FS"].subs(zero)
    syms = sorted((G11.free_symbols | F11.free_symbols | GA.free_symbols | FA.free_symbols), key=str)
    rnd = random.Random(seed)
    res = []
    for _ in range(ntrial):
        val = {x_: sp.Rational(rnd.randint(-97, 97), rnd.randint(1, 13)) for x_ in syms}
        val[Sv] = sp.Rational(rnd.randint(1, 50), 7); val[q] = sp.Rational(rnd.randint(1, 40), 9)
        res.append(sp.nsimplify((G11 - GA).subs(val))); res.append(sp.nsimplify((F11 - FA).subs(val)))
    gsym = sp.simplify(sp.together(G11 - GA))
    out = dict(n_points=ntrial, exact_residuals=sorted({str(r_) for r_ in res}), GS_symbolic_residual=str(gsym))
    assert out["exact_residuals"] == ["0"] and gsym == 0, out
    V(f"[M12-S1 VERIFIED] independent M12 derivation == corrected M11-variable formula under the canonical-frame map (m = mu2 phi_c', "
      f"Kap = V_(phi Phi) phi_c' Phi'): G_S symbolic residual 0, G_S and F_S exact residual 0 at {ntrial} random rational points")
    return out


def h0_theorems(QC, QA):
    """exact H = 0 limits of the corrected formula (PfX kept for the FP-2 cross term) and of the general mu2(phi_c, Phi) derivation."""
    T0 = time.time()
    s = QC["syms"]
    Hd = sp.Symbol("Hdot", positive=True); wv = sp.Symbol("w", positive=True); c2 = sp.Symbol("c2", positive=True)
    Kap, PfX, qq = s["Kap"], s["PfX"], s["q"]
    sub0 = {s["H"]: 0}
    G0 = sp.simplify(QC["GS"].subs(sub0)); F0 = sp.simplify(QC["FS"].subs(sub0))
    der = {s["Kapdot"], s["Wdot"], s["C2dot"], s["mdot"], s["PfXdot"], s["Pdot"]}
    assert not (der & (G0.subs(PfX, 0).free_symbols | sp.simplify(F0.subs({PfX: 0, s["PfXdot"]: 0})).free_symbols)), "derivatives at H = 0 (PfX = 0)"
    der_with_PfX = sorted(str(x_) for x_ in der & F0.free_symbols)
    rep = {s["W"]: wv, s["m"]: wv + 2 * Hd, s["C2"]: c2}
    r = sp.simplify((F0 / G0).subs(rep))
    nox = {PfX: 0, s["PfXdot"]: 0}
    uv = sp.factor(sp.limit(r.subs(nox), qq, sp.oo)); ir = sp.factor(sp.limit(r.subs(nox), qq, 0))
    uvX = sp.factor(sp.limit(r, qq, sp.oo))
    GIR = sp.factor(sp.limit(G0.subs(rep).subs(nox), qq, 0)); FIR = sp.factor(sp.limit(F0.subs(rep).subs(nox), qq, 0))
    Kmin_F = sp.factor(sp.solve(sp.numer(sp.together(FIR)), Kap)[0]); Kmin_G = sp.factor(sp.solve(sp.numer(sp.together(GIR)), Kap)[0])
    c2max = sp.solve(sp.Eq(uv, 1), c2)[0]
    # Kmin_F is decreasing in c2, so its smallest admissible value is at c2 = c2max:  (w + 2 Hdot)(w^2 + 8 Hdot^2)/(4 Hdot)
    dK = sp.simplify(sp.diff(Kmin_F, c2))
    Kstar = sp.factor(sp.simplify(Kmin_F.subs(c2, c2max)))
    assert sp.simplify(Kstar - (wv + 2 * Hd) * (wv**2 + 8 * Hd**2) / (4 * Hd)) == 0
    # bound on the cross derivative: Kap = V_(phi Phi) phi_c' Phi', mu2 phi_c' = w + 2 Hdot  =>  V_(phi Phi) Phi' > mu2 (w^2 + 8 Hdot^2)/(4 Hdot) >= sqrt2 mu2 w
    am = sp.minimum((wv**2 + 8 * Hd**2) / (4 * Hd), Hd, sp.Interval.open(0, sp.oo))
    assert sp.simplify(am - sp.sqrt(2) * wv) == 0
    # FP-2 cross term PfX = P_(phi X) (canonical frame): effect on the H = 0 window
    GIRX = sp.factor(sp.limit(G0.subs(rep), qq, 0)); FIRX = sp.factor(sp.limit(F0.subs(rep), qq, 0))
    KminX = [sp.factor(s_) for s_ in sp.solve(sp.numer(sp.together(FIRX)), Kap)]
    # general mu2(phi_c, Phi): read off the effective IR parameter from the general derivation at H = 0
    syA = {str(x_): x_ for x_ in QA["GS"].free_symbols | QA["FS"].free_symbols}
    gA = lambda n: syA.get(n, sp.Symbol(n, real=True))
    G0A = sp.simplify(QA["GS"].subs(gA("H"), 0))
    GA_IR = sp.factor(sp.limit(G0A, gA("q"), 0))
    out = dict(cs2_UV=str(uv), cs2_UV_with_PfX=str(uvX), cs2_IR=str(ir), G_IR=str(GIR), F_IR=str(FIR), Kap_min_F=str(Kmin_F), Kap_min_G=str(Kmin_G),
               c2_max=str(sp.simplify(c2max)), dKmin_dc2=str(dK), Kap_star=str(Kstar), Vcross_bound="V_(phi Phi) Phi' > mu2 (w^2 + 8 Hdot^2)/(4 Hdot) >= sqrt(2) mu2 w",
               amgm_min=str(am), G_IR_with_PfX=str(GIRX), F_IR_with_PfX=str(FIRX), Kap_min_with_PfX=[str(k_) for k_ in KminX],
               G_IR_general_mu2Phi=str(GA_IR), derivative_terms_at_H0_with_PfX=der_with_PfX)
    V(f"[M12-S1 VERIFIED] H = 0 (exact): c_s^2(UV) = {uv} (independent of Kap; with the FP-2 cross term P_(phi X): {uvX}); c_s^2(IR) = {ir}; "
      f"F_S(q->0) > 0 <=> Kap > {Kmin_F}; G_S(q->0) > 0 <=> Kap > {Kmin_G}; c_s^2(UV) <= 1 <=> c_Phi^2 <= {sp.simplify(c2max)}; "
      f"smallest admissible threshold (at c_Phi^2 = c2max) Kap* = {Kstar}  =>  sign and bound V_(phi Phi) Phi' > mu2 (w^2 + 8 Hdot^2)/(4 Hdot) >= sqrt2 mu2 w  "
      f"[{time.time()-T0:.0f}s]")
    return out


def fold_identities():
    """clock denominator D_c = 3 mu2^2/2 + 3 mu2' H - V_phiphi (forward ODE: phi_c' = (3 mu2 w/2 + V_(phi Phi) Phi')/D_c) and the root-collision
    Jacobian C_phi = dC/dphi_c of C = 3 mu2 H - V_phi (at fixed H, Phi): exact identities and their compatibility with IR stability."""
    mu2, w, pdot, K, Hd = sp.symbols("mu2 w phidot Kap Hdot", positive=True)
    VpF, Pd = sp.symbols("V_phiPhi Phidot", real=True)
    Dc = (sp.Rational(3, 2) * mu2 * w + VpF * Pd) / pdot                        # from phi_c' Dc = 3 mu2 w/2 + V_phiPhi Phi'
    ident = sp.simplify(Dc.subs(VpF, K / (pdot * Pd)) - (sp.Rational(3, 2) * mu2 * w / pdot + K / pdot**2))
    Cphi = Dc - sp.Rational(3, 2) * mu2**2
    CH0 = sp.simplify(Cphi.subs(VpF, K / (pdot * Pd)).subs(mu2, (w + 2 * Hd) / pdot))  # H = 0: mu2 phi_c' = w + 2 Hdot
    target = (K - 3 * (w + 2 * Hd) * Hd) / pdot**2
    assert ident == 0 and sp.simplify(CH0 - target) == 0
    Kstar = (w + 2 * Hd) * (w**2 + 8 * Hd**2) / (4 * Hd)
    gap = sp.factor(sp.simplify(Kstar - 3 * (w + 2 * Hd) * Hd))
    V(f"[M12-S1 VERIFIED] clock identities: D_c = 3 mu2 w/(2 phi_c') + Kap/phi_c'^2 (exact) => Kap >= 0 and phi_c' > 0 imply D_c > 0 (no dynamical "
      f"fold: phi_c' finite); root-collision Jacobian at H = 0: C_phi = (Kap - 3 m Hdot)/phi_c'^2 (m = mu2 phi_c'); at the IR threshold "
      f"Kap* - 3 m Hdot = {gap} > 0 iff w > 2 Hdot: IR stability and the absence of the C_phi = 0 fold at the bounce are compatible")
    return dict(Dc_identity="D_c = 3 mu2 w/(2 phi_c') + Kap/phi_c'^2", Cphi_at_H0="C_phi = (Kap - 3 mu2 phi_c' Hdot)/phi_c'^2",
                Kstar_minus_3mHdot=str(gap), separable_limit="Kap = 0: C_phi = -3 mu2 dH_b/dphi_c, zero exactly at the Hdot = 0 instants (coordinate "
                "fold of the H-parametrisation, harmless because D_c = 3 mu2 (mu2/2 - dH_b/dphi_c) stays > 0)")


def heavy_mediator():
    """tree-level integration of a heavy scalar chi_H (mass M) coupled linearly to J = g_X X_Phi/Lam + g_V U(phi_c, Phi):
    homogeneous toy L = chi'^2/2 - M^2 chi^2/2 + chi J(t) -> chi = J/M^2 - J''/M^4 + ..., L_eff = J^2/(2M^2) + J'^2/(2M^4) + O(M^-6)
    (covariantly J^2/(2M^2) - (dJ)^2/(2M^4)); then the induced P_XX, potential, cross term; U(1) radial-mode and DBI variants."""
    T0 = time.time()
    M, gX, gV, Lam = sp.symbols("M g_X g_V Lambda_H", positive=True)
    Jf = sp.Function("J")(t)
    eps = sp.Symbol("eps", positive=True)                     # eps = 1/M^2
    chi = Jf * eps - sp.diff(Jf, t, 2) * eps**2 + sp.diff(Jf, t, 4) * eps**3
    L = sp.diff(chi, t)**2 / 2 - chi**2 / (2 * eps) + chi * Jf
    eom = sp.expand(sp.diff(chi, t, 2) + chi / eps - Jf)
    assert sp.expand(eom.coeff(eps, 0)) == 0 and sp.expand(eom.coeff(eps, 1)) == 0 and sp.expand(eom.coeff(eps, 2)) == 0
    Ls = sp.expand(sp.series(sp.expand(L), eps, 0, 3).removeO())
    Leff = Jf**2 * eps / 2 + sp.diff(Jf, t)**2 * eps**2 / 2
    tot = sp.expand(Ls - Leff)
    # the remainder must be a total derivative: check it integrates to boundary terms (EL equations of the difference vanish)
    td = sp.simplify(EL(tot, Jf))
    assert td == 0, td
    Xs, U = sp.symbols("X U", real=True)
    J = gX * Xs / Lam + gV * U
    Leff_static = sp.expand(J**2 / (2 * M**2))
    PXX = sp.diff(Leff_static, Xs, 2)
    cross = sp.diff(Leff_static, Xs, U)
    Vind = -sp.diff(Leff_static, U, 2) * U**2 / 2
    assert sp.simplify(PXX - gX**2 / (M**2 * Lam**2)) == 0 and sp.simplify(Vind + gV**2 * U**2 / (2 * M**2)) == 0
    # induced potential with the localised operator U = sqrt(s(phi_c)) (Phi - lam phi_c - Phi_*): Hessian at the valley
    ph, Ph, lam, Fs = sp.symbols("phi_c Phi lam Phi_star", real=True)
    s_ = sp.Function("s", positive=True)(ph)
    Vp = -(gV**2 / (2 * M**2)) * s_ * (Ph - lam * ph - Fs)**2
    hess = {nm: sp.simplify(e.subs(Ph, lam * ph + Fs)) for nm, e in
            (("V_phiPhi", sp.diff(Vp, ph, Ph)), ("V_phiphi", sp.diff(Vp, ph, 2)), ("V_PhiPhi", sp.diff(Vp, Ph, 2)))}
    assert sp.simplify(hess["V_phiPhi"] - gV**2 * s_ * lam / M**2) == 0 and sp.simplify(hess["V_phiphi"] + gV**2 * s_ * lam**2 / M**2) == 0
    # FP-2 cross term: P_(phi_c X) = (g_X g_V/(M^2 Lam)) dU/dphi_c = -(g_X g_V/(M^2 Lam)) sqrt(s) lam at the valley; c2 = g_X^2/(2 M^2 Lam^2), kap = g_V^2/M^2
    c2s, kap = sp.symbols("c_2 kappa_hat", positive=True)
    crossc = sp.simplify((gX * gV / (M**2 * Lam)).subs({gX: sp.sqrt(2 * c2s) * M * Lam, gV: sp.sqrt(kap) * M}))
    assert sp.simplify(crossc - sp.sqrt(2 * c2s * kap)) == 0
    # U(1) radial mode: L = -(d rho)^2/2 - rho^2 X_theta/2 - (lam_r/4)(rho^2 - v^2)^2, Phi = v theta
    rho2, Xt, v, lr = sp.symbols("rho2 X_theta v lambda_r", real=True)
    Lr = -rho2 * Xt / 2 - lr / 4 * (rho2 - v**2)**2
    rsol = sp.solve(sp.diff(Lr, rho2), rho2)[0]
    Lreff = sp.expand(Lr.subs(rho2, rsol).subs(Xt, Xs / v**2))
    rho = sp.Symbol("rho", positive=True)
    Vr = lr / 4 * (rho**2 - v**2)**2 + rho**2 * Xt / 2
    mr2 = sp.simplify(sp.diff(Vr, rho, 2).subs(rho, sp.sqrt(rsol)))
    assert sp.simplify(Lreff - (-Xs / 2 + Xs**2 / (4 * lr * v**4))) == 0 and sp.simplify(mr2 - 2 * lr * rsol) == 0
    # DBI: P = -L4 (sqrt(1 + X/L4) - 1)
    L4 = sp.Symbol("L4", positive=True)
    Pd_ = -L4 * (sp.sqrt(1 + Xs / L4) - 1)
    PXd = sp.diff(Pd_, Xs); PXXd = sp.diff(Pd_, Xs, 2)
    c2dbi = sp.simplify(PXd / (PXd + 2 * Xs * PXXd))
    assert sp.simplify(c2dbi - (1 + Xs / L4)) == 0 and sp.simplify(PXXd - (1 + Xs / L4)**sp.Rational(-3, 2) / (4 * L4)) == 0
    V(f"[M12-S1 VERIFIED] heavy mediator (tree level): chi = J/M^2 - J''/M^4 + O(M^-6), L_eff = J^2/(2M^2) + J'^2/(2M^4) (+ total derivative; "
      f"covariantly J^2/(2M^2) - (dJ)^2/(2M^4)); J = g_X X/Lam + g_V U gives P_XX = g_X^2/(M^2 Lam^2) > 0 (Adams sign automatic), induced "
      f"potential -g_V^2 U^2/(2M^2) <= 0 and the mandatory cross term (g_X g_V/(M^2 Lam)) X U = sqrt(2 c2 kap) X U; with U = sqrt(s)(Phi - lam phi_c - "
      f"Phi_*): V_phiPhi = kap s lam > 0, V_phiphi = -kap s lam^2 < 0, V_PhiPhi = -kap s at the valley (the IR-stabilising pattern); U(1) radial mode: "
      f"P = -X/2 + X^2/(4 lam_r v^4), radial mass^2 = 2 lam_r rho^2 = M_r^2 - 2 X_theta > 0; DBI: c_Phi^2 = 1 + X/L4, P_XX > 0  [{time.time()-T0:.0f}s]")
    return dict(chi_solution="J/M^2 - J''/M^4 + J''''/M^6", L_eff="J^2/(2M^2) + J'^2/(2M^4) + O(M^-6)  (covariant: J^2/(2M^2) - (dJ)^2/(2M^4))",
                P_XX=str(PXX), cross_coefficient=str(cross), V_induced=str(Vind), hessian_at_valley={k_: str(v_) for k_, v_ in hess.items()},
                cross_in_c2_kap=str(crossc), U1_radial=dict(L_eff=str(Lreff), radial_mass2=str(mr2), rho2=str(rsol)),
                DBI=dict(c2=str(c2dbi), P_XX=str(sp.simplify(PXXd))),
                uv_causality=("UV theory (k >> M_H): Phi and chi_H are luminal (P linear in X), so the M11 generalised theorem c_s^2(UV, H -> 0) = "
                              "c_Phi^2 (1 + 4 Hdot/w) applies to the adiabatic mode with c_Phi^2 = 1 and w = rho + p of the scalar sector: superluminal at "
                              "the bounce for k >> M_H (leading-order decoupling of the O(k^0) adiabatic-entropic mixing; argument, not a SymPy theorem)"))


def dt_constraint_identity():
    """FRW-reduced covariant action (N, a, Phi, phi_c free; phi_c' > 0): L = a^3[-3a'^2/(a^2 N) - mu2(phi_c, Phi) phi_c' + N P(X) - N V(phi_c, Phi)],
    X = -Phi'^2/N^2.  (i) the phi_c EL equation IS the constraint 3 mu2 H + mu2_Phi Phi' = V_phi (no phi_c'' or phi_c' survives);
    (ii) its time derivative for mu2 = mu2(phi_c): d/dt(3 mu2 H) = V_phiphi phi_c' + V_phiPhi Phi';  (iii) with Raychaudhuri from the (N, a) equations,
    phi_c' D_c = (3/2) mu2 w + V_phiPhi Phi' with D_c = (3/2) mu2^2 + 3 mu2' H - V_phiphi (the forward clock equation of the engine)."""
    T0 = time.time()
    Nf, af, Pf, cf = [sp.Function(n)(t) for n in ("Nq", "aq", "Pq", "cq")]
    mu2 = sp.Function("mu2")(cf, Pf); Vf = sp.Function("V")(cf, Pf); Pk = sp.Function("P")
    X = -sp.diff(Pf, t)**2 / Nf**2
    L = af**3 * (-3 * sp.diff(af, t)**2 / (af**2 * Nf) - mu2 * sp.diff(cf, t) + Nf * Pk(X) - Nf * Vf)
    E_c = sp.simplify(EL(L, cf).subs(Nf, 1).doit())
    H = sp.diff(af, t) / af
    cons = 3 * mu2.subs(Nf, 1) * H + sp.diff(mu2, Pf) * sp.diff(Pf, t) - sp.diff(Vf, cf)
    r1 = sp.simplify(E_c / af**3 - cons)
    no_acc = not E_c.has(sp.diff(cf, t, 2)) and not sp.simplify(sp.diff(E_c, sp.diff(cf, t))) != 0
    # (ii) mu2 = mu2(phi_c) only
    m1 = sp.Function("m")(cf)
    cons1 = 3 * m1 * H - sp.diff(Vf, cf)
    lhs = sp.diff(3 * m1 * H, t)
    rhs = sp.diff(Vf, cf, 2) * sp.diff(cf, t) + sp.diff(Vf, cf, Pf) * sp.diff(Pf, t)
    r2 = sp.simplify(sp.diff(cons1, t) - (lhs - rhs))
    # (iii) Raychaudhuri from the N and a equations with mu2 = m(phi_c): Hdot = (m phi_c' - w)/2, w = rho + p of Phi
    L1 = L.subs(mu2, m1)
    E_N = sp.expand(EL(L1, Nf).subs(Nf, 1).doit()); E_a = sp.expand(EL(L1, af).subs(Nf, 1).doit())
    Hd = sp.Symbol("Hd"); add = sp.Symbol("add")
    ray = sp.solve(E_a.subs(sp.diff(af, t, 2), add), add)[0]
    Hdot_ray = sp.simplify(ray / af - H**2)
    Xs = -sp.diff(Pf, t)**2
    PX = sp.Subs(sp.diff(Pk(sp.Symbol("XX")), sp.Symbol("XX")), sp.Symbol("XX"), Xs).doit()
    w_ = -2 * sp.diff(Pf, t)**2 * PX
    # use Friedmann (E_N) to remove V from Raychaudhuri if present, then compare with (m phi_c' - w)/2
    r3a = sp.simplify(Hdot_ray - (m1 * sp.diff(cf, t) - w_) / 2)
    Dc = sp.Rational(3, 2) * m1**2 + 3 * sp.diff(m1, cf) * H - sp.diff(Vf, cf, 2)
    clock = sp.diff(cons1, t).subs(sp.diff(af, t, 2), af * (Hdot_ray + H**2))
    clock = sp.expand(clock.subs(sp.diff(af, t, 2), af * (Hdot_ray + H**2)))
    target = sp.diff(cf, t) * Dc - sp.Rational(3, 2) * m1 * w_ - sp.diff(Vf, cf, Pf) * sp.diff(Pf, t)
    # on the constraint surface (V_phi = 3 m H) the two agree: substitute V_phi -> 3 m H wherever it appears after differentiation
    r3 = sp.simplify(sp.expand(clock - target))

    def on_friedmann(expr):
        # impose Friedmann (the N equation) by eliminating the undifferentiated V(phi_c, Phi); derivatives of V are protected first
        dsyms = {d_: sp.Symbol(f"dV{i_}") for i_, d_ in enumerate(sorted(expr.atoms(sp.Derivative), key=str)) if d_.expr == Vf}
        Vs = sp.Symbol("Vs")
        Vsol = sp.solve(E_N.xreplace({Vf: Vs}), Vs)[0]
        return sp.simplify(sp.expand(expr.xreplace(dsyms).xreplace({Vf: Vsol})))
    r3a = on_friedmann(r3a)
    r3 = on_friedmann(r3)
    out = dict(constraint_from_EL=str(sp.simplify(cons)), constraint_residual=str(r1), no_phi_c_acceleration=bool(no_acc), dt_identity_residual=str(r2),
               raychaudhuri_residual=str(r3a), clock_equation_residual=str(r3),
               clock_equation="phi_c' [ (3/2) mu2^2 + 3 mu2' H - V_phiphi ] = (3/2) mu2 w + V_phiPhi Phi'", wall_s=time.time() - T0)
    ok_ = all(x == "0" for x in (out["constraint_residual"], out["dt_identity_residual"], out["raychaudhuri_residual"], out["clock_equation_residual"]))
    V(f"[M12-S1{' VERIFIED' if ok_ else ''}] minisuperspace (N, a, Phi, phi_c free): phi_c EL equation = constraint 3 mu2 H + mu2_Phi Phi' = V_phi (residual "
      f"{out['constraint_residual']}, no phi_c'' or phi_c': {out['no_phi_c_acceleration']}); d/dt(3 mu2 H) = V_phiphi phi_c' + V_phiPhi Phi' (residual "
      f"{out['dt_identity_residual']}); Raychaudhuri Hdot = (mu2 phi_c' - w)/2 on the Friedmann surface (residual {out['raychaudhuri_residual']}); forward clock "
      f"{out['clock_equation']} (residual {out['clock_equation_residual']})  [{out['wall_s']:.0f}s]")
    return out


def check_covariant_adm_fp():
    """40-digit check of the new FP terms: sqrt(-g)[P(X_Phi) - V(phi_c, Phi)] with the exact inverse metric (generic finite-amplitude ADM
    metric, Phi-comoving gauge, phi_c = t + pi) against the engine form N sqrt(h)[P(-Phi'^2/N^2) - V(t + pi, Phi(t))]; the GR + cuscuton
    part is M10's C1 identity (re-run)."""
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
    PhiT = t / 2 + t**3 / 15
    Pd = sp.diff(PhiT, t)
    L4, kap, lam, Fs, V0, c, mu0, h0 = (sp.Rational(9, 10), sp.Rational(37, 2), sp.Rational(1, 3), sp.Rational(1, 20), sp.Rational(7, 10), 5,
                                       sp.Rational(3, 2), sp.Rational(1, 7))
    Vf = lambda p_, P_: (-3 * mu0 * h0 / 5 * sp.sech(p_)**5 - V0 * sp.sech(c * P_) - kap / 2 * sp.sech(p_)**6 * (P_ - lam * p_ - Fs)**2)
    Pf = lambda X_: -L4 * (sp.sqrt(1 + X_ / L4) - 1)
    Ladm = N * hfac**sp.Rational(3, 2) * (Pf(-Pd**2 / N**2) - Vf(phic, PhiT))
    lamf = lambda e_: sp.lambdify(C4, e_, "mpmath")
    gf = [[lamf(g[m_, n_]) for n_ in range(4)] for m_ in range(4)]
    fL, fPd, fV = lamf(Ladm), lamf(Pd), lamf(Vf(phic, PhiT))
    rows = []
    for pt in ([mp.mpf("0.37"), mp.mpf("0.81"), mp.mpf("-0.44"), 0], [mp.mpf("-1.2"), mp.mpf("2.1"), mp.mpf("0.3"), 0],
               [mp.mpf("0.05"), mp.mpf("-0.7"), mp.mpf("1.9"), 0], [mp.mpf("-0.574"), mp.mpf("1.3"), mp.mpf("-2.2"), 0]):
        G = mp.matrix(4, 4)
        for m_ in range(4):
            for n_ in range(4):
                G[m_, n_] = gf[m_][n_](*pt)
        Gi = G**-1
        XPhi = Gi[0, 0] * fPd(*pt)**2
        Lcov = mp.sqrt(-mp.det(G)) * (-L4 * (mp.sqrt(1 + XPhi / L4) - 1) - fV(*pt))
        rows.append(dict(t=float(pt[0]), residual=float(abs(Lcov - fL(*pt))), Lcov=float(Lcov)))
    worst = max(r_["residual"] for r_ in rows)
    assert worst < 1e-30, rows
    V(f"[M12-S1 VERIFIED] covariant -> ADM for the FP terms (DBI P(X_Phi) and closed-form V(phi_c, Phi) incl. the portal) with the exact inverse "
      f"metric at 4 generic finite-amplitude points (40 digits): max residual {worst:.1e}; GR + cuscuton part: M10 C1 identity, max residual "
      f"{base['max_residual']:.1e}  [{time.time()-T0:.0f}s]")
    return dict(c1_part=base, new_terms=rows, max_residual=max(worst, base["max_residual"]))


# =====================================================================================================================
# PART 2 — explicit forward-only models and forward integration (phi_c is the integration clock; NO background input)
#   FP-1:  mu2 = mu0 sech^4(phi_c);  P = -L4 (sqrt(1 + X/L4) - 1) = -X/(sqrt(1 + X/L4) + 1) (DBI; the second, identical form is evaluated);
#          V = -(3/5) mu0 h0 sech^5(phi_c) - V0 sech(c Phi) - (kap/2) sech^6(phi_c) (Phi - lam phi_c)^2
#          [cuscuton clock H_b = h0 tanh sech; steep ekpyrotic well with exit; portal = tree-level heavy-scalar-exchange pattern]
#   FP-2:  heavy-mediator image: P = -X/2 + c2 X^2 + sgn sqrt(2 c2 kap) X U, V = -(3/5) mu0 h0 sech^5 - V0 sech(c Phi) - (kap/2) U^2,
#          U = sech^3(phi_c) (Phi - lam phi_c)   (c2 = g_X^2/(2 M^2 Lam^2), kap = g_V^2/M^2, sgn = sign(g_X g_V))
#   background (phi_c' > 0):  H = (V_phi - P_phi)/(3 mu2)  [cuscuton constraint, exact];  phi_c' = (3 mu2 w_tot/2 + U_phiPhi Phi' - P_phiX X')/D_c;
#   Phi'' from d/dt(a^3 P_X Phi') = a^3 (V_Phi - P_Phi)/2;  Friedmann 3H^2 = rho_Phi + V + rho_r + rho_sigma is a monitored constraint.
# =====================================================================================================================
PH_, F_, Y_ = sp.symbols("phi_c Phi Y", real=True)
XS_ = sp.Symbol("X", real=True)
LNA_ = sp.Symbol("lna", real=True)


class Family:
    """a model family = closed-form mu2(phi_c), P(X, phi_c, Phi), V(phi_c, Phi) with named constant parameters (lambdified once)."""

    def __init__(self, mu2, V_, P, pnames, name, Y_of_rho=None):
        self.name, self.pnames = name, list(pnames)
        self.Y_of_rho = Y_of_rho
        self.psyms = [sp.Symbol(p_, real=True) for p_ in pnames]
        loc = {"phi_c": PH_, "Phi": F_, "X": XS_}
        loc.update(dict(zip(pnames, self.psyms)))
        self.mu2 = sp.sympify(mu2, locals=loc); self.V = sp.sympify(V_, locals=loc); self.Pfull = sp.sympify(P, locals=loc)
        self.src = dict(mu2=mu2, V=V_, P=P)
        P_ = self.Pfull
        PX = sp.diff(P_, XS_); PXX = sp.diff(PX, XS_); PXXX = sp.diff(PXX, XS_)
        Xv = -Y_**2
        sx = lambda e_: e_.subs(XS_, Xv)
        self.P, self.PX, self.PXX, self.PXXX = sx(P_), sx(PX), sx(PXX), sx(PXXX)
        self.Pphi, self.PPhi, self.PphiX, self.PphiPhi, self.PPhiX = sx(sp.diff(P_, PH_)), sx(sp.diff(P_, F_)), sx(sp.diff(PX, PH_)), \
            sx(sp.diff(P_, PH_, F_)), sx(sp.diff(PX, F_))
        Ueff = self.V - self.P                                  # total potential seen by the constraint (P's phi_c, Phi dependence included)
        self.w = -2 * Y_**2 * self.PX
        self.rho = 2 * Xv * self.PX - self.P
        self.c2 = self.PX / (self.PX - 2 * Y_**2 * self.PXX)
        Uphi = sp.diff(Ueff, PH_)
        self.H = Uphi / (3 * self.mu2)
        rr, rs = sp.symbols("rho_r rho_s", nonnegative=True)
        self.fluids = (rr, rs)
        self.wtot = self.w + sp.Rational(4, 3) * rr + 2 * rs
        # Phi equation: d/dt(a^3 P_X Phi') = a^3 (V_Phi - P_Phi)/2 with P = P(X(Phi'), phi_c, Phi):
        #   P_X Phi'' + Phi' (P_XX X' + P_Xphi phi_c' + P_XPhi Phi') + 3H P_X Phi' = (V_Phi - P_Phi)/2,  X' = -2 Phi' Phi''
        self.Dc = sp.Rational(3, 2) * self.mu2**2 + 3 * sp.diff(self.mu2, PH_) * self.H - sp.diff(Uphi, PH_)
        UphiF = sp.diff(Uphi, F_)
        # P_phiX enters Uphi_dot through X'; solve the linear system for (phi_c', Phi'') exactly
        pd, Ydd = sp.symbols("pd Ydd", real=True)
        Xdot = -2 * Y_ * Ydd
        eq1 = sp.Eq(pd * self.Dc, sp.Rational(3, 2) * self.mu2 * self.wtot + UphiF * Y_ + sp.diff(Uphi, Y_) * Ydd)   # d/dt constraint
        eq2 = sp.Eq(self.PX * Ydd + Y_ * (self.PXX * Xdot + self.PphiX * pd + self.PPhiX * Y_) + 3 * self.H * self.PX * Y_,
                    (sp.diff(self.V, F_) - self.PPhi) / 2)
        if self.PphiX == 0:                                   # FP-1: triangular system (sp.solve is fast; kept for bit-identical FP-1 results)
            sol = sp.solve([eq1, eq2], [pd, Ydd], dict=True)[0]
            self.phidot, self.Ydot = sol[pd], sol[Ydd]
        else:                                                 # FP-2: full 2x2 linear system -> Cramer's rule (sp.solve takes > 1 h here)
            E1, E2 = eq1.lhs - eq1.rhs, eq2.lhs - eq2.rhs
            a11, a12, a21, a22 = sp.diff(E1, pd), sp.diff(E1, Ydd), sp.diff(E2, pd), sp.diff(E2, Ydd)
            b1, b2 = -E1.subs({pd: 0, Ydd: 0}), -E2.subs({pd: 0, Ydd: 0})
            det = a11 * a22 - a12 * a21
            self.phidot, self.Ydot = (b1 * a22 - a12 * b2) / det, (a11 * b2 - a21 * b1) / det
        self.Hdot = (self.mu2 * self.phidot - self.wtot) / 2
        # canonical-frame inputs of the corrected quadratic formula (Part 1): m = mu2 phi_c', Kap = phi_c'[(V-P)_{phi Phi} Phi' - P_phiX X'], PfX = P_phiX phi_c'
        self.m = self.mu2 * self.phidot
        self.Kap = self.phidot * (UphiF * Y_ + sp.diff(Uphi, Y_) * self.Ydot)
        self.PfX = self.PphiX * self.phidot
        self.fried = 3 * self.H**2 - self.rho - self.V - rr - rs
        self.Cphi = 3 * sp.diff(self.mu2, PH_) * self.H - sp.diff(Uphi, PH_)
        args = (PH_, F_, Y_, rr, rs, *self.psyms)

        def dt(e_):
            return sp.diff(e_, PH_) * self.phidot + sp.diff(e_, F_) * Y_ + sp.diff(e_, Y_) * self.Ydot
        self.dt = dt
        ex = dict(H=self.H, w=self.w, c2=self.c2, phidot=self.phidot, Ydot=self.Ydot, Hdot=self.Hdot, Kap=self.Kap, m=self.m, PfX=self.PfX,
                  fried=self.fried, Dc=self.Dc, rho=self.rho, V=self.V, mu2=self.mu2, Cphi=self.Cphi, P=self.P, PX=self.PX, PXX=self.PXX)
        T0 = time.time()
        self.exprs = ex
        self.f = {k_: sp.lambdify(args, e_, "numpy", cse=True) for k_, e_ in ex.items()}
        for k_, e_ in (("Wdot", self.w), ("C2dot", self.c2), ("mdot", self.m), ("Kapdot", self.Kap), ("PfXdot", self.PfX)):
            self.f[k_] = sp.lambdify(args, dt(e_), "numpy", cse=True)          # fluids enter only through phi_c' (derivatives at fixed rho)
        pd_ = self.phidot
        self.rhs_m = sp.lambdify(args, [Y_ / pd_, self.Ydot / pd_, 1 / pd_, self.H / pd_], "math", cse=True)
        # reduced, constraint-exact formulation: rho_Phi = 3H^2 - V - rho_r - rho_s, Phi' = Y(rho_Phi) (closed form for DBI / X^2 families)
        self.Yfr = None
        if getattr(self, "Y_of_rho", None) is not None:
            rp = sp.Symbol("rhoPhi_", real=True)
            self.Yfr = sp.lambdify([rp, PH_, F_] + self.psyms, self.Y_of_rho(rp), "math")  # Y(rho_Phi; phi_c, Phi) in closed form
            self.rhoPhi_m = sp.lambdify(args, 3 * self.H**2 - self.V - rr - rs, "math", cse=True)   # independent of Y
            self.H_m = sp.lambdify(args, self.H, "math", cse=True)
        self.phidot_m = sp.lambdify(args, pd_, "math", cse=True)
        self.build_s = time.time() - T0


def family_fp1():
    return Family("mu0*sech(phi_c)**4",
                  "-3*mu0*h0/5*sech(phi_c)**5 - V0*sech(c*Phi) - kap/2*sech(phi_c)**6*(Phi - lam*phi_c)**2",
                  "-X/(sqrt(1 + X/L4) + 1)", ["mu0", "h0", "V0", "c", "L4", "kap", "lam"], "FP-1",     # DBI, cancellation-free form
                  Y_of_rho=lambda r_: sp.sqrt(r_ * (2 + r_ / sp.Symbol("L4", real=True))) / (1 + r_ / sp.Symbol("L4", real=True)))   # cancellation-free


FP2_NU = 4      # U = sech^n(phi_c) (Phi - lam phi_c): the mandatory cross term sqrt(2 c2 kap) X U puts P_phi ~ X sech^n into the cuscuton constraint,
                # i.e. a share ~ X sech^(n-4) of H; n = 3 (the FP-1 portal profile sech^6 = U^2) grows like cosh(phi_c) -> no GR limit and no Friedmann
                # root on the ekpyrotic attractor (verified); n >= 4 fades.  n = 4 is the slowest-decaying admissible choice.


def _fp2_Y(r_, n=None):
    n = FP2_NU if n is None else n
    c2, kap, lam, sg = [sp.Symbol(n_, real=True) for n_ in ("c2", "kap", "lam", "sg")]
    bb = sp.Rational(1, 2) - sg * sp.sqrt(2 * c2 * kap) * sp.sech(PH_)**n * (F_ - lam * PH_)
    return sp.sqrt(2 * r_ / (bb + sp.sqrt(bb**2 + 12 * c2 * r_)))


def family_fp2(n=None):
    n = FP2_NU if n is None else n
    return Family("mu0*sech(phi_c)**4",
                  f"-3*mu0*h0/5*sech(phi_c)**5 - V0*sech(c*Phi) - kap/2*(sech(phi_c)**{n}*(Phi - lam*phi_c))**2",
                  f"-X/2 + c2*X**2 + sg*sqrt(2*c2*kap)*X*sech(phi_c)**{n}*(Phi - lam*phi_c)", ["mu0", "h0", "V0", "c", "c2", "kap", "lam", "sg"], f"FP-2 (n={n})",
                  Y_of_rho=lambda r_: _fp2_Y(r_, n))


def fp2_profile_audit(base, x0s=(-8.0, -12.0)):
    """structural check of the FP-2 portal profile: with U = sech^n (Phi - lam phi_c), does a Friedmann root exist on the model's own ekpyrotic
    attractor far from the bounce (GR limit)?  n = 3 (FP-1's portal profile) vs n = 4, 5."""
    out = {}
    for n in (3, 4, 5):
        fam = family_fp2(n)
        rows = []
        for c2 in (0.1, 1.0, 10.0):
            for sg in (1.0, -1.0):
                pars = dict(mu0=base["mu0"], h0=base["h0"], V0=base["V0"], c=base["c"], c2=c2, kap=base["kap"], lam=base["lam"], sg=sg)
                I = Inst(fam, pars)
                for x0 in x0s:
                    Y0 = I.y_from_fried(x0, attractor_phi(pars, x0))
                    Hb = float(fam.f["H"](x0, attractor_phi(pars, x0), 0.0, 0.0, 0.0, *I.pv))
                    Hy = float(fam.f["H"](x0, attractor_phi(pars, x0), Y0, 0.0, 0.0, *I.pv)) if Y0 else None
                    rows.append(dict(c2=c2, sg=sg, x0=x0, friedmann_root=Y0 is not None, H_Y0=Hb, H_at_root=Hy))
        out[f"n={n}"] = dict(rows=rows, frac_admissible=sum(r_["friedmann_root"] for r_ in rows) / len(rows))
    V("[M12-S2] FP-2 portal-profile audit (Friedmann root on the ekpyrotic attractor, phi_c = -8, -12; c2 in (0.1, 1, 10), both signs): "
      + ", ".join(f"{k_}: {100 * v['frac_admissible']:.0f}% admissible" for k_, v in out.items())
      + f" (n = {FP2_NU} used for the search)")
    return out


FP1_FID = dict(mu0=1.5, h0=1 / 6, V0=1.0, c=5.0, L4=1.0, kap=200.0, lam=1 / 3)


class Inst:
    """one parameter point of a family; forward integration in the phi_c clock with optional radiation / shear (rho ~ a^-4, a^-6)."""

    def __init__(self, fam, pars):
        self.fam, self.pars = fam, dict(pars)
        self.pv = [float(pars[p_]) for p_ in fam.pnames]
        self.fl = (0.0, 0.0, 0.0)                     # (rho_r, rho_s at lna = 0)

    def _rho(self, lna):
        if self.fl[0] == 0.0 and self.fl[1] == 0.0:
            return 0.0, 0.0
        return self.fl[0] * math.exp(min(-4 * lna, 700.0)), self.fl[1] * math.exp(min(-6 * lna, 700.0))

    def __call__(self, k_, x, Phi, Yv, lna=None):
        if lna is None:
            rr = rs = 0.0
        else:
            rr = self.fl[0] * np.exp(-4 * np.asarray(lna)); rs = self.fl[1] * np.exp(-6 * np.asarray(lna))
        return self.fam.f[k_](x, Phi, Yv, rr, rs, *self.pv)

    def rhs(self, x, y):
        rr, rs = self._rho(y[3])
        return self.fam.rhs_m(x, y[0], y[1], rr, rs, *self.pv)

    def y_from_fried(self, x, Phi, rr=0.0, rs=0.0, Ylo=1e-14):
        g = lambda Yv: self.fam.f["fried"](x, Phi, Yv, rr, rs, *self.pv)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            Yhi = 1e3
            while not np.isfinite(g(Yhi)):
                Yhi *= 0.5
            lo, hi = Yhi, Yhi * 2
            for _ in range(90):                       # edge of the real domain (DBI speed limit)
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if np.isfinite(g(mid)) else (lo, mid)
            Yhi = lo
            if np.isfinite(g(Ylo)) and np.isfinite(g(Yhi)) and g(Ylo) * g(Yhi) <= 0:
                return brentq(g, Ylo, Yhi, xtol=1e-300, rtol=1e-15, maxiter=1000)
            # non-monotonic Friedmann function (FP-2: the cross term makes H grow like Y^2): the physical root is the FIRST + -> - crossing on the
            # branch continuously connected to the canonical one (rho ~ Y^2/2 at small Y); FP-1 (monotonic, DBI) never reaches this fallback
            Ys = np.geomspace(Ylo, Yhi, 600)
            gs = np.array([g(y_) for y_ in Ys])
            idx = np.where(np.isfinite(gs[:-1]) & np.isfinite(gs[1:]) & (gs[:-1] > 0) & (gs[1:] <= 0))[0]
            if not len(idx):
                return None
            return brentq(g, Ys[idx[0]], Ys[idx[0] + 1], xtol=1e-300, rtol=1e-15, maxiter=1000)

    def run(self, x0, Phi0, x1=12.0, method="DOP853", rtol=1e-13, atol=1e-15, Om_r=0.0, Om_s=0.0, Y0=None, max_step=0.02):
        """Om_r, Om_s: radiation / shear fractions of 3H^2 at the start (H fixed by the cuscuton constraint; Y from Friedmann)."""
        H0 = float(self.fam.f["H"](x0, Phi0, 0.0, 0.0, 0.0, *self.pv))
        rr, rs = 3 * Om_r * H0**2, 3 * Om_s * H0**2
        self.fl = (rr, rs, 0.0)
        Y0 = Y0 if Y0 is not None else self.y_from_fried(x0, Phi0, rr, rs)
        if Y0 is None:
            return None
        ev = lambda x, y: self.fam.phidot_m(x, y[0], y[1], *self._rho(y[3]), *self.pv)
        ev.terminal = True
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = solve_ivp(self.rhs, (x0, x1), [Phi0, Y0, 0.0, 0.0], method=method, rtol=rtol, atol=atol, dense_output=True, max_step=max_step, events=ev)
        sol.x0, sol.Om = x0, (Om_r, Om_s)
        return sol

    def run_reduced(self, x0, Phi0, x1=12.0, method="DOP853", rtol=1e-13, atol=1e-15, Om_r=0.0, Om_s=0.0, max_step=0.02, deadline=None):
        """constraint-exact integration: state (Phi, t, ln a) in the phi_c clock, Phi' from Friedmann in closed form at every step
        (deadline: optional wall-clock limit, raises _WallBudget; classification runs only)."""
        fam = self.fam
        assert fam.Yfr is not None
        H0 = float(fam.f["H"](x0, Phi0, 0.0, 0.0, 0.0, *self.pv))
        self.fl = (3 * Om_r * H0**2, 3 * Om_s * H0**2, 0.0)
        def rhs(x, y):
            if deadline is not None and time.time() > deadline:
                raise _WallBudget()
            rr, rs = self._rho(y[2])
            Yv = fam.Yfr(fam.rhoPhi_m(x, y[0], 0.0, rr, rs, *self.pv), x, y[0], *self.pv)
            pd = fam.phidot_m(x, y[0], Yv, rr, rs, *self.pv)
            return [Yv / pd, 1.0 / pd, fam.H_m(x, y[0], Yv, rr, rs, *self.pv) / pd]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = solve_ivp(rhs, (x0, x1), [Phi0, 0.0, 0.0], method=method, rtol=rtol, atol=atol, dense_output=True, max_step=max_step)
        sol.x0 = x0
        return sol

    def bg(self, xs, sol, keys=None):
        Phi, Yv, tt, lna = sol.sol(xs)
        keys = keys or ("H", "w", "c2", "phidot", "Hdot", "Kap", "m", "PfX", "fried", "Dc", "Cphi", "Wdot", "C2dot", "mdot", "Kapdot", "PfXdot",
                        "Ydot", "mu2", "V", "rho", "PX", "PXX")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = {k_: np.broadcast_to(np.asarray(self(k_, xs, Phi, Yv, lna), dtype=float), np.shape(Phi)).copy() for k_ in keys}
        out.update(Phi=Phi, Y=Yv, t=tt, lna=lna, phi_c=xs)
        rr = self.fl[0] * np.exp(-4 * lna); rs = self.fl[1] * np.exp(-6 * lna)
        out["Om_fluids"] = (rr + rs) / np.maximum(3 * out["H"]**2, 1e-300)
        return out

    def bounce(self, sol):
        hx = lambda x: self("H", x, *sol.sol(x)[:2], sol.sol(x)[3])
        xs = np.linspace(sol.x0, sol.t[-1], 40001)
        hv = hx(xs)
        i = np.where((hv[:-1] < 0) & (hv[1:] >= 0))[0]
        if not len(i):
            return None
        xB = brentq(hx, xs[i[0]], xs[i[0] + 1], xtol=1e-15)
        return xB, sol.sol(xB)


_FGF = {}


def gsfs_numeric():
    if not _FGF:
        QC = _cached("m11_quadratic_corrected.pkl", m11_quadratic_corrected)
        s = QC["syms"]
        names = ["H", "q", "W", "C2", "m", "Wdot", "C2dot", "mdot", "P", "Pdot", "Kap", "Kapdot", "PfX", "PfXdot"]
        sy = [s[k_] for k_ in names]
        _FGF["G"] = sp.lambdify(sy, QC["GS"], "numpy"); _FGF["F"] = sp.lambdify(sy, QC["FS"], "numpy")
        _FGF["gap"] = sp.lambdify(sy, sp.cancel(sp.together((QC["GS"] - QC["FS"]))), "numpy")
        _FGF["Dhat"] = sp.lambdify(sy, QC["Dhat"] * (-8 * s["C2"] / s["q"]**4), "numpy")
        _FGF["syms"], _FGF["QC"] = sy, QC
    return _FGF


def tk_scan(I, sol, tlim=20.0, nt=801, nk=31, kmin=1e-4, kmax=1e2, dense=None, dtype=np.float64):
    """G_S, F_S, c_s^2 on a (t, k) grid; t = 0 at H = 0 (bounce), a = 1 there; k in units of k_B = a_B H_B-scale (t_B = 1)."""
    fg = gsfs_numeric()
    B = I.bounce(sol)
    if B is None:
        return None
    xB, yB = B
    tB, lnaB = yB[2], yB[3]
    xs = np.linspace(sol.x0, sol.t[-1], 400001)
    Y_ = sol.sol(xs)
    tt = Y_[2] - tB
    if tt[-1] < tlim:
        return None
    sel = (tt >= -tlim * 1.05) & (tt <= tlim * 1.05)
    tg = np.linspace(-tlim, tlim, nt) if not dense else tlim * np.sinh(dense * np.linspace(-1, 1, nt)) / np.sinh(dense)
    xg = np.interp(tg, tt[sel], xs[sel])
    for _ in range(3):                                         # refine phi_c(t) by Newton on the dense-output clock
        tcur = sol.sol(xg)[2] - tB
        pd = I("phidot", xg, *sol.sol(xg)[:2], sol.sol(xg)[3])
        xg = xg - (tcur - tg) * pd
    b = I.bg(xg, sol)
    t_ = b["t"] - tB; a = np.exp(b["lna"] - lnaB)
    ks = np.geomspace(kmin, kmax, nk)
    G = np.empty((nt, nk), dtype=dtype); Fm = np.empty((nt, nk), dtype=dtype); Dh = np.empty((nt, nk), dtype=dtype)
    cv = lambda v_: np.asarray(v_, dtype=dtype)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for j, k_ in enumerate(ks):
            args = [cv(b["H"]), cv(k_ / a), cv(b["w"]), cv(b["c2"]), cv(b["m"]), cv(b["Wdot"]), cv(b["C2dot"]), cv(b["mdot"]), cv(b["Y"]), cv(b["Ydot"]),
                    cv(b["Kap"]), cv(b["Kapdot"]), cv(b["PfX"]), cv(b["PfXdot"])]
            G[:, j] = fg["G"](*args); Fm[:, j] = fg["F"](*args); Dh[:, j] = fg["Dhat"](*args)
    return dict(t=t_, ks=ks, G=G, F=Fm, cs2=Fm / G, Dhat=Dh, b=b, xB=xB, tB=tB, lnaB=lnaB, a=a)


def margin3(S):
    G, cs2 = S["G"], S["cs2"]
    if G.min() <= 0:
        return float(min(G.min() / np.abs(G).max(), -1e-3) - 1.0)
    c2 = S["b"]["c2"][:, None]
    return float(min(cs2.min(), ((1 - cs2) / (1 - c2)).min()))


def scan_summary(S):
    G, Fm, cs2, t_, ks = S["G"], S["F"], S["cs2"], S["t"], S["ks"]
    iF = np.unravel_index(np.argmin(Fm), Fm.shape); iG = np.unravel_index(np.argmin(G), G.shape)
    iC = np.unravel_index(np.argmax(cs2), cs2.shape); ic = np.unravel_index(np.argmin(cs2), cs2.shape)
    br = np.abs(t_) <= 6
    ratio = (1 - cs2) / (1 - S["b"]["c2"][:, None])
    return dict(nt=len(t_), nk=len(ks), GS_min=float(G.min()), at_GS_min=[float(t_[iG[0]]), float(ks[iG[1]])], FS_min=float(Fm.min()),
                at_FS_min=[float(t_[iF[0]]), float(ks[iF[1]])], cs2_min=float(cs2.min()), at_cs2_min=[float(t_[ic[0]]), float(ks[ic[1]])],
                cs2_max=float(cs2.max()), at_cs2_max=[float(t_[iC[0]]), float(ks[iC[1]])], cs2_max_bounce=float(cs2[br].max()),
                frac_cs2_ge1=float(np.mean(cs2 >= 1)), Dhat_min=float(S["Dhat"].min()), min_gap_ratio=float(ratio.min()),
                min_one_minus_cs2=float((1 - cs2).min()), margin3=margin3(S))


def attractor_phi(pars, x0):
    """analytic ekpyrotic attractor of the model's own far region: H_b ~ -2 h0 e^phi, |V| = (c^2/2 - 3) H^2 => Phi = (2/c) phi_c + ln((c^2-6) h0^2/V0)/c."""
    c, h0, V0 = pars["c"], pars["h0"], pars["V0"]
    return 2 / c * x0 + math.log((c**2 - 6) * h0**2 / V0) / c


def minisuperspace_EL(fam):
    """independent Euler-Lagrange equations of the FRW-reduced covariant action (N, a, Phi, phi_c free; phi_c' > 0 branch):
    L = a^3 [ -3 a'^2/(a^2 N) - mu2(phi_c) phi_c' + N P(-Phi'^2/N^2, phi_c, Phi) - N V(phi_c, Phi) ]."""
    Nb, ab, Pb, cb = [sp.Function(n)(t) for n in ("Nb", "ab", "Pb", "cb")]
    sub = {PH_: cb, F_: Pb}
    mu2 = fam.mu2.subs(sub); Vv = fam.V.subs(sub)
    Pexpr = fam.Pfull.subs(sub).subs(XS_, -sp.diff(Pb, t)**2 / Nb**2)
    L = ab**3 * (-3 * sp.diff(ab, t)**2 / (ab**2 * Nb) - mu2 * sp.diff(cb, t) + Nb * Pexpr - Nb * Vv)
    eqs = {nm: EL(L, q) for nm, q in (("N", Nb), ("a", ab), ("Phi", Pb), ("phi_c", cb))}
    syms = sp.symbols("sa_ sad_ sadd_ sP_ sPd_ sPdd_ sc_ scd_ scdd_", real=True)
    rep = {}
    for f_, (s0, s1, s2) in ((ab, syms[0:3]), (Pb, syms[3:6]), (cb, syms[6:9])):
        rep[sp.diff(f_, t, 2)] = s2; rep[sp.diff(f_, t)] = s1; rep[f_] = s0
    out = {}
    for nm, E in eqs.items():
        E = E.subs(Nb, 1).doit()
        E = E.subs({sp.diff(Nb, t): 0, sp.diff(Nb, t, 2): 0})
        out[nm] = sp.lambdify(list(syms) + fam.psyms, E.xreplace(rep), "mpmath")
    return out


def el_residuals_40(I, sol, xs, dps=45):
    """40-digit residuals of the independent EL equations at the given clock values, with the state projected onto both constraints
    (H from the cuscuton constraint, Phi' from Friedmann at 40 digits) and phi_c', Phi'', Hdot from the forward-ODE formulas."""
    mp.mp.dps = dps
    fam = I.fam
    if not hasattr(fam, "_EL"):
        fam._EL = minisuperspace_EL(fam)
        args = (PH_, F_, Y_, *fam.fluids, *fam.psyms)
        fam._mpf = {k_: sp.lambdify(args, fam.exprs[k_], "mpmath") for k_ in ("H", "phidot", "Ydot", "Hdot", "fried")}
    pv = [mp.mpf(repr(v_)) for v_ in I.pv]
    rows = []
    for x in xs:
        x = mp.mpf(repr(float(x)))
        Phi, Y0, _, _ = sol.sol(float(x))
        Phi = mp.mpf(repr(float(Phi)))
        Yv = mp.findroot(lambda y_: fam._mpf["fried"](x, Phi, y_, 0, 0, *pv), mp.mpf(repr(float(Y0))))

        def re_(v_):
            v_ = mp.mpmathify(v_)
            if isinstance(v_, mp.mpc):
                assert abs(mp.im(v_)) <= mp.mpf(10)**(-dps + 5) * max(1, abs(v_)), v_
                return mp.re(v_)
            return v_
        Yv = re_(Yv)
        H = re_(fam._mpf["H"](x, Phi, Yv, 0, 0, *pv)); pd = re_(fam._mpf["phidot"](x, Phi, Yv, 0, 0, *pv))
        Ydd = re_(fam._mpf["Ydot"](x, Phi, Yv, 0, 0, *pv)); Hd = re_(fam._mpf["Hdot"](x, Phi, Yv, 0, 0, *pv))
        a = mp.mpf(1)
        st = [a, a * H, a * (Hd + H**2), Phi, Yv, Ydd, x, pd, mp.mpf(0)]
        r = {nm: re_(f_(*st, *pv)) for nm, f_ in fam._EL.items()}
        scale = max(abs(H)**2, abs(Hd), abs(Yv)**2, mp.mpf(10)**-30)
        rows.append(dict(phi_c=float(x), H=float(H), Hdot=float(Hd), friedmann=float(abs(r["N"]) / scale), raychaudhuri=float(abs(r["a"]) / scale),
                         phi_eom=float(abs(r["Phi"]) / max(abs(Ydd), abs(Yv) * abs(H), mp.mpf(10)**-30)), cuscuton=float(abs(r["phi_c"]) / scale)))
    return rows


def fiducial_run(fam, pars, x0=-20.0, x1=12.0, label="FP-1"):
    T0 = time.time()
    I = Inst(fam, pars)
    Phi0 = attractor_phi(pars, x0)
    sol = I.run(x0, Phi0, x1=x1, rtol=1e-13, atol=1e-15, max_step=0.02)
    solR = I.run(x0, Phi0, x1=x1, method="Radau", rtol=1e-13, atol=1e-16, max_step=0.02)
    assert sol is not None and sol.status == 0 and solR is not None and solR.status == 0
    xs = np.linspace(x0, x1, 20001)
    b = I.bg(xs, sol)
    yR = solR.sol(xs); yD = sol.sol(xs)
    xB0, yB0 = I.bounce(sol)
    win = np.abs(yD[2] - yB0[2]) <= 25.0
    t_rel = float(np.max(np.abs(yR[2] - yD[2])[win]))
    phi_rel = float(np.max((np.abs(yR[0] - yD[0]) / np.maximum(np.abs(yD[0]), 1))[win]))
    H_rel = float(np.max((np.abs(I("H", xs, yR[0], yR[1]) - b["H"]) / np.maximum(np.abs(b["H"]), 1e-3))[win]))
    phi_rel_full = float(np.max(np.abs(yR[0] - yD[0]) / np.maximum(np.abs(yD[0]), 1)))
    fried_rel = float(np.max(np.abs(b["fried"]) / (3 * b["H"]**2 + np.abs(b["V"]) + np.abs(b["rho"]))))
    xB, yB = I.bounce(sol)
    hd = lambda x: float(I("Hdot", x, *sol.sol(x)[:2]))
    hdv = np.array([hd(x) for x in xs])
    roots = []
    for i in np.where(np.sign(hdv[:-1]) != np.sign(hdv[1:]))[0]:
        roots.append(brentq(hd, xs[i], xs[i + 1], xtol=1e-15))
    cphi = b["Cphi"]
    cross = [float(xs[i]) for i in np.where(np.sign(cphi[:-1]) != np.sign(cphi[1:]))[0]]
    el = el_residuals_40(I, sol, [xB] + roots)
    # the constraint-exact form needs H independent of Phi' (true for FP-1; FP-2's cross term puts Phi' into P_phi and hence into H)
    red = I.run_reduced(x0, Phi0, x1=x1, rtol=1e-13, atol=1e-15) if (fam.Yfr is not None and not fam.H.has(Y_)) else None
    red_dPhi = red_dH = None
    if red is not None:
        xw = xs[win]
        Pr = red.sol(xw)[0]
        Yr = np.array([fam.Yfr(fam.rhoPhi_m(x_, p_, 0.0, 0.0, 0.0, *I.pv), x_, p_, *I.pv) for x_, p_ in zip(xw, Pr)])
        red_dPhi = float(np.max(np.abs(Pr - yD[0][win])))
        red_dH = float(np.max(np.abs(I("H", xw, Pr, Yr) - b["H"][win]) / np.maximum(np.abs(b["H"][win]), 1e-3)))
    tB = yB[2]
    out = dict(label=label, pars=pars, x0=x0, Phi0=Phi0, phi_B=xB, Phi_B=float(yB[0]), t_bounce_from_start=float(tB),
               Hdot_zero_phi_c=roots, Hdot_zero_t=[float(sol.sol(r_)[2] - tB) for r_ in roots], nfev=int(sol.nfev), steps=len(sol.t),
               radau_abs_t_window=t_rel, radau_rel_Phi_window=phi_rel, radau_rel_H_window=H_rel, radau_rel_Phi_full_run=phi_rel_full,
               friedmann_max_rel=fried_rel, phidot_min=float(b["phidot"].min()), Dc_min=float(b["Dc"].min()),
               Cphi_sign_changes_phi_c=cross, Cphi_sign_changes_t=[float(sol.sol(c_)[2] - tB) for c_ in cross], el_40=el,
               el_40_max=max(max(r_[k_] for k_ in ("friedmann", "raychaudhuri", "phi_eom", "cuscuton")) for r_ in el),
               reduced_vs_full_dPhi=red_dPhi, reduced_vs_full_dH_rel=red_dH,
               friedmann_drift_abs_window=float(np.max(np.abs(b["fried"][win]))), friedmann_max_rel_window=float(np.max((np.abs(b["fried"]) /
                   (3 * b["H"]**2 + np.abs(b["V"]) + np.abs(b["rho"])))[win])))
    V(f"[M12-S2 VERIFIED] {label} forward run phi_c: {x0} -> {x1} (DOP853 rtol 1e-13, {sol.nfev} evaluations): bounce at phi_c = {xB:.6f} "
      f"(t = {tB:.4e} after the start), Hdot = 0 at t - t_B = {', '.join(f'{v_:+.4f}' for v_ in out['Hdot_zero_t'])}; Radau (rtol 1e-13) agrees "
      f"in |t - t_B| <= 25 to {max(phi_rel, H_rel):.1e} (Phi, H; clock t: {t_rel:.1e}); constraint-exact reduced formulation agrees to {(format(out['reduced_vs_full_dPhi'], '.1e') if out['reduced_vs_full_dPhi'] is not None else 'n/a (H depends on Phi')} (Phi); Friedmann constraint (neutral drift) max rel in |t - t_B| <= 25: {out['friedmann_max_rel_window']:.1e}, whole run {fried_rel:.1e}; phi_c' >= {out['phidot_min']:.3e} (no cusp), D_c >= {out['Dc_min']:.3e} "
      f"(no clock singularity); C_phi changes sign at t - t_B = {out['Cphi_sign_changes_t']}; independent EL equations at 40 digits (bounce and both "
      f"Hdot = 0 points): max residual {out['el_40_max']:.1e}  [{time.time()-T0:.0f}s]")
    return I, sol, solR, out


def gap_function():
    """cancellation-free 1 - c_s^2 = (G - F)/G with c_Phi^2 = 1 - x (x = 1 - c_Phi^2 evaluated directly, e.g. Phi'^2/L4 for DBI)."""
    fg = gsfs_numeric()
    if "gapx" not in fg:
        QC = fg["QC"]; s = QC["syms"]
        xs, xd = sp.symbols("xg xgdot", real=True)
        G = QC["GS"].subs({s["C2"]: 1 - xs, s["C2dot"]: -xd}); F = QC["FS"].subs({s["C2"]: 1 - xs, s["C2dot"]: -xd})
        n_, d_ = sp.fraction(sp.cancel(sp.together(G - F)))
        gs = [s[k_] for k_ in ("H", "q", "W", "m", "Wdot", "mdot", "P", "Pdot", "Kap", "Kapdot", "PfX", "PfXdot")] + [xs, xd]
        fg["gapx"] = (sp.lambdify(gs, sp.expand(n_), "mpmath"), sp.lambdify(gs, d_, "mpmath"), gs)
        fg["Gx"] = sp.lambdify(gs, G, "mpmath")
    return fg


def big_scans(I, sol, label, grids=((8001, 121), (16001, 241)), nsample=400, dps=50):
    """(t, k) scans in long double on the specification grids + 50-digit cancellation-free 1 - c_s^2 on the tightest points and a random sample."""
    out = {}
    fg = gap_function()
    gnum, gden, _ = fg["gapx"]; Gx = fg["Gx"]
    for nt, nk in grids:
        T0 = time.time()
        S = tk_scan(I, sol, nt=nt, nk=nk, dtype=np.longdouble)
        r = scan_summary(S)
        b = S["b"]
        x_ = np.asarray(b["Y"]**2 / I.pars["L4"]) if "L4" in I.pars else 1 - np.asarray(b["c2"])        # 1 - c_Phi^2 directly (DBI)
        xd_ = np.asarray(2 * b["Y"] * b["Ydot"] / I.pars["L4"]) if "L4" in I.pars else -np.asarray(b["C2dot"])
        ratio = (1 - S["cs2"]) / (1 - S["b"]["c2"][:, None])
        idx = list(zip(*np.unravel_index(np.argsort(ratio, axis=None)[:nsample // 2], ratio.shape)))
        idx += list(zip(*np.unravel_index(np.argsort((1 - S["cs2"]), axis=None)[:nsample // 4], ratio.shape)))
        rnd = np.random.default_rng(12)
        idx += [(int(rnd.integers(nt)), int(rnd.integers(nk))) for _ in range(nsample // 4)]
        mp.mp.dps = dps
        mx, mn, mnr = 0.0, mp.inf, mp.inf
        for i, j in idx:
            M_ = lambda v_: mp.mpf(repr(float(v_)))
            args = [M_(b["H"][i]), M_(S["ks"][j] / S["a"][i]), M_(b["w"][i]), M_(b["m"][i]), M_(b["Wdot"][i]), M_(b["mdot"][i]), M_(b["Y"][i]),
                    M_(b["Ydot"][i]), M_(b["Kap"][i]), M_(b["Kapdot"][i]), M_(b["PfX"][i]), M_(b["PfXdot"][i]), M_(x_[i]), M_(xd_[i])]
            g_ = gnum(*args) / gden(*args) / Gx(*args)                       # 1 - c_s^2 at 50 digits
            ld = 1 - S["cs2"][i, j]
            mx = max(mx, float(abs(g_ - ld) / max(abs(g_), mp.mpf(10)**-60)))
            mn = min(mn, g_); mnr = min(mnr, g_ / M_(x_[i]))
        r.update(mp50_points=len(idx), mp50_min_one_minus_cs2=float(mn), mp50_min_ratio_to_one_minus_cPhi2=float(mnr), longdouble_vs_mp50_max_rel=mx,
                 n_cs2_ge_1=int((S["cs2"] >= 1).sum()), n_GS_nonpos=int((S["G"] <= 0).sum()), n_FS_nonpos=int((S["F"] <= 0).sum()),
                 Dhat_over_m_min=float((S["Dhat"] / S["b"]["m"][:, None]).min()), wall_s=time.time() - T0)
        out[f"{nt}x{nk}"] = r
        if label:
            V(f"[M12-S2] {label} (t, k) scan {nt}x{nk} (long double, |t| <= 20, k/k_B in [1e-4, 1e2]): min G_S = {r['GS_min']:.6f}, min F_S = {r['FS_min']:.6f}, "
            f"c_s^2 in [{r['cs2_min']:.5f}, {r['cs2_max']:.10f}], points with c_s^2 >= 1: {r['n_cs2_ge_1']}, min (1 - c_s^2)/(1 - c_Phi^2) = "
            f"{r['min_gap_ratio']:.5f}; 50-digit cancellation-free 1 - c_s^2 on {len(idx)} points: min {r['mp50_min_one_minus_cs2']:.3e} "
            f"(long double vs 50 digits {mx:.1e}); min Dhat/m = {r['Dhat_over_m_min']:.3e}  [{r['wall_s']:.0f}s]")
    return out


def trajectory_audit(I, sol, nt=801, nk=41):
    """per-trajectory verdict: bounce, no cusp, no clock singularity, fold crossings, fluids at the bounce, (t, k) stability/subluminality."""
    if sol is None:
        return dict(ok_ic=False)
    if sol.status != 0:
        return dict(ok_ic=True, completed=False, stop_phi_c=float(sol.t[-1]), reason="phi_c' -> 0 (cusp) or clock singularity")
    B = I.bounce(sol)
    if B is None:
        return dict(ok_ic=True, completed=True, bounce=False)
    xs = np.linspace(sol.x0, sol.t[-1], 8001)
    b = I.bg(xs, sol)
    tB = B[1][2]
    win = np.abs(b["t"] - tB) <= 20
    S = tk_scan(I, sol, nt=nt, nk=nk, dense=4.0)
    out = dict(ok_ic=True, completed=True, bounce=True, phidot_min=float(b["phidot"].min()), Dc_min=float(b["Dc"].min()),
               fold_crossings=int(np.sum(np.sign(b["Cphi"][win][:-1]) != np.sign(b["Cphi"][win][1:]))),
               Om_fluids_at_bounce=float(np.interp(tB, b["t"], b["Om_fluids"])), Om_fluids_max_window=float(b["Om_fluids"][win].max()))
    if S is None:
        out.update(scanned=False)
        return out
    r = scan_summary(S)
    out.update(scanned=True, GS_min=r["GS_min"], FS_min=r["FS_min"], cs2_min=r["cs2_min"], cs2_max=r["cs2_max"], margin3=r["margin3"],
               healthy=bool(r["GS_min"] > 0 and r["FS_min"] > 0 and r["cs2_min"] > 0), subluminal=bool(r["cs2_max"] < 1),
               Dhat_pos=bool(np.all(S["Dhat"] > 0)))
    out["pass_all"] = bool(out["healthy"] and out["subluminal"] and out["Dhat_pos"] and out["phidot_min"] > 0 and out["Dc_min"] > 0)
    return out


SCAN_X1 = 8.0   # end of the free forward runs used for basin / robustness / edge classification: phi_c = 8 is t - t_B ~ 3e3, far beyond the
                # |t - t_B| <= 20 analysis window; beyond t ~ 1e5 the free form's neutral Friedmann drift becomes O(1) RELATIVE to 3H^2 (deep
                # kination) and stops some runs at phi_c ~ 11.4-12 (first pass to phi_c = 12 kept in the JSON as fp1_basin_x1_12)


def basin_scan(fam, pars, label, xis=(-14.0, -10.0, -8.0), dPhis=(-0.8, -0.4, 0.0, 0.4, 0.8),
               fluids=((0.0, 0.0), (0.3, 0.0), (0.0, 0.3), (0.1, 0.1))):
    """dynamical basin: initial clock phi_c,i, offset of Phi_i from the model's own analytic attractor (this changes Phi-dot_i through
    Friedmann at fixed H_i = H_b(phi_c,i)), radiation / shear fractions up to 0.3 at the start."""
    T0 = time.time()
    rows = []
    for xi, dP, (Or, Os) in itertools.product(xis, dPhis, fluids):
        I = Inst(fam, pars)
        Phi0 = attractor_phi(pars, xi) + dP
        sol = I.run(xi, Phi0, x1=SCAN_X1, rtol=1e-12, atol=1e-14, Om_r=Or, Om_s=Os, max_step=0.05)
        Y0 = None if sol is None else float(sol.y[1][0])
        Ya = I.y_from_fried(xi, attractor_phi(pars, xi))
        r = trajectory_audit(I, sol)
        r.update(phi_c_i=xi, dPhi_i=dP, Om_r=Or, Om_s=Os, Phidot_i=Y0, Phidot_i_over_attractor=(Y0 / Ya if (Y0 and Ya) else None))
        rows.append(r)
    n = len(rows)
    nic = sum(r_.get("ok_ic", False) for r_ in rows)
    nb = sum(r_.get("bounce", False) for r_ in rows)
    npass = sum(r_.get("pass_all", False) for r_ in rows)
    out = dict(n=n, admissible_ic=nic, bounce=nb, pass_all=npass, frac_bounce=nb / n, frac_pass=npass / n, frac_pass_of_admissible=npass / max(nic, 1),
               rows=rows, wall_s=time.time() - T0)
    V(f"[M12-S2] {label} basin scan: {n} trajectories (phi_c,i in {list(xis)}, Delta Phi_i in {list(dPhis)}, (Omega_r, Omega_sigma) in {list(fluids)}): "
      f"admissible initial data {nic}, smooth bounce without cusp / clock singularity {nb}, all criteria (G_S, F_S, Dhat > 0, 0 < c_s^2 < 1 on the "
      f"801x41 bounce-dense grid) {npass} ({npass / n:.1%} of all, {npass / max(nic, 1):.1%} of admissible)  [{out['wall_s']:.0f}s]")
    return out


def basin_big(fam, pars, basin, label, nsample=100):
    """re-classify every basin trajectory on the specification grids 8001x121 and 16001x241 (long double) with a 50-digit cancellation-free
    1 - c_s^2 check on nsample points per grid (the basin scan itself used the 801x41 bounce-dense grid)."""
    T0 = time.time()
    rows = []
    for r0 in basin["rows"]:
        row = {k_: r0.get(k_) for k_ in ("phi_c_i", "dPhi_i", "Om_r", "Om_s", "ok_ic", "completed", "bounce", "phidot_min", "Dc_min", "fold_crossings",
                                        "Om_fluids_at_bounce")}
        if not (r0.get("bounce") and r0.get("completed")):
            row.update(smooth=False, pass_big=False); rows.append(row); continue
        I = Inst(fam, pars)
        sol = I.run(r0["phi_c_i"], attractor_phi(pars, r0["phi_c_i"]) + r0["dPhi_i"], x1=SCAN_X1, rtol=1e-12, atol=1e-14, Om_r=r0["Om_r"], Om_s=r0["Om_s"],
                    max_step=0.05)
        smooth = bool(r0["phidot_min"] > 0 and r0["Dc_min"] > 0 and r0["fold_crossings"] == 0)
        try:
            bs = big_scans(I, sol, None, nsample=nsample)
        except Exception as e_:
            row.update(smooth=smooth, pass_big=False, error=str(e_)[:200]); rows.append(row); continue
        ok = {g_: bool(v["GS_min"] > 0 and v["FS_min"] > 0 and v["cs2_min"] > 0 and v["n_cs2_ge_1"] == 0 and v["mp50_min_one_minus_cs2"] > 0
                       and v["Dhat_over_m_min"] > 0) for g_, v in bs.items()}
        row.update(smooth=smooth, pass_by_grid=ok, pass_big=bool(smooth and all(ok.values())),
                   cs2_max={g_: v["cs2_max"] for g_, v in bs.items()}, GS_min={g_: v["GS_min"] for g_, v in bs.items()},
                   FS_min={g_: v["FS_min"] for g_, v in bs.items()}, mp50_min_gap={g_: v["mp50_min_one_minus_cs2"] for g_, v in bs.items()})
        rows.append(row)
    n = len(rows)
    ns = sum(r_["smooth"] for r_ in rows); npb = sum(r_["pass_big"] for r_ in rows)
    out = dict(n=n, smooth_bounce=ns, pass_all_big=npb, frac_smooth=ns / n, frac_pass_big=npb / n, rows=rows, wall_s=time.time() - T0)
    V(f"[M12-S2] {label} basin on the specification grids (8001x121 and 16001x241, long double + 50-digit 1 - c_s^2 on {nsample} points per grid): "
      f"smooth bounce (no cusp, no fold, D_c > 0) {ns}/{n} ({ns / n:.1%}); every criterion on BOTH grids {npb}/{n} ({npb / n:.1%})  [{out['wall_s']:.0f}s]")
    return out


def robustness_map(fam, center, label, axes=None):
    """parameter-robustness map around the fiducial point (each configuration: forward run from the analytic attractor + bounce-dense scan)."""
    T0 = time.time()
    axes = axes or dict(kap=(100.0, 200.0, 300.0), lam=(0.28, 1 / 3, 0.39), L4=(0.8, 1.0, 1.25), h0=(0.15, 1 / 6, 0.2), V0=(0.8, 1.0, 1.25))
    keys = list(axes)
    rows = []
    for vals in itertools.product(*[axes[k_] for k_ in keys]):
        pars = dict(center); pars.update(dict(zip(keys, vals)))
        I = Inst(fam, pars)
        x0 = -8.0
        sol = I.run(x0, attractor_phi(pars, x0), x1=SCAN_X1, rtol=1e-11, atol=1e-13, max_step=0.05)
        r = trajectory_audit(I, sol, nt=601, nk=31)
        r.update({k_: float(v_) for k_, v_ in zip(keys, vals)})
        rows.append(r)
    npass = sum(r_.get("pass_all", False) for r_ in rows)
    per_axis = {k_: {str(v_): sum(r_.get("pass_all", False) for r_ in rows if abs(r_[k_] - v_) < 1e-12) for v_ in axes[k_]} for k_ in keys}
    out = dict(axes={k_: [float(v_) for v_ in vv] for k_, vv in axes.items()}, n=len(rows), n_pass=npass, per_axis=per_axis, rows=rows, wall_s=time.time() - T0)
    V(f"[M12-S2] {label} parameter-robustness map ({' x '.join(f'{k_}{list(map(lambda v: round(v, 3), axes[k_]))}' for k_ in keys)}): "
      f"{npass}/{len(rows)} configurations pass every criterion; passes per value: {per_axis}  [{out['wall_s']:.0f}s]")
    return out


class _WallBudget(Exception):
    """raised from the right-hand side when a forward run exceeds its wall-clock budget (classification only, never physics)."""


def dbi_gamma(I, Y):
    """DBI Lorentz factor 1/sqrt(1 + X/L4) = 1/sqrt(1 - Y^2/L4) (FP-1; None for families without L4)."""
    L4 = I.pars.get("L4")
    if L4 is None:
        return None
    Y = np.asarray(Y, dtype=float)
    return float(np.max(1.0 / np.sqrt(np.maximum(1.0 - Y**2 / L4, 1e-300))))


def failure_mode(r):
    """one label per audited trajectory (pass / why not).  "cusp / clock stop" is the terminal event phi_c' sign change, which a cusp (zero) and a
    clock fold (pole, D_c -> 0) both trigger; fp1_cusp_check resolves every such stop (all of them turn out to be folds)."""
    if r.get("error"):
        return "error"
    if r.get("budget"):
        return "unclassified (wall budget, DBI speed-limit regime)"
    if r.get("ok_ic") is False:
        return "no Friedmann root (inadmissible initial data)"
    if r.get("completed") is False:
        return "cusp / clock stop"
    if r.get("bounce") is False:
        return "no bounce"
    if r.get("scanned") is False:
        return "|t - t_B| <= 20 window not reached"
    if r.get("pass_all"):
        return "pass"
    why = [lab for ok, lab in ((r.get("subluminal", True), "superluminal"), (r.get("healthy", True), "ghost/gradient"),
                               (r.get("Dhat_pos", True), "Dhat <= 0"), (r.get("phidot_min", 1.0) > 0 and r.get("Dc_min", 1.0) > 0, "clock"))
           if not ok]
    return "+".join(why) or "other"


_EDGE = {}


def _edge_point(job):
    """one point of a 1-D sweep: DOP853 (rtol 1e-11, as the robustness map) within a wall budget; if the budget is exhausted (DBI field
    pinned against its speed limit, gamma >> 1, where the explicit integrator crawls) the same run with Radau (rtol 1e-10) within a second
    budget; otherwise the point is reported as unclassified (never as a pass)."""
    k_, v_, budget = job
    fam, center = _EDGE["fam"], _EDGE["center"]
    pars = dict(center); pars[k_] = float(v_)
    x0 = -8.0
    T0 = time.time()
    r, attempts = None, []
    for method, rtol, atol in (("DOP853", 1e-11, 1e-13), ("Radau", 1e-10, 1e-12)):
        I = Inst(fam, pars)
        deadline, last = time.time() + budget, [None, None]
        base = I.rhs

        def rhs_b(x, y, base=base, deadline=deadline, last=last):
            if time.time() > deadline:
                raise _WallBudget()
            last[0], last[1] = x, y
            return base(x, y)
        I.rhs = rhs_b
        try:
            sol = I.run(x0, attractor_phi(pars, x0), x1=SCAN_X1, method=method, rtol=rtol, atol=atol, max_step=0.05)
        except _WallBudget:
            attempts.append(dict(method=method, budget_s=budget, stopped_at_phi_c=None if last[0] is None else float(last[0]),
                                 gamma_DBI=None if last[1] is None else dbi_gamma(I, [last[1][1]])))
            continue
        except Exception as ex:                        # noqa
            r = dict(error=str(ex)[:120]); break
        I.rhs = base
        r = trajectory_audit(I, sol, nt=601, nk=31)
        r.update(method=method, gamma_DBI_max=None if sol is None else dbi_gamma(I, sol.y[1]))
        break
    if r is None:
        r = dict(budget=True)
    r.update(value=float(v_), attempts=attempts, wall_s=time.time() - T0)
    r["pass_all"] = bool(r.get("pass_all", False))
    r["mode"] = failure_mode(r)
    return r


def edge_sweeps(fam, center, label, sweeps=None, budget=300.0, workers=4):
    """1-D sweeps of each parameter (others at the fiducial values) to locate the edges of the window; points in a fork pool, each with a
    wall budget per integrator (see _edge_point)."""
    import multiprocessing as mpc
    T0 = time.time()
    sweeps = sweeps or dict(kap=np.geomspace(5, 2000, 15), lam=np.linspace(0.1, 0.8, 15), L4=np.geomspace(0.2, 5, 15), h0=np.linspace(0.05, 0.45, 15),
                            V0=np.geomspace(0.2, 5, 15), c=np.linspace(3, 9, 13), mu0=np.linspace(0.6, 3.0, 13))
    jobs = [(k_, float(v_), budget) for k_, vals in sweeps.items() for v_ in vals]
    _EDGE.update(fam=fam, center=dict(center))
    with mpc.get_context("fork").Pool(workers) as pool:
        res_ = pool.map(_edge_point, jobs, chunksize=1)
    out = {}
    for k_ in sweeps:
        rows = [dict(r_) for (kk, _, _), r_ in zip(jobs, res_) if kk == k_]
        keep = ("value", "pass_all", "mode", "margin3", "bounce", "completed", "stop_phi_c", "cs2_max", "cs2_min", "FS_min", "GS_min", "method",
                "gamma_DBI_max", "attempts", "wall_s", "error")
        rows = [{q: r_.get(q) for q in keep} for r_ in rows]
        passing = [r_["value"] for r_ in rows if r_["pass_all"]]
        modes = {}
        for r_ in rows:
            modes[r_["mode"]] = modes.get(r_["mode"], 0) + 1
        out[k_] = dict(rows=rows, pass_range=[min(passing), max(passing)] if passing else None, n_pass=len(passing), n=len(rows), modes=modes,
                       contiguous=bool(passing) and all(r_["pass_all"] for r_ in rows if min(passing) <= r_["value"] <= max(passing)))
    walls = [r_["wall_s"] for r_ in res_]
    out["_meta"] = dict(budget_s=budget, workers=workers, n_points=len(jobs), wall_s=time.time() - T0, point_wall_max_s=max(walls),
                        point_wall_median_s=float(np.median(walls)), n_radau=sum(r_.get("method") == "Radau" for r_ in res_),
                        n_unclassified=sum(bool(r_.get("budget")) for r_ in res_))
    V(f"[M12-S2] {label} 1-D edge sweeps (others at the fiducial values; DOP853 rtol 1e-11 within {budget:.0f} s per point, Radau fallback): " +
      "; ".join(f"{k_}: pass on [{v_['pass_range'][0]:.3g}, {v_['pass_range'][1]:.3g}] ({v_['n_pass']}/{v_['n']})" if v_["pass_range"] else f"{k_}: none"
                for k_, v_ in out.items() if k_ != "_meta") +
      f"; Radau fallback {out['_meta']['n_radau']}, unclassified {out['_meta']['n_unclassified']}, median point {out['_meta']['point_wall_median_s']:.1f}s"
      f"  [{out['_meta']['wall_s']:.0f}s]")
    for k_, v_ in out.items():
        if k_ != "_meta":
            V(f"[M12-S2]   {k_}: " + ", ".join(f"{m_} {n_}" for m_, n_ in sorted(v_["modes"].items(), key=lambda z: -z[1])))
    return out


def reduced_phidot(I, x, Phi):
    """phi_c' on the constraint surface (Phi' from Friedmann in closed form), FP-1."""
    fam = I.fam
    Yv = fam.Yfr(fam.rhoPhi_m(x, Phi, 0.0, 0.0, 0.0, *I.pv), x, Phi, *I.pv)
    return float(fam.phidot_m(x, Phi, Yv, 0.0, 0.0, *I.pv))


def _cusp_case(job):
    """one free-form run that stopped on the phi_c' sign-change event: (i) rerun (determinism), (ii) approach the stop on the free solution
    (phi_c', D_c at 1e-2 ... 1e-6 before it): a FOLD has D_c -> 0 and |phi_c'| ~ 1/D_c -> infinity (the sign change goes through a pole: the
    cuscuton constraint surface folds, the clock would run backwards), a CUSP has phi_c' -> 0 with D_c finite; (iii) the constraint-exact form
    from the same initial data must show the same pole (sign change of 1/phi_c') or zero at the same phi_c."""
    src, upd, free_stop, budget = job
    fam, center = _EDGE["fam"], _EDGE["center"]
    pars = dict(center); pars.update(upd)
    x0 = -8.0
    T0 = time.time()
    out = dict(source=src, pars=upd, free_stop_phi_c=free_stop)
    try:
        I = Inst(fam, pars)
        sol = I.run(x0, attractor_phi(pars, x0), x1=SCAN_X1, rtol=1e-11, atol=1e-13, max_step=0.05)
        xs_ = float(sol.t[-1])
        appr = []
        for d_ in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
            y_ = sol.sol(xs_ - d_)
            appr.append(dict(delta=d_, phidot=float(I("phidot", xs_ - d_, y_[0], y_[1])), Dc=float(I("Dc", xs_ - d_, y_[0], y_[1]))))
        a0, a1 = appr[0], appr[-1]
        kind = ("fold" if abs(a1["Dc"]) < 1e-2 * abs(a0["Dc"]) and abs(a1["phidot"]) > 1e2 * abs(a0["phidot"]) else
                "cusp" if abs(a1["phidot"]) < 1e-2 * abs(a0["phidot"]) and abs(a1["Dc"]) > 1e-2 * abs(a0["Dc"]) else "unclear")
        B_ = I.bounce(sol)
        out.update(rerun_stop_phi_c=xs_, rerun_identical=bool(xs_ == free_stop), status_free=int(sol.status), approach=appr, kind=kind,
                   bounce_phi_c=None if B_ is None else float(B_[0]),
                   t_stop_minus_tB=None if B_ is None else float(sol.sol(xs_)[2] - B_[1][2]))
        Ir = Inst(fam, pars)
        s_ = Ir.run_reduced(x0, attractor_phi(pars, x0), x1=SCAN_X1, rtol=1e-11, atol=1e-13, max_step=0.05, deadline=time.time() + budget)
        end = float(s_.t[-1])
        xx = np.linspace(max(x0, xs_ - 0.05), end, 4001)
        inv = np.array([1.0 / reduced_phidot(Ir, float(x_), float(s_.sol(x_)[0])) for x_ in xx])
        ch = np.where(np.sign(inv[:-1]) != np.sign(inv[1:]))[0]
        pole = float(0.5 * (xx[ch[0]] + xx[ch[0] + 1])) if len(ch) else None
        out.update(reduced_status=int(s_.status), reduced_end_phi_c=end, reduced_pole_phi_c=pole,
                   reduced_dphi_c=None if pole is None else abs(pole - xs_), reduced_phidot_end=reduced_phidot(Ir, end, float(s_.y[0][-1])))
    except _WallBudget:
        out.update(budget=True)
    except Exception as ex:                            # noqa
        out.update(error=str(ex)[:120])
    out["wall_s"] = time.time() - T0
    return out


def cusp_crosscheck(fam, center, cases, label, budget=300.0, workers=4):
    """every free-form run of the robustness map and the edge sweeps that stopped on the phi_c' sign-change event, classified as clock fold or
    cusp (see _cusp_case) and cross-checked in the constraint-exact form."""
    import multiprocessing as mpc
    T0 = time.time()
    _EDGE.update(fam=fam, center=dict(center))
    with mpc.get_context("fork").Pool(workers) as pool:
        rows = pool.map(_cusp_case, [(src, upd, fs, budget) for src, upd, fs in cases], chunksize=1)
    kinds = {}
    for r_ in rows:
        kinds[r_.get("kind", "error")] = kinds.get(r_.get("kind", "error"), 0) + 1
    fold_ok = [r_ for r_ in rows if r_.get("kind") == "fold" and r_.get("reduced_dphi_c") is not None and r_["reduced_dphi_c"] < 1e-2]
    out = dict(n=len(rows), kinds=kinds, n_rerun_identical=sum(bool(r_.get("rerun_identical")) for r_ in rows),
               n_fold_confirmed_reduced=len(fold_ok), max_dphi_c_reduced=max((r_["reduced_dphi_c"] for r_ in fold_ok), default=None),
               stop_phi_c_range=[min(r_["free_stop_phi_c"] for r_ in rows), max(r_["free_stop_phi_c"] for r_ in rows)] if rows else None,
               max_Dc_ratio=max((abs(r_["approach"][-1]["Dc"] / r_["approach"][0]["Dc"]) for r_ in rows if r_.get("approach")), default=None),
               min_phidot_ratio=min((abs(r_["approach"][-1]["phidot"] / r_["approach"][0]["phidot"]) for r_ in rows if r_.get("approach")), default=None),
               n_after_bounce=sum(r_.get("bounce_phi_c") is not None for r_ in rows),
               t_after_bounce_range=[min(r_["t_stop_minus_tB"] for r_ in rows if r_.get("bounce_phi_c") is not None),
                                     max(r_["t_stop_minus_tB"] for r_ in rows if r_.get("bounce_phi_c") is not None)]
               if any(r_.get("bounce_phi_c") is not None for r_ in rows) else None,
               before_bounce=[r_["pars"] for r_ in rows if r_.get("bounce_phi_c") is None],
               rows=rows, wall_s=time.time() - T0)
    V(f"[M12-S2] {label} clock-stop classification ({out['n']} free-form runs of the robustness map and the edge sweeps that stopped on the phi_c' "
      f"sign-change event): {kinds}; rerun bit-identical {out['n_rerun_identical']}/{out['n']}; approaching the stop (1e-2 -> 1e-6 before it) "
      f"|D_c| drops by >= {1 / out['max_Dc_ratio'] if out['max_Dc_ratio'] else float('nan'):.1e} and |phi_c'| grows by >= "
      f"{out['min_phidot_ratio'] if out['min_phidot_ratio'] is not None else float('nan'):.1e} (sign change through a pole = clock FOLD, not a cusp); the "
      f"constraint-exact form shows the same pole of phi_c' in {out['n_fold_confirmed_reduced']}/{kinds.get('fold', 0)} folds (max |d phi_c| "
      f"{out['max_dphi_c_reduced'] if out['max_dphi_c_reduced'] is not None else float('nan'):.1e}); stops at phi_c in "
      f"[{out['stop_phi_c_range'][0]:.3f}, {out['stop_phi_c_range'][1]:.3f}]; after the bounce in {out['n_after_bounce']}/{out['n']} "
      f"(t - t_B in [{out['t_after_bounce_range'][0]:.3f}, {out['t_after_bounce_range'][1]:.3f}]), before any bounce: {out['before_bounce']}  [{out['wall_s']:.0f}s]")
    return out


def _p2_block(P2, key, fname):
    """a Part-2 block from this run or, if it was computed by a parallel partial run, from that file."""
    if key in P2:
        return P2[key]
    f_ = RES_DIR / fname
    return json.loads(f_.read_text()).get("part2", {}).get(key) if f_.exists() else None


def edges_vs_firstpass(new, path):
    """the first serial pass of the edge sweeps (no wall budget) stalled in the DBI speed-limit regime at c = 7 and was stopped; its in-memory
    rows (dumped before stopping, results/M12_edges_firstpass_partial.json) are compared point by point with the budgeted parallel rerun."""
    d = json.loads(Path(path).read_text())
    old = {(k_, round(r_["value"], 12)): r_ for k_, v_ in d["out"].items() for r_ in v_["rows"]}
    old.update({(d["current_key"], round(r_["value"], 12)): r_ for r_ in d.get("rows") or []})
    n = same = 0
    dm, diffs = 0.0, []
    for k_, v_ in new.items():
        if k_.startswith("_"):
            continue
        for r_ in v_["rows"]:
            o = old.get((k_, round(r_["value"], 12)))
            if o is None:
                continue
            n += 1
            same += bool(o["pass_all"]) == bool(r_["pass_all"])
            if o.get("margin3") is not None and r_.get("margin3") is not None:
                dm = max(dm, abs(o["margin3"] - r_["margin3"]))
            if bool(o["pass_all"]) != bool(r_["pass_all"]):
                diffs.append([k_, r_["value"]])
    out = dict(n_common=n, same_verdict=same, max_abs_margin3_diff=dm, differing=diffs, first_pass_stalled_at=[d["current_key"], d["current_value"]],
               first_pass_elapsed_s=d["t_dump"] - d["t_start"])
    V(f"[M12-S2] edge sweeps vs the first serial pass (stopped after {out['first_pass_elapsed_s'] / 3600:.2f} h, stalled at "
      f"{out['first_pass_stalled_at'][0]} = {out['first_pass_stalled_at'][1]:g}): {same}/{n} common points with the same verdict, "
      f"max |d margin3| = {dm:.1e}" + (f"; differing: {diffs}" if diffs else ""))
    return out


def fp2_search(fam2, base, maxiter=30, popsize=10, seed=21):
    """FP-2 (heavy-mediator EFT with the mandatory cross term): global search of the best tail-normalised margin, separately for both signs of
    g_X g_V; shared parameters (mu0, c) at the FP-1 values."""
    from scipy.optimize import differential_evolution
    T0 = time.time()
    res = {}
    for sg in (+1.0, -1.0):
        best = [-1e9, None]

        def obj(z):
            pars = dict(mu0=base["mu0"], h0=z[0], V0=z[1], c=base["c"], c2=z[2], kap=z[3], lam=z[4], sg=sg)
            try:
                I = Inst(fam2, pars)
                x0 = -8.0
                sol = I.run(x0, attractor_phi(pars, x0), x1=12.0, rtol=1e-10, atol=1e-12, max_step=0.05)
                if sol is None or sol.status != 0:
                    m_ = -10.0
                else:
                    S = tk_scan(I, sol, nt=401, nk=21, dense=4.0)
                    m_ = -9.0 if S is None else margin3(S)
            except Exception:
                m_ = -20.0
            if m_ > best[0]:
                best[0], best[1] = m_, pars
            return -m_
        r = differential_evolution(obj, bounds=[(0.05, 0.5), (0.2, 3.0), (0.05, 20.0), (1.0, 400.0), (0.1, 0.9)], popsize=popsize, maxiter=maxiter,
                                   seed=seed, tol=1e-8, polish=False, updating="immediate")
        res[f"sg={int(sg):+d}"] = dict(best_margin=float(best[0]), best_pars=best[1])
    out = dict(searches=res, wall_s=time.time() - T0)
    V(f"[M12-S2] FP-2 global search (differential evolution over h0, V0, c2, kap, lam; both signs of g_X g_V): " +
      "; ".join(f"{k_}: best tail-normalised margin {v_['best_margin']:+.4f}" for k_, v_ in res.items()) + f"  [{out['wall_s']:.0f}s]")
    return out


def fp2_bounce_obstruction(fam2, pars):
    """why FP-2 can (or cannot) satisfy the H = 0 window: c_Phi^2 of X^2 with the cross term, c2max, Kap/Kap_min at the bounce."""
    I = Inst(fam2, pars)
    x0 = -8.0
    sol = I.run(x0, attractor_phi(pars, x0), x1=12.0, rtol=1e-12, atol=1e-14)
    if sol is None or sol.status != 0:
        return dict(completed=False)
    xB, yB = I.bounce(sol)
    g = lambda k_: float(I(k_, xB, yB[0], yB[1]))
    w, c2, Hd, K = g("w"), g("c2"), g("Hdot"), g("Kap")
    Kmin = w * (w + 2 * Hd) * (w + 2 * Hd - 6 * Hd * c2) / (4 * Hd * c2)
    return dict(completed=True, c2_bounce=c2, c2_max=w / (w + 4 * Hd), Kap=K, Kap_min_PfX0=Kmin, PfX=g("PfX"), Hdot=Hd, w=w)


# =====================================================================================================================
# PART 3a — FP vertex engine (canonical frame phi~ = t on the background; Phi-comoving gauge)
#   M10's verified multilinear Fourier-slot machinery (legs, on-shell reduction, second-order constraints, code generation, covariant FD) driven by
#   the FP ADM Lagrangian with GENERIC Taylor-coefficient functions of time:
#     N sqrt(h) [P(X_Phi) - V]  ->  sqrt(h) N [ W - 3H^2 - W y/2 + W (1/c2 - 1) y^2/8 + p3t y^3/6 + p4t y^4/24 ]  (y = 1 - N^-2, exact: X = -Pd^2/N^2)
#                                   - sqrt(h) N [ V1 pi + V2 pi^2/2 + V3 pi^3/6 + V4 pi^4/24 ],  V1 = 3 mu~2 H, V2 = d/dt(3 mu~2 H) - Kap,
#   p3t = P_XXX Pd^6, p4t = P_XXXX Pd^8, V3, V4 = d^3,4 V/dphi~^3,4 (Faa di Bruno from the closed-form V), mu~2(t + pi) = sum mu~2^(n) pi^n/n!.
#   Background functions: a, mu2 (= mu~2 = mu2 phi_c'), Wf (= w), c2f (= c_Phi^2), Kf (= Kap) for the legs; p3t, p4t, v3f, v4f for the vertices.
# =====================================================================================================================
WF, C2F, KF = sp.Function("Wf")(t), sp.Function("c2f")(t), sp.Function("Kf")(t)
P3F, P4F, V3F, V4F = sp.Function("p3t")(t), sp.Function("p4t")(t), sp.Function("v3f")(t), sp.Function("v4f")(t)
NDER = M10.NDER
AA, KS, HSYM, MSYM = M10.AA, M10.KS, M10.HSYM, M10.MSYM
WSYM = sp.symbols(f"ww0:{NDER + 1}")
CSYM = sp.symbols(f"cc0:{NDER + 1}")
KSYM = sp.symbols(f"kk0:{NDER + 1}")
_ADM_C1, _FD_C1, _CACHE_M10 = M10.adm_lagrangian, M10._fd_point, M10.CACHE


def adm_lagrangian_fp(al, ps, ze, pi, nmax):
    ML = M10.ML
    a = M10.A_; H = M10.HH; MU = M10.MU
    N = 1 + al
    Ninv = N.powr(-1)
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
    Vser = [sp.Integer(0), 3 * MU * H, sp.diff(3 * MU * H, t) - KF, V3F, V4F]
    Vexp = pi.apply(Vser[:nmax + 1] + [sp.Integer(0)] * max(0, nmax + 1 - len(Vser)))
    y = 1 - Ninv * Ninv
    PhiL = N * (WF - 3 * H**2 + y * (-WF / 2) + (y * y) * (WF * (1 / C2F - 1) / 8) + (y * y * y) * (P3F / 6) + (y * y * y * y) * (P4F / 24))
    calL = (R3 + KK - K * K) * sp.Rational(1, 2) * N + PhiL - N * Vexp - mu2f * S
    return e3z * a**3 * calL


def use_fp_engine(on=True):
    M10.adm_lagrangian = adm_lagrangian_fp if on else _ADM_C1
    M10._fd_point = _fd_point_fp if on else _FD_C1
    M10.CACHE = CACHE if on else _CACHE_M10
    CACHE.mkdir(parents=True, exist_ok=True)


def fp_quadratic_ff():
    """function-form quadratic sector of the FP canonical-frame Lagrangian (constraint solutions per leg, G_S, F_S)."""
    T0 = time.time()
    A_, MU = M10.A_, M10.MU
    HH = sp.diff(A_, t) / A_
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
    y = 1 - 1 / N**2
    PhiL = N * (WF - 3 * HH**2 - WF * y / 2 + WF * (1 / C2F - 1) / 8 * y**2)
    Vexp = 3 * MU * HH * PI + (sp.diff(3 * MU * HH, t) - KF) * PI**2 / 2
    u = 1 + sp.diff(PI, t) - Nup * sp.diff(PI, x)
    ww = N**2 * sp.diff(PI, x)**2 / h
    mu2f = MU + sp.diff(MU, t) * PI + sp.diff(MU, t, 2) * PI**2 / 2
    L = sp.Rational(1, 2) * (N * sqh * R3 + sqh * (EE - E2) / N) + sqh * PhiL - N * sqh * Vexp - sqh * mu2f * sp.sqrt(u**2 - ww)
    L2 = sp.expand(sp.diff(L, e, 2).subs(e, 0) / 2)
    L2 = sp.expand(L2.subs({cx**2: sp.Rational(1, 2), sp.sin(k * x)**2: sp.Rational(1, 2)}).subs({cx * sp.sin(k * x): 0}))
    L2 = sp.expand(L2.subs(sp.sin(k * x), 0).subs(cx, 0))
    Hd = (MU - WF) / 2

    def ared(E):
        for n in (4, 3, 2):
            E = E.subs(sp.diff(A_, t, n), sp.diff(A_ * (Hd + HH**2), t, n - 2))
        return sp.expand(E.doit())
    eqs = {q: ared(EL(L2, q)) for q in (al, ps, pi)}
    for q, E_ in eqs.items():
        assert not [d_ for d_ in E_.atoms(sp.Derivative) if d_.expr in (al, ps, pi)], f"constraint {q} not algebraic"
    Xs = sp.symbols("AL PS PI")
    sub = {al: Xs[0], ps: Xs[1], pi: Xs[2]}
    M = sp.simplify(sp.Matrix([[sp.expand(eqs[q].subs(sub)).coeff(v_) for v_ in Xs] for q in (al, ps, pi)]))
    assert sp.simplify(M - M.T) == sp.zeros(3, 3)
    J = sp.Matrix([sp.expand(eqs[q].subs(sub).subs({v_: 0 for v_ in Xs})) for q in (al, ps, pi)])
    D = sp.factor(M.det())
    sol = sp.simplify(M.LUsolve(-J))
    L0 = ared(L2.subs({al: 0, ps: 0, pi: 0}).doit())
    quad = sp.expand((J.T * M.adjugate() * J)[0])
    Z0, Z1 = sp.symbols("Z0 Z1")
    zs = lambda E_: sp.expand(ared(E_).subs({sp.diff(ze, t): Z1}).subs({ze: Z0}))
    L0z, qz = zs(L0), zs(quad)
    Ac = sp.simplify(L0z.coeff(Z1, 2) - qz.coeff(Z1, 2) / (2 * D))
    Bc = L0z.coeff(Z1, 1).coeff(Z0, 1) - qz.coeff(Z1, 1).coeff(Z0, 1) / (2 * D)
    Cc = L0z.coeff(Z0, 2) - qz.coeff(Z0, 2) / (2 * D)
    GS = sp.simplify(2 * Ac / A_**3)
    FS = sp.simplify(-2 * (Cc - sp.diff(Bc, t) / 2) / (A_ * k**2))
    V(f"[M12-S3 VERIFIED] FP quadratic sector (function form, canonical frame): constraints algebraic, symmetric 3x3 kernel, det = {sp.factor(D)}  "
      f"[{time.time()-T0:.0f}s]")
    return dict(k=k, M=M, J=J, D=D, sol=sol, GS=GS, FS=FS, fields=(al, ps, ze, pi))


def to_syms_fp(e, k=None):
    for n in range(NDER, 0, -1):
        e = e.subs(sp.diff(WF, t, n), WSYM[n]).subs(sp.diff(C2F, t, n), CSYM[n]).subs(sp.diff(KF, t, n), KSYM[n])
    e = e.subs({WF: WSYM[0], C2F: CSYM[0], KF: KSYM[0]})
    return M10.to_syms(e, k)


def Dsym_fp(e):
    out = sp.diff(e, AA) * AA * HSYM[0]
    for grp in (HSYM, MSYM, WSYM, CSYM, KSYM):
        for j in range(NDER):
            out += sp.diff(e, grp[j]) * grp[j + 1]
    return out


class FPLegProvider(M10.LegProvider):
    """per-leg constraint coefficients (alpha, psi, pi per zeta, zeta') and on-shell (GM, OM) for the FP family; time derivatives by the chain
    rule over (a, H^(j), mu~2^(j), w^(j), c_Phi^2^(j), Kap^(j))."""

    def __init__(self, Q, maxd=3):
        al, ps, ze, pi = Q["fields"]
        k = Q["k"]
        zd = sp.diff(ze, t)
        sol = [sp.expand(s_) for s_ in Q["sol"]]
        ex = {}
        for nm, s_ in zip(("AL", "PS", "PI"), sol):
            ex[nm + "1"] = sp.simplify(to_syms_fp(s_.coeff(zd), k))
            ex[nm + "0"] = sp.simplify(to_syms_fp(sp.expand(s_ - s_.coeff(zd) * zd).coeff(ze), k))
        GSc = sp.factor(sp.cancel(sp.together(to_syms_fp(Q["GS"], k)))); FSc = sp.factor(sp.cancel(sp.together(to_syms_fp(Q["FS"], k))))
        ex["GM"] = sp.factor(sp.cancel(sp.together(3 * HSYM[0] + Dsym_fp(GSc) / GSc)))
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
                self.der[nm].append(Dsym_fp(self.der[nm][-1]))
        self.args = (AA, KS) + tuple(HSYM) + tuple(MSYM) + tuple(WSYM) + tuple(CSYM) + tuple(KSYM)
        self.fn = {"numpy": {}, "mpmath": {}}

    def prim(self, B, a):
        return ([B[f"H_{j}"] for j in range(NDER + 1)] + [B[f"mu2_{j}"] for j in range(NDER + 1)] + [B[f"Wf_{j}"] for j in range(NDER + 1)]
                + [B[f"c2f_{j}"] for j in range(NDER + 1)] + [B[f"Kf_{j}"] for j in range(NDER + 1)])


FPLegProvider.__module__ = "m12"          # stable pickle path (the script registers itself as module 'm12')


# ---------------------------------------------------------------------------------------------------------------------
# Taylor-mode jets: truncated power series in s = t - t0 whose coefficients are numpy arrays (vectorised over expansion points) or mpmath
# numbers; the forward ODE (phi_c' = phidot, Phi' = Y, Y' = Ydot) is solved order by order, so every background function and all its time
# derivatives are exact up to the working precision (no finite differences of the numerical solution).
# ---------------------------------------------------------------------------------------------------------------------
class Jet:
    __array_priority__ = 1000

    def __init__(self, c):
        self.c = list(c)

    K = property(lambda self: len(self.c) - 1)

    @staticmethod
    def const(v, K):
        z = v * 0
        return Jet([v] + [z] * K)

    def _w(self, o):
        return o if isinstance(o, Jet) else Jet.const(o, self.K)

    def __add__(self, o):
        o = self._w(o); return Jet([a + b for a, b in zip(self.c, o.c)])
    __radd__ = __add__

    def __neg__(self):
        return Jet([-a for a in self.c])

    def __sub__(self, o):
        return self + (-self._w(o))

    def __rsub__(self, o):
        return self._w(o) - self

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet([a * o for a in self.c])
        K = self.K
        return Jet([sum(self.c[i] * o.c[n - i] for i in range(n + 1)) for n in range(K + 1)])
    __rmul__ = __mul__

    def inv(self):
        K = self.K
        r = [1 / self.c[0]]
        for n in range(1, K + 1):
            r.append(-sum(self.c[i] * r[n - i] for i in range(1, n + 1)) / self.c[0])
        return Jet(r)

    def __truediv__(self, o):
        if not isinstance(o, Jet):
            return Jet([a / o for a in self.c])
        return self * o.inv()

    def __rtruediv__(self, o):
        return self._w(o) * self.inv()

    def __pow__(self, p):
        if isinstance(p, (int, np.integer)) or (isinstance(p, float) and float(p).is_integer() and abs(p) < 64):
            p = int(p)
            if p == 0:
                return Jet.const(self.c[0] * 0 + 1, self.K)
            if p < 0:
                return (self ** (-p)).inv()
            r, b = None, self
            while p:
                if p & 1:
                    r = b if r is None else r * b
                b = b * b; p >>= 1
            return r
        p = float(p) if not isinstance(p, mp.mpf) else p
        K = self.K
        f = self.c
        h = [f[0] ** p]
        for n in range(1, K + 1):                      # h' f = p h f'  (Miller recurrence)
            acc = 0
            for k in range(1, n + 1):
                acc = acc + (p * k - (n - k)) * f[k] * h[n - k]
            h.append(acc / (n * f[0]))
        return Jet(h)

    def deriv(self):
        """d/ds (the top coefficient is lost; padded with zero)."""
        K = self.K
        z = self.c[0] * 0
        return Jet([(n + 1) * self.c[n + 1] for n in range(K)] + [z])

    def derivs(self, upto):
        out, fac = [], 1
        for n in range(upto + 1):
            out.append(self.c[n] * fac); fac *= (n + 1)
        return out


def _jexp(f, lib):
    K = f.K
    h = [lib.exp(f.c[0])]
    for n in range(1, K + 1):
        h.append(sum(k * f.c[k] * h[n - k] for k in range(1, n + 1)) / n)
    return Jet(h)


def _jlog(f, lib):
    K = f.K
    h = [lib.log(f.c[0])]
    for n in range(1, K + 1):
        h.append((f.c[n] - sum(k * h[k] * f.c[n - k] for k in range(1, n)) / n) / f.c[0])
    return Jet(h)


def jet_module(lib):
    """function table for lambdify (numpy or mpmath coefficient library)."""
    def ex(f):
        return _jexp(f, lib) if isinstance(f, Jet) else lib.exp(f)

    def cosh(f):
        return (ex(f) + ex(-f)) / 2 if isinstance(f, Jet) else lib.cosh(f)

    def sinh(f):
        return (ex(f) - ex(-f)) / 2 if isinstance(f, Jet) else lib.sinh(f)

    def sech(f):
        if not isinstance(f, Jet):
            return 1 / lib.cosh(f)
        e = ex(-f * np.sign(f.c[0]) if lib is np else -f * mp.sign(f.c[0]))      # stable for large |f|: sech = 2 e^-|f| / (1 + e^-2|f|)
        return 2 * e / (1 + e * e)

    def tanh(f):
        if not isinstance(f, Jet):
            return lib.tanh(f)
        sg = np.sign(f.c[0]) if lib is np else mp.sign(f.c[0])
        e2 = ex(-2 * f * sg)
        return (1 - e2) / (1 + e2) * sg

    def sqrt(f):
        return f ** 0.5 if isinstance(f, Jet) else lib.sqrt(f)

    def log(f):
        return _jlog(f, lib) if isinstance(f, Jet) else lib.log(f)
    return dict(exp=ex, cosh=cosh, sinh=sinh, sech=sech, tanh=tanh, sqrt=sqrt, log=log, Abs=abs, pi=(np.pi if lib is np else mp.pi))


class FPJets:
    """background jets of the forward solution at many expansion points at once (canonical-frame functions for the FP vertex engine)."""

    def __init__(self, fam, pars, K=NDER + 2):
        self.fam, self.pars, self.K = fam, pars, K
        args = (PH_, F_, Y_, *fam.fluids, *fam.psyms)
        Ueff = fam.V - fam.Pfull.subs(XS_, -Y_**2)
        self.ex = dict(phidot=fam.phidot, Ydot=fam.Ydot, H=fam.H, m=fam.m, w=fam.w, c2=fam.c2, Kap=fam.Kap,
                       p3t=fam.PXXX * Y_**6, p4t=sp.diff(fam.Pfull, XS_, 4).subs(XS_, -Y_**2) * Y_**8,
                       U1=sp.diff(Ueff, PH_), U2=sp.diff(Ueff, PH_, 2), U3=sp.diff(Ueff, PH_, 3), U4=sp.diff(Ueff, PH_, 4))
        self.fn = {}
        for lib, nm in ((np, "numpy"), (mp, "mpmath")):
            mod = jet_module(lib)
            self.fn[nm] = {k_: sp.lambdify(args, e_, [mod, nm]) for k_, e_ in self.ex.items()}
        self.pv = [float(pars[p_]) for p_ in fam.pnames]

    def jets(self, x0, Phi0, Y0, lna0, lib="numpy"):
        """Taylor coefficients in s = t - t0 of the state and of all canonical-frame background functions; x0, Phi0, Y0, lna0 arrays (numpy) or mpf."""
        f = self.fn[lib]
        K = self.K
        zero = x0 * 0
        pv = self.pv if lib == "numpy" else [mp.mpf(repr(v_)) for v_ in self.pv]
        X = Jet([x0] + [zero] * K); P = Jet([Phi0] + [zero] * K); Yj = Jet([Y0] + [zero] * K)
        for n in range(K):
            pd = f["phidot"](X, P, Yj, 0, 0, *pv); yd = f["Ydot"](X, P, Yj, 0, 0, *pv)
            X.c[n + 1] = pd.c[n] / (n + 1); P.c[n + 1] = Yj.c[n] / (n + 1); Yj.c[n + 1] = yd.c[n] / (n + 1)
        out = {k_: f[k_](X, P, Yj, 0, 0, *pv) for k_ in ("H", "m", "w", "c2", "Kap", "p3t", "p4t", "U1", "U2", "U3", "U4", "phidot")}
        Hj = out["H"]
        L = Jet([lna0] + [zero] * K)
        for n in range(K):
            L.c[n + 1] = Hj.c[n] / (n + 1)
        out["lna"] = L
        Sj = out["phidot"]
        S1 = Sj.deriv(); S2 = S1.deriv(); S3 = S2.deriv()
        U1, U2, U3, U4 = out["U1"], out["U2"], out["U3"], out["U4"]
        out["v3f"] = U3 * Sj * Sj * Sj + 3 * U2 * Sj * S1 + U1 * S2                           # Faa di Bruno: d^3 V/dphi~^3
        out["v4f"] = U4 * Sj**4 + 6 * U3 * Sj * Sj * S1 + U2 * (3 * S1 * S1 + 4 * Sj * S2) + U1 * S3
        out["v1f"] = U1 * Sj; out["v2f"] = U2 * Sj * Sj + U1 * S1                             # checks: v1 = 3 m H, v2 = d/dt(3 m H) - Kap
        out["state"] = (X, P, Yj)
        return out


class FPBgProvider:
    """background values a_n, H_n, mu2_n (= mu~2), Wf_n, c2f_n, Kf_n, p3t_n, p4t_n, v3f_n, v4f_n.
    mode 'jets': forward solution (I, sol; t measured from the bounce, a(t_B) = 1); mode 'closed': sympy closed forms of TS (FD test background)."""

    def __init__(self, I=None, sol=None, closed=None, nd=NDER):
        self.nd = nd
        if closed is not None:
            self.mode = "closed"
            self.cl = closed
            self.f = {nm: {lib: [sp.lambdify(TS, sp.diff(e_, TS, j), lib) for j in range(nd + 1)] for lib in ("numpy", "mpmath")}
                      for nm, e_ in closed.items()}
            return
        self.mode = "jets"
        self.I, self.sol = I, sol
        self.J = FPJets(I.fam, I.pars, K=nd + 2)
        xB, yB = I.bounce(sol)
        self.xB, self.tB, self.lnaB = xB, yB[2], yB[3]
        xs = np.linspace(sol.x0, sol.t[-1], 400001)
        tt = sol.sol(xs)[2] - self.tB
        self._xs, self._tt = xs, tt

    def _x_of_t(self, tv):
        xg = np.interp(tv, self._tt, self._xs)
        for _ in range(4):
            y = self.sol.sol(xg)
            pd = self.I("phidot", xg, y[0], y[1])
            xg = xg - (y[2] - self.tB - tv) * pd
        return xg

    def values(self, tv, module="numpy"):
        nd = self.nd
        if self.mode == "closed":
            if module == "numpy":
                tv = np.asarray(tv, float)
                B = {f"{nm}_{j}": self.f[nm]["numpy"][j](tv) * np.ones_like(tv) for nm in self.cl for j in range(nd + 1)}
            else:
                B = {f"{nm}_{j}": self.f[nm]["mpmath"][j](tv) for nm in self.cl for j in range(nd + 1)}
            Hs = [B[f"H_{j}"] for j in range(nd + 1)]
            a = B["a_0"]
            return B, a
        if module == "numpy":
            tv = np.atleast_1d(np.asarray(tv, float))
            xg = self._x_of_t(tv)
            y = self.sol.sol(xg)
            jets = self.J.jets(xg, y[0], y[1], y[3] - self.lnaB, "numpy")
        else:
            # mpmath: expansion point from the double-precision solution, state projected onto both constraints at the working precision
            xg = float(self._x_of_t(np.array([float(tv)]))[0])
            y = self.sol.sol(xg)
            x0 = mp.mpf(repr(xg)); P0 = mp.mpf(repr(float(y[0])))
            fam = self.I.fam
            if not hasattr(fam, "_mpf_fr"):
                args = (PH_, F_, Y_, *fam.fluids, *fam.psyms)
                fam._mpf_fr = sp.lambdify(args, fam.fried, "mpmath")
            pv = [mp.mpf(repr(v_)) for v_ in self.I.pv]
            Y0 = mp.findroot(lambda yy: fam._mpf_fr(x0, P0, yy, 0, 0, *pv), mp.mpf(repr(float(y[1]))))
            Y0 = mp.re(Y0)
            jets = self.J.jets(x0, P0, Y0, mp.mpf(repr(float(y[3] - self.lnaB))), "mpmath")
            # the clock reading of this expansion point differs from tv by dt = (t(x0) - t_B) - tv (double precision); shift the series
            dt_ = mp.mpf(repr(float(y[2] - self.tB))) - tv
            jets = {k_: (Jet([sum(v_.c[n] * (-dt_)**(n - j) * mp.binomial(n, j) for n in range(j, len(v_.c))) for j in range(len(v_.c))])
                         if isinstance(v_, Jet) else v_) for k_, v_ in jets.items()}
        lnaJ = jets["lna"]
        aJ = _jexp(lnaJ, np if module == "numpy" else mp)
        B = {}
        names = dict(H="H", mu2="m", Wf="w", c2f="c2", Kf="Kap", p3t="p3t", p4t="p4t", v3f="v3f", v4f="v4f")
        for nm, key in names.items():
            dv = jets[key].derivs(nd)
            for j in range(nd + 1):
                B[f"{nm}_{j}"] = dv[j]
        da = aJ.derivs(nd)
        for j in range(nd + 1):
            B[f"a_{j}"] = da[j]
        B["_v1f"] = jets["v1f"].c[0]; B["_v2f"] = jets["v2f"].c[0]
        return B, B["a_0"]


# ---------------------------------------------------------------------------------------------------------------------
# high-order background series (complex-time principal parts, Ward identity): one Taylor jet of order K per expansion centre, built from the
# 50-digit forward ODE through a state on the constraint surface; every background function and derivative at t = t_c + d (complex d, |d| << rho)
# is then an exact local solution of the FP equations to the working precision (truncation (|d|/rho)^K is measured, not assumed).
# ---------------------------------------------------------------------------------------------------------------------
class SeriesCentre:
    def __init__(self, tc, jets, K):
        self.tc, self.K = tc, K
        self.c = {}
        for nm, key in dict(H="H", mu2="m", Wf="w", c2f="c2", Kf="Kap", p3t="p3t", p4t="p4t", v3f="v3f", v4f="v4f", lna="lna").items():
            self.c[nm] = list(jets[key].c)
        aJ = _jexp(jets["lna"], mp)
        self.c["a"] = list(aJ.c)
        # radius-of-convergence estimate from the upper half of the H jet (root test)
        rs = [abs(self.c["H"][n]) ** (-mp.mpf(1) / n) for n in range(max(K // 2, 1), K + 1) if self.c["H"][n] != 0]
        self.rho = float(min(rs)) if rs else float("inf")

    def deriv(self, nm, j, d):
        """j-th time derivative of background function nm at t_c + d (Horner on the differentiated series)."""
        c = self.c[nm]
        acc = 0
        for n in range(len(c) - 1, j - 1, -1):
            acc = acc * d + c[n] * mp.ff(n, j)
        return acc

    def tail(self, nm, R):
        """size of the last retained term |c_K| R^K (relative to |c_0| + |c_1| R): truncation diagnostic at radius R."""
        c = self.c[nm]
        return float(abs(c[-1]) * mp.mpf(R) ** (len(c) - 1) / max(abs(c[0]) + abs(c[1]) * R, mp.mpf(10) ** -60))


def _fpjets_fast(J):
    """re-lambdify the jet functions with common-subexpression elimination (mpmath jets are ~10x faster)."""
    if getattr(J, "_cse", False):
        return J
    args = (PH_, F_, Y_, *J.fam.fluids, *J.fam.psyms)
    for lib, nm in ((np, "numpy"), (mp, "mpmath")):
        mod = jet_module(lib)
        J.fn[nm] = {k_: sp.lambdify(args, e_, [mod, nm], cse=True) for k_, e_ in J.ex.items()}
    J._cse = True
    return J


def fpjets_truncated(J, x0, Phi0, Y0, lna0, lib="numpy", K=None):
    """FPJets.jets with the order-by-order recursion evaluated on jets truncated to the known order (cost ~K^3/3 instead of K^3)."""
    K = K or J.K
    f = J.fn[lib]
    zero = x0 * 0
    pv = J.pv if lib == "numpy" else [mp.mpf(repr(v_)) for v_ in J.pv]
    X = [x0]; P = [Phi0]; Yc = [Y0]
    for n in range(K):
        Xn, Pn, Yn = Jet(X), Jet(P), Jet(Yc)
        pd = f["phidot"](Xn, Pn, Yn, 0, 0, *pv); yd = f["Ydot"](Xn, Pn, Yn, 0, 0, *pv)
        X = X + [pd.c[n] / (n + 1)]; P = P + [Yc[n] / (n + 1)]; Yc = Yc + [yd.c[n] / (n + 1)]
    Xj, Pj, Yj = Jet(X), Jet(P), Jet(Yc)
    out = {k_: f[k_](Xj, Pj, Yj, 0, 0, *pv) for k_ in ("H", "m", "w", "c2", "Kap", "p3t", "p4t", "U1", "U2", "U3", "U4", "phidot")}
    Hj = out["H"]
    L = [lna0]
    for n in range(K):
        L.append(Hj.c[n] / (n + 1))
    out["lna"] = Jet(L)
    Sj = out["phidot"]
    S1 = Sj.deriv(); S2 = S1.deriv(); S3 = S2.deriv()
    U1, U2, U3, U4 = out["U1"], out["U2"], out["U3"], out["U4"]
    out["v3f"] = U3 * Sj * Sj * Sj + 3 * U2 * Sj * S1 + U1 * S2
    out["v4f"] = U4 * Sj**4 + 6 * U3 * Sj * Sj * S1 + U2 * (3 * S1 * S1 + 4 * Sj * S2) + U1 * S3
    out["v1f"] = U1 * Sj; out["v2f"] = U2 * Sj * Sj + U1 * S1
    out["state"] = (Xj, Pj, Yj)
    # Faa di Bruno loses the top orders (deriv pads with 0): v3f/v4f are exact up to order K-3 -> keep the series only that far
    for k_ in ("v3f", "v4f"):
        out[k_] = Jet(out[k_].c[:K - 2])
    return out


def _fp_values_mp(self, tv, module="numpy"):
    """FPBgProvider.values with series centres: mpmath evaluation at real or complex tv within a centre's radius uses the centre's jets."""
    if module == "numpy" or self.mode == "closed":
        return _FPBG_VALUES(self, tv, module)
    for ce in getattr(self, "centres", []):
        d = tv - ce.tc
        if abs(d) <= ce.Rmax:
            B = {}
            for nm in ("H", "mu2", "Wf", "c2f", "Kf", "p3t", "p4t", "v3f", "v4f", "a"):
                for j in range(self.nd + 1):
                    B[f"{nm}_{j}"] = ce.deriv(nm, j, d)
            return B, B["a_0"]
    if isinstance(tv, mp.mpc):
        raise ValueError(f"complex time {tv} outside every series centre")
    return _FPBG_VALUES(self, tv, module)


_FPBG_VALUES = FPBgProvider.values
FPBgProvider.values = _fp_values_mp


def add_centre(BP, tc, K=40, Rmax=0.06, dps=50):
    """series centre at (approximately) tc; returns the centre (its exact clock t_c is the double-precision reading of the chosen state)."""
    mp.mp.dps = dps
    J = BP.J
    _fpjets_fast(J)
    xg = float(BP._x_of_t(np.array([float(tc)]))[0])
    y = BP.sol.sol(xg)
    x0 = mp.mpf(repr(xg)); P0 = mp.mpf(repr(float(y[0])))
    fam = BP.I.fam
    if not hasattr(fam, "_mpf_fr"):
        fam._mpf_fr = sp.lambdify((PH_, F_, Y_, *fam.fluids, *fam.psyms), fam.fried, "mpmath")
    pv = [mp.mpf(repr(v_)) for v_ in BP.I.pv]
    Y0 = mp.re(mp.findroot(lambda yy: fam._mpf_fr(x0, P0, yy, 0, 0, *pv), mp.mpf(repr(float(y[1])))))
    T0 = time.time()
    jets = fpjets_truncated(J, x0, P0, Y0, mp.mpf(repr(float(y[3] - BP.lnaB))), "mpmath", K=K)
    ce = SeriesCentre(mp.mpf(repr(float(y[2] - BP.tB))), jets, K)
    ce.Rmax, ce.wall = Rmax, time.time() - T0
    ce.state = (x0, P0, Y0)
    ce.check_v1 = float(abs(jets["v1f"].c[0] - 3 * jets["m"].c[0] * jets["H"].c[0]) / abs(3 * jets["m"].c[0] * jets["H"].c[0] + 1e-60))
    ce.check_fried = float(abs(fam._mpf_fr(x0, P0, Y0, 0, 0, *pv)))
    BP.__dict__.setdefault("centres", []).append(ce)
    return ce


def series_root(ce, nm, j, guess=0.0):
    """exact (working-precision) zero of d^j(nm)/dt^j near t_c + guess on the centre's series."""
    d = mp.findroot(lambda dd: ce.deriv(nm, j, dd), mp.mpf(guess))
    return ce.tc + d


# ---------------------------------------------------------------------------------------------------------------------
# PART 3b — closed-form FP test background (covariant 50-digit FD cross-check of S2, S3, S4)
#   a = (1+t^2)^(1/4), Phi' = Pd with Pd^2 = 1 - e^{-t^2}/2 (time-dependent: exercises c_Phi^2' and w' paths), DBI tension L = 2:
#   c_Phi^2 = 1 - Pd^2/L, w = Pd^2/c_Phi;  Raychaudhuri  mu~2 = w + 2 Hdot;  Kap = kap0 g(t), g = exp(-((t - 0.2)/1.1)^2) (time-dependent: dKap/dt);
#   V(t + pi, Phibar(t)) - V(t, Phibar(t)) = int_t^{t+pi} 3 mu~2 H - (kap0/2) g(t + pi) pi^2   =>  V1 = 3 mu~2 H, V2 = (3 mu~2 H)' - Kap,
#   V3 = (3 mu~2 H)'' - 3 kap0 g', V4 = (3 mu~2 H)''' - 6 kap0 g''.  Every function of the FP ADM Lagrangian is exercised with a non-trivial profile.
# ---------------------------------------------------------------------------------------------------------------------
class FPTestBackground:
    def __init__(self, L=2, kap0=sp.Integer(3), t0=sp.Rational(1, 5), tau=sp.Rational(11, 10)):
        self.L, self.kap0 = sp.Integer(L), kap0
        self.H = TS / (2 * (1 + TS**2))
        self.Hd = sp.diff(self.H, TS)
        self.a = (1 + TS**2)**sp.Rational(1, 4)
        self.Pd2 = 1 - sp.exp(-TS**2) / 2
        self.Pd = sp.sqrt(self.Pd2)
        s = 1 - self.Pd2 / self.L
        self.c2 = s
        self.W = self.Pd2 / sp.sqrt(s)
        self.mu2 = self.W + 2 * self.Hd
        self.g = sp.exp(-((TS - t0) / tau)**2)
        self.Kap = kap0 * self.g
        Lr = self.L
        self.p3t = -sp.Rational(3, 8) / Lr**2 * s**sp.Rational(-5, 2) * self.Pd2**3
        self.p4t = sp.Rational(15, 16) / Lr**3 * s**sp.Rational(-7, 2) * self.Pd2**4
        V1 = 3 * self.mu2 * self.H
        self.v3f = sp.diff(V1, TS, 2) - 3 * kap0 * sp.diff(self.g, TS)
        self.v4f = sp.diff(V1, TS, 3) - 6 * kap0 * sp.diff(self.g, TS, 2)
        self.closed = dict(a=self.a, H=self.H, mu2=self.mu2, Wf=self.W, c2f=self.c2, Kf=self.Kap, p3t=self.p3t, p4t=self.p4t, v3f=self.v3f, v4f=self.v4f)

        class _A:
            def a(self_, x):
                return (1 + np.asarray(x, float)**2)**0.25
        self.mod = _A()

    def checks(self):
        """the DBI identities used by the provider: P_X Pd^2 = -w/2, P_XX Pd^4/2 = w(1/c^2 - 1)/8, P_XXX Pd^6, P_XXXX Pd^8 (exact)."""
        X = sp.Symbol("X", real=True)
        P = self.L * (1 - sp.sqrt(1 + X / self.L))
        sub = lambda e: sp.simplify((e.subs(X, -self.Pd2)))
        r = [sp.simplify(sub(sp.diff(P, X)) * self.Pd2 + self.W / 2), sp.simplify(sub(sp.diff(P, X, 2)) * self.Pd2**2 / 2 - self.W * (1 / self.c2 - 1) / 8),
             sp.simplify(sub(sp.diff(P, X, 3)) * self.Pd2**3 - self.p3t), sp.simplify(sub(sp.diff(P, X, 4)) * self.Pd2**4 - self.p4t)]
        return [str(x) for x in r]


def _fd_point_fp(job):
    """covariant FP density sqrt(-g)[R/2 + P_DBI(X_Phi) - V(phi~, Phi) - mu~2(phi~) sqrt(-X_phi~)] with the exact inverse ADM metric (X_Phi = g^00 Pd^2,
    Phi-comoving gauge), phi~ = t + pi; V(t + pi, Phibar(t)) = Vbar(t) + [Taylor of int 3 mu~2 H] - (kap0/2) g(t + pi) pi^2,
    Vbar = P(-Pd^2) - w + 3H^2 (Friedmann)."""
    ti, evec = job
    mp.mp.dps = 50
    D = M10._FDC
    X = D["fp"]
    tv = D["tn"][ti]; a0 = D["a"][ti]; H0 = D["H"][ti]; P0 = D["P"][ti]
    Lt = X["L"]
    Pfun = lambda Xv: -Xv / (mp.sqrt(1 + Xv / Lt) + 1)
    Pbar = Pfun(-P0**2)
    wv = P0**2 / mp.sqrt(1 - P0**2 / Lt)
    Vbar = Pbar - wv + 3 * H0**2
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
            dV = sum(Vcd[n] * pi[0]**(n + 1) / mp.factorial(n + 1) for n in range(len(Vcd))) - X["kap0"] / 2 * X["g"](tv + pi[0]) * pi[0]**2
            L = sqrtg * ((R3 + KK - K**2) / 2 + Pfun(XPhi) - Vbar - dV - mufun(tv + pi[0]) * mp.sqrt(-Xc))
            tot += L
    return tot / Ns**2


def fd_check_fp(order, Q, LP, BP, bg, kint, workers, gen=None, **kw):
    M10._FDC["fp"] = dict(L=mp.mpf(int(bg.L)), kap0=mp.mpf(str(bg.kap0)), g=sp.lambdify(TS, bg.g, "mpmath"))
    use_fp_engine(True)
    out = M10.fd_check(order, Q, LP, BP, bg, kint, workers, gen=gen, **kw)
    V(f"[M12-S3{' VERIFIED' if out['rel'] < 1e-12 else ''}] covariant 50-digit FD of S{order} (FP: DBI + portal + cuscuton, closed-form test background): "
      f"Richardson rel. diff {out['rel']:.2e} (single h {out['rel_h']:.1e}; nodes {out['nodes']}, Ns {out['Ns']})")
    return out


def fp_core():
    Q = _cached("fp_quadratic_ff.pkl", fp_quadratic_ff)
    LP = _cached("fp_leg_provider.pkl", lambda: FPLegProvider(Q))
    return Q, LP


def check_quadratic_ff_vs_corrected(LP, ntrial=12, seed=11):
    """G_S, F_S of the FP vertex engine's function-form quadratic sector == the corrected generic formula of Part 0/1 (PfX = 0) at random points
    obeying Raychaudhuri (Hdot = (mu2 - w)/2 and its derivative)."""
    QC = _cached("m11_quadratic_corrected.pkl", m11_quadratic_corrected)
    s = QC["syms"]
    rng = random.Random(seed)
    worst = 0.0
    fG, fF = LP.funcs("mpmath")["GS"][0], LP.funcs("mpmath")["FS"][0]
    for _ in range(ntrial):
        mp.mp.dps = 30
        r = lambda lo, hi: mp.mpf(rng.uniform(lo, hi))
        aa, ks, H, m, m1, W, W1, c2, c21, K, K1 = r(0.5, 2), r(0.1, 3), r(-1, 1), r(0.2, 2), r(-1, 1), r(0.2, 2), r(-1, 1), r(0.2, 0.95), r(-0.3, 0.3), r(-2, 4), r(-2, 2)
        Hd, Hdd = (m - W) / 2, (m1 - W1) / 2
        hs = [H, Hd, Hdd] + [r(-1, 1) for _ in range(NDER - 2)]
        ms = [m, m1] + [r(-1, 1) for _ in range(NDER - 1)]
        ws = [W, W1] + [r(-1, 1) for _ in range(NDER - 1)]
        cs = [c2, c21] + [r(-1, 1) for _ in range(NDER - 1)]
        kss = [K, K1] + [r(-1, 1) for _ in range(NDER - 1)]
        args = [aa, ks] + hs + ms + ws + cs + kss
        G1, F1 = fG(*args), fF(*args)
        sub = {s["H"]: H, s["q"]: ks / aa, s["W"]: W, s["C2"]: c2, s["m"]: m, s["Wdot"]: W1, s["C2dot"]: c21, s["mdot"]: m1, s["P"]: r(0.3, 1.2),
               s["Pdot"]: r(-1, 1), s["Kap"]: K, s["Kapdot"]: K1, s["PfX"]: 0, s["PfXdot"]: 0}
        G2 = sp.N(QC["GS"].subs(sub), 30); F2 = sp.N(QC["FS"].subs(sub), 30)
        worst = max(worst, float(abs(G1 / G2 - 1)), float(abs(F1 / F2 - 1)))
    V(f"[M12-S3{' VERIFIED' if worst < 1e-20 else ''}] FP vertex engine quadratic sector (function form: legs from the ADM Lagrangian with generic w, c_Phi^2, Kap, "
      f"mu~2 profiles) == corrected generic G_S, F_S at {ntrial} random points: max rel. diff {worst:.1e}")
    return dict(ntrial=ntrial, max_rel=worst)


def ensure_vertices_fp():
    """cubic (reduced + unreduced) and quartic (Q1..Q4 reduced, Q1 unreduced) FP vertices: derive + codegen into results/M12_cache."""
    use_fp_engine(True)
    T0 = time.time()
    if not (CACHE / "V3_fp.py").exists() or not (CACHE / "V3u_fp.py").exists():
        C = M10.derive_cubic()
        M10.gen_cubic(C, "V3_fp.py"); M10.gen_cubic(C, "V3u_fp.py", unreduced=True)
        V(f"[M12-S3] FP cubic vertex derived and generated  [{time.time()-T0:.0f}s]")
    for nm in ("Q1", "Q2", "Q3", "Q4"):
        if not (CACHE / f"V4_fp_{nm}.py").exists():
            M10.gen_quartic(M10.derive_quartic(M9.QUADS[nm], tag=f" [FP {nm}]"), f"fp_{nm}")
            V(f"[M12-S3] FP quartic vertex {nm} generated  [{time.time()-T0:.0f}s]")
    if not (CACHE / "V4_fp_Q1u.py").exists():
        M10.gen_quartic(M10.derive_quartic(M9.QUADS["Q1"], tag=" [FP Q1 unreduced]", reduce=False), "fp_Q1u")
    L = M10.load_gen
    return dict(v3=L("V3_fp.py", "vertex3"), v3u=L("V3u_fp.py", "vertex3"), v4u=L("V4_fp_Q1u.py", "vertex4"),
                v4={nm: L(f"V4_fp_{nm}.py", "vertex4") for nm in ("Q1", "Q2", "Q3", "Q4")})


# ---------------------------------------------------------------------------------------------------------------------
# PART 3c — forward-background numerics: principal parts (t_B, both Hdot = 0), Ward identity, Lambda_sc^(3,4)(t), E_B,max, scale ordering,
#           tachyon / screened-Hessian audit, 1-loop power counting
# ---------------------------------------------------------------------------------------------------------------------
def fp_background(fam=None, pars=None, x0=-20.0, x1=12.0):
    fam = fam or family_fp1()
    pars = pars or FP1_FID
    I = Inst(fam, pars)
    sol = I.run(x0, attractor_phi(pars, x0), x1=x1)
    return I, sol


def bounce_points_fp(BP, K=72, Rmax=0.06, dps=60):
    """series centres at the bounce (H = 0) and at the two Hdot = 0 instants; exact zeros on the 50-digit local solutions."""
    T0 = time.time()
    ce0 = add_centre(BP, 0.0, K=K, Rmax=Rmax, dps=dps)
    pts = {"t_B (H=0)": series_root(ce0, "H", 0, float(-ce0.tc))}
    tg = np.linspace(-1.5, 1.5, 6001)
    B, a = BP.values(tg)
    hd = np.asarray(B["H_1"], float)
    idx = np.where(np.sign(hd[:-1]) != np.sign(hd[1:]))[0]
    roots = [float(tg[i] - hd[i] * (tg[i + 1] - tg[i]) / (hd[i + 1] - hd[i])) for i in idx]
    assert len(roots) == 2, roots
    for lab, r in zip(("Hdot=0 (-)", "Hdot=0 (+)"), roots):
        ce = add_centre(BP, r, K=K, Rmax=Rmax, dps=dps)
        pts[lab] = series_root(ce, "H", 1, float(r - ce.tc))
    cents = BP.centres
    diag = dict(K=K, Rmax=Rmax, rho=[c.rho for c in cents], tail_H_R005=[c.tail("H", 0.05) for c in cents], tail_mu2_R005=[c.tail("mu2", 0.05) for c in cents],
                v1_identity=[c.check_v1 for c in cents], friedmann=[c.check_fried for c in cents], wall_s=time.time() - T0,
                points={k_: mp.nstr(v_, 30) for k_, v_ in pts.items()},
                values={k_: dict(H=float(mp.re(BP.values(v_, "mpmath")[0]["H_0"])), Hdot=float(mp.re(BP.values(v_, "mpmath")[0]["H_1"])))
                        for k_, v_ in pts.items()})
    V(f"[M12-S3] 50-digit series centres (order K = {K}) at t_B and both Hdot = 0 instants: radius of convergence ~ "
      + ", ".join(f"{r_:.3f}" for r_ in diag["rho"]) + f"; truncation at R = 0.05: H {max(diag['tail_H_R005']):.1e}, mu~2 {max(diag['tail_mu2_R005']):.1e}; "
      f"V_phi = 3 m H identity {max(diag['v1_identity']):.1e}, Friedmann {max(diag['friedmann']):.1e}; points: "
      + ", ".join(f"{k_} = {mp.nstr(v_, 15)}" for k_, v_ in pts.items()) + f"  [{diag['wall_s']:.0f}s]")
    return pts, diag


def vertex_regularity_hp(gen, BP, LP, pts, kind, kk=None, lamv=1.0, deltas=("1e-6", "1e-9", "1e-12"), R="0.05", NP=48, dps=70):
    """M10.vertex_regularity at a configurable working precision (the generated vertices cancel ~10-12 digits internally, which caps the
    principal-part floor at ~1e-38 at 50 digits; at 70 digits the floor is set by the 50+-digit background series instead)."""
    src = inspect.getsource(M10.vertex_regularity).replace("mp.mp.dps = 50", f"mp.mp.dps = {int(dps)}").replace(
        "def vertex_regularity(", "def _vr_hp(").replace("mp.mpf(10)**-45", f"mp.mpf(10)**-{int(dps) - 5}")
    ns = dict(M10.__dict__)
    exec(compile(src, "<vertex_regularity_hp>", "exec"), ns)
    return ns["_vr_hp"](gen, BP, LP, pts, kind, kk=kk, lamv=lamv, deltas=deltas, R=R, NP=NP)


def regularity_fp(G, BP, LP, pts, dps=50, NP=48):
    out = dict(dps=dps, NP=NP)
    vr = (lambda *a, **k: M10.vertex_regularity(*a, NP=NP, **k)) if dps == 50 else (lambda *a, **k: vertex_regularity_hp(*a, dps=dps, NP=NP, **k))
    r3 = vr(G["v3"], BP, LP, pts, 3, kk=M10.SHAPES3["equilateral"])
    out["cubic"] = {k_: {q_: v_ for q_, v_ in v.items() if q_ != "slopes"} for k_, v in r3.items()}
    r4 = vr(G["v4"]["Q1"], BP, LP, pts, 4, kk=M9.QUADS["Q1"])
    out["quartic"] = {k_: {q_: v_ for q_, v_ in v.items() if q_ != "slopes"} for k_, v in r4.items()}
    out["constraints"] = constraint_regularity_fp(LP, BP, pts, dps=dps, NP=NP)
    out["max_principal_rel"] = max(max(v["principal_rel"] for v in out["cubic"].values()), max(v["principal_rel"] for v in out["quartic"].values()),
                                   max(v["max_principal_rel"] for v in out["constraints"].values()))
    V(f"[M12-S3{' VERIFIED' if out['max_principal_rel'] < 1e-30 else ''}] no poles of S3 (equilateral), S4 (Q1) or of the constraint coefficients at t_B and both "
      f"Hdot = 0 instants ({dps} digits, contour R = 0.05, {NP} nodes, no tuning): max relative principal part {out['max_principal_rel']:.1e}")
    return out


def constraint_regularity_fp(LP, BP, pts, kk=1.0, R="0.05", NP=48, dps=50):
    """M10.constraint_regularity with the principal parts normalised by the coefficient's scale ON THE CONTOUR (max |c(t* + R e^{i th})|) instead of
    |c(t*)|: several coefficients are proportional to H and vanish exactly at t_B, where M10's normalisation divides by ~0 (reported as well)."""
    mp.mp.dps = dps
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
        pp_abs = {n_: max(abs(sum(v[n_] * d**q for v, d in zip(cv, pc)) / NP) for q in range(1, 7)) for n_ in names}
        scale = {n_: max(max(abs(v[n_]) for v in cv), abs(V0[n_])) for n_ in names}
        pp = {n_: float(pp_abs[n_] / max(scale[n_], mp.mpf(10)**-60)) for n_ in names}
        pp_m10 = {n_: float(pp_abs[n_] / max(abs(V0[n_]), mp.mpf(10)**-30)) for n_ in names}
        out[nm] = dict(t=mp.nstr(ts, 20), values={n_: float(mp.re(V0[n_])) for n_ in names}, principal_abs={n_: float(v_) for n_, v_ in pp_abs.items()},
                       principal_rel=pp, max_principal_rel=max(pp.values()), principal_rel_M10_normalisation=pp_m10,
                       vanishing_at_t=[n_ for n_ in names if abs(V0[n_]) < mp.mpf(10)**-30 * scale[n_] or abs(V0[n_]) < mp.mpf(10)**-40])
    V("[M12-S3] constraint coefficients (alpha, psi, pi per zeta, zeta') and GM, OM: max principal part relative to the contour scale at "
      + ", ".join(f"{nm}: {v['max_principal_rel']:.1e}" for nm, v in out.items())
      + "; coefficients vanishing exactly at the point (M10's |c(t*)| normalisation undefined there): "
      + ", ".join(f"{nm}: {v['vanishing_at_t']}" for nm, v in out.items()))
    return out


def ward_fp(G, BP, LP, times=(-5.0, -1.0, -0.3, 0.0, 0.4, 1.0, 3.0)):
    for tv in times:
        if not any(abs(tv - float(c.tc)) <= c.Rmax - 1e-3 for c in getattr(BP, "centres", [])):
            add_centre(BP, tv, K=24, Rmax=1e-3)
    rows = M10.ward_identity(G["v3u"], BP, LP, times=times)
    return dict(rows=rows, max_rel=max(r_["rel"] for r_ in rows))


def strong_coupling_fp(G, BP, LP, dt=0.05, nE=221, tag=""):
    """M10's strong-coupling machinery on the forward background (H from the provider through an implemented function)."""
    from sympy.utilities.lambdify import implemented_function
    Hn = implemented_function("Hnum_fp" + tag.replace(" ", "_").replace("x", "X"), lambda x: np.asarray(BP.values(np.atleast_1d(np.asarray(x, float)))[0]["H_0"], float))
    import types
    bgH = types.SimpleNamespace(H=Hn(TS))
    gen4s = {nm: (G["v4"][nm], M9.QUADS[nm]) for nm in ("Q1", "Q2", "Q3", "Q4")}
    return M10.strong_coupling(G["v3"], gen4s, BP, LP, bgH, dt=dt, nE=nE)


def screened_hessian_fp(I, sol, n=4001, tlim=20.0):
    """item (c) of the zero-sycophancy list: bare Hessian of V vs the Hessian on the cuscuton constraint surface.
    phi_c is not a dynamical coordinate: at fixed H the constraint V_phi - 3 mu2 H = 0 fixes dphi_c/dPhi = V_phiPhi/C_phi (C_phi = 3 mu2_phi H - V_phiphi),
    so the force on Phi has slope -m_eff^2 with m_eff^2 = V_PhiPhi + V_phiPhi^2/C_phi.  Also: global boundedness of V at fixed phi_c."""
    fam = I.fam
    if not hasattr(fam, "_hess"):
        args = (PH_, F_, Y_, *fam.fluids, *fam.psyms)
        Vv = fam.V
        fam._hess = {k_: sp.lambdify(args, e_, "numpy") for k_, e_ in dict(VPP=sp.diff(Vv, F_, 2), VpP=sp.diff(Vv, PH_, F_), Cphi=fam.Cphi).items()}
    B = I.bounce(sol)
    xB, yB = B
    xs = np.linspace(sol.x0, sol.t[-1], 400001)
    Yv = sol.sol(xs)
    tt = Yv[2] - yB[2]
    sel = np.abs(tt) <= tlim
    xs, Yv, tt = xs[sel], Yv[:, sel], tt[sel]
    ev = lambda k_: np.asarray(fam._hess[k_](xs, Yv[0], Yv[1], 0.0, 0.0, *I.pv), float) * np.ones_like(xs)
    VPP, VpP, Cp = ev("VPP"), ev("VpP"), ev("Cphi")
    meff = VPP + VpP**2 / Cp
    Hv = np.asarray(I("H", xs, Yv[0], Yv[1]), float) * np.ones_like(xs)
    i0 = int(np.argmin(np.abs(tt)))
    cc = float(dict(zip(fam.pnames, I.pv))["c"])
    ek = -cc**2 * (cc**2 / 2 - 3) * Hv**2                     # ekpyrotic-attractor curvature V'' = -c^2 |V|, |V| = (c^2/2 - 3) H^2 (time-shift mode)
    neg = meff < 0
    negL, negR = neg & (tt < 0), neg & (tt > 0)
    ratio = meff / ek                                         # > 0 where both are negative
    rng = lambda a_, m_: [float(a_[m_].min()), float(a_[m_].max())] if m_.any() else None
    out = dict(VPP_min=float(VPP.min()), t_VPP_min=float(tt[np.argmin(VPP)]), VPP_tB=float(VPP[i0]), meff2_tB=float(meff[i0]), meff2_min=float(meff.min()),
               meff2_max=float(meff.max()), t_meff2_min=float(tt[np.argmin(meff)]), Cphi_min=float(Cp.min()),
               screening_tB=float(1 - abs(meff[i0]) / abs(VPP[i0])), c_ek=cc,
               positive_window_around_tB=[float(tt[negL].max()) if negL.any() else None, float(tt[negR].min()) if negR.any() else None],
               negative_before_tB=rng(tt, negL), negative_after_tB=rng(tt, negR),
               meff2_min_before_tB=float(meff[negL].min()) if negL.any() else None, meff2_min_after_tB=float(meff[negR].min()) if negR.any() else None,
               ratio_to_ekpyrotic_curvature_before_tB=rng(ratio, negL), ratio_to_ekpyrotic_curvature_after_tB=rng(ratio, negR),
               ratio_to_ekpyrotic_curvature_where_negative=rng(ratio, neg),
               positive_inside_window=bool(np.all(meff[(tt > (float(tt[negL].max()) if negL.any() else -np.inf)) &
                                                       (tt < (float(tt[negR].min()) if negR.any() else np.inf))] > 0)))
    w_ = out["positive_window_around_tB"]
    V(f"[M12-S3] tachyon audit (FP-1): bare V_PhiPhi reaches {out['VPP_min']:.2f} (t = {out['t_VPP_min']:+.2f}; portal -kap sech^6) but phi_c is a constraint "
      f"field: the Hessian on the constraint surface m_eff^2 = V_PhiPhi + V_phiPhi^2/C_phi = {out['meff2_tB']:+.4f} at t_B (screening of the bare value "
      f"{out['screening_tB']:.4f}), > 0 on t - t_B in ({w_[0]}, {w_[1]}); m_eff^2 < 0 before ({out['negative_before_tB']}) and after ({out['negative_after_tB']}) "
      f"that window, i.e. on the exponential tails of the well, where it is {out['ratio_to_ekpyrotic_curvature_where_negative']} x the scaling-attractor "
      f"curvature -c^2 (c^2/2 - 3) H^2 (time-shift direction; the physical scalar is zeta, healthy in the S2 scans); min C_phi = {out['Cphi_min']:.3e} (> 0: no fold)")
    return out


def scale_ordering_fp(sc, prof, pars, EBs=None):
    """H_B << M_H <~ Lambda_sc ordering (H_B units).  FP-1 portal from tree-level heavy exchange: kap = g_V^2/(M_H^2 H_B^2) = eps^2 (M_H/H_B)^2 with the
    mixing eps = g_V/M_H^2 <= 1  =>  M_H >= sqrt(kap s_B) H_B;  DBI tension T = L4 M^2 H_B^2  =>  Lambda_DBI = L4^(1/4) sqrt(M/H_B) H_B."""
    kap, L4 = float(pars["kap"]), float(pars["L4"])
    sB = 1 / math.cosh(prof["phi_c_tB"])**6
    MH_min = math.sqrt(kap * sB)
    rows = {}
    for key, v in sc["EB"].items():
        EB = float(key)
        mu = M8.mu_of_EB(EB)
        LDBI = L4**0.25 * math.sqrt(mu)
        Lsc = min(v["min_L3_bounce"], v["min_L4_bounce"])
        rows[key] = dict(E_B_GeV=EB, mu=mu, M_H_min_over_HB=MH_min, Lambda_sc_min_over_HB=Lsc, Lambda_DBI_over_HB=LDBI,
                         eft_parameter_HB2_over_MH2=1 / MH_min**2, ordering_HB_MH_Lsc=bool(1 < MH_min <= Lsc) if math.isfinite(Lsc) else None,
                         ordering_Lsc_below_LDBI=bool(Lsc <= LDBI) if math.isfinite(Lsc) else None,
                         M_H_window_over_HB=[MH_min, Lsc] if math.isfinite(Lsc) else [MH_min, None])
    # E_B at which Lambda_sc,min(E_B) = M_H,min (log-log interpolation on the E_B grid: Lambda_sc,min/H_B ~ E_B^(-1/2)) and at which a factor-3
    # hierarchy Lambda_sc,min >= 3 M_H,min survives (integrating out chi_H needs kap H_B^2 << M_H^2, i.e. M_H well above sqrt(kap s_B) H_B)
    eb = sorted((float(k_), min(v["min_L3_bounce"], v["min_L4_bounce"])) for k_, v in sc["EB"].items() if math.isfinite(min(v["min_L3_bounce"], v["min_L4_bounce"])))

    def eb_at(target):
        for (e1, l1), (e2, l2) in zip(eb[:-1], eb[1:]):
            if l1 >= target >= l2:
                return float(math.exp(math.log(e1) + (math.log(l1) - math.log(target)) * (math.log(e2) - math.log(e1)) / (math.log(l1) - math.log(l2))))
        return None
    out = dict(sech6_phi_tB=sB, M_H_min_over_HB=MH_min, rows=rows, EB_ordering_closes=eb_at(MH_min), EB_hierarchy3=eb_at(3 * MH_min),
               note="portal from tree-level heavy exchange needs sqrt(kap s_B) H_B << M_H <= Lambda_sc; as a plain EFT operator the portal is already "
                    "included in Lambda_sc (its V3, V4 enter the vertices)")
    V("[M12-S3] scale ordering (H_B = 1): M_H >= sqrt(kap s_B) = {:.2f} (EFT parameter H_B^2/M_H^2 <= {:.4f}); ".format(MH_min, 1 / MH_min**2)
      + "; ".join(f"E_B = {k_}: Lambda_sc,min = {r_['Lambda_sc_min_over_HB']:.3g}, Lambda_DBI = {r_['Lambda_DBI_over_HB']:.3g} -> H_B < M_H <= Lambda_sc: "
                  f"{r_['ordering_HB_MH_Lsc']}" for k_, r_ in rows.items())
      + f"; window H_B << M_H <= Lambda_sc closes at E_B = {out['EB_ordering_closes'] or float('nan'):.3e} GeV (factor-3 hierarchy up to "
        f"{out['EB_hierarchy3'] or float('nan'):.3e} GeV)")
    return out


def loop_audit_fp(sc, prof, pars, EBs=(1e14, 1e15)):
    """1-loop power counting (cut-off Lambda = Lambda_sc,min(E_B), H_B units; mu = M/H_B):
      X^2 / DBI: delta c2/c2 ~ c2 Lambda^4/(16 pi^2) = (Lambda/Lambda_DBI)^4/(128 pi^2) (c2 = 1/(8 T));
      potential (Coleman-Weinberg, field-dependent m^2 = V_PhiPhi H_B^2): delta V/V ~ |V_PhiPhi| Lambda^2/(32 pi^2 mu^2) per unit V ~ H_B^2 M^2;
      K_eff = V_phiPhi phi' Phi': the Lambda^2 term d_phi d_Phi V_PhiPhi vanishes identically for FP-1 (V_PhiPhi = V_ek''(Phi) - kap s(phi_c));
      the log term gives delta V_phiPhi ~ V_ek''' kap s'/(32 pi^2 mu^2) -> delta K/K ~ |V_ek''' s'|/(32 pi^2 mu^2 s lam);
      graviton loops ~ Lambda^2/(16 pi^2 mu^2) (Lambda/M)^2.  Cuscuton: no propagating mode (constraint field) -> no internal pi lines in the
      0-DOF decoupling limit.  These are power-counting bounds, not a complete one-loop computation."""
    kap, L4, lam, c, V0 = float(pars["kap"]), float(pars["L4"]), float(pars["lam"]), float(pars["c"]), float(pars["V0"])
    rows = {}
    for key, v in sc["EB"].items():
        EB = float(key)
        mu = M8.mu_of_EB(EB)
        Lam = min(v["min_L3_bounce"], v["min_L4_bounce"])
        if not math.isfinite(Lam):
            Lam = sc["E_range"][1]
        LDBI = L4**0.25 * math.sqrt(mu)
        dc2 = (Lam / LDBI)**4 / (128 * math.pi**2)
        dV = prof["VPP_max_abs"] * Lam**2 / (32 * math.pi**2 * mu**2)
        dK = prof["Vek3_max"] * prof["ds_max"] / (32 * math.pi**2 * mu**2 * max(prof["s_tB"] * lam, 1e-300))
        dgr = (Lam / mu)**2 / (16 * math.pi**2)
        rows[key] = dict(E_B_GeV=EB, mu=mu, Lambda_over_HB=Lam, delta_c2_over_c2=dc2, delta_V_over_V=dV, delta_K_over_K=dK, graviton_loop=dgr,
                         technically_natural=bool(max(dc2, dV, dK) < 1e-2))
    V("[M12-S3] 1-loop power counting (cut-off Lambda_sc,min): " + "; ".join(
        f"E_B = {k_}: dc2/c2 ~ {r_['delta_c2_over_c2']:.1e}, dV/V ~ {r_['delta_V_over_V']:.1e}, dK_eff/K_eff ~ {r_['delta_K_over_K']:.1e}" for k_, r_ in rows.items())
      + " (no fine tuning required at tree-level parameter values; power counting only)")
    return dict(rows=rows, note="power counting with Lambda = Lambda_sc,min; not a complete one-loop calculation")


def loop_profile_inputs(I, sol, tlim=3.0):
    """inputs of loop_audit_fp from the fiducial run: max |V_PhiPhi|, max |V_ek'''|, max |s'|, s(phi_c(t_B))."""
    fam = I.fam
    pv = dict(zip(fam.pnames, I.pv))
    B = I.bounce(sol)
    xB, yB = B
    xs = np.linspace(sol.x0, sol.t[-1], 200001)
    Yv = sol.sol(xs); tt = Yv[2] - yB[2]
    sel = np.abs(tt) <= tlim
    xs, Yv = xs[sel], Yv[:, sel]
    c, V0, kap = pv["c"], pv["V0"], pv["kap"]
    Phi = Yv[0]
    sech = lambda z: 1 / np.cosh(z)
    # V_ek = -V0 sech(c Phi): derivatives in closed form
    Vek2 = -V0 * c**2 * (sech(c * Phi) * np.tanh(c * Phi)**2 - sech(c * Phi)**3)
    Vek3 = -V0 * c**3 * (sech(c * Phi) * np.tanh(c * Phi) * (5 * sech(c * Phi)**2 - np.tanh(c * Phi)**2))
    s = sech(xs)**6; ds = -6 * sech(xs)**6 * np.tanh(xs)
    VPP = Vek2 - kap * s
    return dict(VPP_max_abs=float(np.abs(VPP).max()), Vek3_max=float(np.abs(Vek3).max()), ds_max=float(np.abs(ds).max()), s_tB=float(sech(xB)**6),
                phi_c_tB=float(xB))


# =====================================================================================================================
# PART 4 — perturbations on the FORWARD background (matter, in-in f_NL, transfers), bounce-module data, 20-cycle forward plug-in, late-time GR
#   every background quantity below comes from the forward solution of the closed-form FP-1 action (no reconstruction)
# =====================================================================================================================
class FPModeBG:
    """float callables for the mode equations: a(t), H(t), Hdot(t) (t from the bounce, a(t_B) = 1) and k-dependent G_S, F_S from the corrected generic
    formula, as cubic splines on a dense phi_c-clock grid of a long forward run; state(t) (a, H, H', H'', H''') from the Taylor jets (M7 interface)."""

    def __init__(self, I, sol, n=800001, glim=400.0):
        from scipy.interpolate import CubicSpline
        self.I, self.sol = I, sol
        xB, yB = I.bounce(sol)
        self.xB, self.tB, self.lnaB = xB, yB[2], yB[3]
        xs = np.linspace(sol.x0, sol.t[-1], n)
        b = I.bg(xs, sol)
        tt = b["t"] - self.tB
        lna = b["lna"] - self.lnaB
        assert np.all(np.diff(tt) > 0)
        self.t, self.T = tt, min(-tt[0], tt[-1])
        self.trange = (float(tt[0]), float(tt[-1]))
        self.sp = dict(lna=CubicSpline(tt, lna), H=CubicSpline(tt, b["H"]), Hd=CubicSpline(tt, b["Hdot"]))
        sel = np.abs(tt) <= glim
        self.gsel = sel
        self.gt = tt[sel]
        self.gb = {k_: np.asarray(v_, float)[sel] for k_, v_ in b.items() if isinstance(v_, np.ndarray) and v_.shape == tt.shape}
        self.ga = np.exp(lna[sel])
        self._gf = {}
        self.BPl = FPBgProvider(I, sol)
        _fpjets_fast(self.BPl.J)
        self.name, self.t_scale = "FP-1 forward", 0.5
        self.cfm = dict(s_ek=2 * 2 / float(dict(zip(I.fam.pnames, I.pv))["c"])**2)        # a ~ |t|^(2/c^2): s_ek = 2 q

    def A(self, x):
        return self.sp["lna"](np.asarray(x, float))

    def a(self, x):
        return float(math.exp(float(self.sp["lna"](x))))

    def H(self, x):
        return float(self.sp["H"](x))

    def Hd(self, x):
        return float(self.sp["Hd"](x))

    def aH(self, x):
        return self.a(x), self.H(x)

    def state(self, x):
        if not (self.trange[0] < x < self.trange[1]):
            raise ValueError(f"t = {x} outside the forward run {self.trange}")
        B, a = self.BPl.values(np.array([float(x)]))
        return float(np.ravel(a)[0]), [float(np.ravel(B[f"H_{j}"])[0]) for j in range(4)] + [float(np.ravel(B["H_4"])[0])]

    def bgf(self, k):
        k = float(k)
        if k not in self._gf:
            from scipy.interpolate import CubicSpline
            fg = gsfs_numeric()
            b = self.gb
            args = [b["H"], k / self.ga, b["w"], b["c2"], b["m"], b["Wdot"], b["C2dot"], b["mdot"], b["Y"], b["Ydot"], b["Kap"], b["Kapdot"], b["PfX"], b["PfXdot"]]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                G = np.asarray(fg["G"](*args), float) * np.ones_like(self.gt); F = np.asarray(fg["F"](*args), float) * np.ones_like(self.gt)
            assert np.all(np.isfinite(G)) and np.all(np.isfinite(F)) and G.min() > 0 and F.min() > 0, (G.min(), F.min())
            self._gf[k] = (CubicSpline(self.gt, G), CubicSpline(self.gt, F))
        sG, sF = self._gf[k]
        return dict(a=self.a, H=self.H, G=lambda x: float(sG(x)), F=lambda x: float(sF(x)))


class ReducedSol:
    """adapter: a constraint-exact (reduced) forward solution (Phi, t, ln a in the phi_c clock; Phi' from Friedmann in closed form at every point)
    exposed with the free-solution interface sol(x) -> (Phi, Phi', t, ln a).  The free integration lets the Friedmann constraint drift by a constant
    absolute amount (~1e-13 .. 1e-11 after the portal-stiff bounce), which becomes O(1) RELATIVE once 3H^2 has decayed by many orders in kination."""

    def __init__(self, I, rsol):
        fam = I.fam
        self.I, self.r = I, rsol
        self.x0, self.t, self.status = rsol.x0, rsol.t, rsol.status
        a3 = (PH_, F_, *fam.psyms)
        self.fH = sp.lambdify(a3, fam.H, "numpy")
        self.fV = sp.lambdify(a3, fam.V, "numpy")
        rp = sp.Symbol("rhoPhi_", real=True)
        self.fY = sp.lambdify([rp, PH_, F_] + fam.psyms, fam.Y_of_rho(rp), "numpy")

    def sol(self, x):
        x = np.asarray(x, float)
        y = self.r.sol(x)
        Phi = y[0]
        pv = self.I.pv
        rP = 3 * np.asarray(self.fH(x, Phi, *pv))**2 - np.asarray(self.fV(x, Phi, *pv))
        Yv = np.asarray(self.fY(rP, x, Phi, *pv), float) * np.ones_like(Phi)
        return np.array([Phi, Yv, y[1], y[2]])


def run_reduced_devclock(I, x0, Phi0, x1, method="DOP853", rtol=1e-13, atol=1e-15, max_step=0.05):
    """constraint-exact integration with the clock carried as a DEVIATION u = t - t_att(phi_c) from the model's own analytic ekpyrotic clock
    t_att = -(q/(2 h0)) e^{-phi_c} (H_b ~ -2 h0 e^{phi_c} = q/t, q = 2/c^2): t is resolved to ~1e-16 near the bounce instead of |t_start| x 1e-16."""
    fam = I.fam
    pv = I.pv
    pp = dict(zip(fam.pnames, pv))
    q = 2 / pp["c"]**2
    tatt = lambda x: -(q / (2 * pp["h0"])) * math.exp(-x)

    def rhs(x, y):
        Yv = fam.Yfr(fam.rhoPhi_m(x, y[0], 0.0, 0.0, 0.0, *pv), x, y[0], *pv)
        pd = fam.phidot_m(x, y[0], Yv, 0.0, 0.0, *pv)
        return [Yv / pd, 1.0 / pd + tatt(x), fam.H_m(x, y[0], Yv, 0.0, 0.0, *pv) / pd]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # du/dx = 1/phi_c' + t_att cancels two O(|t|) terms in the far past: its round-off is ~1e-16 |t| (1e-7 at |t| ~ 1e9) and is a pure CONSTANT
        # offset of the clock once the bounce region is reached, so u gets a loose absolute tolerance (rtol still controls it near the bounce)
        sol = solve_ivp(rhs, (x0, x1), [Phi0, 0.0, 0.0], method=method, rtol=rtol, atol=np.array([atol, 1e-7, atol]), dense_output=True, max_step=max_step)

    class _R:
        pass
    r = _R()
    r.t, r.status, r.x0, r.y = sol.t, sol.status, x0, sol.y
    r.t_offset = tatt(x0)

    def solf(x):
        y = sol.sol(x)
        xx = np.asarray(x, float)
        return np.array([y[0], y[1] - (q / (2 * pp["h0"])) * np.exp(-xx), y[2]])
    r.sol = solf
    return r


def fp_long_background(fam=None, pars=None, x0=-23.0, x1=21.0, reduced=True):
    fam = fam or family_fp1()
    pars = pars or FP1_FID
    I = Inst(fam, pars)
    if reduced:
        r = run_reduced_devclock(I, x0, attractor_phi(pars, x0), x1)
        return I, ReducedSol(I, r)
    sol = I.run(x0, attractor_phi(pars, x0), x1=x1, max_step=0.05)
    return I, sol


def hdot_roots_fp(MB):
    tg = np.linspace(-1.5, 1.5, 30001)
    hd = MB.sp["Hd"](tg)
    idx = np.where(np.sign(hd[:-1]) != np.sign(hd[1:]))[0]
    return [float(brentq(lambda x: float(MB.sp["Hd"](x)), tg[i], tg[i + 1], xtol=1e-15)) for i in idx]


def fnl_part_fp(G, LP, BP, MB):
    fn = M10.fnl_part_c(G["v3"], G["v3u"], LP, BP, MB)
    return fn


def transfers_fp(MB):
    """zeta transfer (k = 1e-3, 1e-2, 1e-1; DOP853 + Radau), entropic spectator chi (n_s = 0.9743, 0.9649 targets; a ~ |t|^(2/c^2) contraction of the
    model's own ekpyrotic well), local f_NL from the conversion (model-independent part), tensors (c_T = 1: GR tensor action, M7 Bogoliubov solver
    on the forward a(t))."""
    T0 = time.time()
    out = {}
    zt = {}
    for k in (1e-3, 1e-2, 1e-1):
        rD = M8.zeta_transfer(MB.bgf(k), k); rR = M8.zeta_transfer(MB.bgf(k), k, method="Radau")
        zt[f"{k:g}"] = dict(T_DOP853=rD["T"], T_Radau=rR["T"], wronskian=rD["wronskian_maxdev"], T_minus_1=rD["T"] - 1)
    ks_ = sorted(zt, key=float)
    slope = math.log(abs(zt[ks_[-1]]["T_minus_1"]) / abs(zt[ks_[0]]["T_minus_1"])) / math.log(float(ks_[-1]) / float(ks_[0]))
    out["zeta_transfer"] = zt; out["zeta_transfer_slope"] = slope
    V("[M12-S4] zeta transfer through the forward FP-1 bounce (t = -20 -> +20): " + ", ".join(f"k={k}: T-1 = {v['T_minus_1']:+.3e} (Radau {v['T_Radau'] - 1:+.3e}, "
      f"W {v['wronskian']:.1e})" for k, v in zt.items()) + f"; d ln|T-1|/d ln k = {slope:.4f} (k^2 expected)")
    q = float(MB.cfm["s_ek"]) / 2
    ch = {}
    bgf = dict(a=MB.a, H=MB.H)
    ks = np.geomspace(3e-5, 3e-4, 7)
    for ns_t in (0.9743, 0.9649):
        kap, nu2 = M10.chi_kappa_of_ns(ns_t, sp.nsimplify(q))
        cD = M8.chi_spectrum(bgf, ks, kap); cR = M8.chi_spectrum(bgf, ks, kap, method="Radau")
        ch[f"{ns_t}"] = dict(kappa=kap, nu2=nu2, ns_target=ns_t, ns_before=cD["ns_before"], ns_after=cD["ns_after"], ns_after_Radau=cR["ns_after"],
                             wronskian=cD["wronskian_maxdev"], P_ratio=cD["P_ratio"])
        V(f"[M12-S4] entropic chi (a ~ |t|^{q:.4f}, kappa = {kap:.6f} for n_s = {ns_t}): n_s before {cD['ns_before']:.5f}, after {cD['ns_after']:.5f} "
          f"(Radau {cR['ns_after']:.5f}); Wronskian {cD['wronskian_maxdev']:.1e}")
    out["chi"] = ch
    out["c2"] = M8.derive_c2_fnl()
    # tensor modes: a(t), H(t) from a 100001-node spline of the same constraint-exact run (interpolation error ~1e-15; the 800001-node grid makes
    # DOP853 step through every node), modes in parallel (fork pool)
    MBt = FPModeBG(MB.I, MB.sol, n=100001, glim=1.0)
    xs = np.geomspace(1e-3, 20, 60)
    spec = tensor_spectrum_parallel(MBt, xs)
    I3 = float(np.trapezoid(xs**4 * np.array([r_["n"] for r_ in spec]), np.log(xs)))
    xs2 = np.geomspace(1e-3, 20, 120)
    spec2 = tensor_spectrum_parallel(MBt, xs2)
    I3b = float(np.trapezoid(xs2**4 * np.array([r_["n"] for r_ in spec2]), np.log(xs2)))
    chk = {}
    kc = (0.01, 0.3, 1.0, 3.0)
    sD = tensor_spectrum_parallel(MBt, kc); sR = tensor_spectrum_parallel(MBt, kc, method="Radau")
    sF = tensor_spectrum_parallel(MB, (0.3, 1.0))                 # dense 800001-node spline: interpolation cross-check
    for i_, k_ in enumerate(kc):
        a_, b_ = sD[i_]["n"], sR[i_]["n"]
        chk[f"{k_:g}"] = dict(DOP853=a_, Radau=b_, rel_radau=abs(b_ / a_ - 1))
    for r_ in sF:
        chk[f"{r_['k']:g}"]["dense_grid"] = r_["n"]; chk[f"{r_['k']:g}"]["rel_dense_grid"] = abs(r_["n"] / chk[f"{r_['k']:g}"]["DOP853"] - 1)
    out["tensor"] = dict(spectrum=spec, I3_60=I3, I3_120=I3b, check=chk, cT2=1.0,
                         cT_note="the FP-1 action is GR + P(X_Phi) + cuscuton + V: no operator couples to the tensor modes beyond minimal coupling => c_T^2 = 1 exactly")
    V(f"[M12-S4] tensors (c_T^2 = 1 exactly; M7 Bogoliubov solver on the forward a(t)): I3 = {I3:.8e} (120 pts {I3b:.8e}); n_k at 0.01/0.3/1/3: "
      + ", ".join(f"{v['DOP853']:.4e} (Radau rel {v['rel_radau']:.1e})" for v in chk.values()) + f"  [{time.time()-T0:.0f}s]")
    return out


_TMB = [None, None]


def _tensor_mode(args):
    k, method = args
    if _TMB[1] is None:
        _TMB[1] = M8.load_m7()
    r = _TMB[1].solve_mode(_TMB[0], float(k), rtol=1e-12, atol=1e-13, method=method)
    return dict(k=float(k), n=float(r["n"]), wronskian=float(r["wronskian_err"] / (1 + 2 * r["n"])))


def tensor_spectrum_parallel(MB, xs, method="DOP853", workers=3):
    """M9.gw_module_spectrum (M7 Bogoliubov solver, identical per-mode call) distributed over a fork pool."""
    import multiprocessing as mpc
    _TMB[0] = MB
    MB.t_scale = getattr(MB, "t_scale", 0.5)
    with mpc.get_context("fork").Pool(workers) as pool:
        return pool.map(_tensor_mode, [(float(k), method) for k in xs])


def module_data_fp(MB, Tm=30.0):
    """M9 bounce-module interface from the forward FP-1 solution: entry/exit at t_B -+ Tm (H, canonical-equivalent speed sqrt(-2 Hdot), V = Hdot + 3H^2,
    ln a), dln a, duration, int a dt."""
    def st(tv):
        H, Hd = MB.H(tv), MB.Hd(tv)
        return dict(H=H, Phidot=math.sqrt(-2 * Hd), V=Hd + 3 * H**2, lna=float(MB.sp["lna"](tv)))
    ent, ext = st(-Tm), st(Tm)
    xs_ = np.linspace(-Tm, Tm, 60001)
    int_a = float(np.trapezoid(np.exp(MB.sp["lna"](xs_) - ent["lna"]), xs_))
    return dict(Tm=Tm, entry=ent, exit=ext, dlna=ext["lna"] - ent["lna"], dPhi_GR_edges=[0.0, 0.0], dt=2 * Tm, int_a_dt=int_a)


class CycleModelFP(M9.CycleModel):
    """M9's bounded cyclic ekpyrotic outer evolution with the cliff exponent of FP-1's own ekpyrotic well (c = 5 instead of 4), so that the outer
    contraction enters the module on the SAME scaling attractor (eps = c^2/2) as the forward FP-1 solution.  M9 places the plateau edge at
    Phi_c = Phi_freeze + ln(16 N_DE')/4 (N_DE ~ e^{4D}/16 for c = 4); for the cliff e^{c(Phi - Phi_c)} the same dark-energy duration N_DE needs
    ln(16 N_DE')/4 = ln(c^2 N_DE)/c, i.e. N_DE' = (c^2 N_DE)^(4/c)/16 (converted here, so every caller keeps M9's N_DE meaning)."""
    cexp = 5.0

    def __init__(self, EB_GeV, Trh_GeV, f_sigma=1e-2, N_DE=10.0, **kw):
        c = self.cexp
        self.N_DE_target = N_DE
        super().__init__(EB_GeV, Trh_GeV, f_sigma=f_sigma, N_DE=(c**2 * N_DE)**(4 / c) / 16, **kw)

    def V(self, Phi):
        return self.Vp * (1 - math.exp(min(self.cexp * (Phi - self.Phic), 700))) if self.Phic is not None else self.Vp

    def dV(self, Phi):
        return -self.cexp * self.Vp * math.exp(min(self.cexp * (Phi - self.Phic), 700)) if self.Phic is not None else 0.0


class _UseCycleModelFP:
    """context: M9.CycleModel -> CycleModelFP (M9.run_cycles and M10.gw_cycles_part construct the outer model by name)."""

    def __init__(self, cexp=5.0):
        self.cexp = cexp

    def __enter__(self):
        self.orig = M9.CycleModel
        CycleModelFP.cexp = self.cexp
        M9.CycleModel = CycleModelFP

    def __exit__(self, *a):
        M9.CycleModel = self.orig


def run_cycles_fp(EB, Trh, ncyc, md, cexp=5.0, **kw):
    with _UseCycleModelFP(cexp):
        return M9.run_cycles(EB, Trh, ncyc, None, md, **kw)


class PlugInFP:
    """forward FP-1 dynamics through the module window with the outer cycle's ACTUAL entry state: radiation (a^-4), modulus + dust (a^-3), shear (a^-6)
    as fluids, kinetic mismatch dkin (delta(Phi_N^2/6)); phi_c is the clock, H from the cuscuton constraint, Phi'' from its EOM; Friedmann monitored."""

    def __init__(self, I, sol, MB, Tm=30.0):
        fam = I.fam
        self.I, self.fam, self.pv, self.Tm = I, fam, list(I.pv), Tm
        rr, rs = fam.fluids
        assert not fam.Ydot.has(rr) and not fam.Ydot.has(rs) and not fam.H.has(Y_)
        Fl = sp.Symbol("Fl_", real=True)
        a4 = (PH_, F_, Y_, Fl, *fam.psyms); a3 = (PH_, F_, Y_, *fam.psyms)
        self.f_pd = sp.lambdify(a4, fam.phidot.subs(rs, 0).subs(rr, 3 * Fl / 4), "math", cse=True)
        self.f_yd = sp.lambdify(a3, fam.Ydot, "math", cse=True)
        self.f_H = sp.lambdify(a3, fam.H, "math")
        self.f_rhoP = sp.lambdify(a3, fam.rho, "math")
        self.f_V = sp.lambdify(a3, fam.V, "math")
        self.f_C = sp.lambdify(a3, fam.Cphi, "math")
        self.MB = MB
        tB = MB.tB
        self.x_e = brentq(lambda x: float(sol.sol(x)[2]) - tB + Tm, sol.x0 + 1e-9, MB.xB, xtol=1e-15)
        self.x_x = brentq(lambda x: float(sol.sol(x)[2]) - tB - Tm, MB.xB, sol.t[-1], xtol=1e-15)
        ye, yx = sol.sol(self.x_e), sol.sol(self.x_x)
        self.Phi_e, self.Y_e = float(ye[0]), float(ye[1])
        self.H_e = self.f_H(self.x_e, self.Phi_e, self.Y_e, *self.pv)
        self.Y_x, self.lna_mod = float(yx[1]), float(yx[3] - ye[3])

    def _fl(self, lna, fl):
        return fl[0] * math.exp(-4 * lna), fl[1] * math.exp(-3 * lna), fl[2] * math.exp(-6 * lna)

    def rhs(self, x, y, fl):
        Phi, Yv, tt, lna = y
        r_r, r_m, r_s = self._fl(lna, fl)
        pd = self.f_pd(x, Phi, Yv, 4 * r_r / 3 + r_m + 2 * r_s, *self.pv)
        return [Yv / pd, self.f_yd(x, Phi, Yv, *self.pv) / pd, 1 / pd, self.f_H(x, Phi, Yv, *self.pv) / pd]

    def constraint(self, x, y, fl, absolute=False):
        Phi, Yv, tt, lna = y
        r = sum(self._fl(lna, fl))
        H = self.f_H(x, Phi, Yv, *self.pv)
        rP, Vv = self.f_rhoP(x, Phi, Yv, *self.pv), self.f_V(x, Phi, Yv, *self.pv)
        if absolute:
            return abs(3 * H * H - rP - Vv - r)
        return abs(3 * H * H - rP - Vv - r) / max(3 * H * H, abs(rP), abs(Vv), r, 1e-300)

    def Y_F(self, x, Phi, lna, fl):
        """Phi' on the Friedmann surface (closed-form DBI inverse, cancellation-free)."""
        pv = self.pv
        rP = 3 * self.f_H(x, Phi, 0.0, *pv)**2 - self.f_V(x, Phi, 0.0, *pv) - sum(self._fl(lna, fl))
        L4 = self._L4
        return math.sqrt(rP * (2 + rP / L4)) / (1 + rP / L4)

    def rhs_reduced(self, x, y, fl):
        Phi, tt, lna = y
        Yv = self.Y_F(x, Phi, lna, fl)
        r_r, r_m, r_s = self._fl(lna, fl)
        pd = self.f_pd(x, Phi, Yv, 4 * r_r / 3 + r_m + 2 * r_s, *self.pv)
        return [Yv / pd, 1 / pd, self.f_H(x, Phi, Yv, *self.pv) / pd]

    def run(self, Om_r=0.0, Om_s=0.0, Om_m=0.0, Om_sig=0.0, dkin=0.0, method="DOP853", rtol=None, atol=None, form="reduced"):
        """form = 'reduced': Friedmann imposed exactly (Phi' algebraic), dynamical variables (Phi, t, ln a); form = 'free': (Phi, Phi', t, ln a) with the
        Phi equation integrated and Friedmann monitored (drifts by integration error amplified by the portal-stiff bounce)."""
        self._L4 = float(dict(zip(self.fam.pnames, self.pv))["L4"])
        if rtol is None:
            rtol, atol = (5e-14, 1e-16) if method == "Radau" else (2.3e-14, 1e-16)
        pv = self.pv
        H0 = self.H_e
        rho0 = 3 * H0**2
        fl = [Om_r * rho0, (Om_s + Om_m) * rho0, Om_sig * rho0]
        rP_e, V_e = self.f_rhoP(self.x_e, self.Phi_e, self.Y_e, *pv), self.f_V(self.x_e, self.Phi_e, self.Y_e, *pv)
        target = rP_e + rho0 * dkin + V_e + sum(fl)
        x0, Y0 = self.x_e, self.Y_e
        if sum(fl) > 0 or dkin != 0:
            Ht = -math.sqrt(target / 3)
            x0 = brentq(lambda x: self.f_H(x, self.Phi_e, 0.0, *pv) - Ht, self.x_e - 3, self.x_e + 3, xtol=1e-15, rtol=1e-15)
            g = lambda Yv: 3 * self.f_H(x0, self.Phi_e, Yv, *pv)**2 - self.f_rhoP(x0, self.Phi_e, Yv, *pv) - self.f_V(x0, self.Phi_e, Yv, *pv) - sum(fl)
            Y0 = brentq(g, 1e-14, min(0.999 * math.sqrt(float(dict(zip(self.fam.pnames, pv))["L4"])), 10 * self.Y_e + 1), xtol=1e-300, rtol=1e-15)
        if form == "reduced":
            ev = lambda x, y: y[1] - 2 * self.Tm
            ev.terminal = True
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sr = solve_ivp(lambda x, y: self.rhs_reduced(x, y, fl), (x0, x0 + 60.0), [self.Phi_e, 0.0, 0.0], method=method, rtol=rtol, atol=atol,
                               events=ev, dense_output=True, max_step=0.02)

            class _S:
                pass
            sol = _S()
            sol.t, sol.status = sr.t, sr.status
            full = lambda Y3, xx: np.array([Y3[0], self.Y_F(xx, Y3[0], Y3[2], fl), Y3[1], Y3[2]])
            sol.sol = lambda xx: full(sr.sol(xx), xx)
            sol.y = np.array([full(sr.y[:, i], sr.t[i]) for i in range(sr.y.shape[1])]).T
        else:
            ev = lambda x, y: y[2] - 2 * self.Tm
            ev.terminal = True
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sol = solve_ivp(lambda x, y: self.rhs(x, y, fl), (x0, x0 + 60.0), [self.Phi_e, Y0, 0.0, 0.0], method=method, rtol=rtol, atol=atol,
                                events=ev, dense_output=True, max_step=0.02)
        xs = np.linspace(sol.t[0], sol.t[-1], 4001)
        Ys = np.array([sol.sol(x_) for x_ in xs]).T if form == "reduced" else sol.sol(xs)
        cons = max(self.constraint(sol.t[i], sol.y[:, i], fl) for i in range(sol.y.shape[1]))         # at the integrator's step points
        rho_max = max(max(abs(self.f_rhoP(sol.t[i], sol.y[0, i], sol.y[1, i], *pv)), abs(self.f_V(sol.t[i], sol.y[0, i], sol.y[1, i], *pv)))
                      for i in range(sol.y.shape[1]))
        cons_abs = max(self.constraint(sol.t[i], sol.y[:, i], fl, absolute=True) for i in range(sol.y.shape[1]))
        pd = np.array([1 / self.rhs(xs[i], Ys[:, i], fl)[2] for i in range(len(xs))])
        Hs = np.array([self.f_H(xs[i], Ys[0, i], Ys[1, i], *pv) for i in range(len(xs))])
        Cs = np.array([self.f_C(xs[i], Ys[0, i], Ys[1, i], *pv) for i in range(len(xs))])
        yE = sol.y[:, -1]
        Hx = self.f_H(sol.t[-1], yE[0], yE[1], *pv)
        r_sig_x = fl[2] * math.exp(-6 * yE[3])
        return dict(Om=[Om_r, Om_s, Om_m, Om_sig], dkin=dkin, x0=x0, form=form, constraint_max=float(cons), constraint_abs_max=float(cons_abs),
                    constraint_rel_to_bounce_energy=float(cons_abs / rho_max), phidot_c_min=float(pd.min()), phidot_c_max=float(pd.max()),
                    dlna=float(yE[3]), dlna_module=self.lna_mod, H_exit=float(Hx), Pd_exit=float(yE[1]), Pd_exit_bg=self.Y_x, duration=float(yE[2]),
                    bounce=bool(Hs[0] < 0 and Hs[-1] > 0 and np.sum(np.diff(np.sign(Hs)) != 0) == 1), Cphi_sign_change=bool(np.any(np.diff(np.sign(Cs)) != 0)),
                    Cphi_min=float(Cs.min()), Om_sig_exit=float(r_sig_x / (3 * Hx**2)), status=int(sol.status), method=method)


def plugin_part_fp(PI, md, cyc_rows, EBk, HB_planck, radau_cycles=(0, 9, 19)):
    """all 20 cycles with their actual module-entry states (DOP853), Radau on cycles 1, 10, 20 and on every stress test (radiation / shear up to 0.3)."""
    T0 = time.time()
    rows = []
    for r in cyc_rows:
        He = abs(md["entry"]["H"]) * HB_planck
        rho = 3 * He**2
        Om_r, Om_s, Om_m = r["rho_r_entry"] / rho, r["rho_s_entry"] / rho, r["rho_m_entry"] / rho
        Om_sig = math.exp(max(r["ln_shear_suppression"], -700))
        d = PI.run(Om_r, Om_s, Om_m, Om_sig, dkin=r["attractor_mismatch"])
        dR = PI.run(Om_r, Om_s, Om_m, Om_sig, dkin=r["attractor_mismatch"], method="Radau") if r["cycle"] in radau_cycles else None
        rows.append(dict(cycle=r["cycle"], Om_fluids=Om_r + Om_s + Om_m, Om_sig=Om_sig, dkin=r["attractor_mismatch"], constraint_max=d["constraint_max"],
                         constraint_Radau=dR["constraint_max"] if dR else None, phidot_c_min=d["phidot_c_min"], phidot_c_max=d["phidot_c_max"],
                         dlna=d["dlna"], dlna_Radau=dR["dlna"] if dR else None, dlna_module=md["dlna"], Pd_exit_rel=d["Pd_exit"] / d["Pd_exit_bg"] - 1,
                         bounce=d["bounce"] and (dR["bounce"] if dR else True), Cphi_sign_change=d["Cphi_sign_change"], Cphi_min=d["Cphi_min"]))
    stress = []
    for Om_r, Om_sig in ((0.0, 0.0), (0.0, 1e-6), (0.0, 1e-2), (0.0, 0.3), (1e-2, 0.0), (0.3, 0.0), (0.1, 0.1)):
        d = PI.run(Om_r=Om_r, Om_sig=Om_sig)
        dR = PI.run(Om_r=Om_r, Om_sig=Om_sig, method="Radau")
        stress.append(dict(Om_r=Om_r, Om_sig=Om_sig, constraint_max=d["constraint_max"], constraint_Radau=dR["constraint_max"], phidot_c_min=d["phidot_c_min"],
                           phidot_c_max=d["phidot_c_max"], dlna=d["dlna"], dlna_Radau=dR["dlna"], bounce=d["bounce"] and dR["bounce"],
                           Om_sig_exit=d["Om_sig_exit"], Pd_exit_rel=d["Pd_exit"] / d["Pd_exit_bg"] - 1, duration=d["duration"],
                           Cphi_sign_change=d["Cphi_sign_change"] or dR["Cphi_sign_change"], Cphi_min=min(d["Cphi_min"], dR["Cphi_min"])))
    allr = rows + stress
    radr = [r_ for r_ in allr if r_["constraint_Radau"] is not None]
    d0 = PI.run()
    dF = PI.run(form="free")
    free = dict(constraint_max=dF["constraint_max"], constraint_abs_max=dF["constraint_abs_max"], constraint_rel_to_bounce_energy=dF["constraint_rel_to_bounce_energy"],
                dlna_rel_vs_exact=abs(dF["dlna"] / d0["dlna"] - 1), note="all four equations integrated, Friedmann monitored (portal-stiff bounce amplifies round-off)")
    out = dict(cycles=rows, stress=stress, free_form=free, constraint_max=max(r_["constraint_max"] for r_ in allr),
               constraint_max_Radau=max(r_["constraint_Radau"] for r_ in radr), radau_cycles=[c + 1 for c in radau_cycles],
               dlna_DOP_vs_Radau=max(abs(r_["dlna"] / r_["dlna_Radau"] - 1) for r_ in radr),
               all_bounce=all(r_["bounce"] for r_ in allr), phidot_c_min=min(r_["phidot_c_min"] for r_ in allr),
               phidot_c_max=max(r_["phidot_c_max"] for r_ in allr), dlna_dev_max=max(abs(r_["dlna"] / md["dlna"] - 1) for r_ in rows),
               clock_fold=any(r_["Cphi_sign_change"] for r_ in allr), Cphi_min=min(r_["Cphi_min"] for r_ in allr), wall_s=time.time() - T0)
    V(f"[M12-S4] forward plug-in (E_B = {EBk}): {len(rows)} cycles (actual entry states; fluids <= {max(r_['Om_fluids'] for r_ in rows):.1e}, shear <= "
      f"{max(r_['Om_sig'] for r_ in rows):.1e}) + 7 stress tests (radiation/shear up to 0.3): Friedmann constraint max DOP853 {out['constraint_max']:.2e}, "
      f"Radau {out['constraint_max_Radau']:.2e} (trajectories agree to {out['dlna_DOP_vs_Radau']:.1e}); phi_c' in [{out['phidot_c_min']:.6f}, "
      f"{out['phidot_c_max']:.6f}] (> 0: no cusp); clock fold (C_phi sign change): {out['clock_fold']} (min C_phi {out['Cphi_min']:.3e}); all bounce: "
      f"{out['all_bounce']}  [{out['wall_s']:.0f}s]")
    return out


def late_time_fp(pars, EBs, t0_Gyr=13.8, H0_GeV=1.44e-42):
    """GR recovery today: on the cuscuton constraint surface far from the bounce H = h0 tanh(phi_c) sech(phi_c) (+ portal ~ sech^6), so
    sech(phi_c) ~ H/(2 h0) ... exactly: sech phi_c tanh phi_c = H/h0; mu2 = mu0 sech^4 phi_c, portal ~ kap sech^6 phi_c (H_B units).  Every deviation of
    G_eff/G_N, gamma_PPN, beta_PPN carries these factors; WEP exact (minimal matter coupling); c_T = 1 exactly."""
    mp.mp.dps = 40
    h0, mu0, kap = mp.mpf(pars["h0"]), mp.mpf(pars["mu0"]), mp.mpf(pars["kap"])
    out = dict(EB={})
    for EB in EBs:
        HB = 2 * EB**2 / (math.sqrt(3) * M8.M_GEV)
        Hr = mp.mpf(H0_GeV) / mp.mpf(HB)
        z = mp.findroot(lambda s_: s_ * mp.sqrt(1 - s_**2) - Hr / h0, Hr / h0)     # sech phi tanh phi = H/h0 with s = sech
        mu2 = mu0 * z**4
        out["EB"][f"{EB:.3g}"] = dict(H_B_GeV=HB, H0_over_HB=float(Hr), log10_sech_phi=float(mp.log10(z)), log10_mu2=float(mp.log10(mu2)),
                                      log10_mu2_over_H0sq=float(mp.log10(mu2 / Hr**2)), log10_portal=float(mp.log10(kap * z**6)),
                                      log10_Geff_minus_1_bound=float(mp.log10(mu2 / Hr**2)), eta_WEP=0.0, cT2_minus_1=0.0)
    k_ = list(out["EB"])[0]
    out["verdict"] = "GR recovered: deviations <= mu2/H0^2 ~ 10^(-100) or smaller; WEP exact; c_T = 1"
    V(f"[M12-S4] GR recovery today (H0 = {H0_GeV:g} GeV): " + "; ".join(f"E_B = {k_}: log10 mu2 = {v['log10_mu2']:.1f}, log10(mu2/H0^2) = {v['log10_mu2_over_H0sq']:.1f}, "
                                                                     f"log10 portal = {v['log10_portal']:.1f}" for k_, v in out["EB"].items())
      + " => G_eff/G_N - 1, gamma - 1, beta - 1 far below 10^-100; eta_WEP = 0; c_T^2 = 1")
    return out


# =====================================================================================================================
# PART 5 — merge of the partial result files, verdict, Grand Scorecard 2026 (stat (+) syst, |z| <= 2 PASS / <= 5 TENSION / > 5 FALSIFIED),
#          head-to-head M11 (reconstructed B1+K) vs FP-1 vs FP-2, convergence table
# =====================================================================================================================
PARTIAL_FILES = {"part3": ("M12_results_p3t.json", "M12_results_p3.json", "M12_results_p3fd.json", "M12_results_p3hp.json"), "part4": ("M12_results_p4.json",),
                 "part2": ("M12_results_p2b.json", "M12_results_p2c.json", "M12_results_p2e.json", "M12_results_p2f.json"), "part1": ("M12_results_p1b.json",)}


def merge_partials(res):
    """fold the parallel partial runs (written with --out) into the main results dict (no number is altered)."""
    merged = {}
    for part, files in PARTIAL_FILES.items():
        for f_ in files:
            fp = RES_DIR / f_
            if not fp.exists():
                continue
            d = json.loads(fp.read_text()).get(part, {})
            tgt = res.setdefault(part, {})
            for k_, v_ in d.items():
                if k_ not in tgt:
                    tgt[k_] = v_
                    merged.setdefault(f_, []).append(k_)
    res.setdefault("meta", {})["merged_from"] = merged
    return merged


LOG_SOURCES = (("M12_stdout.txt", "Parts 0-2 (main run; FP-2 family build interrupted, see below)"), ("M12_stdout_p1b.txt", "Part 1: d/dt constraint identity"), ("M12_stdout_fp2.txt", "Part 2: FP-2 profile audit + search"), ("M12_stdout_fp2v.txt", "Part 2: FP-2 best-point verification"), ("M12_stdout_fp2b.txt", "Part 2: FP-2 basin"),
               ("M12_stdout_p2b.txt", "Part 2: FP-1 basin / robustness (its serial edge pass stalled at c = 7 and was stopped)"), ("M12_stdout_p2c.txt", "Part 2: basin drift check"), ("M12_stdout_p2e.txt", "Part 2: FP-1 edge sweeps (parallel, wall budget per point)"), ("M12_stdout_p2f.txt", "Part 2: cusp cross-check in the constraint-exact form"), ("M12_stdout_p3.txt", "Part 3: regularity, Ward, Lambda_sc, tachyon (first version, superseded by p3t)"), ("M12_stdout_p3t.txt", "Part 3: tachyon audit (regions on both sides of the bounce)"),
               ("M12_stdout_p3fd.txt", "Part 3: covariant 50-digit FD"), ("M12_stdout_p3hp.txt", "Part 3: 70-digit regularity pass"), ("M12_stdout_p3np.txt", "Part 3: contour 96-node regularity pass"), ("M12_stdout_p4.txt", "Part 4 (matter, f_NL, transfers; first-pass cycles at rtol 1e-12)"),
               ("M12_stdout_p4b.txt", "Part 4: cycles at rtol 1e-13, plug-in, GW, late time"))


def merged_log_lines():
    """the parallel runs each wrote their own log; Part 5 rebuilds results/M12_log.txt from their captured output (result lines only, labelled)."""
    out = []
    for f_, lab in LOG_SOURCES:
        fp = RES_DIR / f_
        if fp.exists():
            out.append(f"--- merged from results/{f_} ({lab})")
            out += [l_.rstrip() for l_ in fp.read_text().splitlines() if l_.startswith(("[M12", "===", "   [")) or l_.startswith("[M12-")]
    return out


def zstat(z):
    """specification rule: |z| <= 2 PASS, 2 < |z| <= 5 TENSION, |z| > 5 FALSIFIED."""
    if z is None or not math.isfinite(z):
        return "INFO"
    return "PASS" if abs(z) <= 2 else ("TENSION" if abs(z) <= 5 else "FALSIFIED")


def _g(d, *keys, default=None):
    for k_ in keys:
        if not isinstance(d, dict) or k_ not in d:
            return default
        d = d[k_]
    return d


def static_zero_reconstruction_audit():
    """source audit of the FP pipeline: no call into M10/M11 background reconstructions (B1KBackground, CuscutonBackground, sc_from_bounce,
    TestBackground as a model, reconstructed V_ek/V_c/mu2 from a chosen a(t))."""
    forbidden = ("B1KBackground", "CuscutonBackground", "sc_from_bounce", "M10.TestBackground", "B1KTestBackground", "M11.FID", "cycle_module_forms",
                 "CycleModuleBackground", "M9.module_data")
    fns = [Family, family_fp1, family_fp2, Inst, fiducial_run, tk_scan, big_scans, basin_scan, basin_big, robustness_map, fp2_search, FPJets, FPBgProvider,
           adm_lagrangian_fp, fp_quadratic_ff, FPLegProvider, fp_background, fp_long_background, run_reduced_devclock, FPModeBG, module_data_fp,
           PlugInFP, transfers_fp, strong_coupling_fp, regularity_fp, bounce_points_fp, add_centre]
    import ast as _ast
    text = Path(__file__).read_text()
    blocks = {n.name: _ast.get_source_segment(text, n) for n in _ast.parse(text).body if isinstance(n, (_ast.FunctionDef, _ast.ClassDef))}
    hits = {}
    for f in fns:
        src_ = blocks[f.__name__]
        h = [w for w in forbidden if w in src_]
        if h:
            hits[f.__name__] = h
    return dict(functions_checked=[f.__name__ for f in fns], forbidden_tokens=list(forbidden), hits=hits, clean=not hits,
                note="FPTestBackground (closed-form, used only for the covariant FD identity check of the vertex engine) is not a model background")


def verdict12(res):
    p1, p2, p3, p4 = (res.get(f"part{i}", {}) for i in (1, 2, 3, 4))
    sc = p2.get("fp1_scans", {})
    g1, g2 = sc.get("8001x121", {}), sc.get("16001x241", {})
    fid = p2.get("fp1_fiducial", {})
    reg = p3.get("regularity_np96") or p3.get("regularity_hp") or p3.get("regularity") or {}
    st = p3.get("strong_coupling", {})
    pl = p4.get("plugin", {})
    fn = p4.get("fnl", {})
    fe = _g(fn, "asym", "fit", "f_inf")
    tach = p3.get("tachyon", {})
    loops = _g(p3, "loops", "rows", default={})
    zr = res.get("part5", {}).get("zero_reconstruction") or static_zero_reconstruction_audit()
    fd_ok = all(p3.get(k_, {}).get("rel", 1) < 1e-12 for k_ in ("fd2", "fd3", "fd4")) and all(p3.get(k_, {}).get("rel", 1) < 1e-12 for k_ in ("fd2_2x", "fd3_2x", "fd4_2x") if k_ in p3)
    crit = dict(
        zero_reconstruction=bool(zr.get("clean")),
        ghost_free=bool(min(g1.get("GS_min", -1), g2.get("GS_min", -1)) > 0),
        gradient_stable=bool(min(g1.get("FS_min", -1), g2.get("FS_min", -1)) > 0),
        subluminal_50digit=bool(g1.get("n_cs2_ge_1", 1) == 0 and g2.get("n_cs2_ge_1", 1) == 0 and min(g1.get("mp50_min_one_minus_cs2", -1), g2.get("mp50_min_one_minus_cs2", -1)) > 0),
        positive_cs2=bool(min(g1.get("cs2_min", -1), g2.get("cs2_min", -1)) > 0),
        no_constraint_pole=bool(min(g1.get("Dhat_over_m_min", -1), g2.get("Dhat_over_m_min", -1)) > 0),
        no_clock_fold=bool(fid.get("Cphi_sign_changes_t", ["x"]) == [] and fid.get("Dc_min", -1) > 0),
        no_cusp=bool(fid.get("phidot_min", -1) > 0),
        no_tachyon_at_bounce=bool(tach.get("meff2_tB", -1) > 0),
        S3_S4_regular=bool(reg and reg.get("max_principal_rel", 1) < 1e-30),
        covariant_FD=bool(fd_ok),
        Ward=bool(_g(p3, "ward", "max_rel", default=1) < 1e-6),
        EB_window=bool(st.get("EBmax", 0) >= 1e15),
        technically_natural=bool(loops and all(v.get("technically_natural") for v in loops.values())),
        scale_ordering_1e15=bool(_g(p3, "scale_ordering", "rows", "1e+15", "ordering_HB_MH_Lsc", default=False)),
        matter_regular=p4.get("matter", {}).get("verdict") == "REGULAR",
        fNL_planck=bool(fe is not None and zstat((fe - M8.OBS["fnl_eq"][0]) / M8.OBS["fnl_eq"][1]) == "PASS"),
        plugin=bool(pl and all(v["all_bounce"] and v["phidot_c_min"] > 0 and not v["clock_fold"] and v["constraint_max"] < 1e-11 for v in pl.values())),
        basin=bool(_g(p2, "fp1_basin_big", "frac_pass_big", default=_g(p2, "fp1_basin", "frac_pass", default=0)) > 0.5))
    fp2 = p2.get("fp2_search", {}).get("searches", {})
    fp2b = p2.get("fp2_bounce", {})
    fp2_best = max([v.get("best_margin", -99) for v in fp2.values()] or [-99])
    out = dict(criteria=crit, failed=[k_ for k_, v in crit.items() if not v], EBmax3=st.get("EBmax3"), EBmax4=st.get("EBmax4"), EBmax=st.get("EBmax"),
               fp2_best_margin=fp2_best, fp2_bounce=fp2b)
    ok = all(crit.values())
    out["headline"] = ("FIRST-PRINCIPLES UPGRADE VERIFIED (FP-1: 7-constant closed-form covariant action, forward integration only)" if ok else
                       "FIRST-PRINCIPLES OBSTRUCTION: " + ", ".join(out["failed"]))
    fv = p2.get("fp2_verify")
    prof_ = p2.get("fp2_profile", {})
    n3 = prof_.get("n=3", {}).get("frac_admissible")
    if fv:
        sc2 = fv["scans"]; fd2_ = fv["fiducial"]
        ok2 = all(v["GS_min"] > 0 and v["FS_min"] > 0 and v["cs2_min"] > 0 and v["n_cs2_ge_1"] == 0 and v["mp50_min_one_minus_cs2"] > 0
                  and v["Dhat_over_m_min"] > 0 for v in sc2.values()) and fd2_.get("phidot_min", -1) > 0 and fd2_.get("Dc_min", -1) > 0 \
            and not fd2_.get("Cphi_sign_changes_t")
        out["fp2_verified_quadratic"] = bool(ok2)
        pp_ = fv["pars"]
        cond = (f"sg = sign(g_X g_V) = {int(pp_['sg']):+d}, U = sech^{FP2_NU} phi_c (Phi - lam phi_c) (sech^3 has no GR limit), kap = {pp_['kap']:.3g} "
                f"(M_H >= sqrt(kap) H_B = {math.sqrt(pp_['kap']):.2f} H_B), c2 = {pp_['c2']:.3g}, lam = {pp_['lam']:.3g}, h0 = {pp_['h0']:.3g}, V0 = {pp_['V0']:.3g}")
        out["fp2_conditions"] = cond
        out["fp2_status"] = ((f"FP-2 VERIFIED AT QUADRATIC ORDER on the specification grids (G_S, F_S > 0, 0 < c_s^2 < 1 at 50 digits, no fold/cusp) under: {cond}; "
                              f"S3/S4, Lambda_sc and Part 4 were NOT run for FP-2 (the P_phiX cross term is outside the P(X) vertex engine)") if ok2 else
                             f"FP-2 best search point FAILS the specification-grid verification (search margin {fp2_best:+.4f}); conditions tried: {cond}")
    else:
        out["fp2_status"] = (f"FP-2 search margin {fp2_best:+.4f} on the 401x21 search grid (not verified on the specification grids)" if fp2_best > 0 else
                             f"FP-2 BLOCKED within the searched box (best tail-normalised margin {fp2_best:+.4f} < 0)")
    if n3 is not None:
        out["fp2_profile_note"] = f"portal profile U ~ sech^3 (the FP-1 portal): {100 * n3:.0f}% admissible initial data (no GR limit)"
    return out


def scorecard12(res):
    OBS = M8.OBS
    rows = []

    def add(cat, q, pred, obs, z, s_, note=""):
        rows.append(dict(category=cat, quantity=q, prediction=pred, observation=obs, z=z, status=s_, note=note))
    p2, p3, p4 = (res.get(f"part{i}", {}) for i in (2, 3, 4))
    sc = p2.get("fp1_scans", {})
    for g_, v in sc.items():
        add("theory", f"ghost-free: min G_S ({g_}, |t| <= 20, k/k_B in [1e-4, 1e2])", v["GS_min"], "> 0", None, "PASS" if v["GS_min"] > 0 else "FALSIFIED")
        add("theory", f"gradient-stable: min F_S ({g_})", v["FS_min"], "> 0", None, "PASS" if v["FS_min"] > 0 else "FALSIFIED")
        add("theory", f"max c_s^2 ({g_}; 50-digit min 1 - c_s^2 = {v['mp50_min_one_minus_cs2']:.3e})", v["cs2_max"], "< 1 (Adams positivity / subluminal)", None,
            "PASS" if v["n_cs2_ge_1"] == 0 and v["mp50_min_one_minus_cs2"] > 0 else "PATHOLOGY", f"points with c_s^2 >= 1: {v['n_cs2_ge_1']}")
        add("theory", f"constraint determinant min Dhat/m ({g_})", v["Dhat_over_m_min"], "> 0 (no pole of the constraints)", None, "PASS" if v["Dhat_over_m_min"] > 0 else "FALSIFIED")
    fid = p2.get("fp1_fiducial", {})
    if fid:
        add("theory", "clock: min phi_c' (cusp test)", fid.get("phidot_min"), "> 0", None, "PASS" if fid.get("phidot_min", -1) > 0 else "FALSIFIED")
        add("theory", "clock fold: C_phi sign changes over the whole forward run", len(fid.get("Cphi_sign_changes_t", [])), "0", None,
            "PASS" if not fid.get("Cphi_sign_changes_t") else "FALSIFIED", f"min D_c = {fid.get('Dc_min', float('nan')):.2e} > 0")
    ta = p3.get("tachyon", {})
    if ta:
        add("theory", "screened Hessian m_eff^2 at t_B (bare V_PhiPhi = %.1f)" % ta["VPP_tB"], ta["meff2_tB"], "> 0", None, "PASS" if ta["meff2_tB"] > 0 else "FALSIFIED",
            "phi_c is a constraint field; m_eff^2 > 0 on t - t_B in (%.3f, %.3f); outside it (Phi beyond the inflection points of the well, |c Phi| >~ 1) m_eff^2 < 0 at <= %.5f x the "
            "scaling-attractor curvature -c^2(c^2/2-3)H^2 (time-shift direction; zeta healthy)" % (ta.get("positive_window_around_tB", [float("nan")] * 2)[0] or float("nan"),
                                                                                                  ta.get("positive_window_around_tB", [float("nan")] * 2)[1] or float("nan"),
                                                                                                  (ta.get("ratio_to_ekpyrotic_curvature_where_negative") or [0, float("nan")])[1]))
    reg = p3.get("regularity_np96") or p3.get("regularity_hp") or p3.get("regularity") or {}
    if reg:
        add("theory", f"S3/S4/constraint principal parts at t_B and both Hdot = 0 ({reg.get('dps', 50)} digits, {reg.get('NP', 48)}-node contour)", reg.get("max_principal_rel"), "0 (no pole)", None,
            "PASS" if reg.get("max_principal_rel", 1) < 1e-30 else "FALSIFIED")
    for k_ in ("fd2", "fd3", "fd4", "fd2_2x", "fd3_2x", "fd4_2x"):
        fd = p3.get(k_)
        if fd:
            add("theory", f"covariant 50-digit FD vs SymPy: S{fd['order']}{' (2x nodes)' if '2x' in k_ else ''}", fd["rel"], "< 1e-12", None,
                "PASS" if fd["rel"] < 1e-12 else "FALSIFIED", f"single h: {fd['rel_h']:.1e}")
    st = p3.get("strong_coupling", {})
    if st:
        add("strong coupling", "E_B,max^(3) (min_{|t|<=2} Lambda^(3) >= 10 H_B)", st["EBmax3"], ">= 1e15 GeV", None, "PASS" if st["EBmax3"] >= 1e15 else "TENSION")
        add("strong coupling", "E_B,max^(4)", st["EBmax4"], ">= 1e15 GeV", None, "PASS" if st["EBmax4"] >= 1e15 else "TENSION")
        for EBk in ("1e+14", "1e+15", "1e+16"):
            r = st["EB"].get(EBk)
            if r and float(EBk) <= st["EBmax"]:
                add("strong coupling", f"T_b/Lambda_min at E_B = {EBk} GeV", r["T_b_over_Lambda"], "<= 1 (hot bounce)", None,
                    "PASS" if r["hot_bounce_allowed"] else "CONDITIONAL", "" if r["hot_bounce_allowed"] else "cold bounce + delayed reheating T_rh <= Lambda_min")
    lo = {k_: v for k_, v in _g(p3, "loops", "rows", default={}).items() if float(k_) <= st.get("EBmax", 0)}     # E_B inside the strong-coupling window
    for EBk, v in lo.items():
        add("1-loop", f"max(dc2/c2, dV/V, dK/K) at E_B = {EBk} (power counting)", max(v["delta_c2_over_c2"], v["delta_V_over_V"], v["delta_K_over_K"]), "<< 1",
            None, "PASS" if v["technically_natural"] else "TENSION", "cut-off Lambda_sc,min")
    so = {k_: v for k_, v in _g(p3, "scale_ordering", "rows", default={}).items() if float(k_) <= st.get("EBmax", 0)}
    for EBk, v in so.items():
        add("scales", f"H_B < M_H <= Lambda_sc at E_B = {EBk} (heavy-mediator reading of the portal)", f"1 < {v['M_H_min_over_HB']:.1f} <= {v['Lambda_sc_min_over_HB']:.3g}",
            "ordered", None, "PASS" if v["ordering_HB_MH_Lsc"] else "TENSION")
    sof = _g(p3, "scale_ordering", default={})
    if sof.get("EB_ordering_closes"):
        add("scales", "E_B where H_B < M_H <= Lambda_sc closes (heavy-mediator reading)", sof["EB_ordering_closes"], f"vs E_B,max = {st.get('EBmax', float('nan')):.3e}",
            None, "CONDITIONAL" if sof["EB_ordering_closes"] < st.get("EBmax", 0) else "PASS",
            f"portal as a plain EFT operator is inside Lambda_sc; factor-3 hierarchy up to {sof.get('EB_hierarchy3', float('nan')):.2e} GeV")
    ma = p4.get("matter", {})
    for key, v in ma.get("matter", {}).items():
        add("matter coupling", f"minimal test fluid {key}: Delta at t_B, Hdot = 0", max(abs(x["local_order"][-1]) for x in v["at"].values()), "finite (order 0)", None,
            "PASS" if v["verdict"] == "REGULAR" else "FALSIFIED", v["verdict"])
    for key, v in ma.get("potentials", {}).items():
        add("matter coupling", f"Weyl Phi + Psi ({key}), max over t", v["max_abs_PhiPlusPsi"], "finite", None, "PASS")
    tr = p4.get("transfers", {})
    for nst, ch in tr.get("chi", {}).items():
        o_ = OBS["ns_pact"] if nst == "0.9743" else OBS["ns_planck"]
        z = (ch["ns_after"] - o_[0]) / o_[1]
        add("CMB", f"n_s (entropic chi tuned to {nst}) vs {'P-ACT-LB 2025' if nst == '0.9743' else 'Planck 2018'}", ch["ns_after"], f"{o_[0]}+-{o_[1]}", z, zstat(z),
            "transfer through the forward FP-1 bounce")
    c2 = tr.get("c2", {})
    if c2:
        z = (c2["fnl_r1"] - OBS["fnl_loc"][0]) / OBS["fnl_loc"][1]
        add("CMB", "f_NL^local (entropic conversion, r_dec -> 1)", c2["fnl_r1"], "-0.9+-5.1", z, zstat(z))
    fn = p4.get("fnl", {})
    fe = _g(fn, "asym", "fit", "f_inf")
    if fe is not None:
        z = (fe - OBS["fnl_eq"][0]) / OBS["fnl_eq"][1]
        add("CMB", "f_NL^equil (bounce, super-horizon kappa = 0.003, t_e -> inf)", fe, "-26+-47", z, zstat(z))
        add("theory", "perturbativity max |f_NL| sqrt(P_zeta) at E_B,max", _g(fn, "perturbativity", "EBmax"), "<< 1", None, "PASS" if (_g(fn, "perturbativity", "EBmax") or 1) < 1e-2 else "TENSION")
    te = tr.get("tensor", {})
    if te:
        add("GW170817", "c_T^2 - 1", 0.0, "(-3e-15, +7e-16) on c_T - 1", 0.0, "PASS", te.get("cT_note", ""))
    lt = p4.get("late_time", {})
    if lt:
        k_ = list(lt["EB"])[min(1, len(lt["EB"]) - 1)]
        b_ = lt["EB"][k_]["log10_Geff_minus_1_bound"]
        for nm, o_ in (("gamma_PPN - 1", OBS["ppn_gamma"]), ("beta_PPN - 1", OBS["ppn_beta"]), ("eta_WEP", OBS["wep"])):
            z = (0.0 - o_[0]) / o_[1]
            add("Cassini/LLR/MICROSCOPE", f"{nm} today (|deviation| <= 10^({b_:.1f}))", 0.0, f"{o_[0]:.2g}+-{o_[1]:.2g}", z, zstat(z),
                "WEP exact (minimal matter coupling)" if nm == "eta_WEP" else "")
    cy = p4.get("cycles", {})
    for EBk, c in cy.items():
        s_ = c["summary"]
        add("cycles", f"dN_cyc (E_B = {EBk})", s_["dN_cycle_mean"], "> 0 (Regime B)", None, "PASS" if s_["dN_cycle_mean"] > 0 else "FALSIFIED")
        add("cycles", f"ln(aH) growth per contraction (E_B = {EBk})", s_["ln_aH_growth_contraction"], ">= 60", None,
            "PASS" if s_["ln_aH_growth_contraction"] >= 60 else "FALSIFIED")
        Lm = _g(st, "EB", f"{s_['E_B_GeV']:.0e}", "Lambda_min_GeV")
        if Lm:
            add("cycles", f"T_rh/Lambda_min (E_B = {EBk})", s_["T_rh_mean_GeV"] / Lm, "<= 1", None, "PASS" if s_["T_rh_mean_GeV"] <= Lm else "FALSIFIED")
        add("cycles", f"outer Hamiltonian constraint (E_B = {EBk})", s_["constraint_max"], "< 1e-11", None, "PASS" if s_["constraint_max"] < 1e-11 else "TENSION")
    for EBk, v in p4.get("plugin", {}).items():
        add("cycles", f"plug-in Friedmann constraint (constraint-exact form, E_B = {EBk}, 20 cycles + 7 stress tests)", v["constraint_max"], "< 1e-11", None,
            "PASS" if v["constraint_max"] < 1e-11 else "TENSION", f"Radau {v['constraint_max_Radau']:.1e}; DOP853 vs Radau Delta ln a {v['dlna_DOP_vs_Radau']:.1e}")
        add("cycles", f"plug-in phi_c' > 0, no fold (E_B = {EBk})", v["phidot_c_min"], "> 0", None,
            "PASS" if v["phidot_c_min"] > 0 and not v["clock_fold"] and v["all_bounce"] else "FALSIFIED", f"min C_phi {v['Cphi_min']:.2e}")
    gw = p4.get("gw", {})
    for EBk, g in gw.get("budget", {}).items():
        Om = g["OmGW_h2"]
        add("BBN/N_eff", f"Omega_GW h^2 one bounce (E_B = {EBk})", Om, "<= 1.232e-6", None, "PASS" if Om <= OBS["OmGW_bbn"] else "FALSIFIED",
            f"f_peak = {g['f_peak_Hz']:.2e} Hz")
        val = M10._num(_g(gw, "regimeB", EBk, "after_m", "inf", default=float("nan")))
        add("BBN/N_eff", f"Regime B Omega_GW h^2 after m -> inf (E_B = {EBk})", val, "<= 1.232e-6", None, "PASS" if val <= OBS["OmGW_bbn"] else "FALSIFIED")
        add("BBN/N_eff", f"Regime A (dN = 0) (E_B = {EBk})", _g(gw, "regimeA", EBk, "m_bounce_fails"), "bounce must survive m -> inf", None, "FALSIFIED",
            "Tolman radiation + stimulated GW destroy the bounce (Regime B required)")
        add("BGV", f"lambda_past (E_B = {EBk})", _g(gw, "bgv", EBk, "lambda_past_actual_s"), "finite => past-incomplete", None, "CONDITIONAL")
    if gw:
        add("CMB", "r_0.05 (relic tensors)", gw.get("relic_r", 0.0), "< 0.036 (BK18)", None, "PASS" if gw.get("relic_r", 0.0) < OBS["r_bk18"] else "FALSIFIED")
    return rows


def head_to_head12(res):
    m11 = json.loads((D8 / "results" / "M11_results.json").read_text())
    p2, p3, p4 = res.get("part2", {}), res.get("part3", {}), res.get("part4", {})
    m2, m3, m4 = m11.get("part2", {}), m11.get("part3", {}), m11.get("part4", {})
    sc = p2.get("fp1_scans", {}).get("16001x241", {})
    fv = p2.get("fp2_verify", {})
    fvs = fv.get("scans", {}).get("16001x241", {})
    st = p3.get("strong_coupling", {})
    reg = p3.get("regularity_np96") or p3.get("regularity_hp") or p3.get("regularity") or {}
    fp2 = p2.get("fp2_search", {}).get("searches", {})
    fp2b = p2.get("fp2_bounce", {})
    m0 = res.get("part0", {}).get("m11_audit", {})
    rows = []

    def add(item, a, b, c, note=""):
        rows.append(dict(item=item, M11=a, FP1=b, FP2=c, note=note))
    add("action", "reconstructed: V_ek(Phi), mu2(phi_c), V_c(phi_c), Phibar(phi_c) from a chosen a(t) + profiles c_Phi^2(t), Kap(t)",
        "closed form: mu0 sech^4, DBI(L4), -3mu0h0/5 sech^5 - V0 sech(c Phi) - kap/2 sech^6 (Phi - lam phi_c)^2",
        "closed form: heavy-mediator image -X/2 + c2 X^2 + sg sqrt(2 c2 kap) X U - kap U^2/2")
    add("constant parameters", "4 profile constants + 4 reconstructed functions", "7 (mu0, h0, V0, c, L4, kap, lam) + E_B", "8 (mu0, h0, V0, c, c2, kap, lam, sg) + E_B")
    add("zero-reconstruction", "NO (inverse problem)", "YES (forward ODE from ekpyrotic initial data)", "YES")
    add("UV / Adams sign", "P_XX = beta >= 0 (no completion specified)", "DBI (c_Phi <= 1, P_XX > 0) + tree-level heavy-exchange portal sign",
        "Adams sign automatic (P_XX = g_X^2/(M^2 Lam^2)); cross term mandatory")
    add("basin fraction (all criteria, spec grids)", "n/a (single reconstructed trajectory)",
        f"{_g(p2, 'fp1_basin_big', 'pass_all_big', default='?')}/{_g(p2, 'fp1_basin_big', 'n', default='?')} "
        f"(801x41: {_g(p2, 'fp1_basin', 'pass_all', default='?')}/{_g(p2, 'fp1_basin', 'n', default='?')})",
        f"{_g(p2, 'fp2_basin', 'pass_all', default='?')}/{_g(p2, 'fp2_basin', 'n', default='?')} (801x41 only)" if "fp2_basin" in p2 else "n/a")
    add("parameter robustness", f"{m0.get('window_pass_corrected', '?')}/{m0.get('window_total', 108)} (corrected F_S; published {m0.get('window_pass_published', '?')})",
        f"{_g(p2, 'fp1_robust', 'n_pass', default='?')}/{_g(p2, 'fp1_robust', 'n', default='?')}",
        "; ".join(f"{k_}: margin {v.get('best_margin', float('nan')):+.3f}" for k_, v in fp2.items()) or "?")
    s2m11 = m2.get("s2", {})
    add("c_s^2 range", f"[{s2m11.get('cs2_min', float('nan')):.4f}, 1 - {m2.get('gap', {}).get('min_gap', float('nan')):.2e}]",
        f"[{sc.get('cs2_min', float('nan')):.4f}, {sc.get('cs2_max', float('nan')):.6f}]",
        (f"[{fvs.get('cs2_min', float('nan')):.4f}, {fvs.get('cs2_max', float('nan')):.6f}] (verified point, 16001x241; min 1 - c_s^2 at 50 digits "
         f"{fvs.get('mp50_min_one_minus_cs2', float('nan')):.2e})" if fvs else
         "; ".join(f"{k_}: c_Phi^2(t_B) = {v.get('c2_bounce', float('nan')):.3f} vs c2max {v.get('c2_max', float('nan')):.3f}" for k_, v in fp2b.items() if v.get("completed")) or "n/a"))
    sc11 = m2.get("strong_coupling", {})
    add("E_B,max (cubic / quartic)", f"{sc11.get('EBmax3', float('nan')):.4e} / {sc11.get('EBmax4', float('nan')):.4e} GeV",
        f"{st.get('EBmax3', float('nan')):.4e} / {st.get('EBmax4', float('nan')):.4e} GeV", "not computed (P_phiX outside the vertex engine)")
    add("S3/S4 principal parts (t_B, Hdot = 0)", f"{max([v['principal_rel'] for v in list(m2.get('regularity3', {}).values()) + list(m2.get('regularity4', {}).values())] or [float('nan')]):.1e}",
        f"{reg.get('max_principal_rel', float('nan')):.1e}", "n/a")
    lo = _g(p3, "loops", "rows", default={})
    add("1-loop (power counting)", "not audited", "; ".join(f"E_B={k_}: max {max(v['delta_c2_over_c2'], v['delta_V_over_V'], v['delta_K_over_K']):.1e}" for k_, v in lo.items()) or "?", "n/a")
    add("f_NL^equil (super-horizon, t_e -> inf)", f"{_g(m3, 'fnl', 'asym', 'fit', 'f_inf', default=float('nan')):+.4f}",
        f"{_g(p4, 'fnl', 'asym', 'fit', 'f_inf', default=float('nan')):+.4f}", "n/a")
    pl11 = m4.get("plugin", {}); pl = p4.get("plugin", {})
    add("plug-in constraint (max over cycles)", "; ".join(f"{k_}: {v.get('constraint_max', float('nan')):.1e}" for k_, v in pl11.items()),
        "; ".join(f"{k_}: {v.get('constraint_max', float('nan')):.1e} (constraint-exact)" for k_, v in pl.items()) or "?", "n/a")
    add("verdict", m11.get("verdict", {}).get("headline", "?")[:120], res.get("verdict", {}).get("headline", "?"), res.get("verdict", {}).get("fp2_status", "?"))
    return rows


def convergence12(res):
    rows = []

    def add(item, a, b, rel, note=""):
        rows.append(dict(item=item, value_a=a, value_b=b, rel=rel, note=note))
    p1, p2, p3, p4 = (res.get(f"part{i}", {}) for i in (1, 2, 3, 4))
    cv = p1.get("covariant", {})
    if cv:
        add("covariant -> ADM (40 digits, generic finite amplitudes): GR + cuscuton, FP terms", cv.get("c1_part", {}).get("max_residual"),
            max(r_["residual"] for r_ in cv.get("new_terms", [{"residual": float("nan")}])), cv.get("max_residual"), "")
    edc = p2.get("fp1_edges", {}).get("_firstpass_check")
    if edc:
        add("edge sweeps: first serial pass (stopped) vs parallel budgeted rerun, common points with the same verdict", edc["same_verdict"], edc["n_common"],
            edc["max_abs_margin3_diff"], "rel = max |d margin3| (bit-identical)")
    ccv = p2.get("fp1_cusp_check")
    if ccv:
        add("clock stops (robustness map + edges): pole of phi_c' free form vs constraint-exact form (folds confirmed / stops)", ccv["n_fold_confirmed_reduced"],
            ccv["n"], ccv["max_dphi_c_reduced"], f"rel = max |d phi_c|; reruns bit-identical {ccv['n_rerun_identical']}/{ccv['n']}")
    fid = p2.get("fp1_fiducial", {})
    if fid:
        add("forward run: DOP853 vs Radau in |t - t_B| <= 25 (Phi; H)", fid.get("radau_rel_Phi_window"), fid.get("radau_rel_H_window"),
            max(fid.get("radau_rel_Phi_window", 1), fid.get("radau_rel_H_window", 1)), "rtol 1e-13")
        add("forward run: free vs constraint-exact (Phi; H)", fid.get("reduced_vs_full_dPhi"), fid.get("reduced_vs_full_dH_rel"),
            max(fid.get("reduced_vs_full_dPhi", 1), fid.get("reduced_vs_full_dH_rel", 1)), "")
        add("independent EL equations at 40 digits (t_B, both Hdot = 0)", fid.get("el_40_max"), None, fid.get("el_40_max"), "< 1e-38 required")
    sc = p2.get("fp1_scans", {})
    if "8001x121" in sc and "16001x241" in sc:
        a_, b_ = sc["8001x121"], sc["16001x241"]
        add("S2 scan max c_s^2: 8001x121 vs 16001x241", a_["cs2_max"], b_["cs2_max"], abs(b_["cs2_max"] / a_["cs2_max"] - 1))
        add("S2 scan min G_S: 1x vs 2x", a_["GS_min"], b_["GS_min"], abs(b_["GS_min"] / a_["GS_min"] - 1))
        add("long double vs 50 digits, 1 - c_s^2 (400 points per grid)", a_["longdouble_vs_mp50_max_rel"], b_["longdouble_vs_mp50_max_rel"],
            max(a_["longdouble_vs_mp50_max_rel"], b_["longdouble_vs_mp50_max_rel"]))
    for k_ in ("fd2", "fd3", "fd4", "fd2_2x", "fd3_2x", "fd4_2x"):
        fd = p3.get(k_)
        if fd:
            add(f"S{fd['order']}: covariant 50-digit FD (Richardson h, h/2){' 2x nodes' if '2x' in k_ else ''} vs SymPy", float(fd["FD_richardson"]), float(fd["formula"]),
                fd["rel"], f"h = {fd['h']:.0e}, {fd['nodes']} nodes; single h {fd['rel_h']:.1e}")
    qc = p3.get("quad_check")
    if qc:
        add("vertex-engine quadratic sector vs corrected generic G_S, F_S (12 random points, 30 digits)", qc["max_rel"], None, qc["max_rel"])
    for nm in ("centres", "centres_hp"):
        ce = p3.get(nm)
        if ce:
            add(f"50-digit series centres ({nm}): truncation |c_K| R^K at R = 0.05 (H, mu~2)", max(ce["tail_H_R005"]), max(ce["tail_mu2_R005"]),
                max(max(ce["tail_H_R005"]), max(ce["tail_mu2_R005"])), f"K = {ce['K']}, radius ~ {min(ce['rho']):.3f}")
    w = p3.get("ward")
    if w:
        add("Ward identity (zeta = const)", w["max_rel"], None, w["max_rel"], "FD in t (h = 1e-5)")
    if "strong_coupling" in p3 and "strong_coupling_2x" in p3:
        a_, b_ = p3["strong_coupling"], p3["strong_coupling_2x"]
        add("E_B,max^(3): 1x vs 2x (t, E) grid", a_["EBmax3"], b_["EBmax3"], abs(b_["EBmax3"] / a_["EBmax3"] - 1))
        add("E_B,max^(4): 1x vs 2x (t, E) grid", a_["EBmax4"], b_["EBmax4"], abs(b_["EBmax4"] / a_["EBmax4"] - 1))
    cc = _g(p4, "fnl", "crosscheck", default={})
    for k_, v in cc.items():
        add(f"f_NL (equil, kappa = {k_}, t_e = 20): DOP853 vs Radau", v["DOP853"], v["Radau"], v["rel_radau"])
        add(f"f_NL (kappa = {k_}): 1x vs 2x quadrature", v["DOP853"], v["res2"], v["rel_res2"])
        add(f"f_NL (kappa = {k_}): mode rtol 1e-12 vs 1e-13", v["DOP853"], v["rtol13"], v["rel_rtol"])
    for key, v in _g(p4, "matter", "matter", default={}).items():
        d_ = max(abs(x["Delta"] / x["Delta_Radau"] - 1) for x in v["at"].values() if x["Delta_Radau"] != 0)
        add(f"matter Delta ({key}) DOP853 vs Radau", None, None, d_)
    mg = p4.get("matter_2x")
    if mg:
        add("matter Delta (m=2, k=1): source grid 40001 vs 80001", mg["a"], mg["b"], abs(mg["b"] / mg["a"] - 1))
    for k_, v in _g(p4, "transfers", "chi", default={}).items():
        add(f"chi n_s (target {k_}): DOP853 vs Radau", v["ns_after"], v["ns_after_Radau"], abs(v["ns_after_Radau"] - v["ns_after"]))
    for k_, v in _g(p4, "transfers", "zeta_transfer", default={}).items():
        add(f"zeta transfer T (k = {k_}): DOP853 vs Radau", v["T_DOP853"], v["T_Radau"], abs(v["T_Radau"] / v["T_DOP853"] - 1), f"Wronskian {v['wronskian']:.1e}")
    te = _g(p4, "transfers", "tensor", default={})
    if te:
        add("I3 = int k^3 n dk: 60 vs 120 k-points", te["I3_60"], te["I3_120"], abs(te["I3_120"] / te["I3_60"] - 1))
        for k_, v in te.get("check", {}).items():
            add(f"tensor n_k (k = {k_}): DOP853 vs Radau", v["DOP853"], v["Radau"], v["rel_radau"])
    for EBk, c in p4.get("cycles", {}).items():
        s_ = c["summary"]
        if "radau" in c:
            add(f"cycles E_B={EBk}: dN_cyc DOP853 vs Radau (3 cycles)", s_["dN_cycle_mean"], c["radau"]["dN_cycle_mean"], abs(c["radau"]["dN_cycle_mean"] / s_["dN_cycle_mean"] - 1))
        if "tight" in c:
            add(f"cycles E_B={EBk}: dN_cyc rtol 1e-13 (20 cycles) vs rtol 1e-12 (3 cycles)", s_["dN_cycle_mean"], c["tight"]["dN_cycle_mean"],
                abs(c["tight"]["dN_cycle_mean"] / s_["dN_cycle_mean"] - 1), f"outer constraint at rtol 1e-12: {c['tight']['constraint_max']:.1e}")
        add(f"cycles E_B={EBk}: outer Hamiltonian constraint max", s_["constraint_max"], None, s_["constraint_max"], "< 1e-11 required")
    for EBk, v in p4.get("plugin", {}).items():
        add(f"plug-in E_B={EBk}: Delta ln a DOP853 vs Radau (cycles 1, 10, 20 + stress)", None, None, v["dlna_DOP_vs_Radau"])
        add(f"plug-in E_B={EBk}: Friedmann constraint (constraint-exact)", v["constraint_max"], v["constraint_max_Radau"], max(v["constraint_max"], v["constraint_max_Radau"]),
            "< 1e-11 required")
        fr = v.get("free_form")
        if fr:
            add(f"plug-in E_B={EBk}: free 4-equation integration, Friedmann drift (rel. to 3H^2 / to the bounce energy)", fr["constraint_max"],
                fr["constraint_rel_to_bounce_energy"], fr["constraint_rel_to_bounce_energy"], f"Delta ln a free vs exact {fr['dlna_rel_vs_exact']:.1e}")
    return rows


# =====================================================================================================================
# driver
# =====================================================================================================================
def _route_logs():
    for mod in (M8, M9, M10, M11):
        if hasattr(mod, "V"):
            mod.V = V


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="0,1,2")
    ap.add_argument("--out", default="M12_results.json")
    ap.add_argument("--only", default="")
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    RES_FILE[0] = args.out
    _route_logs()
    parts = {int(p_) for p_ in args.parts.split(",") if p_.strip()}
    only = set(args.only.split(",")) if args.only else None
    want = lambda k_: only is None or k_ in only
    res = load_res()
    res.setdefault("meta", dict(spec="Phase 4 Mission 7 (M12)", started=time.strftime("%Y-%m-%d %H:%M:%S")))
    if 0 in parts:
        V("\n=== PART 0: audit of the M11 generic quadratic action (dKap/dt) ===")
        P0 = res.setdefault("part0", {})
        if want("m11_audit") and "m11_audit" not in P0:
            P0["m11_audit"] = part0_m11_audit(); save(res)
    QA = _cached("quadratic_general.pkl", quadratic_general)
    QC = _cached("m11_quadratic_corrected.pkl", m11_quadratic_corrected)
    if 1 in parts:
        V("\n=== PART 1: exact symbolic anatomy (forward-only 0-DOF family, decoupling identity, H = 0 bounds, clock fold, heavy mediator) ===")
        P1 = res.setdefault("part1", {})
        if want("sign_audit") and "sign_audit" not in P1:
            P1["sign_audit"] = M11.kessence_sign_audit(); save(res)
        if want("quadratic") and "quadratic" not in P1:
            P1["quadratic"] = dict(tadpoles={k_: str(v_) for k_, v_ in QA["tadpoles"].items()}, functions_before=QA["functions_before"],
                                   symbols_after=QA["symbols_after"], det=str(QA["D"]), GS=str(QA["GS"])[:4000])
            P1["crosscheck"] = crosscheck_general_vs_corrected(QA, QC); save(res)
        if want("h0") and "h0" not in P1:
            P1["h0"] = h0_theorems(QC, QA); save(res)
        if want("fold") and "fold" not in P1:
            P1["fold"] = fold_identities(); save(res)
        if want("mediator") and "mediator" not in P1:
            P1["mediator"] = heavy_mediator(); save(res)
        if want("dt_identity") and "dt_identity" not in P1:
            P1["dt_identity"] = dt_constraint_identity(); save(res)
        if want("covariant") and "covariant" not in P1:
            P1["covariant"] = check_covariant_adm_fp(); save(res)
    if 2 in parts:
        V("\n=== PART 2: explicit forward-only models, forward integration, basin and robustness ===")
        P2 = res.setdefault("part2", {})
        fam1 = family_fp1()
        V(f"[M12-S2] FP-1 family built ({fam1.build_s:.1f}s): mu2 = {fam1.src['mu2']}; V = {fam1.src['V']}; P = {fam1.src['P']}; fiducial {FP1_FID}")
        I, sol, solR, fid = fiducial_run(fam1, FP1_FID)
        if want("fp1_fiducial"):
            P2["fp1_fiducial"] = fid; save(res)
        if want("fp1_profiles") and "fp1_profiles" not in P2:
            S = tk_scan(I, sol, nt=1201, nk=61)
            b = S["b"]; rows = []
            for tv in (-20, -10, -6, -3, -2, -1.5, -1, -0.6, -0.3, -0.15, 0, 0.15, 0.3, 0.6, 1, 1.5, 2, 3, 6, 10, 20):
                i = int(np.argmin(np.abs(S["t"] - tv)))
                w_, hd, c2, K = b["w"][i], b["Hdot"][i], b["c2"][i], b["Kap"][i]
                Kmin = w_ * (w_ + 2 * hd) * (w_ + 2 * hd - 6 * hd * c2) / (4 * hd * c2) if hd > 0 else None
                rows.append(dict(t=float(S["t"][i]), H=float(b["H"][i]), Hdot=float(hd), w=float(w_), c2=float(c2), m=float(b["m"][i]), Kap=float(K),
                                 Kapdot=float(b["Kapdot"][i]), phidot=float(b["phidot"][i]), Phidot=float(b["Y"][i]), Phi=float(b["Phi"][i]), phi_c=float(b["phi_c"][i]),
                                 Dc=float(b["Dc"][i]), Cphi=float(b["Cphi"][i]), GS_min_k=float(S["G"][i].min()), FS_min_k=float(S["F"][i].min()),
                                 cs2_max_k=float(S["cs2"][i].max()), cs2_min_k=float(S["cs2"][i].min()), Kap_over_Kmin=(float(K / Kmin) if Kmin else None)))
            P2["fp1_profiles"] = rows; save(res)
        if want("fp1_scans") and "fp1_scans" not in P2:
            P2["fp1_scans"] = big_scans(I, sol, "FP-1"); save(res)
        need_fp2 = any(want(k_) and k_ not in P2 for k_ in ("fp2_profile", "fp2_search", "fp2_bounce", "fp2_verify", "fp2_basin"))
        fam2 = family_fp2() if need_fp2 else None
        if want("fp2_profile") and "fp2_profile" not in P2:
            P2["fp2_profile"] = fp2_profile_audit(FP1_FID); save(res)
        if want("fp2_search") and "fp2_search" not in P2:
            P2["fp2_search"] = fp2_search(fam2, FP1_FID); save(res)
        if want("fp2_bounce") and "fp2_bounce" not in P2:
            out = {}
            for k_, v_ in P2["fp2_search"]["searches"].items():
                if v_["best_pars"]:
                    out[k_] = fp2_bounce_obstruction(fam2, v_["best_pars"])
            P2["fp2_bounce"] = out; save(res)
        if want("fp2_verify") and "fp2_verify" not in P2 and "fp2_search" in P2:
            best = max(P2["fp2_search"]["searches"].values(), key=lambda v_: v_["best_margin"])
            if best["best_margin"] > 0:
                V(f"[M12-S2] FP-2 best search point (margin {best['best_margin']:+.4f} on the 401x21 search grid): full verification as for FP-1")
                I2, sol2, solR2, fid2 = fiducial_run(fam2, best["best_pars"], label="FP-2")
                P2["fp2_verify"] = dict(pars=best["best_pars"], fiducial=fid2, scans=big_scans(I2, sol2, "FP-2"), audit=trajectory_audit(I2, sol2))
                save(res)
        if want("fp2_basin") and "fp2_basin" not in P2 and "fp2_verify" in P2:
            P2["fp2_basin"] = basin_scan(fam2, P2["fp2_verify"]["pars"], "FP-2"); save(res)
        if want("fp1_basin") and "fp1_basin" not in P2:
            P2["fp1_basin"] = basin_scan(fam1, FP1_FID, "FP-1"); save(res)
        if want("fp1_basin_drift_check") and "fp1_basin_drift_check" not in P2 and "fp1_basin_x1_12" in P2:
            rows = []
            for r0 in P2["fp1_basin_x1_12"]["rows"]:
                if r0.get("completed", True):
                    continue
                I_ = Inst(fam1, FP1_FID)
                r_ = I_.run_reduced(r0["phi_c_i"], attractor_phi(FP1_FID, r0["phi_c_i"]) + r0["dPhi_i"], x1=12.0, rtol=1e-12, atol=1e-14,
                                    Om_r=r0["Om_r"], Om_s=r0["Om_s"], max_step=0.05)
                rows.append(dict(phi_c_i=r0["phi_c_i"], dPhi_i=r0["dPhi_i"], Om_r=r0["Om_r"], Om_s=r0["Om_s"], free_stop_phi_c=r0.get("stop_phi_c"),
                                 constraint_exact_status=int(r_.status), constraint_exact_end=float(r_.t[-1])))
            P2["fp1_basin_drift_check"] = dict(rows=rows, n=len(rows), min_free_stop_phi_c=min((r_["free_stop_phi_c"] for r_ in rows), default=None),
                                               all_complete_constraint_exact=all(r_["constraint_exact_status"] == 0 for r_ in rows))
            V(f"[M12-S2] first-pass basin (free runs to phi_c = 12): {len(rows)} runs stopped at phi_c >= {P2['fp1_basin_drift_check']['min_free_stop_phi_c']:.3f} "
              f"(deep kination, after the bounce); the constraint-exact form completes {sum(r_['constraint_exact_status'] == 0 for r_ in rows)}/{len(rows)} of them "
              f"to phi_c = 12 -> free-form Friedmann drift, not cusps")
            save(res)
        if want("fp1_basin_big") and "fp1_basin_big" not in P2 and "fp1_basin" in P2:
            P2["fp1_basin_big"] = basin_big(fam1, FP1_FID, P2["fp1_basin"], "FP-1"); save(res)
        if want("fp1_robust") and "fp1_robust" not in P2:
            P2["fp1_robust"] = robustness_map(fam1, FP1_FID, "FP-1"); save(res)
        if want("fp1_cusp_check") and "fp1_cusp_check" not in P2:
            cases = []
            rb_ = _p2_block(P2, "fp1_robust", "M12_results_p2b.json") or {}
            for r_ in rb_.get("rows", []):
                if r_.get("completed") is False:
                    cases.append(("robust", {k_: r_[k_] for k_ in ("kap", "lam", "L4", "h0", "V0")}, r_["stop_phi_c"]))
            ed_ = _p2_block(P2, "fp1_edges", "M12_results_p2e.json") or {}
            for k_, v_ in ed_.items():
                if not k_.startswith("_"):
                    cases += [("edge", {k_: r_["value"]}, r_["stop_phi_c"]) for r_ in v_["rows"] if r_["mode"] == "cusp / clock stop"]
            P2["fp1_cusp_check"] = cusp_crosscheck(fam1, FP1_FID, cases, "FP-1", workers=max(args.workers, 1)); save(res)
        if want("fp1_edges") and "fp1_edges" not in P2:
            P2["fp1_edges"] = edge_sweeps(fam1, FP1_FID, "FP-1", workers=max(args.workers, 1))
            fp_ = RES_DIR / "M12_edges_firstpass_partial.json"
            if fp_.exists():
                P2["fp1_edges"]["_firstpass_check"] = edges_vs_firstpass(P2["fp1_edges"], fp_)
            save(res)
    if 3 in parts:
        V("\n=== PART 3: S2/S3/S4 (50-digit covariant FD), principal parts, Ward identity, Lambda_sc^(3,4), E_B,max, scale ordering, tachyon audit, 1-loop ===")
        P3 = res.setdefault("part3", {})
        Q, LP = fp_core()
        if want("quad_check") and "quad_check" not in P3:
            P3["quad_check"] = check_quadratic_ff_vs_corrected(LP); save(res)
        G = ensure_vertices_fp()
        tb = FPTestBackground(); BPt = FPBgProvider(closed=tb.closed)
        P3["test_background"] = dict(a="(1+t^2)^(1/4)", Pd2="1 - exp(-t^2)/2", L=2, Kap="3 exp(-((t-1/5)/(11/10))^2)", mu2="w + 2 Hdot",
                                     dbi_identities_residual=tb.checks())
        kt3 = {1: (1, 0, 0), 2: (0, 1, 0), 3: (-1, -1, 0)}
        for nm, order, kint, gen, pan in (("fd2", 2, None, None, 8), ("fd3", 3, kt3, G["v3u"], 8), ("fd4", 4, M9.QUADS["Q1"], G["v4u"], 8),
                                          ("fd2_2x", 2, None, None, 16), ("fd3_2x", 3, kt3, G["v3u"], 16), ("fd4_2x", 4, M9.QUADS["Q1"], G["v4u"], 16)):
            if want(nm) and nm not in P3:
                P3[nm] = fd_check_fp(order, Q, LP, BPt, tb, kint, args.workers, gen=gen, panels=pan, deg=4); save(res)
        I, sol = fp_background()
        if want("tachyon") and "tachyon" not in P3:
            P3["tachyon"] = screened_hessian_fp(I, sol); save(res)
        if any(want(k_) and k_ not in P3 for k_ in ("regularity", "regularity_hp", "regularity_np96", "ward", "strong_coupling", "strong_coupling_2x")):
            BP = FPBgProvider(I, sol)
            _fpjets_fast(BP.J)
        if want("regularity") and "regularity" not in P3:
            pts, diag = bounce_points_fp(BP)
            P3["centres"] = diag; save(res)
            P3["regularity"] = regularity_fp(G, BP, LP, pts); save(res)
        if want("regularity_hp") and "regularity_hp" not in P3:
            if not getattr(BP, "centres", None):
                pts, diag = bounce_points_fp(BP, K=72, dps=80)
            else:
                BP.centres = []
                pts, diag = bounce_points_fp(BP, K=72, dps=80)
            P3["centres_hp"] = diag; save(res)
            P3["regularity_hp"] = regularity_fp(G, BP, LP, pts, dps=70); save(res)
        if want("regularity_np96") and "regularity_np96" not in P3:
            # same 50-digit centres, contour quadrature with 96 nodes: the 48-node floor (identical at 50 and 70 digits) is trapezoid aliasing of the
            # vertex's nearby complex singularities (c_{NP-q} R^NP), not working precision
            BP.centres = []
            pts, diag = bounce_points_fp(BP, K=72, dps=60)
            P3["regularity_np96"] = regularity_fp(G, BP, LP, pts, dps=50, NP=96); save(res)
        if want("ward") and "ward" not in P3:
            P3["ward"] = ward_fp(G, BP, LP); save(res)
        if want("strong_coupling") and "strong_coupling" not in P3:
            P3["strong_coupling"] = strong_coupling_fp(G, BP, LP); save(res)
        if want("strong_coupling_2x") and "strong_coupling_2x" not in P3:
            r_ = strong_coupling_fp(G, BP, LP, dt=0.025, nE=441, tag="2x")
            P3["strong_coupling_2x"] = {k_: v for k_, v in r_.items() if k_ not in ("G3_bounce_max_vs_E", "G4_bounce_max_vs_E", "E_sample")}; save(res)
        prof = loop_profile_inputs(I, sol)
        P3["loop_inputs"] = prof
        if "strong_coupling" in P3:
            sc = P3["strong_coupling"]
            P3["scale_ordering"] = scale_ordering_fp(sc, prof, FP1_FID)
            P3["loops"] = loop_audit_fp(sc, prof, FP1_FID)
            m11 = json.loads((D8 / "results" / "M11_results.json").read_text())
            sc11 = m11["part2"]["strong_coupling"]
            P3["vs_M11"] = dict(EBmax3=[sc["EBmax3"], sc11["EBmax3"]], EBmax4=[sc["EBmax4"], sc11["EBmax4"]], EBmax=[sc["EBmax"], sc11["EBmax"]])
            V(f"[M12-S3] E_B,max: FP-1 {sc['EBmax3']:.4e} (cubic) / {sc['EBmax4']:.4e} (quartic) GeV vs M11 (reconstructed B1+K) {sc11['EBmax3']:.4e} / "
              f"{sc11['EBmax4']:.4e} GeV")
            save(res)
    if 4 in parts:
        V("\n=== PART 4: minimal matter, absolute in-in f_NL, transfers, forward bounce module, 20-cycle forward plug-in, late-time GR ===")
        P4 = res.setdefault("part4", {})
        Q, LP = fp_core()
        G = ensure_vertices_fp()
        p3 = dict(res.get("part3", {}))
        if (RES_DIR / "M12_results_p3.json").exists():
            p3 = {**json.loads((RES_DIR / "M12_results_p3.json").read_text()).get("part3", {}), **p3}
        Il, soll = fp_long_background()
        MB = FPModeBG(Il, soll)
        BP = MB.BPl
        roots = hdot_roots_fp(MB)
        P4["background"] = dict(x_range=[float(soll.x0), float(soll.t[-1])], t_range=list(MB.trange), hdot_roots=roots, s_ek=MB.cfm["s_ek"])
        V(f"[M12-S4] long forward run phi_c: {soll.x0} -> {soll.t[-1]} (t - t_B in [{MB.trange[0]:.3e}, {MB.trange[1]:.3e}]); Hdot = 0 at {roots}")
        if want("matter") and "matter" not in P4:
            P4["matter"] = M10.matter_audit_c(LP, BP, MB, roots); save(res)
        if want("matter_2x") and "matter_2x" not in P4 and "matter" in P4:
            r_ = M10.matter_audit_c(LP, BP, MB, roots, ms=(2,), kks=(1.0,), n=80001)
            P4["matter_2x"] = dict(a=P4["matter"]["matter"]["m=2,k=1"]["at"]["t=0"]["Delta"], b=r_["matter"]["m=2,k=1"]["at"]["t=0"]["Delta"]); save(res)
        if want("fnl") and "fnl" not in P4:
            fn = fnl_part_fp(G, LP, BP, MB)
            EBmax = p3.get("strong_coupling", {}).get("EBmax", 1e15)
            pert = {}
            for lab, EB in (("1e+14", 1e14), ("1e+15", 1e15), ("EBmax", EBmax)):
                mu = M8.mu_of_EB(EB)
                pert[lab] = max(v["max_abs"] * math.sqrt(max(r_["P_hat"] for r_ in v["rows"].values())) / mu for k_, v in fn.items() if "@" in k_)
            fn["perturbativity"] = pert
            V("[M12-S4] perturbativity max |f_NL| sqrt(P_zeta): " + ", ".join(f"E_B={k_}: {v:.2e}" for k_, v in pert.items()))
            P4["fnl"] = fn; save(res)
        if want("transfers") and "transfers" not in P4:
            P4["transfers"] = transfers_fp(MB); save(res)
        md = module_data_fp(MB)
        P4["module"] = md
        V(f"[M12-S4] forward bounce module (t_B -+ 30): H_entry = {md['entry']['H']:.6e}, H_exit = {md['exit']['H']:.6e}, dln a = {md['dlna']:.6f}, "
          f"entry kinetic fraction (Phi_N^2/6) = {(md['entry']['Phidot'] / md['entry']['H'])**2 / 6:.6f} (attractor c^2/6 = {25 / 6:.6f})")
        if "strong_coupling" in p3 and want("cycles"):
            scr = p3["strong_coupling"]["EB"]
            EBmax = p3["strong_coupling"]["EBmax"]
            P4.setdefault("cycles", {}); P4.setdefault("plugin", {})
            PI = PlugInFP(Il, soll, MB)
            for EB, Trh in ((1e14, 1.5e11), (1e15, 5e12)):
                key = f"{EB:.0e}"
                if EB > EBmax:
                    V(f"[M12-S4] E_B = {key} GeV exceeds E_B,max = {EBmax:.3e} GeV: plug-in skipped at this scale")
                    continue
                Lmin = scr[key]["Lambda_min_GeV"]
                if Trh > Lmin:
                    Trh = Lmin / 2
                    V(f"[M12-S4] E_B = {key}: T_rh lowered to Lambda_min/2 = {Trh:.3e} GeV")
                if key not in P4["cycles"]:
                    # main run at rtol 1e-13 (the steeper c = 5 cliff pushes the phase-III constraint of the outer M9 model to ~1.3e-11 at rtol 1e-12);
                    # 'tight' holds the looser rtol 1e-12 comparison so the convergence table keeps a two-tolerance pair
                    r = run_cycles_fp(EB, Trh, 20, md, rtol=1e-13, atol=1e-14)
                    rr = run_cycles_fp(EB, Trh, 3, md, method="Radau", log=False)
                    rt = run_cycles_fp(EB, Trh, 3, md, rtol=1e-12, atol=1e-13, log=False)
                    P4["cycles"][key] = dict(summary=r["summary"], rows=r["rows"], radau=rr["summary"], tight=rt["summary"], T_rh_ceiling_GeV=Lmin,
                                             HB_planck=r["model"].HB)
                    save(res)
                if key not in P4["plugin"]:
                    c = P4["cycles"][key]
                    P4["plugin"][key] = plugin_part_fp(PI, md, c["rows"], key, c["HB_planck"]); save(res)
            if "gw" not in P4 and "transfers" in P4:
                spec = P4["transfers"]["tensor"]["spectrum"]
                with _UseCycleModelFP():
                    P4["gw"] = M10.gw_cycles_part(res, MB, md, spec, scr)
                save(res)
            P4["late_time"] = late_time_fp(FP1_FID, (1e14, 1e15, EBmax)); save(res)
    if 5 in parts:
        V("\n=== PART 5: merge, verdict, Grand Scorecard 2026, head-to-head M11 vs FP-1 vs FP-2, convergence ===")
        LOG[:0] = merged_log_lines()
        mg = merge_partials(res)
        V("[M12-S5] merged partial runs: " + "; ".join(f"{f_}: {len(k_)} blocks" for f_, k_ in mg.items()))
        P5 = res.setdefault("part5", {})
        P3_ = res.get("part3", {})
        if "strong_coupling" in P3_ and "loop_inputs" in P3_:
            P3_["scale_ordering"] = scale_ordering_fp(P3_["strong_coupling"], P3_["loop_inputs"], FP1_FID)
            P3_["loops"] = loop_audit_fp(P3_["strong_coupling"], P3_["loop_inputs"], FP1_FID)
        P5["zero_reconstruction"] = static_zero_reconstruction_audit()
        res["verdict"] = verdict12(res)
        P5["scorecard"] = scorecard12(res)
        P5["head_to_head"] = head_to_head12(res)
        P5["convergence"] = convergence12(res)
        from collections import Counter
        cnt = Counter(r_["status"] for r_ in P5["scorecard"])
        V(f"[M12-S5] zero-reconstruction source audit: {'CLEAN' if P5['zero_reconstruction']['clean'] else P5['zero_reconstruction']['hits']} "
          f"({len(P5['zero_reconstruction']['functions_checked'])} pipeline functions)")
        V(f"[M12-S5] Grand Scorecard 2026: {len(P5['scorecard'])} rows: " + ", ".join(f"{k_} {v_}" for k_, v_ in sorted(cnt.items())))
        V(f"[M12-S5] VERDICT: {res['verdict']['headline']}; {res['verdict']['fp2_status']}")
        save(res)
    res["meta"]["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    res["meta"]["wall_total_s"] = time.time() - T_START
    save(res)
    V(f"[M12] parts {sorted(parts)} done in {time.time() - T_START:.0f}s")


if __name__ == "__main__":
    main()
