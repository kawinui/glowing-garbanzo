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

    def __init__(self, mu2, V_, P, pnames, name):
        self.name, self.pnames = name, list(pnames)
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
        sol = sp.solve([eq1, eq2], [pd, Ydd], dict=True)[0]
        self.phidot, self.Ydot = sol[pd], sol[Ydd]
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
        self.phidot_m = sp.lambdify(args, pd_, "math", cse=True)
        self.build_s = time.time() - T0


def family_fp1():
    return Family("mu0*sech(phi_c)**4",
                  "-3*mu0*h0/5*sech(phi_c)**5 - V0*sech(c*Phi) - kap/2*sech(phi_c)**6*(Phi - lam*phi_c)**2",
                  "-X/(sqrt(1 + X/L4) + 1)", ["mu0", "h0", "V0", "c", "L4", "kap", "lam"], "FP-1")     # DBI, cancellation-free form


def family_fp2():
    return Family("mu0*sech(phi_c)**4",
                  "-3*mu0*h0/5*sech(phi_c)**5 - V0*sech(c*Phi) - kap/2*(sech(phi_c)**3*(Phi - lam*phi_c))**2",
                  "-X/2 + c2*X**2 + sg*sqrt(2*c2*kap)*X*sech(phi_c)**3*(Phi - lam*phi_c)", ["mu0", "h0", "V0", "c", "c2", "kap", "lam", "sg"], "FP-2")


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
            if not (np.isfinite(g(Ylo)) and np.isfinite(g(Yhi))) or g(Ylo) * g(Yhi) > 0:
                return None
            return brentq(g, Ylo, Yhi, xtol=1e-300, rtol=1e-15, maxiter=1000)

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
    tB = yB[2]
    out = dict(label=label, pars=pars, x0=x0, Phi0=Phi0, phi_B=xB, Phi_B=float(yB[0]), t_bounce_from_start=float(tB),
               Hdot_zero_phi_c=roots, Hdot_zero_t=[float(sol.sol(r_)[2] - tB) for r_ in roots], nfev=int(sol.nfev), steps=len(sol.t),
               radau_abs_t_window=t_rel, radau_rel_Phi_window=phi_rel, radau_rel_H_window=H_rel, radau_rel_Phi_full_run=phi_rel_full,
               friedmann_max_rel=fried_rel, phidot_min=float(b["phidot"].min()), Dc_min=float(b["Dc"].min()),
               Cphi_sign_changes_phi_c=cross, Cphi_sign_changes_t=[float(sol.sol(c_)[2] - tB) for c_ in cross], el_40=el,
               el_40_max=max(max(r_[k_] for k_ in ("friedmann", "raychaudhuri", "phi_eom", "cuscuton")) for r_ in el))
    V(f"[M12-S2 VERIFIED] {label} forward run phi_c: {x0} -> {x1} (DOP853 rtol 1e-13, {sol.nfev} evaluations): bounce at phi_c = {xB:.6f} "
      f"(t = {tB:.4e} after the start), Hdot = 0 at t - t_B = {', '.join(f'{v_:+.4f}' for v_ in out['Hdot_zero_t'])}; Radau (rtol 1e-13) agrees "
      f"in |t - t_B| <= 25 to {max(phi_rel, H_rel):.1e} (Phi, H; clock t: {t_rel:.1e}); Friedmann constraint max rel {fried_rel:.1e}; phi_c' >= {out['phidot_min']:.3e} (no cusp), D_c >= {out['Dc_min']:.3e} "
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
        V(f"[M12-S2] {label} (t, k) scan {nt}x{nk} (long double, |t| <= 20, k/k_B in [1e-4, 1e2]): min G_S = {r['GS_min']:.6f}, min F_S = {r['FS_min']:.6f}, "
          f"c_s^2 in [{r['cs2_min']:.5f}, {r['cs2_max']:.10f}], points with c_s^2 >= 1: {r['n_cs2_ge_1']}, min (1 - c_s^2)/(1 - c_Phi^2) = "
          f"{r['min_gap_ratio']:.5f}; 50-digit cancellation-free 1 - c_s^2 on {len(idx)} points: min {r['mp50_min_one_minus_cs2']:.3e} "
          f"(long double vs 50 digits {mx:.1e}); min Dhat/m = {r['Dhat_over_m_min']:.4f}  [{r['wall_s']:.0f}s]")
    return out
