#!/usr/bin/env python3
"""
M9 — OH-10 + OH-7 Deep Dive (Phase 3B, Mission 4): quartic DHOST audit S4[zeta~] (second-order constraints, P_XXXX at the
gamma-crossing, Lambda_sc^(4), convergence of P(phi_gamma, X)), absolute f_NL(k_B) with field-redefinition boundary terms,
matter-coupling audit at t_gamma, bounded cyclic ekpyrotic cosmology with a tuned DHOST Ia bounce and delayed reheating,
multi-cycle GW dilution vs stimulated amplification and the BGV trade-off.
====================================================================================================================
Conventions: identical to M8 (imported, not re-typed):  signature (-,+,+,+);  X = g^{mu nu} phi_mu phi_nu;  unitary gauge phi = t/t_B;
  t_B = 1, M = M_Pl,red = 1 classically; mu = M/H_B = (sqrt3/2)(M/E_B)^2;  P = sum p_n y^n, Q = sum q_n y^n, f = 1/2 + sum f_n y^n,
  y = X + 1;  A1 = A2 = A3 = A5 = 0, A4 = 6 f_X^2/f (DHOST Ia, c_T = 1, no GW decay).
  Fourier multilinear normalisation (M8): for distinct modes the ML coefficient V is the full mixed derivative, so the averaged
  Lagrangian of zeta~ = g(t) sum_a cos(k_a.x) is V_3/4 (cubic, closed triangle) and V_4/8 (quartic, closed quadrilateral).
Usage: python M9_OH10_OH7_quartic_dhost_and_bounded_cyclic.py [--workers N] [--resume] [--fast]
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
CACHE = RES_DIR / "M9_cache"
T_START = time.time()
LOG = []

_spec = importlib.util.spec_from_file_location("m8", str(HERE / "M8_OH10_covariant_dhost_cubic_strong_coupling.py"))
M8 = importlib.util.module_from_spec(_spec)
sys.modules["m8"] = M8
_spec.loader.exec_module(M8)
t, ML, TS = M8.t, M8.ML, M8.TS
fs = frozenset
lam = sp.Symbol("lam", positive=True)
Th = sp.Function("Th")(t)
GS = sp.Function("GS")(t)


def V(msg):
    print(msg, flush=True)
    LOG.append(msg)


def F(n):
    return sp.Function(n, real=True)(t)


def save(res):
    RES_DIR.mkdir(exist_ok=True)
    (RES_DIR / "M9_results.json").write_text(json.dumps(M8.to_json(res), indent=1))
    (RES_DIR / "M9_log.txt").write_text("\n".join(LOG) + "\n")


# =====================================================================================================================
# PART 1 — quartic action S4[zeta~]: multilinear Fourier engine with 4 legs + second-order (pair) constraint fields
# =====================================================================================================================
def unitary_lagrangian_fields(coef, al, ps, ze):
    """M8.unitary_lagrangian with externally supplied ML fields (so that pair fields occupying two slots can be included)."""
    a = coef["a"]; H = sp.diff(a, t) / a
    N = 1 + al; Ninv = N.powr(-1)
    e2z = (ze * 2).exp(); em2z = (ze * (-2)).exp(); e3z = (ze * 3).exp()
    dps = [ps.dx(j) for j in range(3)]; dze = [ze.dx(j) for j in range(3)]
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
    A = Ninv
    Nsh = [hinv * dps[i] for i in range(3)]
    Vv = Ninv * (A.dt() - sum((Nsh[i] * A.dx(i) for i in range(3)), ML()))
    acc = [Ninv * al.dx(i) for i in range(3)]
    Y = hinv * sum((acc[i] * acc[i] for i in range(3)), ML())
    y = 1 - A * A
    P = M8.poly_y(y, coef["p"])
    s, Aa = sp.symbols("s Aa")
    Fpoly = [sp.integrate((1 - s**2)**n, (s, 0, Aa)) for n in range(len(coef["q"]))]

    def polyA(coeffs):
        out = ML()
        for n, c in enumerate(coeffs):
            pl = sp.Poly(Fpoly[n], Aa); term = ML()
            for (deg,), cc in pl.terms():
                pw = ML.const(1)
                for _ in range(deg):
                    pw = pw * A
                term = term + pw * cc
            out = out + term * c
        return out
    Qf = M8.poly_y(y, coef["q"]); Fq = polyA(coef["q"]); Ft = polyA([sp.diff(q, t) for q in coef["q"]])
    fc = [sp.Rational(1, 2)] + list(coef["f"][1:])
    f = M8.poly_y(y, fc); fX = M8.poly_y(y, [n * fc[n] for n in range(1, len(fc))]); ft = M8.poly_y(y, [sp.diff(c, t) for c in fc])
    A4 = fX * fX * f.powr(-1) * 6
    calL = (P - Qf * A * K + Fq * K + A * Ft + f * (R3 + KK - K * K) - A * K * ft * 2 + A * Vv * K * fX * 4
            + A * A * fX * Y * 4 + A4 * (A * A * A * A * Y - A * A * Vv * Vv))
    return N * e3z * a**3 * calL


def generic_coef4():
    return M8.generic_coef(nq=5, nf=5, np_=5)


def ksq_of(kv):
    return lam**2 * sum(c * c for c in kv)


def onshell_rules(coef, legs, maxd=6):
    """zeta~'' = -(3H + G_S'/G_S) zeta~' - (F_S/G_S)(k^2/a^2) zeta~ and its time derivatives, for every leg {name: (function, k^2)}."""
    a = coef["a"]; fn = coef["f"]; H = sp.diff(a, t) / a
    FSexpr = sp.diff(a * (1 + 2 * fn[1]) / Th, t) / a - 1
    rules = {}
    for nm, (z, kq) in legs.items():
        zdd = -(3 * H + sp.diff(GS, t) / GS) * sp.diff(z, t) - (FSexpr / GS) * kq / a**2 * z
        chain = {2: zdd}
        for n in range(3, maxd + 1):
            chain[n] = sp.expand(sp.diff(chain[n - 1], t).subs(sp.diff(z, t, 2), zdd))
        for n, e in chain.items():
            rules[sp.diff(z, t, n)] = e
    return rules


def reduce_onshell(expr, rules):
    """Derivative atoms of different order do not nest, and every rule is written in terms of z, z' only: one xreplace suffices."""
    return sp.expand(sp.expand(expr).xreplace(rules))


def pattern_split(expr, legs):
    """expr (multilinear in the legs, each as z or z') -> {pattern tuple: coefficient}."""
    out = {}
    for term in sp.Add.make_args(sp.expand(expr)):
        pat, c = [], term
        for z in legs:
            d1 = sp.diff(z, t)
            if term.has(d1):
                pat.append(1); c = c / d1
            else:
                assert term.has(z), (term, z)
                pat.append(0); c = c / z
        out[tuple(pat)] = out.get(tuple(pat), 0) + c
    return out


def bg_and_firstorder(Q, coef, L, kv, slots, zt, extra_sub=None):
    """background equations (p0, p1, q0, q1 via Theta~), first-order constraint solutions on single slots, p2 -> G_S."""
    a = coef["a"]; fn = coef["f"]; pn = coef["p"]; qn = coef["q"]
    H = sp.diff(a, t) / a
    q1sol = H * (1 + 2 * fn[1]) - Th
    L = sp.expand(sp.expand(L.subs(Q["bgsub"]).doit()).subs(qn[1], q1sol).doit())
    b1 = Q["beta1"]; Xi = -a**2 * GS; Zc = -(1 + 2 * fn[1]) / Th
    sub = {}
    for a_ in slots:
        alv = sp.diff(zt[a_], t) / Th
        sub[F(f"al{a_}")] = alv
        sub[F(f"ze{a_}")] = zt[a_] + b1 * alv
        sub[F(f"ps{a_}")] = Zc * zt[a_] + Xi * sp.diff(zt[a_], t) / ksq_of(kv[a_])
    if extra_sub:
        sub.update(extra_sub)
    L = sp.expand(L.subs(sub).doit())
    p2sol = sp.solve(sp.Eq(Q["GS"], GS), pn[2])[0]
    return sp.expand(L.subs(pn[2], p2sol).doit())


def derive_cubic_probe(Q, coef, kP, ka, kb):
    """unreduced cubic Lagrangian on the numeric triangle (kP, ka, kb) (kP = -(ka+kb)); returns the coefficient of zeta~''_P with legs a, b
    on-shell, i.e. the quadratic field redefinition  zeta~ = zeta_n + delta,  delta_{ka+kb} = V3^{(P'')}(kP; ka, kb)[legs]/(2 a^3 G_S)
    that eliminates zeta~'' (M8's on-shell cubic vertex = cubic action of zeta_n)."""
    kv = {1: tuple(lam * c for c in kP), 2: tuple(lam * c for c in ka), 3: tuple(lam * c for c in kb)}
    M8.setup(3, kv)
    L = M8.unitary_lagrangian(coef) if False else unitary_lagrangian_fields(coef, ML.field("al"), ML.field("ps"), ML.field("ze"))
    L3 = L.c.get(fs([1, 2, 3]), 0)
    zt = {a_: F(f"zp{a_}") for a_ in (1, 2, 3)}
    L3g = bg_and_firstorder(Q, coef, L3, kv, (1, 2, 3), zt)
    zP2 = sp.diff(zt[1], t, 2)
    assert max([d.derivative_count for d in L3g.atoms(sp.Derivative) if d.expr in zt.values()] + [0]) <= 2
    cP = sp.expand(L3g).coeff(zP2)
    rules = onshell_rules(coef, {2: (zt[2], ksq_of(kv[2])), 3: (zt[3], ksq_of(kv[3]))})
    cP = reduce_onshell(cP, rules)
    a = coef["a"]
    return {p_: sp.expand(c / (2 * a**3 * GS)) for p_, c in pattern_split(cP, [zt[2], zt[3]]).items()}, zt


def derive_quartic(Q, kint, with_dd=True, log=V, tag=""):
    """4-slot multilinear coefficient of the covariant DHOST Ia action on the numeric quadrilateral kint (times lam), with
    first-order constraints on single slots and SECOND-ORDER constraint fields (aa_ab = delta N^(2), pp_ab = psi^(2)) on every pair,
    zeta_pair = beta_1 aa_ab + dd_ab (dd_ab = quadratic redefinition of M8 if with_dd, else 0: S4 of zeta~ itself).
    The pair fields are auxiliary (verified: their Euler-Lagrange equations contain no derivatives of pair fields) and are
    eliminated exactly: L4 = L0 - sum_pairings J1^T M^{-1} J2  (up to total derivatives)."""
    T0 = time.time()
    coef = generic_coef4()
    kv = {a_: tuple(lam * c for c in kint[a_]) for a_ in (1, 2, 3, 4)}
    assert all(sum(kint[a_][j] for a_ in (1, 2, 3, 4)) == 0 for j in range(3))
    M8.setup(4, kv)
    pairs = list(itertools.combinations((1, 2, 3, 4), 2))
    al = ML({**{fs([a_]): F(f"al{a_}") for a_ in kv}, **{fs(pq): F(f"aa{pq[0]}{pq[1]}") for pq in pairs}})
    ps = ML({**{fs([a_]): F(f"ps{a_}") for a_ in kv}, **{fs(pq): F(f"pp{pq[0]}{pq[1]}") for pq in pairs}})
    ze = ML({**{fs([a_]): F(f"ze{a_}") for a_ in kv}, **{fs(pq): F(f"zz{pq[0]}{pq[1]}") for pq in pairs}})
    L = unitary_lagrangian_fields(coef, al, ps, ze)
    L4 = sp.expand(L.c.get(fs([1, 2, 3, 4]), 0))
    zt = {a_: F(f"zt{a_}") for a_ in kv}
    extra = {F(f"zz{p_[0]}{p_[1]}"): Q["beta1"] * F(f"aa{p_[0]}{p_[1]}") + (F(f"dd{p_[0]}{p_[1]}") if with_dd else 0) for p_ in pairs}
    Ls = bg_and_firstorder(Q, coef, L4, kv, (1, 2, 3, 4), zt, extra_sub=extra)
    log(f"[M9-S1]{tag} quartic 4-slot Lagrangian (first-order constraints on legs, pair fields kept): {len(sp.Add.make_args(Ls))} terms  [{time.time()-T0:.0f}s]")
    pairings = [((1, 2), (3, 4)), ((1, 3), (2, 4)), ((1, 4), (2, 3))]
    U = {p_: (F(f"aa{p_[0]}{p_[1]}"), F(f"pp{p_[0]}{p_[1]}")) for p_ in pairs}
    allU = [u for p_ in pairs for u in U[p_]]
    zero = {u: 0 for u in allU}
    L0 = sp.expand(Ls.subs(zero).doit())
    piece = {}
    for P1, P2 in pairings:
        E1 = [sp.expand(M8.EL(Ls, u)) for u in U[P1]]          # = M u2 + J2
        E2 = [sp.expand(M8.EL(Ls, u)) for u in U[P2]]          # = M^T u1 + J1
        for e in E1 + E2:
            assert not any(d.expr in allU for d in e.atoms(sp.Derivative)), "pair-field derivatives in a constraint equation"
        Mm = sp.Matrix(2, 2, lambda i, j: sp.expand(sp.diff(E1[i], U[P2][j])))
        Mt = sp.Matrix(2, 2, lambda i, j: sp.expand(sp.diff(E2[i], U[P1][j])))
        assert sp.simplify(Mm - Mt.T) == sp.zeros(2, 2)
        J2 = [sp.expand(e.subs(zero).doit()) for e in E1]
        J1 = [sp.expand(e.subs(zero).doit()) for e in E2]
        for e in E1 + E2:
            assert sp.expand(sp.diff(e, *[]) if False else 0) == 0
        piece[(P1, P2)] = dict(M=Mm, J1=J1, J2=J2)
    log(f"[M9-S1 VERIFIED]{tag} second-order constraints: algebraic (no derivatives of delta N^(2), psi^(2)), symmetric 2x2 kernels M(q) for "
        f"all 3 pairings  [{time.time()-T0:.0f}s]")
    return dict(L0=L0, piece=piece, zt=zt, kv=kv, coef=coef, pairs=pairs, pairings=pairings, Ls=Ls)


PATS4 = list(itertools.product((0, 1), repeat=4))
PATS2 = list(itertools.product((0, 1), repeat=2))


def bg_names4(exprs):
    names = ["a", "Th", "GS", "f1", "f2", "f3", "f4", "q2", "q3", "q4", "p3", "p4"]
    maxd = 0
    for e in exprs:
        for d in e.atoms(sp.Derivative):
            if getattr(d.expr, "func", None) is not None and str(d.expr.func) in names:
                maxd = max(maxd, d.derivative_count)
    return names, maxd


def symbolizer(names, maxd):
    xmap = {}
    for n in names:
        Fn = sp.Function(n)(t) if n != "a" else sp.Function("a", positive=True)(t)
        for d in range(maxd, -1, -1):
            xmap[sp.diff(Fn, t, d) if d else Fn] = sp.Symbol(f"{n}_{d}")
    return lambda e: e.xreplace(xmap)


def _dd_symbols(pairs, maxd=3):
    sy = {}
    for (a_, b_) in pairs:
        f_ = F(f"dd{a_}{b_}")
        for i in range(maxd, -1, -1):
            sy[sp.diff(f_, t, i) if i else f_] = sp.Symbol(f"DD{a_}{b_}_{i}")
    return sy


def assemble_quartic(Q, R, probes, name, with_dd=True):
    """on-shell quartic vertex in the variable zeta_n of M8, split in leg patterns, code generated.  The redefinition fields dd_ab
    are kept abstract: L0 and the constraint sources J are polynomials (degree <= 2 / <= 1) in dd_ab^(i); the explicit pattern
    coefficients of dd_ab^(i) = d^i/dt^i [sum_P D_P(t) legs_P] (on-shell) are combined numerically:
        V4[P] = L0[P] - sum_pairings sum_ij J1_i[P_ab] (M^-1)_ij J2_j[P_cd]."""
    T0 = time.time()
    coef, zt, kv = R["coef"], R["zt"], R["kv"]
    legs = {a_: (zt[a_], ksq_of(kv[a_])) for a_ in zt}
    rules = onshell_rules(coef, legs)
    sy = _dd_symbols(R["pairs"])
    DDsym = sorted(set(sy.values()), key=str)

    def poly_dd(e):
        e = sp.expand(e.xreplace(sy))
        if not with_dd:
            e = e.subs({s_: 0 for s_ in DDsym})
            return {(): e}
        out = {}
        for term in sp.Add.make_args(e):
            key = tuple(sorted([str(s_) for s_ in term.free_symbols if s_ in DDsym for _ in range(sp.degree(term, s_))]))
            c = term
            for nm in key:
                c = c / sp.Symbol(nm)
            out[key] = out.get(key, 0) + c
        return out
    L0d = poly_dd(R["L0"])
    maxo = max([int(k_.split("_")[1]) for key in L0d for k_ in key] + [0])
    pieces = {}
    for (P1, P2), pc in R["piece"].items():
        J1d = [poly_dd(j) for j in pc["J1"]]; J2d = [poly_dd(j) for j in pc["J2"]]
        maxo = max([maxo] + [int(k_.split("_")[1]) for d in J1d + J2d for key in d for k_ in key])
        pieces[(P1, P2)] = dict(J1=J1d, J2=J2d, M=pc["M"])
    V(f"   [{name}] dd-decomposition: L0 has {len(L0d)} dd-monomials, max derivative order of dd = {maxo}  [{time.time()-T0:.0f}s]")
    # explicit dd^(i) pattern coefficients
    Dpat = {}
    if with_dd:
        for (a_, b_) in R["pairs"]:
            Dp, zp = probes[(a_, b_)]
            expr = sum(c * (sp.diff(zt[a_], t) if pa else zt[a_]) * (sp.diff(zt[b_], t) if pb else zt[b_]) for (pa, pb), c in Dp.items())
            cur = expr
            for i in range(maxo + 1):
                Dpat[(a_, b_, i)] = pattern_split(reduce_onshell(cur, rules), [zt[a_], zt[b_]])
                cur = sp.diff(cur, t)
    # reduce + pattern split all coefficient polynomials
    def red_split(e, lg):
        e = reduce_onshell(e, rules)
        if not lg:
            return {(): e}
        return pattern_split(e, [zt[q] for q in lg])
    L0p = {}
    for key, c in L0d.items():
        sl = set()
        for k_ in key:
            pr = k_[2:4]; sl |= {int(pr[0]), int(pr[1])}
        lg = [q for q in (1, 2, 3, 4) if q not in sl]
        L0p[key] = (lg, red_split(c, lg))
    for pc in pieces.values():
        for side, (P1, P2) in (("J1", (pc, None)), ("J2", (pc, None))):
            pass
    for (P1, P2), pc in pieces.items():
        pc["J1s"] = [{key: red_split(c, list(P1) if not key else []) for key, c in d.items()} for d in pc["J1"]]
        pc["J2s"] = [{key: red_split(c, list(P2) if not key else []) for key, c in d.items()} for d in pc["J2"]]
    allex = [c for (lg, d) in L0p.values() for c in d.values()] + \
        [c for pc in pieces.values() for side in ("J1s", "J2s") for comp in pc[side] for d in comp.values() for c in d.values()] + \
        [pc["M"][i, j] for pc in pieces.values() for i in range(2) for j in range(2)] + [c for d in Dpat.values() for c in d.values()]
    names, maxd = bg_names4(allex)
    sym = symbolizer(names, maxd)
    pc_ = lambda e: sp.pycode(sym(e), fully_qualified_modules=False) if e != 0 else "0"
    lines = [f"# auto-generated by M9 (on-shell quartic vertex in zeta_n, shape {name}, with_dd={with_dd})",
             "def vertex4(B, lam):", "    g = B.get"]
    for n in names:
        lines.append("    " + "; ".join(f"{n}_{d} = g('{n}_{d}', 0)" for d in range(maxd + 1)))
    lines.append("    D = {}")
    for (a_, b_, i), d in Dpat.items():
        for q_ in PATS2:
            lines.append(f"    D[({a_}, {b_}, {i}, {q_})] = {pc_(d.get(q_, 0))}")
    def place(Pmap):
        full = [0, 0, 0, 0]
        for q, v in Pmap.items():
            full[q - 1] = v
        return tuple(full)
    lines.append("    V = {p_: 0 for p_ in " + repr(PATS4) + "}")
    # L0 terms
    for key, (lg, d) in L0p.items():
        dd_list = [(int(k_[2]), int(k_[3]), int(k_.split("_")[1])) for k_ in key]
        if not dd_list:
            for p_, c in d.items():
                lines.append(f"    V[{p_}] += {pc_(c)}")
        elif len(dd_list) == 1:
            (a_, b_, i) = dd_list[0]
            for p_, c in d.items():
                cs = pc_(c)
                for q_ in PATS2:
                    full = place({a_: q_[0], b_: q_[1], lg[0]: p_[0], lg[1]: p_[1]})
                    lines.append(f"    V[{full}] += ({cs}) * D[({a_}, {b_}, {i}, {q_})]")
        else:
            (a_, b_, i), (c_, d_, j) = dd_list
            cs = pc_(d[()])
            for q1 in PATS2:
                for q2 in PATS2:
                    full = place({a_: q1[0], b_: q1[1], c_: q2[0], d_: q2[1]})
                    lines.append(f"    V[{full}] += ({cs}) * D[({a_}, {b_}, {i}, {q1})] * D[({c_}, {d_}, {j}, {q2})]")
    # pairings
    for (P1, P2), pc in pieces.items():
        Mm = pc["M"]
        lines.append(f"    m00, m01, m10, m11 = {pc_(Mm[0, 0])}, {pc_(Mm[0, 1])}, {pc_(Mm[1, 0])}, {pc_(Mm[1, 1])}")
        lines.append("    det = m00 * m11 - m01 * m10")
        lines.append("    i00, i01, i10, i11 = m11 / det, -m01 / det, -m10 / det, m00 / det")
        for side, Pp in (("J1s", P1), ("J2s", P2)):
            for comp in (0, 1):
                for q_ in PATS2:
                    lines.append(f"    {side}_{comp}_{q_[0]}{q_[1]} = 0")
                for key, d in pc[side][comp].items():
                    if not key:
                        for q_, c in d.items():
                            lines.append(f"    {side}_{comp}_{q_[0]}{q_[1]} += {pc_(c)}")
                    else:
                        (a_, b_, i) = (int(key[0][2]), int(key[0][3]), int(key[0].split("_")[1]))
                        cs = pc_(d[()])
                        for q_ in PATS2:
                            lines.append(f"    {side}_{comp}_{q_[0]}{q_[1]} += ({cs}) * D[({a_}, {b_}, {i}, {q_})]")
        for pa in PATS2:
            for pb in PATS2:
                full = place({P1[0]: pa[0], P1[1]: pa[1], P2[0]: pb[0], P2[1]: pb[1]})
                s1 = f"{pa[0]}{pa[1]}"; s2 = f"{pb[0]}{pb[1]}"
                lines.append(f"    V[{full}] -= J1s_0_{s1} * (i00 * J2s_0_{s2} + i01 * J2s_1_{s2}) + J1s_1_{s1} * (i10 * J2s_0_{s2} + i11 * J2s_1_{s2})")
    lines.append("    return V")
    CACHE.mkdir(parents=True, exist_ok=True)
    fn = CACHE / f"V4_{name}{'' if with_dd else '_nodd'}.py"
    fn.write_text("\n".join(lines) + "\n")
    # p4 enters only through the pure-leg part of pattern (1,1,1,1)
    p4 = coef["p"][4]; a = coef["a"]
    c1111 = sp.expand(L0p[()][1].get((1, 1, 1, 1), 0))
    p4coef = sp.simplify(c1111.coeff(p4))
    assert sp.simplify(p4coef - 384 * a**3 / Th**4) == 0, p4coef
    others = [c for key, (lg, d) in L0p.items() for p_, c in d.items() if (key, p_) != ((), (1, 1, 1, 1)) and sp.expand(c).has(p4)]
    others += [c for pc in pieces.values() for side in ("J1s", "J2s") for comp in pc[side] for d in comp.values() for c in d.values() if sp.expand(c).has(p4)]
    assert not others, "p4 appears elsewhere"
    info = dict(names=names, maxd=maxd, size_kB=fn.stat().st_size / 1e3, dd_max_order=maxo, p4_coefficient=str(p4coef),
                n_L0_monomials=len(L0d))
    V(f"[M9-S1 VERIFIED] shape {name}: on-shell quartic vertex generated ({info['size_kB']:.0f} kB); P_XXXX enters ONLY as "
      f"{p4coef} * zeta'^4 (p4 = P_XXXX/24)  [{time.time()-T0:.0f}s]")
    return info


def load_v4(name, with_dd=True):
    """generated quartic vertex; B['_Dx'] (optional) adds numerically to the redefinition pattern coefficients D[(a, b, i, q)]
    (used for the extra redefinition implied by the IBP regularisation of the cubic vertex, see PairIBPRedefinition)."""
    fn = CACHE / f"V4_{name}{'' if with_dd else '_nodd'}.py"
    src = fn.read_text()
    hook = "    for _k, _v in B.get('_Dx', {}).items():\n        D[_k] = D.get(_k, 0) + _v\n"
    if "_Dx" not in src:
        src = src.replace("    V = {p_: 0 for p_ in", hook + "    V = {p_: 0 for p_ in", 1)
    ns = {}
    exec(compile(src, str(fn), "exec"), ns)
    return ns["vertex4"]


def pair_triangle_mp(kint, a_, b_):
    """M8 triangle (k1, k2c, k2s) with leg 1 = -(k_a + k_b) (the redefined internal field), leg 2 = k_a, leg 3 = k_b (50 digits)."""
    ka = [mp.mpf(c) for c in kint[a_]]; kb = [mp.mpf(c) for c in kint[b_]]
    k1v = [-(x + y) for x, y in zip(ka, kb)]
    k1 = mp.sqrt(sum(x * x for x in k1v))
    k2c = sum(x * y for x, y in zip(ka, k1v)) / k1
    k2s = mp.sqrt(max(sum(x * x for x in ka) - k2c**2, mp.mpf(0)))
    return (k1, k2c, k2s)


def cubic_ibp_coeffs(cf, tg, bgm, kkm, VG=None, NP=48, R="0.08", MMAX=4):
    """M8.RegVertex.coeffs at full 50-digit precision for an exact (mpmath) triangle: b_{P,j} of the cubic IBP regularisation."""
    mp.mp.dps = 50
    VG = VG or M8.load_vertex()
    pts = [mp.mpf(R) * mp.expjpi(2 * mp.mpf(k_) / NP) for k_ in range(NP)]
    vals = [VG.vertex({k_: f_(tg + d) for k_, f_ in bgm.items()}, *kkm) for d in pts]
    PPv = {P: [sum(v[P] * d**q for v, d in zip(vals, pts)) / NP for q in range(1, MMAX + 2)] for P in M8.PATS}
    unk, rows = M8.ibp_matrix(cf, tg, pts, kkm, MMAX, bgm)
    ci = {u: i for i, u in enumerate(unk)}
    A, b = [], []
    for P in M8.PATS:
        for si in range(1, MMAX + 2):
            row = [mp.mpc(0)] * len(unk)
            for u, cv in rows[(P, si)].items():
                row[ci[u]] += cv
            A.append(row); b.append(PPv[P][si - 1])
    res, sol, rank = M8.lstsq_mp(A, b)
    return {u: mp.re(sol[i]) for u, i in ci.items()}, res


class PairIBPRedefinition:
    """The IBP regularisation of the cubic vertex, V_reg = V - D[b w] (M8), is the exact total derivative d/dt(b w legs) PLUS the
    on-shell replacement of the zeta'' it generates; the latter is the field redefinition
        delta_c = -(b w)_{(1, q)} legs_q / (2 a^3 G_S)      (leg 1 = the redefined field, legs 2, 3 = the pair (a, b))
    which must be carried to quartic order for the quartic action to be the one of the SAME variable whose cubic vertex is V_reg.
    Returns the additions to the generated D[(a, b, i, q)] (i = 0: delta itself, i = 1: its on-shell time derivative)."""

    def __init__(self, cf, tg, bgm, kint, sigma_b=0.3, MMAX=4):
        self.tg, self.sig, self.bgm, self.MMAX = tg, mp.mpf(sigma_b), bgm, MMAX
        self.FS = sp.lambdify(TS, M8.fs_expr(cf), "mpmath")
        VG = M8.load_vertex()
        self.b, self.res, self.ksq = {}, {}, {}
        for (a_, b_) in itertools.combinations((1, 2, 3, 4), 2):
            kk = pair_triangle_mp(kint, a_, b_)
            self.b[(a_, b_)], self.res[(a_, b_)] = cubic_ibp_coeffs(cf, tg, bgm, kk, VG=VG, MMAX=MMAX)
            self.ksq[(a_, b_)] = (mp.mpf(sum(c * c for c in kint[a_])), mp.mpf(sum(c * c for c in kint[b_])))

    def __call__(self, tv):
        d = tv - self.tg
        B = {k_: f_(tv) for k_, f_ in self.bgm.items() if k_[-1] in "01"}
        a, a1, G, G1 = B["a_0"], B["a_1"], B["GS_0"], B["GS_1"]
        FS = self.FS(tv)
        w = mp.exp(-(d / self.sig)**6); wd = -6 * d**5 / self.sig**6 * w
        nrm = 1 / (2 * a**3 * G); nrmd = -nrm * (3 * a1 / a + G1 / G)
        Gam = 3 * a1 / a + G1 / G
        out = {}
        for (a_, b_), bc in self.b.items():
            Om = [FS * q / (G * a * a) for q in self.ksq[(a_, b_)]]
            X, Xd = {}, {}
            for q in PATS2:
                F = sum(bc[((1,) + q, j)] * d**(-j) for j in range(1, self.MMAX + 1))
                Fd = sum(-j * bc[((1,) + q, j)] * d**(-j - 1) for j in range(1, self.MMAX + 1))
                X[q] = -(F * w) * nrm
                Xd[q] = -((Fd * w + F * wd) * nrm + F * w * nrmd)
            D1 = {q: Xd[q] for q in PATS2}
            for q in PATS2:
                for leg in (0, 1):
                    if q[leg] == 0:
                        r = list(q); r[leg] = 1; D1[tuple(r)] += X[q]
                    else:
                        D1[q] += -Gam * X[q]
                        r = list(q); r[leg] = 0; D1[tuple(r)] += -Om[leg] * X[q]
            for q in PATS2:
                out[(a_, b_, 0, q)] = X[q]
                out[(a_, b_, 1, q)] = D1[q]
        return out


# ---------------------------------------------------------------------------------------------------------------------
# PART 1b — independent 4th-order cross-check: full covariant action (50 digits) on the metric built from the first- AND
#           second-order constraint solutions; mixed derivative d^4 S/(de1 de2 de3 de4) by 16-point central differences
# ---------------------------------------------------------------------------------------------------------------------
_FD4 = {}


def _fd4_point(job):
    tv, wt, evec = job
    gf, dg, ddg, cov_l, Ns = _FD4["gf"], _FD4["dg"], _FD4["ddg"], _FD4["cov"], _FD4["Ns"]
    mp.mp.dps = 50
    tot = 0
    for i in range(Ns):
        for j in range(Ns):
            args = [tv, 2 * mp.pi * i / Ns, 2 * mp.pi * j / Ns, 0] + list(evec)
            G = mp.matrix(4, 4)
            for m in range(4):
                for n in range(4):
                    G[m, n] = gf[m][n](*args)
            Gi = G**-1
            Dd = [[[dg[m][n][l](*args) for l in range(4)] for n in range(4)] for m in range(4)]
            DD = [[[[ddg[m][n][l][s](*args) for s in range(4)] for l in range(4)] for n in range(4)] for m in range(4)]
            low = [[[(Dd[s][n][m] + Dd[s][m][n] - Dd[m][n][s]) / 2 for n in range(4)] for m in range(4)] for s in range(4)]
            Gam = [[[sum(Gi[l, s] * low[s][m][n] for s in range(4)) for n in range(4)] for m in range(4)] for l in range(4)]
            dGi = [[[-sum(Gi[l, a_] * Dd[a_][b_][r] * Gi[b_, s] for a_ in range(4) for b_ in range(4)) for r in range(4)] for s in range(4)] for l in range(4)]
            dlow = [[[[(DD[s][n][m][r] + DD[s][m][n][r] - DD[m][n][s][r]) / 2 for r in range(4)] for n in range(4)] for m in range(4)] for s in range(4)]
            dGam = [[[[sum(dGi[l][s][r] * low[s][m][n] + Gi[l, s] * dlow[s][m][n][r] for s in range(4)) for r in range(4)] for n in range(4)] for m in range(4)] for l in range(4)]
            R = 0
            for m in range(4):
                for n in range(4):
                    Ric = 0
                    for l in range(4):
                        Ric += dGam[l][m][n][l] - dGam[l][m][l][n]
                        for s in range(4):
                            Ric += Gam[l][l][s] * Gam[s][m][n] - Gam[l][n][s] * Gam[s][m][l]
                    R += Gi[m, n] * Ric
            phimn = [[-Gam[0][m][n] for n in range(4)] for m in range(4)]
            box = sum(Gi[m, n] * phimn[m][n] for m in range(4) for n in range(4))
            v = [sum(Gi[m, 0] * phimn[m][n] for m in range(4)) for n in range(4)]
            vu = [sum(Gi[n, r] * v[r] for r in range(4)) for n in range(4)]
            L4 = sum(v[n] * vu[n] for n in range(4))
            Y = Gi[0, 0] + 1
            P = sum(cov_l["p"][n](tv) * Y**n for n in range(5)); Qv = sum(cov_l["q"][n](tv) * Y**n for n in range(5))
            fv = sum(cov_l["f"][n](tv) * Y**n for n in range(5)); fX = sum(n * cov_l["f"][n](tv) * Y**(n - 1) for n in range(1, 5))
            tot += mp.sqrt(-mp.det(G)) * (P + Qv * box + fv * R + 6 * fX**2 / fv * L4)
    return wt * tot / Ns**2


def fd_quartic_check(Q, R, kint, cf, cov, workers, tc="1.5", sig="0.15", h="1e-5", Ns=5, panels=8, deg=4, half=6):
    """R = derive_quartic(..., with_dd=False): S4 of zeta~ itself (first + second order constraints, no redefinition)."""
    T0 = time.time()
    mp.mp.dps = 50
    x, y, z = sp.symbols("x y z", real=True)
    es = sp.symbols("e1:5", real=True)
    C4 = [t, x, y, z]
    tcv, sgv = sp.Rational(tc), sp.Rational(sig)
    g = sp.exp(-(t - tcv)**2 / sgv**2)
    cl = lambda e: e.subs(TS, t)
    coef = R["coef"]; a_c = cl(cf["a"]); Th_c = cl(cf["Th"]); GS_c = cl(cf["GS"])
    bgrep = {coef["a"]: a_c, Th: Th_c, GS: GS_c}
    for n_ in ("f1", "f2", "f3", "q2", "q3", "p3"):
        bgrep[sp.Function(n_)(t)] = cl(cf[n_])
    bgrep[sp.Function("p4")(t)] = cl(cf.get("p4", sp.Integer(0)))
    for n_ in ("f4", "q4"):
        bgrep[sp.Function(n_)(t)] = sp.Integer(0)
    zt = R["zt"]
    def onleg(e):          # every leg -> g(t)
        e = e.xreplace({**{sp.diff(zt[a_], t, d): sp.diff(g, t, d) for a_ in zt for d in range(6, 0, -1)}, **{zt[a_]: g for a_ in zt}})
        return e
    def bgsubst(e):
        return e.xreplace({lam: sp.Integer(1)}).subs(bgrep).doit()
    # pair solutions (amplitude of the k_a + k_b component for unit complex legs), u = -M^{-1} J
    pair_sol = {}
    one = {lam: sp.Integer(1)}                 # integer momenta kint: the scaling parameter lambda = 1
    for (P1, P2), pc in R["piece"].items():
        Mm = pc["M"].xreplace(one)
        Minv = Mm.inv()
        u2 = -(Minv * sp.Matrix(pc["J2"]).xreplace(one))
        u1 = -(Minv * sp.Matrix(pc["J1"]).xreplace(one))
        pair_sol[P1] = [bgsubst(onleg(e)) for e in u1]
        pair_sol[P2] = [bgsubst(onleg(e)) for e in u2]
    b1 = cl(-2 * cf["f1"])
    Zc = -(1 + 2 * cl(cf["f1"])) / Th_c; Xi = -a_c**2 * GS_c
    kvecs = {a_: sp.Matrix(kint[a_]) for a_ in kint}
    X3 = sp.Matrix([x, y, z])
    cosk = {a_: sp.cos((kvecs[a_].T * X3)[0]) for a_ in kint}
    al = 0; ps = 0; ze = 0
    for a_ in kint:
        kq = sum(c * c for c in kint[a_])
        al += es[a_ - 1] * sp.diff(g, t) / Th_c * cosk[a_]
        ze += es[a_ - 1] * (g + b1 * sp.diff(g, t) / Th_c) * cosk[a_]
        ps += es[a_ - 1] * (Zc * g + Xi * sp.diff(g, t) / kq) * cosk[a_]
    for (a_, b_), (aa, pp) in pair_sol.items():
        cq = sp.cos(((kvecs[a_] + kvecs[b_]).T * X3)[0])
        al += es[a_ - 1] * es[b_ - 1] * aa / 2 * cq
        ze += es[a_ - 1] * es[b_ - 1] * b1 * aa / 2 * cq
        ps += es[a_ - 1] * es[b_ - 1] * pp / 2 * cq
    N = 1 + al; hfac = a_c**2 * sp.exp(2 * ze)
    Nl = [sp.diff(ps, x), sp.diff(ps, y), sp.Integer(0)]
    gm = sp.zeros(4, 4)
    gm[0, 0] = -N**2 + sum(Nl[i]**2 for i in range(3)) / hfac
    for i in range(3):
        gm[0, i + 1] = gm[i + 1, 0] = Nl[i]
        gm[i + 1, i + 1] = hfac
    args = C4 + list(es)
    lamf = lambda e: sp.lambdify(args, e, "mpmath")
    _FD4.update(gf=[[lamf(gm[m, n]) for n in range(4)] for m in range(4)],
                dg=[[[lamf(sp.diff(gm[m, n], C4[l])) for l in range(4)] for n in range(4)] for m in range(4)],
                ddg=[[[[lamf(sp.diff(gm[m, n], C4[l], C4[s])) for s in range(4)] for l in range(4)] for n in range(4)] for m in range(4)],
                cov=dict(p=[sp.lambdify(TS, cov[k_], "mpmath") for k_ in ("p0", "p1", "p2", "p3", "p4")],
                         q=[sp.lambdify(TS, cov.get(k_, sp.Integer(0)), "mpmath") for k_ in ("q0", "q1", "q2", "q3", "q4")],
                         f=[sp.lambdify(TS, e, "mpmath") for e in (sp.Rational(1, 2), cov["f1"], cov["f2"], cov["f3"], cov.get("f4", sp.Integer(0)))]),
                Ns=Ns)
    V(f"   [FD4] metric tables built  [{time.time()-T0:.0f}s]")
    from mpmath.calculus.quadrature import GaussLegendre
    nd = GaussLegendre(mp.mp).calc_nodes(deg, mp.mp.prec)
    tcm, sgm = mp.mpf(tc), mp.mpf(sig)
    edges = [tcm - half * sgm + 2 * half * sgm * mp.mpf(i) / panels for i in range(panels + 1)]
    tn, wn = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        tn += [(lo + hi) / 2 + (hi - lo) / 2 * xx for xx, ww in nd]
        wn += [(hi - lo) / 2 * ww for xx, ww in nd]
    hh = mp.mpf(h)
    import multiprocessing as mpc
    D4 = 0
    with mpc.get_context("fork").Pool(workers) as pool:
        for signs in itertools.product((1, -1), repeat=4):
            Sv = sum(pool.map(_fd4_point, [(tv, wv, [s_ * hh for s_ in signs]) for tv, wv in zip(tn, wn)]))
            D4 += mp.mpf(np.prod(signs)) * Sv
    D4 = D4 / (16 * hh**4)
    # formula side: (1/8) int V4 with all legs = g
    L4f = R["L0"]
    for (P1, P2), pc in R["piece"].items():
        Minv = pc["M"].inv()
        L4f = L4f - (sp.Matrix(pc["J1"]).T * Minv * sp.Matrix(pc["J2"]))[0]
    fexpr = bgsubst(onleg(L4f))
    ff = sp.lambdify(t, fexpr, "mpmath")
    S4f = sum(wv * ff(tv) for tv, wv in zip(tn, wn)) / 8
    out = dict(tc=float(tcm), sig=float(sgm), h=float(hh), Ns=Ns, nodes=len(tn), S4_covariant=mp.nstr(D4, 25), S4_formula=mp.nstr(mp.re(S4f), 25),
               S4_rel=float(abs(D4 / mp.re(S4f) - 1)), imag_formula=float(abs(mp.im(S4f))), wall_s=time.time() - T0)
    V(f"[M9-S1] covariant 4th-order FD cross-check (window t_c={tc}, sigma={sig}, quadrilateral {kint}): d^4S/de^4 covariant = {out['S4_covariant'][:20]}, "
      f"formula (first+second-order constraints) = {out['S4_formula'][:20]}, rel diff {out['S4_rel']:.1e}  [{out['wall_s']:.0f}s]")
    return out


# =====================================================================================================================
# PART 2a — absolute f_NL: field-redefinition boundary terms of M8's on-shell reduction
#   L3(zeta~) = L3^on(zeta_n) + sum_a C_a E_a/(a^3 G_S) + O(E^2),  E = d/dt(a^3 G_S zeta') + a F_S k^2 zeta,  dS2 = sum_q (-2 E_q) d zeta_-q
#   => zeta~ = zeta_n + delta,  delta_k = V3^{(a'')}(-k; q2, q3)[X_q2, X_q3]/(4 a^3 G_S) summed over q2 + q3 = k, so that
#   <zeta~ zeta~ zeta~>(t_e) = <zeta_n^3>_in-in + sum_a V3^{(a'')}(k)[C_b, C_c](t_e)/(2 a^3 G_S),  C = (|u|^2, Re u' u*, Re u'' u*)
#   (u'' on-shell).  Normalisation is fixed by the derivation and TESTED by t_e-independence for frozen (super-horizon) modes.
# =====================================================================================================================
def fr_boundary(cf, VG, bgd, kk, modes, tq, sides):
    """B_fr(tq) for the closed triangle kk (k1, k2c, k2s); modes: list of three mode dicts (M8.mode_functions)."""
    a = bgd["a_0"](tq); a1 = bgd["a_1"](tq); G = bgd["GS_0"](tq); G1 = bgd["GS_1"](tq)
    FSf = sp.lambdify(TS, M8.fs_expr(cf), "math")
    FS = FSf(tq)
    Gam = 3 * a1 / a + G1 / G
    B = {k_: f_(tq) for k_, f_ in bgd.items()}
    C = []
    for m, kq in zip(modes, sides):
        u = complex(m["u"](np.array([tq]))[0]); ud = complex(m["ud"](np.array([tq]))[0])
        udd = -Gam * ud - FS * kq * kq / (G * a * a) * u
        C.append([abs(u)**2, (ud * np.conj(u)).real, (udd * np.conj(u)).real])
    e2 = [0.0, 0.0, 1.0]
    tot = 0.0
    for a_ in range(3):
        Zl = [C[0], C[1], C[2]]
        Zl[a_] = e2
        tot += float(np.real(VG.vertex_unreduced(B, Zl, *kk)))
    return tot / (2 * a**3 * G)


def fnl_absolute(cf, tg, rv, kappa, shape="equilateral", t_e=10.0, t_i=-60.0, ic="vacuum", amp=1.0, method="DOP853", res=1,
                 vfun_minimal=False):
    """f_NL of zeta~ (the variable of the covariant metric) = in-in with the (regularised) on-shell vertex + redefinition boundary terms
    at t_e (and, for classical super-horizon initial data defined for zeta~, at t_i).  rv = M8.RegVertex of the tuned model."""
    VG = M8.load_vertex()
    bgd = M8.bg_derivs(cf, "numpy")
    kk = tuple(float(x) for x in kappa * np.array(M8.SHAPES_F[shape]))
    sides = M8.shape_sides(kk)
    r = M8.inin_bispectrum_reg(cf, tg, rv, kappa, shape=shape, ic=ic, t_i=t_i, t_e=t_e, method=method, res=res, amp=amp)
    bgf = M8.make_bgfun(cf)
    modes = [M8.mode_functions(bgf, kq, t_i, t_e, ic=ic, method=method, amp=amp) for kq in sides]
    ue = np.array([m["ue"] for m in modes]); P = np.abs(ue)**2
    norm = P[0] * P[1] + P[1] * P[2] + P[2] * P[0]
    Bfr_e = fr_boundary(cf, VG, bgd, kk, modes, t_e, sides)
    f_inin = r["fNL"]
    f_fr = 5 / 6 * Bfr_e / norm
    out = dict(kappa=kappa, shape=shape, t_e=t_e, fNL_inin=f_inin, fNL_boundary_te=f_fr, P_hat=[float(k_**3 * p / (2 * math.pi**2)) for k_, p in zip(sides, P)])
    if ic == "superhorizon":
        Bfr_i = fr_boundary(cf, VG, bgd, kk, modes, t_i, sides)
        ui = np.array([complex(m["u"](np.array([t_i]))[0]) for m in modes])
        Tr = np.prod((ue / ui).real)
        out["fNL_boundary_ti"] = -5 / 6 * Bfr_i * Tr / norm
    out["fNL_total"] = f_inin + f_fr + out.get("fNL_boundary_ti", 0.0)
    return out


# ---------------------------------------------------------------------------------------------------------------------
# PART 1c — quartic Laurent audit at t_gamma: local pole orders, principal parts (Cauchy contour), removability by quartic total
#           derivatives d/dt[b_P(t) legs_P] (on-shell), tuning with P_XXXX (and optionally Q_XXXX, f_XXXX) Taylor data
# ---------------------------------------------------------------------------------------------------------------------
QUADS = {"Q1": {1: (1, 0, 0), 2: (0, 1, 0), 3: (-2, 1, 0), 4: (1, -2, 0)},
         "Q2": {1: (1, 0, 0), 2: (0, 1, 0), 3: (0, 0, 1), 4: (-1, -1, -1)},
         "Q3": {1: (2, 0, 0), 2: (-1, 1, 0), 3: (0, -2, 1), 4: (-1, 1, -1)},
         "Q4": {1: (1, 1, 0), 2: (-2, 0, 1), 3: (0, -1, -2), 4: (1, 0, 1)}}         # Q4 = out-of-sample check
_Q4J = {}


def _q4_job(args):
    name, mod, idx = args
    mp.mp.dps = 50
    v4, bgd, tg, pts = _Q4J["v4"][name], _Q4J["bgd"], _Q4J["tg"], _Q4J["pts"]
    tv = tg + pts[idx]
    B = {k_: f_(tv) for k_, f_ in bgd.items()}
    if _Q4J.get("dx") and name in _Q4J["dx"]:
        B["_Dx"] = _Q4J["dx"][name](tv)
    if mod:
        nm, m = mod
        d = tv - tg
        for k_ in range(5):
            if k_ <= m:
                B[f"{nm}_{k_}"] = B.get(f"{nm}_{k_}", 0) + mp.factorial(m) / mp.factorial(m - k_) * d**(m - k_)
    return v4(B, mp.mpf(1))


def quartic_local_orders(v4, bgd, tg, deltas=("1e-6", "1e-9", "1e-12")):
    mp.mp.dps = 50
    vals = {}
    for side in (1, -1):
        for dv in deltas:
            tv = tg + side * mp.mpf(dv)
            vals[(side, dv)] = v4({k_: f_(tv) for k_, f_ in bgd.items()}, mp.mpf(1))
    out = {}
    for P in PATS4:
        sl = []
        for side in (1, -1):
            a_ = [abs(vals[(side, d)][P]) for d in deltas]
            sl.append([float(-mp.log(a_[i + 1] / a_[i]) / mp.log(mp.mpf(deltas[i + 1]) / mp.mpf(deltas[i]))) for i in range(len(deltas) - 1)])
        out[str(P)] = sl
    return out


def quartic_principal_scan(names, tg, bgd, workers, mods, NP=64, R="0.08", MMAX=9, cache_file=None, dx=None):
    if cache_file is not None and Path(cache_file).exists():
        return pickle.loads(Path(cache_file).read_bytes())
    mp.mp.dps = 50
    pts = [mp.mpf(R) * mp.expjpi(2 * mp.mpf(k_) / NP) for k_ in range(NP)]
    _Q4J.update(v4={nm: load_v4(nm) for nm in names}, bgd=bgd, tg=tg, pts=pts, dx=dx)
    jobs = [(nm, mod, i) for nm in names for mod in mods for i in range(NP)]
    import multiprocessing as mpc
    with mpc.get_context("fork").Pool(workers) as pool:
        res = pool.map(_q4_job, jobs, chunksize=4)
    PP = {}
    it = iter(res)
    for nm in names:
        for mod in mods:
            vals = [next(it) for _ in range(NP)]
            PP[(nm, mod)] = {P: [sum(v[P] * d**q for v, d in zip(vals, pts)) / NP for q in range(1, MMAX + 1)] for P in PATS4}
    out = dict(PP=PP, pts=pts, NP=NP, R=R, MMAX=MMAX)
    if cache_file is not None:
        Path(cache_file).write_bytes(pickle.dumps(out))
    return out


def ibp_matrix4(cf, tg, pts, kint, MMAX, bgd):
    """principal parts of the on-shell total derivative d/dt[b_P legs_P], b_P = sum_{j=1..MMAX-1} b_{P,j} dt^-j (4 legs)."""
    Gam = lambda tv: 3 * bgd["a_1"](tv) / bgd["a_0"](tv) + bgd["GS_1"](tv) / bgd["GS_0"](tv)
    FSf = sp.lambdify(TS, M8.fs_expr(cf), "mpmath")
    NP = len(pts)
    lau = lambda fv, j: sum(v * d**(-j) for v, d in zip(fv, pts)) / NP
    ksq = [mp.mpf(sum(c * c for c in kint[a_])) for a_ in (1, 2, 3, 4)]
    G = {j: lau([Gam(tg + d) for d in pts], j) for j in range(0, MMAX + 2)}
    O = [{j: lau([FSf(tg + d) / bgd["GS_0"](tg + d) * q / bgd["a_0"](tg + d)**2 for d in pts], j) for j in range(0, MMAX + 2)} for q in ksq]
    JM = MMAX - 1
    unk = [(P, j) for P in PATS4 for j in range(1, JM + 1)]
    rows = {}
    for P in PATS4:
        for si in range(1, MMAX + 1):
            r = {}
            j = si - 1
            if 1 <= j <= JM:
                r[(P, j)] = r.get((P, j), 0) - j
            for a_ in range(4):
                if P[a_] == 1 and 1 <= si <= JM:
                    q = list(P); q[a_] = 0; q = tuple(q)
                    r[(q, si)] = r.get((q, si), 0) + 1
            nd = sum(P)
            for j in range(1, JM + 1):
                if j - si >= 0:
                    r[(P, j)] = r.get((P, j), 0) - nd * G[j - si]
                    for a_ in range(4):
                        if P[a_] == 0:
                            q = list(P); q[a_] = 1; q = tuple(q)
                            r[(q, j)] = r.get((q, j), 0) - O[a_][j - si]
            rows[(P, si)] = r
    return unk, rows


def quartic_tuning(cf, tg, S, names, free_cols, MMAX, bgd, analytic_p4=True):
    """least squares over IBP coefficients (per shape) and Taylor data of the free functions (shared): returns residual, rank, solution.
    free_cols: list of mods (name, m); for name == 'p4' the principal parts are computed analytically from 384 a^3 dt^m/Theta~^4."""
    PP, pts = S["PP"], S["pts"]
    NP = len(pts)
    DM = {nm: ibp_matrix4(cf, tg, pts, QUADS[nm], MMAX, bgd) for nm in names}
    def col(nm, x):
        if x[0] == "p4" and analytic_p4:
            vals = [384 * bgd["a_0"](tg + d)**3 * d**x[1] / bgd["Th_0"](tg + d)**4 for d in pts]
            pr = [sum(v * d**q for v, d in zip(vals, pts)) / NP for q in range(1, MMAX + 1)]
            return {P: (pr if P == (1, 1, 1, 1) else [mp.mpc(0)] * MMAX) for P in PATS4}
        base = PP[(nm, None)]
        return {P: [PP[(nm, x)][P][q] - base[P][q] for q in range(MMAX)] for P in PATS4}
    cols = [("x", x) for x in free_cols] + [("b", nm, u) for nm in names for u in DM[nm][0]]
    ci = {c: i for i, c in enumerate(cols)}
    A, b = [], []
    for nm in names:
        base = PP[(nm, None)]
        cx = {x: col(nm, x) for x in free_cols}
        for P in PATS4:
            for si in range(1, MMAX + 1):
                row = [mp.mpc(0)] * len(cols)
                for x in free_cols:
                    row[ci[("x", x)]] += cx[x][P][si - 1]
                for u, cv in DM[nm][1][(P, si)].items():
                    row[ci[("b", nm, u)]] -= cv
                A.append(row); b.append(-base[P][si - 1])
    res, sol, rank = M8.lstsq_mp(A, b)
    return dict(residual=res, rank=[rank, len(cols), len(b)], x={x: sol[ci[("x", x)]] for x in free_cols})


# =====================================================================================================================
# PART 3 — bounded cyclic ekpyrotic cosmology: DHOST Ia bounce module (ekpyrosis -> bounce -> kination, exact GR + canonical
#          scalar beyond |t| = T2), outer GR evolution with an explicitly bounded cell potential, delayed reheating by a decaying
#          modulus sigma (w = 0), radiation and dark matter; many consecutive cycles
# =====================================================================================================================
def cycle_module_forms(s_ek=sp.Rational(1, 4), s_post=sp.Rational(2, 3), t_c=-4, t_s=1, Tmid=12, wchi=10):
    """H = t s/(2(t^2 + 1 - chi)), chi = [1 + tanh((t^2 - Tmid^2)/wchi)]/2  (chi = 1 - O(e^-86) for |t| >= 24: H = s/(2t) EXACTLY, i.e.
    ekpyrotic scaling a ~ |t|^{1/8} before, kination a ~ t^{1/3} after);  Theta~ = H + e^{-4t^2/9}/4;  W = a N/Theta~ = 2 t a/s
    => F_S = (2t/s)' + 2tH/s - 1 = G_S (c_s = 1);  N = (2t/s) Theta~ -> 1, f1 -> 0, q1 -> 0 exponentially (GR) for |t| >~ 20."""
    s_ = s_ek + (s_post - s_ek) * (1 + sp.tanh((TS - t_c) / t_s)) / 2
    chi = (1 + sp.tanh((TS**2 - Tmid**2) / wchi)) / 2
    H = TS * s_ / (2 * (TS**2 + 1 - chi))
    Th = H + sp.exp(-4 * TS**2 / 9) / 4
    wt = 2 * TS / s_
    FS = sp.diff(wt, TS) + H * wt - 1
    Nn = wt * Th
    return dict(H=H, s=s_, Th=Th, GS=FS, FS=FS, N=Nn, f1=(Nn - 1) / 2, f2=sp.Integer(0), f3=sp.Integer(0), q2=sp.Integer(0),
                q3=sp.Integer(0), p3=sp.Integer(0), s_ek=s_ek, s_post=s_post)


class CycleModuleBackground(M8.EkpBackground):
    """a(t) of the module: spline for |t| <= T1, exact power-law continuation beyond (H = s/(2t) there)."""

    def __init__(self, cf, T1=60.0, n=24001):
        super().__init__(cf, T1=T1, n=n)
        self.se, self.spost = float(cf["s_ek"]), float(cf["s_post"])

    def A(self, x):
        x = np.asarray(x, float)
        out = np.where(np.abs(x) <= self.T1, self.spl(np.clip(x, -self.T1, self.T1)), 0.0)
        out = np.where(x > self.T1, self.Ap + self.spost / 2 * np.log(np.maximum(x, 1e-300) / self.T1), out)
        out = np.where(x < -self.T1, self.Am + self.se / 2 * np.log(np.maximum(-x, 1e-300) / self.T1), out)
        return out


def module_data(cf, mod, Tm=30.0):
    """exit/entry states of the module in t_B units: H, canonical-field speed dPhi/dt (Planck units), V/(H_B^2 M^2), ln a."""
    Hf = sp.lambdify(TS, cf["H"], "mpmath"); Hd = sp.lambdify(TS, sp.diff(cf["H"], TS), "mpmath")
    mp.mp.dps = 30
    def st(tv):
        H = Hf(mp.mpf(tv)); dH = Hd(mp.mpf(tv))
        return dict(H=float(H), Phidot=float(mp.sqrt(-2 * dH)), V=float(dH + 3 * H**2), lna=float(mod.A(tv)))
    ent, ext = st(-Tm), st(Tm)
    # canonical excursion through the GR parts + the DHOST core: dPhi = int sqrt(rho + p) dt with rho + p from the reconstructed sector
    # (in the GR region rho + p = -2 Hdot; the module is unitary-gauge DHOST, so we quote the GR-region excursions separately)
    dPhi_pre = float(mp.quad(lambda x: mp.sqrt(-2 * Hd(x)), [-Tm, -24]))
    dPhi_post = float(mp.quad(lambda x: mp.sqrt(-2 * Hd(x)), [24, Tm]))
    # proper time and null affine parameter across the module (t_B units, a normalised at the entry point)
    xs_ = np.linspace(-Tm, Tm, 60001)
    int_a = float(np.trapezoid(np.exp(mod.A(xs_) - ent["lna"]), xs_))
    return dict(Tm=Tm, entry=ent, exit=ext, dlna=ext["lna"] - ent["lna"], dPhi_GR_edges=[dPhi_pre, dPhi_post], dt=2 * Tm, int_a_dt=int_a)


RHO_LAMBDA_GEV4 = 2.5e-47          # (2.24 meV)^4: today's dark-energy density (Planck 2018: Omega_L h^2 ~ 0.31, rho_c = 8.1e-47 h^2 GeV^4)
T_EQ_GEV = 0.8e-9                  # matter-radiation equality temperature


class CycleModel:
    """outer GR evolution in reduced Planck units (M = 1).  V(Phi) = Vp [1 - exp(4 (Phi - Phi_c))] inside a cell (plateau -> c = 4 cliff),
    truncated by the DHOST module at the ekpyrotic entry point;  sigma: w = 0 modulus produced at each bounce with fraction f_sigma,
    decays with rate Gamma (T_rh) into radiation (+ a fraction b_dm into dark matter)."""

    def __init__(self, EB_GeV, Trh_GeV, f_sigma=1e-2, N_DE=10.0, mod=None, Tm=30.0, rtol=1e-12, atol=1e-13, method="DOP853", gstar=106.75):
        self.M_GeV = M8.M_GEV
        self.EB = EB_GeV / self.M_GeV
        self.HB = 2 * self.EB**2 / math.sqrt(3)                   # E_B^4 = (3/4) M^2 H_B^2
        self.Vp = RHO_LAMBDA_GEV4 / self.M_GeV**4
        self.Trh = Trh_GeV / self.M_GeV
        self.g = gstar
        self.Gam = math.sqrt(math.pi**2 * gstar / 90) * self.Trh**2   # Gamma = H(T_rh)
        self.bdm = T_EQ_GEV / Trh_GeV
        self.fs, self.NDE, self.mod, self.Tm = f_sigma, N_DE, mod, Tm
        self.rtol, self.atol, self.method = rtol, atol, method
        self.Phic = None
        if mod is not None:
            self.calibrate_gamma(Trh_GeV)

    def reheating_temperature(self):
        """T_rh = temperature when rho_r first exceeds rho_s after the bounce (no cliff: plateau only)."""
        from scipy.integrate import solve_ivp
        H = self.HB * self.mod["exit"]["H"]; self.rho0 = 3 * H**2
        keep = self.Phic; self.Phic = None
        y0 = [0.0, math.sqrt(2 * (1 - self.fs) * 3), math.log(self.fs), 0.0, 0.0]
        def ev(N, y):
            rs, rr, rm = self.rhos(N, y)
            return rr - rs if N > 0.01 else -1.0
        ev.terminal = True; ev.direction = 1
        sol = solve_ivp(self.rhs_N, (0, 200), y0, method=self.method, rtol=self.rtol, atol=self.atol, events=ev)
        self.Phic = keep
        rs, rr, rm = self.rhos(sol.t[-1], sol.y[:, -1])
        return (30 * rr / (math.pi**2 * self.g))**0.25

    def calibrate_gamma(self, Trh_GeV):
        target = Trh_GeV / self.M_GeV
        for _ in range(6):
            Tm = self.reheating_temperature()
            self.Gam *= (target / Tm)**2
        self.Trh_measured_GeV = self.reheating_temperature() * self.M_GeV

    def V(self, Phi):
        return self.Vp * (1 - math.exp(min(4 * (Phi - self.Phic), 700))) if self.Phic is not None else self.Vp

    def dV(self, Phi):
        return -4 * self.Vp * math.exp(min(4 * (Phi - self.Phic), 700)) if self.Phic is not None else 0.0

    # ---- phase I (expansion): N = ln a, y = [Phi, Phi_N, ln rho_s, ln rho_r, ln rho_m]; H from the Friedmann constraint (exact):
    #      free Raychaudhuri evolution is unstable in expansion (relative constraint error grows as (H_0/H)^2), so the Friedmann
    #      equation is imposed and the Raychaudhuri equation d lnH/dN = -eps is CHECKED along the solution (dense output)
    # comoving densities (units rho0 = 3 H_exit^2, N measured from the module exit): S = rho_s a^3, R = rho_r a^4, Mm = rho_m a^3
    def rhos(self, N, y):
        Phi, PN, lS, R, Mm = y
        return self.rho0 * math.exp(min(max(lS - 3 * N, -745), 700)), self.rho0 * R * math.exp(-4 * N), self.rho0 * Mm * math.exp(-3 * N)

    def H_of(self, N, y):
        rs, rr, rm = self.rhos(N, y)
        num, den = self.V(y[0]) + rs + rr + rm, 3 - y[1]**2 / 2
        if num <= 0 or den <= 0:
            return 1e-160
        return math.sqrt(num / den)

    def eps_of(self, N, y, H):
        rs, rr, rm = self.rhos(N, y)
        return 0.5 * y[1]**2 + (rs + 4 * rr / 3 + rm) / (2 * H**2)

    def rhs_N(self, N, y):
        Phi, PN, lS, R, Mm = y
        H = self.H_of(N, y)
        eps = self.eps_of(N, y, H)
        GH = min(self.Gam / H, 1e4)                     # Gamma/H > 1e4: the modulus is already gone (fraction < e^-1e4); cap = no physics change
        if lS < -800:                                   # modulus fully decayed (rho_s/rho < e^-800): freeze ln S
            return [PN, -(3 - eps) * PN - self.dV(Phi) / H**2, 0.0, 0.0, 0.0]
        Sv = math.exp(min(lS, 700))
        return [PN, -(3 - eps) * PN - self.dV(Phi) / H**2, -GH, (1 - self.bdm) * GH * Sv * math.exp(N), self.bdm * GH * Sv]

    def _ev_eps(self, N, y):
        """terminal: after the post-bounce kination (N > 10), kinetic fraction Phi_N^2/6 > 5/6: the field is rolling off the plateau, V will
        cross zero (0/0 in the constraint-solved H) and the turnaround follows -> switch to cosmic time."""
        if N < 10:
            return -1.0
        return y[1]**2 - 5.0
    _ev_eps.terminal = True

    def energy_identity(self, N, y):
        """analytic d ln H/dN of the constraint-solved H (fluid + field equations) vs Raychaudhuri -eps: vanishes iff the coupled
        system conserves total energy (decay terms transfer rho_s -> rho_r + rho_m exactly)."""
        Phi, PN, lS, R, Mm = y
        H = self.H_of(N, y); eps = self.eps_of(N, y, H)
        rs, rr, rm = self.rhos(N, y)
        GH = self.Gam / H
        rnk = self.V(Phi) + rs + rr + rm
        drnk = self.dV(Phi) * PN + rs * (-3 - GH) + (-4 * rr + (1 - self.bdm) * GH * rs) + (-3 * rm + self.bdm * GH * rs)
        dPN = -(3 - eps) * PN - self.dV(Phi) / H**2
        dlnH = 0.5 * (drnk / rnk + PN * dPN / (3 - PN**2 / 2))
        return abs(dlnH + eps) / max(eps, 1e-300)

    def raychaudhuri_residual(self, sol, Ns):
        out = 0.0
        for N in Ns:
            hN = 1e-4
            yp, ym, y0 = sol.sol(N + hN), sol.sol(N - hN), sol.sol(N)
            dl = (math.log(self.H_of(N + hN, yp)) - math.log(self.H_of(N - hN, ym))) / (2 * hN)
            e0 = self.eps_of(N, y0, self.H_of(N, y0))
            out = max(out, abs(dl + e0) / max(e0, 1e-3))
        return out

    def run_cycle(self, state, first=False):
        """state at module exit: dict(N, Phi, H, Phidot, rho_s, rho_r, rho_m).  Returns the state at the next module exit + diagnostics."""
        from scipy.integrate import solve_ivp
        out = dict(N_exit=state["N"])
        H = state["H"]
        rho_tot = 3 * H**2
        rho_s = state["rho_s"] + self.fs * rho_tot                    # modulus produced at the bounce
        self.rho0 = rho_tot
        rho_r, rho_m = state["rho_r"], state["rho_m"]
        base = state["Phi"]                                            # field measured from this cycle's exit point (V depends on Phi - Phi_c)
        if not first:
            self.Phic = self.Phic_off                                  # the new cell: exit point sits on its plateau, V = Vp (1 - e^{-4 off})
        else:
            self.Phic = None
        kin = rho_tot - rho_s - rho_r - rho_m - self.V(0.0)
        PN = math.sqrt(2 * kin) / H
        y0 = [0.0, PN, math.log(rho_s / rho_tot), rho_r / rho_tot, rho_m / rho_tot]
        if first:
            def ev_freeze(N, y):
                return y[1] - 1e-9
            ev_freeze.terminal = True
            s0 = solve_ivp(self.rhs_N, (0, 400), y0, method=self.method, rtol=self.rtol, atol=self.atol, events=ev_freeze)
            self.Phic_off = s0.y[0, -1] + math.log(16 * self.NDE) / 4     # N_DE ~ e^{4 D}/16
        self.Phic = self.Phic_off
        # two smooth segments: (A) modulus decaying, until ln(rho_s/rho0 a^-3) = -700 (fraction e^-700: physically gone); (B) modulus
        # removed (ln S frozen).  The split avoids the non-smooth switch inside one integration (needed by the implicit Radau check).
        def ev_gone(N, y):
            return y[2] + 700.0
        ev_gone.terminal = True
        sA = solve_ivp(self.rhs_N, (0, 2000), y0, method=self.method, rtol=self.rtol, atol=self.atol, dense_output=True,
                       events=[self._ev_eps, ev_gone])
        if sA.status == 1 and len(sA.t_events[1]) > 0:
            yB = sA.y[:, -1].copy(); yB[2] = -801.0
            sB = solve_ivp(self.rhs_N, (sA.t[-1], 2000), yB, method=self.method, rtol=self.rtol, atol=self.atol, dense_output=True,
                           events=[self._ev_eps])
            NA = sA.t[-1]
            class _Comp:
                def __init__(s_, a_, b_):
                    s_.a, s_.b = a_, b_
                def sol(s_, N):
                    N = np.asarray(N, float)
                    if N.ndim == 0:
                        return s_.a.sol(float(N)) if N <= NA else s_.b.sol(float(N))
                    return np.where(N[None, :] <= NA, s_.a.sol(np.minimum(N, NA)), s_.b.sol(np.maximum(N, NA)))
            sol = _Comp(sA, sB)
            sol.t = np.concatenate([sA.t, sB.t[1:]]); sol.y = np.concatenate([sA.y, sB.y[:, 1:]], axis=1); sol.status = sB.status
        else:
            sol = sA
        Ns = sol.t; Y = sol.y
        rr = float("nan")          # Raychaudhuri holds identically once the Friedmann constraint is imposed (accuracy: DOP853 vs Radau)
        Ng = np.linspace(0.0, Ns[-1], 20001)
        Yg = sol.sol(Ng)
        Hg = np.array([self.H_of(Ng[i], Yg[:, i]) for i in range(len(Ng))])
        dt_I = float(np.trapezoid(1 / Hg, Ng)); dlam_I = float(np.trapezoid(np.exp(Ng) / Hg, Ng))
        ident = max(self.energy_identity(Ng[i], Yg[:, i]) for i in range(0, len(Ng), 50) if Hg[i] > 1e-150)
        # reheating: rho_r = rho_s crossing;  entropy per comoving volume (a^3 rho_r^{3/4}) after reheating; DE onset (V = rho_r + rho_m)
        RH = np.array([self.rhos(Ns[i], Y[:, i]) for i in range(len(Ns))])
        i_rh = int(np.argmax(RH[:, 1] > RH[:, 0]))
        from scipy.optimize import brentq
        def _cr(N):
            rs_, rr_, rm_ = self.rhos(N, sol.sol(N)); return math.log(rr_ / rs_)
        N_rh_x = brentq(_cr, Ns[max(i_rh - 1, 0)], Ns[i_rh], xtol=1e-14) if i_rh > 0 else Ns[0]
        T_rh_meas = (30 * self.rhos(N_rh_x, sol.sol(N_rh_x))[1] / (math.pi**2 * self.g))**0.25
        Vv = np.array([self.V(p_) for p_ in Y[0]])
        after = np.arange(len(Ns)) > i_rh
        i_de = int(np.argmax(after & (Vv > RH[:, 1] + RH[:, 2])))
        S_com = (RH[i_de, 1])**0.75 * math.exp(3 * (state["N"] + Ns[i_de]))
        # radiation-era reference point (GW bookkeeping): R_ref = rho_r a^4 / (rho0 a_exit^4), T_ref
        def _de(N):
            y_ = sol.sol(N); rs_, rr_, rm_ = self.rhos(N, y_); return self.V(y_[0]) - rr_ - rm_
        N_de_x = brentq(_de, Ns[max(i_de - 1, 0)], Ns[i_de], xtol=1e-12) if i_de > 0 else Ns[i_de]
        N_ref = min(N_rh_x + 8.0, N_de_x - 3.0)
        y_ref = sol.sol(N_ref); rs_ref, rr_ref, rm_ref = self.rhos(N_ref, y_ref)
        out.update(T_rh_GeV=T_rh_meas * self.M_GeV, N_rh=N_rh_x, N_DE_onset=N_de_x, S_comoving=S_com, raychaudhuri_residual_expansion=rr,
                   Phi_freeze_offset=self.Phic_off, energy_identity_max=ident, dt_I=dt_I, dlam_I=dlam_I,
                   N_ref=N_ref, R_ref=rr_ref * math.exp(4 * N_ref) / self.rho0, T_ref_GeV=(30 * rr_ref / (math.pi**2 * self.g))**0.25 * self.M_GeV,
                   rad_fraction_ref=rr_ref / (rs_ref + rr_ref + rm_ref + self.V(y_ref[0]) + 0.5 * (y_ref[1] * self.H_of(N_ref, y_ref))**2))
        yN = Y[:, -1]
        Hs = self.H_of(Ns[-1], yN)
        cmax = 0.0
        # phase II: turnaround in cosmic time; y = [N, H, Phi, Phidot, rho_s, rho_r, rho_m]
        rs_, rr_, rm_ = self.rhos(Ns[-1], yN)
        z0 = [state["N"] + Ns[-1], Hs, yN[0], yN[1] * Hs, rs_, rr_, rm_]
        def rhs_t(tt, z):
            N, H, Phi, Pd, rs, rr, rm = z
            dH = -0.5 * (Pd**2 + rs + 4 * rr / 3 + rm)
            return [H, dH, Pd, -3 * H * Pd - self.dV(Phi), -3 * H * rs - self.Gam * rs, -4 * H * rr + (1 - self.bdm) * self.Gam * rs,
                    -3 * H * rm + self.bdm * self.Gam * rs]
        def cons_t(z):
            N, H, Phi, Pd, rs, rr, rm = z
            rho = 0.5 * Pd**2 + self.V(Phi) + rs + rr + rm
            return (3 * H**2 - rho) / max(3 * H**2, abs(rho), 0.5 * Pd**2)
        Tscale = 1 / Hs
        def ev_contract(tt, z):
            return z[1] + 30 * Hs
        ev_contract.terminal = True
        s2 = solve_ivp(rhs_t, (0, 1e6 * Tscale), z0, method=self.method, rtol=self.rtol, atol=1e-300, events=ev_contract, dense_output=True)
        Z = s2.y
        i_max = int(np.argmax(Z[0])); N_max = Z[0, i_max]
        c2 = max(abs(cons_t(Z[:, i])) for i in range(Z.shape[1]))
        cmax = max(cmax, c2)
        tg2 = np.linspace(0.0, s2.t[-1], 40001)
        dt_II = float(s2.t[-1]); dlam_II = float(np.trapezoid(np.exp(s2.sol(tg2)[0] - state["N"]), tg2))
        # phase III: contraction with u = ln(-H); y = [N, Phi, Phi_N, Om_s, Om_r, Om_m]  (dN/du = -1/eps)
        zf = Z[:, -1]
        Hc = zf[1]
        if not (s2.status == 1 and Hc < 0):
            raise RuntimeError(f"phase II did not reach contraction: status={s2.status}, H_end={Hc:.3e}, N={zf[0]:.3f}")
        y3 = [zf[0], zf[2], zf[3] / Hc, zf[4] / (3 * Hc**2), zf[5] / (3 * Hc**2), zf[6] / (3 * Hc**2)]
        def rhs_u(u, y):
            N, Phi, PN, Os, Orr, Om = y
            H = -math.exp(u)
            eps = 0.5 * PN**2 + 1.5 * (Os + 4 * Orr / 3 + Om)
            GH = self.Gam / H
            dPN = -(3 - eps) * PN - self.dV(Phi) / H**2
            dOs = Os * (-3 - GH + 2 * eps); dOr = Orr * (-4 + 2 * eps) + (1 - self.bdm) * GH * Os; dOm = Om * (-3 + 2 * eps) + self.bdm * GH * Os
            f = -1 / eps
            return [f, f * PN, f * dPN, f * dOs, f * dOr, f * dOm]
        u_entry = math.log(self.HB * self.mod["entry"]["H"] * -1)
        # phase III at rtol/10: the free (unconstrained) evolution of the contraction amplifies constraint violations (at rtol = 1e-12 the
        # Hamiltonian constraint reaches 1.6e-11 at the module entry; at 1e-13 it stays below 1e-11)
        s3 = solve_ivp(rhs_u, (math.log(-Hc), u_entry), y3, method=self.method, rtol=self.rtol / 10, atol=self.atol / 10, dense_output=True)
        Y3 = s3.y
        def cons_u(u, y):
            N, Phi, PN, Os, Orr, Om = y
            H = math.exp(u)
            return PN**2 / 6 + self.V(Phi) / (3 * H**2) + Os + Orr + Om - 1
        c3 = max(abs(cons_u(s3.t[i], Y3[:, i])) for i in range(Y3.shape[1]))
        cmax = max(cmax, c3)
        ug = np.linspace(s3.t[0], s3.t[-1], 40001); Yu = s3.sol(ug)
        epsu = 0.5 * Yu[2]**2 + 1.5 * (Yu[3] + 4 * Yu[4] / 3 + Yu[5])
        dt_III = float(np.trapezoid(np.exp(-ug) / epsu, ug)) * np.sign(ug[-1] - ug[0])
        dlam_III = float(np.trapezoid(np.exp(Yu[0] - state["N"] - ug) / epsu, ug)) * np.sign(ug[-1] - ug[0])
        ye = Y3[:, -1]
        N_entry = ye[0]
        # attractor check at the module entry: Phi_N^2/6 and V/(3H^2) vs the module's designed values
        He = math.exp(u_entry)
        kin_entry = ye[2]**2 / 6
        kin_module = (self.mod["entry"]["Phidot"] / self.mod["entry"]["H"])**2 / 6
        N_ek = N_max - N_entry
        lnaH_ek = (ye[0] + u_entry) - (Y3[0, 0] + s3.t[0])                     # growth of ln(aH) during the contraction
        ln_shear = 6 * (Y3[0, 0] - ye[0]) - 2 * (u_entry - s3.t[0])              # Omega_sigma ~ a^-6/H^2: ln(Omega_sigma,entry/Omega_sigma,start)
        HB_ = self.HB
        dt_mod = self.mod["dt"] / HB_; dlam_mod = self.mod["int_a_dt"] / HB_ * math.exp(N_entry - state["N"])
        out.update(constraint_phase_II=c2, constraint_phase_III=c3, ln_aH_growth_contraction=lnaH_ek, ln_shear_suppression=ln_shear,
                   dt_II=dt_II, dt_III=dt_III, dt_module=dt_mod, dlam_II=dlam_II, dlam_III=dlam_III, dlam_module=dlam_mod,
                   dt_cycle=dt_I + dt_II + dt_III + dt_mod, dlam_cycle=dlam_I + dlam_II + dlam_III + dlam_mod)
        out.update(N_max=N_max, N_entry=N_entry, N_ekpyrotic_contraction=N_ek, constraint_max=cmax,
                   Omega_fluids_entry=float(ye[3] + ye[4] + ye[5]), attractor_mismatch=abs(kin_entry - kin_module),
                   H_turn_switch=Hs, rho_r_entry=float(ye[4] * 3 * He**2), rho_s_entry=float(ye[3] * 3 * He**2), rho_m_entry=float(ye[5] * 3 * He**2))
        # module transit (exact DHOST bounce solution; fluids as test fluids)
        dl = self.mod["dlna"]
        rr = max(out["rho_r_entry"], 0.0) * math.exp(-4 * dl); rs = max(out["rho_s_entry"], 0.0) * math.exp(-3 * dl)
        rm = max(out["rho_m_entry"], 0.0) * math.exp(-3 * dl)
        Hx = self.HB * self.mod["exit"]["H"]
        nxt = dict(N=N_entry + dl, Phi=base + ye[1] + (self.mod_dPhi if hasattr(self, "mod_dPhi") else 0.0), H=Hx,
                   Phidot=self.HB * self.mod["exit"]["Phidot"], rho_s=rs, rho_r=rr, rho_m=rm)
        out["dN_cycle"] = nxt["N"] - state["N"]
        out["N_expansion"] = N_max - state["N"]
        return nxt, out


def run_cycles(EB_GeV, Trh_GeV, ncyc, mod, md, method="DOP853", rtol=1e-12, atol=1e-13, f_sigma=1e-2, N_DE=10.0, log=True):
    """ncyc consecutive cycles from the first module exit; returns per-cycle diagnostics + limit-cycle summary."""
    T0 = time.time()
    cm = CycleModel(EB_GeV, Trh_GeV, f_sigma=f_sigma, N_DE=N_DE, mod=md, rtol=rtol, atol=atol, method=method)
    st = dict(N=0.0, Phi=0.0, H=cm.HB * md["exit"]["H"], Phidot=cm.HB * md["exit"]["Phidot"], rho_s=0.0, rho_r=0.0, rho_m=0.0)
    rows = []
    for c in range(ncyc):
        st_new, o = cm.run_cycle(st, first=(c == 0))
        o = {k_: (float(v) if isinstance(v, (int, float, np.floating)) else v) for k_, v in o.items()}
        o["Phi_exit"] = float(st["Phi"]); o["cycle"] = c
        rows.append(o)
        if log:
            V(f"   [{method} rtol={rtol:g}] E_B={EB_GeV:.0e} cycle {c:2d}: N_max-N_exit = {o['N_expansion']:.6f}, dN_cyc = {o['dN_cycle']:.10f}, "
              f"N_ek = {o['N_ekpyrotic_contraction']:.6f}, T_rh = {o['T_rh_GeV']:.6e} GeV, constraint II/III = {o['constraint_phase_II']:.1e}/"
              f"{o['constraint_phase_III']:.1e}, Omega_fluids(entry) = {o['Omega_fluids_entry']:.1e}  [{time.time()-T0:.0f}s]")
        st = st_new
    dN = np.array([r["dN_cycle"] for r in rows])
    tail = dN[1:] if len(dN) > 2 else dN
    summ = dict(E_B_GeV=EB_GeV, T_rh_target_GeV=Trh_GeV, T_rh_calibrated_GeV=cm.Trh_measured_GeV, ncyc=ncyc, method=method, rtol=rtol,
                dN_cycle_mean=float(tail.mean()), dN_cycle_spread=float(tail.max() - tail.min()), dN_cycle_first=float(dN[0]),
                Phi_period=float(st["Phi"] / ncyc), constraint_max=float(max(r["constraint_max"] for r in rows)),
                constraint_II_max=float(max(r["constraint_phase_II"] for r in rows)), constraint_III_max=float(max(r["constraint_phase_III"] for r in rows)),
                energy_identity_max=float(max(r["energy_identity_max"] for r in rows)),
                Omega_fluids_entry_max=float(max(abs(r["Omega_fluids_entry"]) for r in rows)),
                attractor_mismatch_max=float(max(r["attractor_mismatch"] for r in rows)),
                T_rh_mean_GeV=float(np.mean([r["T_rh_GeV"] for r in rows[1:]] or [rows[0]["T_rh_GeV"]])),
                N_ek_mean=float(np.mean([r["N_ekpyrotic_contraction"] for r in rows])),
                ln_aH_growth_contraction=float(np.mean([r["ln_aH_growth_contraction"] for r in rows])),
                ln_shear_suppression=float(np.mean([r["ln_shear_suppression"] for r in rows])),
                dt_cycle_Planck=float(np.mean([r["dt_cycle"] for r in rows[1:]] or [rows[0]["dt_cycle"]])),
                dlam_cycle_Planck=float(np.mean([r["dlam_cycle"] for r in rows[1:]] or [rows[0]["dlam_cycle"]])),
                N_expansion_mean=float(np.mean([r["N_expansion"] for r in rows])), wall_s=time.time() - T0)
    return dict(rows=rows, summary=summ, gamma=cm.Gam, model=cm)


# =====================================================================================================================
# PART 4 — gravitational waves and entropy across cycles: exact tensor Bogoliubov spectrum of the bounce module (c_T = 1, G_T = M^2),
#          per-cycle budget (kination -> modulus -> radiation, exact from the outer integration), Regime A (Delta N_cyc = 0,
#          stimulated amplification + Tolman entropy) vs Regime B (Delta N_cyc > 0, red-shift out of band), BGV affine length
# =====================================================================================================================
def gw_module_spectrum(modb, xs, method="DOP853", rtol=1e-12, atol=1e-13):
    M7 = M8.load_m7()
    modb.t_scale = getattr(modb, "t_scale", 0.5)
    out = []
    for k in xs:
        r = M7.solve_mode(modb, float(k), rtol=rtol, atol=atol, method=method)
        out.append(dict(k=float(k), n=float(r["n"]), wronskian=float(r["wronskian_err"] / (1 + 2 * r["n"]))))
    return out


def _interp_n1(xs, ns):
    """log-log cubic interpolation of n_1(x) inside the grid; UV (x > x_max): exponential tail fitted on the last 6 points; IR: power law."""
    from scipy.interpolate import CubicSpline
    lx, ln_ = np.log(xs), np.log(np.maximum(ns, 1e-300))
    spl = CubicSpline(lx, ln_)
    cu = np.polyfit(xs[-6:], ln_[-6:], 1)
    ci = np.polyfit(lx[:6], ln_[:6], 1)
    def f(x):
        x = np.asarray(x, float)
        out = np.where(x > xs[-1], np.exp(np.polyval(cu, x)), np.where(x < xs[0], np.exp(np.polyval(ci, np.log(np.maximum(x, 1e-300)))), 0.0))
        inside = (x >= xs[0]) & (x <= xs[-1])
        out = np.where(inside, np.exp(spl(np.log(np.clip(x, xs[0], xs[-1])))), out)
        return out
    return f, dict(uv_slope=float(cu[0]), ir_slope=float(ci[0]))


def gw_budget(spec, md, row, EB_GeV):
    """Omega_GW h^2 today from one bounce: rho_GW = H_B^4 I3/(pi^2 a^4) (two polarisations), radiation-like after the exit;
    rho_GW/rho_r frozen in the radiation era (R_ref of the exact outer integration)."""
    xs = np.array([r["k"] for r in spec]); ns = np.array([r["n"] for r in spec])
    I3 = float(np.trapezoid(xs**4 * ns, np.log(xs)))
    mu = M8.mu_of_EB(EB_GeV)
    ax, Hx = math.exp(md["exit"]["lna"]), md["exit"]["H"]
    Om_x = I3 / (3 * math.pi**2 * mu**2 * ax**4 * Hx**2)
    R = Om_x / row["R_ref"]
    Om0 = M8.OR0H2 * M8.G_DIL * R
    ipk = int(np.argmax(xs**4 * ns)); xpk = float(xs[ipk])
    HB_GeV = 2 * EB_GeV**2 / (math.sqrt(3) * M8.M_GEV)
    kx = xpk / ax * HB_GeV
    a0_over_aref = (106.75 / 3.909)**(1 / 3) * row["T_ref_GeV"] / M8.T0_GEV
    k0 = kx * math.exp(-row["N_ref"]) / a0_over_aref
    f_peak = k0 / (2 * math.pi) * M8.GEV_HZ
    return dict(I3=I3, Omega_exit=Om_x, rho_GW_over_rho_r=R, OmGW_h2=Om0, x_peak=xpk, n_peak=float(ns[ipk]), n_max=float(ns.max()),
                f_peak_Hz=f_peak, D_rh=R / Om_x, dNeff=Om0 / 5.6e-6)


def regime_A(spec, row, m_max=50, extend=400):
    """Delta N_cyc = 0 (time-symmetric cycles: the contraction exactly undoes the expansion, so the w = 0 dilution D_rh of the expansion is
    undone by the contraction blue-shift): the same comoving modes meet every bounce, n_m = [(1 + 2 n_1)^m - 1]/2 (random phases);
    entropy accumulates (Tolman): rho_r,old(exit)/rho_exit = (m - 1) R_ref."""
    xs = np.array([r["k"] for r in spec]); ns = np.array([r["n"] for r in spec])
    I3_1 = float(np.trapezoid(xs**4 * ns, np.log(xs)))
    rows = []
    m_fail = None
    for m in range(1, max(m_max, extend) + 1):
        nm = 0.5 * ((1 + 2 * ns)**m - 1)
        I3m = float(np.trapezoid(xs**4 * nm, np.log(xs)))
        rad_old = (m - 1) * row["R_ref"]
        if m_fail is None and rad_old >= 1.0:
            m_fail = m
        if m <= m_max or m in (100, 200, 400):
            rows.append(dict(m=m, I3_ratio=I3m / I3_1, n_peak=float(nm.max()), radiation_old_over_rho_exit=rad_old,
                             OmGW_ratio_vs_m1=(I3m / I3_1) / m))
    return dict(rows=rows, m_bounce_fails=m_fail, R_ref=row["R_ref"], growth_per_cycle_peak=float((1 + 2 * ns.max())))


def regime_B(spec, row, dN_list, OmGW1_h2, Om_bound):
    """Delta N_cyc > 0: quanta produced at physical x reach the next bounce at x e^{-dN}; steady state of the stimulated recursion
    n_inf(x) = sum_j n_1(x e^{j dN}) prod_{i<j} (1 + 2 n_1(x e^{i dN})); Tolman accounting (radiation-like contraction, pessimistic):
    rho_r,old/rho_exit = R_ref/(e^{4 dN} - 1)."""
    xs = np.array([r["k"] for r in spec]); ns = np.array([r["n"] for r in spec])
    f1, tails = _interp_n1(xs, ns)
    I3_1 = float(np.trapezoid(xs**4 * ns, np.log(xs)))
    out = []
    for dN in dN_list:
        J = int(min(20000, math.ceil(math.log(xs[-1] * 1e3 / xs[0]) / dN) + 5))
        tot = np.zeros_like(xs); prod = np.ones_like(xs)
        for j in range(J):
            nj = f1(xs * math.exp(j * dN))
            tot += nj * prod
            prod *= (1 + 2 * nj)
            if np.max(nj) < 1e-30 and j > 3:
                break
        I3 = float(np.trapezoid(xs**4 * tot, np.log(xs)))
        # old-generation energy red-shifted by e^{-4 dN} per cycle (already inside the recursion through x^4 weighting)
        Om = OmGW1_h2 * I3 / I3_1
        out.append(dict(dN=dN, I3_ratio=I3 / I3_1, OmGW_inf_h2=Om, BBN_ratio=Om / Om_bound,
                        radiation_old_over_rho_exit=row["R_ref"] / math.expm1(4 * dN)))
    return dict(rows=out, tails=tails)


def dN_min(spec, row, OmGW1_h2, Om_bound, target_frac=0.1, rad_tol=1e-2):
    """smallest Delta N_cyc with (i) steady-state Omega_GW^inf h^2 <= target_frac * bound and (ii) old radiation at the bounce <= rad_tol."""
    from scipy.optimize import brentq
    def g(lg):
        r = regime_B(spec, row, [10**lg], OmGW1_h2, Om_bound)["rows"][0]
        return math.log(r["OmGW_inf_h2"] / (target_frac * Om_bound))
    lo, hi = -4.0, 1.5
    try:
        if g(lo) <= 0:
            dg = 10**lo
        else:
            dg = 10**brentq(g, lo, hi, xtol=1e-6)
    except ValueError:
        dg = float("nan")
    dt = math.log1p(row["R_ref"] / rad_tol) / 4
    return dict(dN_min_GW=dg, dN_min_Tolman=dt, dN_min=max(dg if dg == dg else 0.0, dt), target_frac=target_frac, rad_tol=rad_tol)


def bgv_summary(summ, dNmin):
    """past null affine length (normalised to the scale factor at the start of the present cycle) and proper time."""
    dl, dt, dN = summ["dlam_cycle_Planck"], summ["dt_cycle_Planck"], summ["dN_cycle_mean"]
    tP = 6.582119569e-25 / M8.M_GEV
    lam_act = dl / (-math.expm1(-dN))
    lam_min = dl / (-math.expm1(-dNmin))
    return dict(H_avg_Planck=dN / dt, dlam_cycle_Planck=dl,
                lambda_past_actual_Planck=lam_act, lambda_past_at_dNmin_Planck=lam_min, lambda_past_actual_s=lam_act * tP,
                lambda_past_at_dNmin_s=lam_min * tP, dt_cycle_s=dt * tP, dt_cycle_Gyr=dt * tP / 3.156e16, proper_time_past="infinite (sum of equal periods)",
                geodesically_complete=False)


# =====================================================================================================================
# PART 2b — matter-coupling audit at t_gamma: Bardeen potentials, Weyl tensor (Phi + Psi), comoving density contrast of a test
#           k-essence fluid P(Y^) minimally coupled (C = 1) or X-coupled (g^ = C(X) g, C = exp(c_X (X + 1)))
# =====================================================================================================================
def bardeen_symbolic():
    """linear gauge transformation of (A, B, C, E) [ds^2 = -(1+2A)dt^2 + 2 d_iB dx^i dt + a^2((1-2C) d_ij + 2 d_i d_j E)] and the Newtonian
    potentials built from the unitary-gauge DHOST perturbation (A = delta N, B = psi, C = -zeta, E = 0)."""
    x = sp.Symbol("x", real=True); k = sp.Symbol("k", positive=True); eps = sp.Symbol("eps")
    a = sp.Function("a", positive=True)(t)
    A_, B_, C_, E_, T_, L_ = [sp.Function(n_)(t) for n_ in ("A", "B", "C", "E", "T", "L")]
    cx = sp.cos(k * x)
    X = [t, x, sp.Symbol("y"), sp.Symbol("z")]
    gbar = sp.diag(-1, a**2, a**2, a**2)
    g = sp.zeros(4, 4)
    g[0, 0] = -(1 + 2 * eps * A_ * cx)
    g[0, 1] = g[1, 0] = eps * sp.diff(B_ * cx, x)
    for i in (1, 2, 3):
        g[i, i] = a**2 * (1 - 2 * eps * C_ * cx)
    g[1, 1] += a**2 * 2 * eps * sp.diff(E_ * cx, x, 2)
    xi = [eps * T_ * cx, eps * sp.diff(L_ * cx, x), 0, 0]
    lie = sp.zeros(4, 4)
    for m_ in range(4):
        for n_ in range(4):
            lie[m_, n_] = sum(xi[r] * sp.diff(gbar[m_, n_], X[r]) for r in range(4)) + \
                sum(gbar[r, n_] * sp.diff(xi[r], X[m_]) + gbar[m_, r] * sp.diff(xi[r], X[n_]) for r in range(4))
    dgT = sp.expand(g - gbar + lie)
    At = sp.simplify(-dgT[0, 0].coeff(eps) / (2 * cx)); Bt = sp.simplify(dgT[0, 1].coeff(eps) / sp.diff(cx, x))
    Ct = sp.simplify(-dgT[2, 2].coeff(eps) / (2 * a**2 * cx)); Et = sp.simplify((dgT[1, 1] - dgT[2, 2]).coeff(eps) / (2 * a**2 * sp.diff(cx, x, 2)))
    sol = sp.solve([Et.subs(E_, 0), Bt.subs(E_, 0)], [L_, T_], dict=True)[0]
    Tsol = sol[T_].subs(L_, 0).doit()
    Phi = sp.simplify(At.subs(E_, 0).subs({T_: Tsol}).subs(L_, 0).doit()); Psi = sp.simplify(Ct.subs(E_, 0).subs({T_: Tsol}).subs(L_, 0).doit())
    H = sp.diff(a, t) / a
    assert sp.simplify(Phi - (A_ + sp.diff(B_, t))) == 0 and sp.simplify(Psi - (C_ - H * B_)) == 0
    V("[M9-S2 VERIFIED] Newtonian potentials from the unitary gauge (SymPy gauge transformation): Phi = A + B', Psi = C - H B "
      "(A = delta N, B = psi, C = -zeta)")
    return dict(Phi=str(Phi), Psi=str(Psi), gauge=str(sol))


def weyl_pole_identity(cf):
    """singular parts at t_gamma (Theta~ = 0): delta N = zeta~'/Theta~ (simple pole), psi = Zc zeta~ + Xi zeta~'/k^2 with Zc = -(1+2f1)/Theta~,
    metric zeta = zeta~ + beta_1 delta N (beta_1 = -2 f1).  Phi = dN + psi', Psi = -zeta - H psi.  Returns the exact coefficient of
    zeta~'/Theta~ in Phi + Psi: (1 - beta_1) - (1 + 2 f1) = 0 identically, and Zc Theta~ = -N, which is regular iff N/Theta~ is."""
    f1 = cf["f1"]; Th = cf["Th"]; Nn = cf["N"]
    b1 = -2 * f1
    phipsi_res = sp.simplify((1 - b1) - (1 + 2 * f1))                 # Phi_s = +zeta~'/Theta~, Psi_s = -beta_1 zeta~'/Theta~; Hpsi_s from Zc
    Zc = sp.simplify(-(1 + 2 * f1) / Th)
    zc_regular = sp.simplify(Zc - (-Nn / Th))
    return dict(PhiPsi_singular_coefficient=str(phipsi_res), Zc=str(sp.simplify(-Nn / Th)), Zc_check=str(zc_regular))


def matter_equation():
    """quadratic action of a test k-essence sigma with P(Y^), Y^ = Y/C(X), on the unitary-gauge perturbed metric (one Fourier mode)."""
    T0 = time.time()
    x, k, e = sp.symbols("x k epsilon", real=True)
    cX = sp.Symbol("c_X")
    a = sp.Function("a", positive=True)(t)
    n, ps, ze, s, sb = [sp.Function(nm)(t) for nm in ("n", "psi", "zeta", "s", "sb")]
    Pf = sp.Function("P")
    cx, sx = sp.cos(k * x), sp.sin(k * x)
    N = 1 + e * n * cx; psi = e * ps * cx; zeta = e * ze * cx; sig = sb + e * s * cx
    h = a**2 * sp.exp(2 * zeta)
    Ni = sp.diff(psi, x); Nu = Ni / h
    dts, dxs = sp.diff(sig, t), sp.diff(sig, x)
    Y = dts**2 / N**2 - 2 * Nu * dts * dxs / N**2 - (1 / h - Nu**2 / N**2) * dxs**2
    Xv = -1 / N**2
    C = sp.exp(cX * (Xv + 1))
    Lm = N * a**3 * sp.exp(3 * zeta) * C**2 * Pf(Y / C)
    L2 = sp.expand(sp.series(Lm, e, 0, 3).removeO().coeff(e, 2))
    L2 = sp.expand(L2.subs({cx**2: sp.Rational(1, 2), sx**2: sp.Rational(1, 2)}).subs({cx * sx: 0}))
    L2 = sp.expand(L2.subs(sp.cos(k * x), 0).subs(sp.sin(k * x), 0))
    Es = sp.expand(sp.diff(L2, s) - sp.diff(sp.diff(L2, sp.diff(s, t)), t))
    V(f"[M9-S2] test-matter quadratic action and Euler-Lagrange equation derived (SymPy, P(Y/C) general)  [{time.time()-T0:.0f}s]")
    return dict(Es=Es, syms=(k, cX, n, ps, ze, s, sb, Pf, a))


def matter_audit(cf, tg, ms=(2, 8), cXs=(0, -1), kk=1.0, deltas=(1e-2, 1e-3, 1e-4, 1e-5, 1e-6), mp_deltas=("1e-6", "1e-9", "1e-12"),
                 method="DOP853"):
    from scipy.integrate import solve_ivp
    ME = matter_equation()
    Es = ME["Es"]; k, cX, n, ps, ze, s, sb, Pf, a_f = ME["syms"]
    lamb = lambda e: sp.lambdify(TS, e, "numpy")
    aE = cf["a"]; HE = sp.diff(aE, TS) / aE; ThE = cf["Th"]; GSE = cf["GS"]; f1E = cf["f1"]
    FSE = M8.fs_expr(cf)
    fa, fH, fTh, fG, fF, fb1 = [lamb(e) for e in (aE, HE, ThE, GSE, FSE, -2 * f1E)]
    fZc = lamb(-(1 + 2 * f1E) / ThE); fXi = lamb(-aE**2 * GSE)
    dTh, dG, db1, dZc, dXi = [lamb(sp.diff(e, TS)) for e in (ThE, GSE, -2 * f1E, -(1 + 2 * f1E) / ThE, -aE**2 * GSE)]
    def zrhs(x, y):
        ax = fa(x); return [y[1] / (ax**3 * fG(x)), -ax * fF(x) * kk * kk * y[0]]
    zs = solve_ivp(zrhs, (-20, 20), [1.0, 0.0], method=method, rtol=1e-13, atol=1e-15, dense_output=True)
    def srcs(x):
        z, pi = zs.sol(x); ax = fa(x); G = fG(x); zd = pi / (ax**3 * G)
        zdd = -(3 * fH(x) + dG(x) / G) * zd - fF(x) / G * kk * kk / ax**2 * z
        th = fTh(x); nn = zd / th; nd = zdd / th - zd * dTh(x) / th**2
        b1 = fb1(x); zz = z + b1 * nn; zzd = zd + db1(x) * nn + b1 * nd
        pp = fZc(x) * z + fXi(x) * zd / kk**2
        ppd = dZc(x) * z + fZc(x) * zd + dXi(x) * zd / kk**2 + fXi(x) * zdd / kk**2
        return dict(n=nn, nd=nd, psi=pp, psid=ppd, zeta=zz, zetad=zzd, Phi=nn + ppd, Psi=-zz - fH(x) * pp)
    # metric potentials near t_gamma (mpmath coefficient functions, regular zeta~ from the ODE)
    mp.mp.dps = 50
    lm = lambda e: sp.lambdify(TS, e, "mpmath")
    mTh, mb1, mZc, mXi, mH, mG, mF, ma = [lm(e) for e in (ThE, -2 * f1E, -(1 + 2 * f1E) / ThE, -aE**2 * GSE, HE, GSE, FSE, aE)]
    mdZc, mdXi, mdG = [lm(sp.diff(e, TS)) for e in (-(1 + 2 * f1E) / ThE, -aE**2 * GSE, GSE)]
    pots = {}
    for side in (1, -1):
        for dv in mp_deltas:
            x = tg + side * mp.mpf(dv)
            z, pi = [mp.mpf(float(v)) for v in zs.sol(float(x))]
            ax = ma(x); G = mG(x); zd = pi / (ax**3 * G)
            zdd = -(3 * mH(x) + mdG(x) / G) * zd - mF(x) / G * kk * kk / ax**2 * z
            nn = zd / mTh(x); zz = z + mb1(x) * nn
            pp = mZc(x) * z + mXi(x) * zd / kk**2
            ppd = mdZc(x) * z + mZc(x) * zd + mdXi(x) * zd / kk**2 + mXi(x) * zdd / kk**2
            Phi = nn + ppd; Psi = -zz - mH(x) * pp
            pots[(side, dv)] = dict(Phi=Phi, Psi=Psi, PhiPsi=Phi + Psi, dN=nn)
    def slope(key, side):
        v = [abs(pots[(side, d)][key]) for d in mp_deltas]
        return [float(-mp.log(v[i + 1] / v[i]) / mp.log(mp.mpf(mp_deltas[i + 1]) / mp.mpf(mp_deltas[i]))) for i in range(len(v) - 1)]
    pot_out = {key: dict(order_plus=slope(key, 1), order_minus=slope(key, -1),
                         value_at_1em12=[float(pots[(1, mp_deltas[-1])][key]), float(pots[(-1, mp_deltas[-1])][key])])
               for key in ("Phi", "Psi", "PhiPsi", "dN")}
    pot_out["Phi_residue_times_delta"] = float(pots[(1, mp_deltas[-1])]["Phi"] * mp.mpf(mp_deltas[-1]))
    pot_out["Psi_residue_times_delta"] = float(pots[(1, mp_deltas[-1])]["Psi"] * mp.mpf(mp_deltas[-1]))
    V(f"[M9-S2] Bardeen potentials at t_gamma (k = {kk}): local orders Phi {pot_out['Phi']['order_plus']}, Psi {pot_out['Psi']['order_plus']}, "
      f"Phi+Psi {pot_out['PhiPsi']['order_plus']} (Weyl tensor E_ij ~ d_i d_j (Phi + Psi)); residues Phi {pot_out['Phi_residue_times_delta']:+.6e}, "
      f"Psi {pot_out['Psi_residue_times_delta']:+.6e}")
    # test k-essence P = Y^m: comoving density contrast Delta = (rho_Y dY^ - rho' ds/s')/rho
    res = {}
    Yv = sp.Symbol("Y", positive=True)
    tsym = t
    for m in ms:
        for cx_ in cXs:
            E = Es.subs(Pf, sp.Lambda(Yv, Yv**m)).doit().subs(cX, cx_).subs(k, kk)
            sdot = a_f**sp.Rational(-3, 2 * m - 1)
            E = E.subs({sp.diff(sb, tsym, 2): sp.diff(sdot, tsym), sp.diff(sb, tsym): sdot}).doit()
            E = sp.expand(E.subs(a_f, aE.subs(TS, tsym)).doit())
            ss = sp.symbols("S0 S1 S2"); src = sp.symbols("n0 n1 p0 z0 z1")
            E2 = E.subs({sp.diff(s, tsym, 2): ss[2], sp.diff(s, tsym): ss[1], s: ss[0], sp.diff(n, tsym): src[1], n: src[0], ps: src[2],
                         sp.diff(ze, tsym): src[4], ze: src[3]})
            c2 = sp.lambdify(tsym, E2.coeff(ss[2]), "numpy"); c1 = sp.lambdify(tsym, E2.coeff(ss[1]), "numpy"); c0 = sp.lambdify(tsym, E2.coeff(ss[0]), "numpy")
            cs = [sp.lambdify(tsym, E2.coeff(q), "numpy") for q in src]
            def rhs(x, y):
                S_ = srcs(x)
                S = sum(c(x) * v for c, v in zip(cs, (S_["n"], S_["nd"], S_["psi"], S_["zeta"], S_["zetad"])))
                return [y[1], -(c1(x) * y[1] + c0(x) * y[0] + S) / c2(x)]
            sb_d = lambda x: fa(x)**(-3 / (2 * m - 1))
            rows = {}
            for d in deltas:
                sol = solve_ivp(rhs, (-20, float(tg) - d), [0.0, 0.0], method=method, rtol=1e-12, atol=1e-16)
                x = float(tg) - d; sv, sd = sol.y[:, -1]
                S_ = srcs(x)
                sdo = sb_d(x); sdd = (sb_d(x + 1e-7) - sb_d(x - 1e-7)) / 2e-7
                Yb = sdo**2; rho = (2 * m - 1) * Yb**m; rhoY = m * (2 * m - 1) * Yb**(m - 1)
                dYh = 2 * sdo * sd - 2 * sdo**2 * (1 + cx_) * S_["n"]
                Delta = (rhoY * dYh - rhoY * 2 * sdo * sdd * sv / sdo) / rho
                rows[f"{d:.0e}"] = dict(Delta=float(Delta), Delta_times_delta=float(Delta * d))
            dd = sorted(rows, key=lambda q: -float(q))
            order = [-math.log(abs(rows[dd[i + 1]]["Delta"] / rows[dd[i]]["Delta"])) / math.log(float(dd[i + 1]) / float(dd[i])) for i in range(len(dd) - 1)]
            res[f"m={m},c_X={cx_}"] = dict(m=m, w=1 / (2 * m - 1), c_X=cx_, rows=rows, local_order=order,
                                         verdict="DIVERGENT (simple pole)" if order[-1] > 0.5 else "REGULAR")
            V(f"[M9-S2] test k-essence P = Y^{m} (w = {1/(2*m-1):.4f}), c_X = {cx_}: Delta(t_g - d) local order {order[-1]:+.4f}, "
              f"Delta*d -> {rows[dd[-1]]['Delta_times_delta']:+.4e}, Delta(1e-6) = {rows[dd[-1]]['Delta']:+.4e}  => {res[f'm={m},c_X={cx_}']['verdict']}")
    return dict(potentials=pot_out, matter=res, weyl_identity=weyl_pole_identity(cf), bardeen=bardeen_symbolic())
