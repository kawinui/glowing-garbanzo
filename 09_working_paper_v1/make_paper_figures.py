#!/usr/bin/env python3
"""
make_paper_figures.py — Milestone v1.0, Module 2: publication figures (PDF vector + PNG 300 dpi) for Working Paper v1.0.

Data policy: every plotted number comes from v1_master_metrics.json (registry) or from the ARRAYS stored in M6..M11_results.json
(spectra, profiles, tables).  Where a smooth curve is richer than the stored summary (the c_s^2(t,k) maps of Fig. 3a and the plug-in
trajectories of Fig. 5a) the light closed-form / single-trajectory routines of M11 are evaluated on the figure grid only (seconds); the
20-cycle stress test and the 50-digit finite-difference checks are NOT re-run.  Each figure is generated inside a warnings guard: a
RuntimeWarning, a layout warning or a non-finite plotted value aborts the build.
Usage: python make_paper_figures.py [--only fig3,fig5]
"""
import argparse
import importlib.util
import json
import math
import sys
import time
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
D8 = ROOT / "08_phase3b_deep_dives"
RES = D8 / "results"
FIG = HERE / "figures"

# Okabe-Ito colour-blind-safe palette
C = dict(black="#000000", orange="#E69F00", sky="#56B4E9", green="#009E73", yellow="#F0E442", blue="#0072B2", verm="#D55E00", purple="#CC79A7", grey="#7F7F7F")
MARK = dict(lqc=C["verm"], dhost=C["blue"], cusc=C["orange"], b1k=C["green"])

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"], "mathtext.fontset": "stix",
    "font.size": 7.5, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 6.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "lines.linewidth": 1.1, "figure.dpi": 100, "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.spines.top": True, "axes.spines.right": True, "legend.frameon": False, "figure.constrained_layout.use": True,
})

MET = json.loads((HERE / "v1_master_metrics.json").read_text())
M = MET["metrics"]
TAB = MET["tables"]


def J(n):
    return json.loads((RES / f"M{n}_results.json").read_text())


def g(o, path):
    parts = path.split("/")
    i = 0
    while i < len(parts):
        if isinstance(o, list):
            o = o[int(parts[i])]; i += 1; continue
        for j in range(i + 1, len(parts) + 1):
            k = "/".join(parts[i:j])
            if k in o:
                o = o[k]; i = j; break
        else:
            raise KeyError(path)
    return o


def fin(*arrs, name=""):
    for a in arrs:
        a = np.asarray(a, dtype=float)
        assert np.all(np.isfinite(a)), f"non-finite plotted data in {name}"


def tag(ax, s, x=0.02, y=0.97):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top", ha="left")


def sci(x, d=2):
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x)))); m = x / 10**e
    return rf"{m:.{d}f}\times10^{{{e}}}"


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf"); fig.savefig(FIG / f"{name}.png", dpi=300)
    plt.close(fig)
    for ext in ("pdf", "png"):
        f = FIG / f"{name}.{ext}"
        assert f.exists() and f.stat().st_size > 20_000, f"{f} missing or smaller than 20 kB ({f.stat().st_size if f.exists() else 0})"
    return name


# ====================================================================================================================== Fig. 1
def fig1():
    m7 = J(7)
    fig = plt.figure(figsize=(7.0, 3.1))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0])
    ax = fig.add_subplot(gs[0]); axb = fig.add_subplot(gs[1])
    gam = "0.2375"
    cols = {"BG-1": C["blue"], "BG-2": C["green"], "BG-3": C["verm"]}
    labs = {"BG-1": r"BG-1 (radiation, $q\!=\!1/3$)", "BG-2": r"BG-2 ($q\!=\!1/5$)", "BG-3": r"BG-3 (ekpyrotic $c\!=\!4\to$ rad.)"}
    for b in ("BG-1", "BG-2", "BG-3"):
        d = m7["part1"][b]; s = d["summary"]
        x = np.array(d["x"]); n = np.array(d["n"])
        Cn = s["lqc"][gam]["OmGW_h2_exact"] / s["I3"]
        assert abs(np.trapezoid(x**4 * n, np.log(x)) / s["I3"] - 1) < 1e-6          # normalisation check: Omega = C * int x^4 n dln x
        y = Cn * x**4 * n
        fin(x, y, name="fig1a")
        ax.loglog(x, y, color=cols[b], label=labs[b])
        ax.plot(s["x_peak"], Cn * s["x_peak"]**4 * np.interp(s["x_peak"], x, n), "o", color=cols[b], ms=3.5, mfc="white", zorder=5)
    # sharp cut-off of M6: n = n_IR/x^2 (n(x_c) = 1) for x < x_c
    p4 = m7["part4"]["entropy"]["BG-1"]["sharp"]
    nIR, xc = p4["IR_nx2"], math.sqrt(p4["IR_nx2"] / p4["n_at_cut"])
    I3s = nIR * xc**2 / 2
    assert abs(m7["part1"]["BG-1"]["summary"]["I3"] / I3s / M["m7.BG-1.exact_over_sharp"] - 1) < 1e-6      # sharp-cutoff I3 reproduces the stored ratio
    C1 = m7["part1"]["BG-1"]["summary"]["lqc"][gam]["OmGW_h2_exact"] / m7["part1"]["BG-1"]["summary"]["I3"]
    xs = np.geomspace(1e-4, xc, 80)
    ax.loglog(xs, C1 * xs**4 * nIR / xs**2, "--", color=C["black"], lw=0.9, label=r"sharp cut-off (M6), $x_c\!=\!1/2$")
    ax.plot([xc, xc], [C1 * xc**4 * nIR / xc**2, 1e-300], "--", color=C["black"], lw=0.9) if False else None
    ax.axhline(M["obs.OmGW_bbn"], color=C["grey"], ls=":", lw=1.0)
    ax.text(1.5e-4, M["obs.OmGW_bbn"] / 1.5, "BBN bound:\n" + rf"$\Omega_{{\rm GW}}h^2\leq{sci(M['obs.OmGW_bbn'], 3)}$", fontsize=6.3, color=C["grey"], va="top", ha="left")
    # Stokes tail of BG-1: n ~ exp(-kappa x), kappa = 4 sqrt(pi) Gamma(3/4)/Gamma(1/4) (exact)
    d1 = m7["part1"]["BG-1"]; x1 = np.array(d1["x"]); n1 = np.array(d1["n"])
    kap = M["m7.BG-1.stokes_kappa"]
    sel = (x1 > 8) & (x1 < 20)
    slope = np.polyfit(x1[sel], np.log(n1[sel]), 1)[0]
    assert abs(slope / (-kap) - 1) < 0.03, (slope, kap)            # measured exponential tail agrees with the closed-form Stokes constant
    xt = np.linspace(7, 30, 40); x0 = 10.0
    ax.loglog(xt, C1 * x0**4 * np.interp(x0, x1, n1) * (xt / x0)**4 * np.exp(-kap * (xt - x0)), ":", color=C["blue"], lw=1.0)
    ax.annotate(rf"Stokes tail $e^{{-\kappa x}}$," + "\n" + rf"$\kappa={kap:.3f}$ (exact)", xy=(10.0, 2e-10), xytext=(0.5, 3e-11), fontsize=6.3, color=C["blue"], ha="center", va="center",
                arrowprops=dict(arrowstyle="->", color=C["blue"], lw=0.6))
    ax.set_xlim(1e-4, 30); ax.set_ylim(1e-12, 2e-3)
    ax.set_xlabel(r"$x=k/k_B$"); ax.set_ylabel(r"$d\Omega_{\rm GW}/d\ln k\;h^2$ at $\gamma=0.2375$")
    hp = plt.Line2D([], [], marker="o", ls="", mfc="white", mec="k", ms=3.5)
    hs, ls_ = ax.get_legend_handles_labels()
    ax.legend(hs + [hp], ls_ + [r"open circles: $x_{\rm peak}$ of $x^4n$ (" + ", ".join(rf"{b[-1]}: {M[f'm7.{b}.x_peak']:.2f}" for b in cols) + ")"],
              loc="upper left", bbox_to_anchor=(0.0, 0.945), fontsize=6.2)
    tag(ax, "(a)", y=0.99, x=0.01)
    # ---- (b) back-reaction map
    br = m7["part2"]["backreaction"]
    import re
    pts = []
    for k, v in br.items():
        if "|" in k:
            continue
        e = float(k)
        if v["status"] == "CONVERGED":
            r_, st = v["rGW0_final"], "conv"
        else:
            r_ = float(re.search(r"r_GW\(0\) -> ([\d.e+-]+)", v["status"]).group(1)) if "DIVERGED" in v["status"] else v["iterations"][-1]["rGW0"] if v.get("iterations") else float("nan")
            st = "div" if "DIVERGED" in v["status"] else "nc"
        pts.append((e, abs(r_), st))
    pts.sort()
    fin([p[1] for p in pts], name="fig1b")
    axb.axvspan(1e-17, 0.5, color=C["green"], alpha=0.10, lw=0); axb.axvspan(0.5, 1.5, color=C["yellow"], alpha=0.25, lw=0); axb.axvspan(1.5, 1e3, color=C["verm"], alpha=0.10, lw=0)
    for e, r_, st in pts:
        axb.plot(e, r_, {"conv": "o", "nc": "s", "div": "X"}[st], color={"conv": C["green"], "nc": C["orange"], "div": C["verm"]}[st], ms=4.2, mec="k", mew=0.3)
    axb.set_xscale("log"); axb.set_yscale("log")
    Mgev = M["conv.M_GeV"]
    for EB, lab in ((1e15, "10^{15}"), (1e17, "10^{17}")):
        eps = (EB / Mgev)**4 / 3
        axb.axvline(eps, color=C["blue"], lw=0.8, ls="--")
        axb.text(eps * 1.3, 3e-20, rf"$E_B\!=\!{lab}$ GeV", rotation=90, fontsize=6, color=C["blue"], va="bottom")
    for gm, c_ in (("0.2375", C["verm"]), ("0.274", C["purple"])):
        e = M[f"m7.lqc.eps.{gm}"]
        axb.axvline(e, color=c_, lw=1.1)
    axb.text(M["m7.lqc.eps.0.274"] * 0.8, 3e-20, r"LQC $\gamma\!=\!0.274,\,0.2375$:" + f"\n$\\epsilon={M['m7.lqc.eps.0.274']:.1f},\\,{M['m7.lqc.eps.0.2375']:.1f}$", fontsize=6, color=C["verm"], ha="right", va="bottom")
    axb.text(1e-10, 3e3, r"converged ($\epsilon\leq0.5$)", fontsize=6.5, color=C["green"], ha="center")
    axb.text(1e-10, 1e-8, "sub-Planckian EFT regime:\n" + r"$E_B\lesssim10^{17}$ GeV, $\epsilon\lesssim10^{-6}$", fontsize=6.3, color=C["blue"], ha="center", va="center")
    axb.text(0.55, 3e3, "not conv.", fontsize=6.0, color=C["orange"], ha="left", va="center") if False else None
    axb.text(2.2, 3e-9, "Picard runaway", fontsize=6.5, color=C["verm"], rotation=90, va="bottom")
    axb.set_xlim(1e-17, 1e3); axb.set_ylim(1e-21, 1e15)
    axb.set_xlabel(r"back-reaction strength $\epsilon=H_{\rm cl}^2/M^2=(E_B/M)^4/3$"); axb.set_ylabel(r"$|r_{\rm GW}(0)|$ after Picard iteration")
    h = [plt.Line2D([], [], marker="o", ls="", color=C["green"], mec="k", mew=0.3, ms=4), plt.Line2D([], [], marker="s", ls="", color=C["orange"], mec="k", mew=0.3, ms=4),
         plt.Line2D([], [], marker="X", ls="", color=C["verm"], mec="k", mew=0.3, ms=4)]
    axb.legend(h, ["converged", "not converged", "diverged"], loc="upper left", bbox_to_anchor=(0.0, 0.93))
    tag(axb, "(b)", x=0.01, y=0.99)
    return save(fig, "fig1_lqc_gw_and_backreaction")


# ====================================================================================================================== Fig. 2
def fig2():
    m8, m9, m11 = J(8), J(9), J(11)
    fig, (ax, axb) = plt.subplots(1, 2, figsize=(7.0, 3.1), gridspec_kw=dict(width_ratios=[1.1, 1.0]))
    # ---- (a) residuals
    ty, tx = m9["part1"]["tuning"]["Y"], m9["part1"]["tuning"]["X"]
    cub = [("minimal", M["m8.cubic_residual_minimal"]), (r"$+P_{XXX}$ (tuned)", M["m8.cubic_residual_tuned"])]
    ax.plot([0, 1], [c[1] for c in cub], "o-", color=C["blue"], label=r"$S^{(3)}$ (M8)", ms=4)
    q_lab = ["IBP only", r"$+P_{XXXX}$", r"$+f_{XXXX}$", r"$+Q_{XXXX}$"]
    keys = ["IBP only [Q1,Q2,Q3]", "p4 [Q1,Q2,Q3]", "p4+f4 [Q1,Q2,Q3]", "p4+f4+q4(*) [Q1,Q2,Q3]"]
    ys = [ty[k]["residual"] for k in keys]; xs_ = [ty2[k]["residual"] for ty2 in (tx,) for k in keys]
    fin(ys, xs_, [c[1] for c in cub], name="fig2a")
    xq = np.arange(2.3, 2.3 + 4)
    ax.plot(xq, ys, "s-", color=C["verm"], label=r"$S^{(4)}$, $\zeta_n$ basis", ms=3.8)
    ax.plot(xq, xs_, "D-", color=C["orange"], label=r"$S^{(4)}$, cubic-consistent basis", ms=3.8)
    ax.axhline(M["m9.quartic_floor"], color=C["verm"], ls="--", lw=0.9)
    ax.text(5.45, M["m9.quartic_floor"] * 0.4, rf"quartic floor ${sci(M['m9.quartic_floor'], 1)}$", fontsize=6.3, color=C["verm"], va="top", ha="right")
    ax.annotate(rf"${sci(M['m8.cubic_residual_tuned'], 1)}$", xy=(1, M["m8.cubic_residual_tuned"]), xytext=(0.62, 1e-35), fontsize=6.3, color=C["blue"], arrowprops=dict(arrowstyle="-", lw=0.5, color=C["blue"]))
    ax.set_yscale("log"); ax.set_ylim(1e-55, 3.0)
    ax.set_xticks([0, 1] + list(xq)); ax.set_xticklabels([c[0] for c in cub] + q_lab, rotation=28, ha="right")
    ax.set_ylabel(r"relative residual after IBP at $t_\gamma$ (3 shapes)")
    ax.text(0.98, 0.03, "all functions open for $S^{(4)}$:\n" + r"single shape $Q_1$ reaches " + rf"${sci(M['m9.quartic_Q1_single_allfun_Y'], 0)}$," + "\nthe 3-shape set does not", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.0)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.55), ncol=1)
    tag(ax, "(a)", x=0.01, y=0.99)
    # ---- (b) local scaling near the singular time / regular point
    qs = [("$\\Phi$", M["m9.pot.Phi.order"], C["blue"]), ("$\\Psi$", M["m9.pot.Psi.order"], C["blue"]), (r"$\Phi\!+\!\Psi$ (Weyl)", M["m9.pot.PhiPsi.order"], C["green"]),
          (r"$\Delta$, min. $C\!=\!1$", M["m9.matter.min_w13.order"], C["verm"]), (r"$\Delta$, $C\!=\!e^{-(X+1)}$", M["m9.matter.X_w13.order"], C["orange"]),
          (r"$\Delta$, cuscuton (M11)", abs(M["m11.matter.w13.order_t0"]), C["green"])]
    fin([q[1] for q in qs], name="fig2b")
    yy = np.arange(len(qs))[::-1]
    axb.barh(yy, [q[1] for q in qs], color=[q[2] for q in qs], edgecolor="k", lw=0.4, height=0.62)
    axb.set_yticks(yy); axb.set_yticklabels([q[0] for q in qs])
    axb.axvline(1.0, color=C["black"], ls=":", lw=0.8)
    axb.text(1.03, yy[2], r"$p=1$:" + "\nsimple pole", fontsize=6.3, va="center")
    for yv, q in zip(yy, qs):
        axb.text(max(q[1], 0) + 0.03, yv, f"{q[1]:.1e}" if q[1] < 0.01 else f"{q[1]:.3f}", va="center", fontsize=6.3)
    axb.set_xlim(0, 1.45)
    axb.set_xlabel(r"local order $d\ln|f|/d\ln|t-t_*|$ ($-1\Leftrightarrow$ pole; $\sim0\Leftrightarrow$ regular)".replace(r"-1\Leftrightarrow", r"{\rm pole}\Leftrightarrow") if False else r"order of the pole of $f$ at $t_*$ ($|f|\propto|t-t_*|^{-p}$)" + "\n" + rf"$t_*=t_\gamma\simeq{M['m8.t_gamma']:.4f}$ (DHOST), $t_*=0$ (cuscuton)", fontsize=7)
    tag(axb, "(b)", x=0.01, y=0.99)
    return save(fig, "fig2_dhost_quartic_obstruction")


# ====================================================================================================================== Fig. 3
def _load_m11():
    spec = importlib.util.spec_from_file_location("m11", str(D8 / "M11_OH10_subluminal_cuscuton_escape_audit.py"))
    mod = importlib.util.module_from_spec(spec); sys.modules["m11"] = mod
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        spec.loader.exec_module(mod)
    return mod


def cs2_grid(M11, QB, B, tv, ks):
    s = QB["syms"]
    syms = [s[k_] for k_ in ("H", "q", "W", "C2", "m", "Wdot", "C2dot", "mdot", "P", "Pdot", "Kap", "PfX", "PfXdot")]
    import sympy as sp
    fG = sp.lambdify(syms, QB["GS"], "numpy"); fF = sp.lambdify(syms, QB["FS"], "numpy")
    TS = M11.TS
    L = lambda e: B.lamb(e)
    one = np.ones_like(tv); z = np.zeros_like(tv)
    h = L(B.H)(tv) * one; W = L(B.W)(tv) * one; Wd = L(sp.diff(B.W, TS))(tv) * one; m = L(B.mu2)(tv) * one; md = L(sp.diff(B.mu2, TS))(tv) * one
    c2 = L(B.c2)(tv) * one; c2d = L(sp.diff(B.c2, TS))(tv) * one; Kap = L(B.Kap)(tv) * one
    a = np.asarray(B.mod.a(np.asarray(tv, float)), dtype=np.longdouble)
    G = np.empty((len(tv), len(ks)), dtype=np.longdouble); F = np.empty_like(G)
    for j, kq in enumerate(ks):
        args = [h, kq / a, W, c2, m, Wd, c2d, md, one, z, Kap, z, z]
        G[:, j] = fG(*args); F[:, j] = fF(*args)
    return np.asarray(F / G, dtype=float), np.asarray(G, dtype=float), np.asarray(F, dtype=float)


def fig3():
    import sympy as sp
    M11 = _load_m11()
    QB = M11._cached("b1k_quad_generic.pkl", lambda: M11.b1_quadratic(True))
    Bc = M11.B1KBackground(dict(cmin=sp.Integer(1), tau_c=sp.Integer(2), K0=sp.Integer(0), tau_k=sp.Rational(3, 2)))     # canonical cuscuton limit (M10)
    Bk = M11.B1KBackground()
    # cross-check of the machinery against the stored M10 scan (8001 x 121, |t| <= 20): maximum of c_s^2 and G_S, F_S minima
    tv20 = np.linspace(-20, 20, 8001).astype(np.longdouble); ks = np.geomspace(1e-4, 1e2, 121).astype(np.longdouble)
    cs20, G20, F20 = cs2_grid(M11, QB, Bc, tv20, ks)
    assert abs(cs20.max() / M["m10.s2.cs2_max"] - 1) < 1e-6 and abs(cs20.min() / M["m10.s2.cs2_min"] - 1) < 1e-6, (cs20.max(), M["m10.s2.cs2_max"])
    assert abs(G20.min() / M["m10.s2.GS_min"] - 1) < 1e-6 and abs(F20.min() / M["m10.s2.FS_min"] - 1) < 1e-6
    tv = np.linspace(-6, 6, 241).astype(np.longdouble); kk = np.geomspace(1e-4, 1e2, 161).astype(np.longdouble)
    csC, _, _ = cs2_grid(M11, QB, Bc, tv, kk); csK, _, _ = cs2_grid(M11, QB, Bk, tv, kk)
    fin(csC, csK, name="fig3a")
    assert csK.max() < 1.0 and csK.min() > 0.0 and csC.max() > 1.0
    fig = plt.figure(figsize=(7.0, 6.1))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.95], width_ratios=[1.0, 1.35])
    top = gs[0, :].subgridspec(1, 3, width_ratios=[1, 1, 0.045])
    norm = TwoSlopeNorm(vmin=0.09, vcenter=1.0, vmax=3.2)
    tf = np.asarray(tv, float); kf = np.asarray(kk, float)
    axes = []
    for i, (cs, ttl) in enumerate(((csC, rf"canonical cuscuton (M10): ${M['m10.s2.cs2_min']:.3f}\leq c_s^2\leq{M['m10.s2.cs2_max']:.3f}$"),
                                   (csK, rf"B1+K (M11): ${M['m11.s21x.cs2_min']:.3f}\leq c_s^2<1$"))):
        ax = fig.add_subplot(top[0, i]); axes.append(ax)
        im = ax.pcolormesh(tf, kf, cs.T, cmap="PuOr", norm=norm, shading="auto", rasterized=True)
        sel = np.abs(tf) <= 4.0                                          # c_s^2 = 1 contour only where it is not round-off in the GR tail
        ax.contour(tf[sel], kf, cs[sel].T, levels=[1.0], colors="k", linewidths=0.9)
        ax.set_yscale("log"); ax.set_xlabel(r"$t/t_B$"); ax.set_title(ttl, fontsize=6.8)
        if i == 0:
            ax.set_ylabel(r"$k/k_B$")
        tag(ax, "(a)" if i == 0 else "", x=0.02, y=0.97)
    cax = fig.add_subplot(top[0, 2]); cb = fig.colorbar(im, cax=cax); cb.set_label(r"$c_s^2$"); cb.ax.axhline(1.0, color="k", lw=0.8)
    axes[1].set_yticklabels([])
    # ---- (b-i) no-go bounds and escapes
    ax = fig.add_subplot(gs[1, 0])
    bound = M["m11.B1.bound"]
    ax.axhline(1.0, color=C["black"], lw=0.8); ax.text(0.02, 1.03, "luminal", transform=ax.get_yaxis_transform(), fontsize=6.3, va="bottom")
    ax.axhline(bound, color=C["verm"], ls="--", lw=1.0); ax.text(5.75, bound * 0.97, rf"strict B1: $c_s^2(\infty)\geq1+2\sqrt{{2}}/3={bound:.3f}$", fontsize=6.3, color=C["verm"], ha="right", va="top")
    cs = TAB["cross_scan"]; bgs = cs["backgrounds"]
    for i, (sd, v) in enumerate(bgs.items()):
        ax.plot(i + 1, v["min_cs2_UV_healthy"], "o", color=C["orange"], ms=5, mec="k", mew=0.4)
        ax.text(i + 1, v["min_cs2_UV_healthy"] * 1.05, f"{v['n_healthy']}/{v['n']}", ha="center", va="bottom", fontsize=6.0)
    ax.text(2.5, 3.6, rf"B2 ($f_X\!\neq\!0$): min. $c_s^2(\infty)$ over healthy points per background" + "\n" + rf"min. {M['m11.cross.min_cs2_UV_healthy']:.3f}; healthy+subluminal: {int(M['m11.cross.n_healthy_subluminal'])} of {int(M['m11.cross.n_points'])}", fontsize=6.3, ha="center", va="bottom", color=C["orange"])
    ax.plot([5.2], [M["m11.s21x.cs2_max_bounce"]], "s", color=C["green"], ms=5, mec="k", mew=0.4)
    ax.annotate(rf"B1+K: $\max c_s^2={M['m11.s21x.cs2_max_bounce']:.5f}$" + "\n" + r"($|t|\leq6$, all $k$; $c_s^2<1$ everywhere)", xy=(5.2, M["m11.s21x.cs2_max_bounce"]), xytext=(4.7, 0.5), fontsize=6.3, color=C["green"], ha="center", arrowprops=dict(arrowstyle="-", lw=0.5, color=C["green"]))
    ax.set_xlim(0.4, 5.8); ax.set_ylim(0.3, 6.0); ax.set_yscale("log"); ax.set_yticks([0.5, 1, 2, 3, 5]); ax.set_yticklabels(["0.5", "1", "2", "3", "5"]); ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks([1, 2, 3, 4, 5.2]); ax.set_xticklabels(["bg 1", "bg 2", "bg 3", "bg 4", "B1+K"])
    ax.set_ylabel(r"$c_s^2(k\to\infty)$ at $H=0$"); ax.set_xlabel("exact-jet background (120 digits)")
    tag(ax, "(b-i)", x=0.01, y=0.99)
    # ---- (b-ii) window map: 3x3 tiles (tau_c, tau_k), each c_min x K0
    sub = gs[1, 1].subgridspec(3, 3)
    rows = TAB["window_B1K"]
    tcs = sorted({r["tau_c"] for r in rows}); tks = sorted({r["tau_k"] for r in rows}); cms = sorted({r["cmin"] for r in rows}); K0s = sorted({r["K0"] for r in rows})
    for i, tc in enumerate(tcs):
        for j, tk in enumerate(tks):
            a2 = fig.add_subplot(sub[i, j]); Z = np.zeros((len(K0s), len(cms)))
            for r in rows:
                if r["tau_c"] == tc and r["tau_k"] == tk:
                    Z[K0s.index(r["K0"]), cms.index(r["cmin"])] = 1.0 if r["pass_all"] else 0.0
            a2.pcolormesh(np.arange(len(cms) + 1), np.arange(len(K0s) + 1), Z, cmap=matplotlib.colors.ListedColormap([C["verm"], C["green"]]), vmin=0, vmax=1, edgecolor="w", linewidth=0.6)
            a2.set_xticks(np.arange(len(cms)) + 0.5); a2.set_yticks(np.arange(len(K0s)) + 0.5)
            a2.set_xticklabels([f"{c:g}" for c in cms] if i == 2 else []); a2.set_yticklabels([f"{k:g}" for k in K0s] if j == 0 else [])
            a2.tick_params(length=1.5, labelsize=5.8)
            if i == 0:
                a2.set_title(rf"$\tau_k={tk:g}$", fontsize=6.3, pad=2)
            if j == 2:
                a2.yaxis.set_label_position("right"); a2.set_ylabel(rf"$\tau_c={tc:g}$", fontsize=6.3, rotation=270, labelpad=7)
            if i == 2 and j == 1:
                a2.set_xlabel(r"$c_{\min}$ (columns), $K_0$ (rows)", fontsize=6.3)
            if i == 0 and j == 0:
                tag(a2, "(b-ii)", x=-0.05, y=1.55)
    fig.text(0.985, 0.495, rf"B1+K window: {int(M['m11.win_pass'])}/{int(M['m11.win_total'])} configurations pass (green), fail (orange)", ha="right", va="bottom", fontsize=6.3, color=C["green"])
    return save(fig, "fig3_cuscuton_subluminal_escape")


# ====================================================================================================================== Fig. 4
def fig4():
    m8, m9, m10, m11 = J(8), J(9), J(10), J(11)
    fig = plt.figure(figsize=(7.0, 3.3))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.0])
    ax = fig.add_subplot(gs[0]); axb = fig.add_subplot(gs[1])
    EB = "1e+16"
    t8 = np.array(m8["part3"]["tuned"]["t"])[::5]; l8 = np.array(m8["part3"]["tuned"]["EB"][EB]["lam_t"])
    assert len(t8) == len(l8)
    t9 = np.array(m9["part1"]["lambda4"]["t"])[::4]; l9 = np.array(m9["part1"]["lambda4"]["EB"][EB]["lam_t"])
    assert len(t9) == len(l9)
    fin(t8, l8, t9, l9, name="fig4a")
    ax.plot(t8, l8, color=MARK["dhost"], label=r"tuned DHOST Ia, $\Lambda^{(3)}$ (M8)")
    ax.plot(t9, l9, color=MARK["dhost"], ls="--", label=r"tuned DHOST Ia, $\Lambda^{(4)}$ (M9)")
    for J_, tg, c_, lab in ((m10, "m10", MARK["cusc"], "canonical cuscuton (M10)"), (m11, "m11", MARK["b1k"], "B1+K (M11)")):
        r = J_["part2"]["strong_coupling"]["EB"][EB]
        tp = np.array(r["profile_t"]); a3 = np.array(r["L3_profile"]); a4 = np.array(r["L4_profile"]); aH = np.array(r["absH_profile"])
        fin(tp, a3, a4, name="fig4a-prof")
        ax.plot(tp, a3, "o-", color=c_, ms=2.8, label=rf"{lab}, $\Lambda^{{(3)}}$")
        ax.plot(tp, a4, "s--", color=c_, ms=2.6, mfc="white", label=rf"{lab}, $\Lambda^{{(4)}}$")
    r11 = m11["part2"]["strong_coupling"]["EB"][EB]
    ax.plot(np.array(r11["profile_t"]), 10 * np.array(r11["absH_profile"]), color=C["grey"], ls=":", lw=1.0, label=r"$10|H(t)|/H_B$")
    ax.axhline(10, color=C["black"], lw=0.8, ls="-"); ax.text(-9.9, 10.5, r"$10H_B$", fontsize=6.3, va="bottom")
    ax.set_yscale("log"); ax.set_xlim(-10, 10); ax.set_ylim(1e-1, 2e3)
    ax.set_xlabel(r"$t/t_B$"); ax.set_ylabel(r"$\Lambda_{\rm sc}(t)/H_B$ at $E_B=10^{16}$ GeV")
    ax.legend(loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.0), columnspacing=0.8, handlelength=1.6, fontsize=5.6)
    tag(ax, "(a)", x=0.01, y=0.99) if False else ax.text(0.99, 0.015, "(a)", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right")
    # ---- (b) E_B window
    Ebs = sorted(float(k) for k in m11["part2"]["strong_coupling"]["EB"])
    xs = np.array(Ebs)
    for J_, c_, lab in ((m10, MARK["cusc"], "canonical cuscuton"), (m11, MARK["b1k"], "B1+K")):
        Lm = np.array([J_["part2"]["strong_coupling"]["EB"][f"{e:.0e}".replace("e+0", "e+")]["Lambda_min_GeV"] for e in Ebs])
        fin(Lm, name="fig4b")
        axb.loglog(xs, Lm, "o-", color=c_, ms=3, label=rf"$\Lambda_{{\min}}(E_B)$, {lab}")
    Tb = np.array([m11["part2"]["strong_coupling"]["EB"][f"{e:.0e}".replace("e+0", "e+")]["T_b_GeV"] for e in Ebs])
    axb.loglog(xs, Tb, "-", color=C["black"], lw=1.0, label=r"hot-bounce temperature $T_b(E_B)$")
    Eg = np.array(sorted(float(k) for k in m9["m8_inputs"]["T_rh_max"]))
    Tr = np.array([m9["m8_inputs"]["T_rh_max"][k] for k in sorted(m9["m8_inputs"]["T_rh_max"], key=float)])
    axb.loglog(Eg, Tr, "^-", color=MARK["dhost"], ms=3, lw=0.8, label=r"$T_{\rm rh,max}$ tuned DHOST (M8/M9)")
    axb.axhline(M["obs.T_EW.val"], color=C["purple"], ls=":", lw=1.0); axb.text(1.4e11, M["obs.T_EW.val"] / 1.25, rf"$T_c^{{\rm EW}}={M['obs.T_EW.val']:.1f}$ GeV", fontsize=6.3, color=C["purple"], va="top")
    vpta = M["obs.v_PTA"]
    axb.axhline(vpta, color=C["grey"], ls="-.", lw=0.9); axb.text(1.4e11, vpta / 1.25, rf"$v_{{\rm PTA,max}}={sci(vpta, 2)}$ GeV", fontsize=6.3, color=C["grey"], va="top")
    for lab, e, c_ in ((r"M8/M9", M["m8.EBmax_bounce_region"], MARK["dhost"]), ("M10", M["m10.sc.EBmax3"], MARK["cusc"]), ("M11", M["m11.sc.EBmax3"], MARK["b1k"])):
        axb.axvline(e, color=c_, lw=0.9, ls="--")
    axb.text(M["m8.EBmax_bounce_region"] * 0.93, 4e3, r"$E_{B,\max}^{(3)}$: M8/M9 $" + sci(M['m8.EBmax_bounce_region'], 3) + "$", rotation=90, fontsize=5.8, color=MARK["dhost"], ha="right", va="bottom")
    axb.text(M["m11.sc.EBmax3"] * 1.07, 4e3, "M10 $" + sci(M['m10.sc.EBmax3'], 3) + "$ / M11 $" + sci(M['m11.sc.EBmax3'], 3) + "$", rotation=90, fontsize=5.8, color=MARK["b1k"], ha="left", va="bottom")
    axb.set_xlabel(r"$E_B$ [GeV]"); axb.set_ylabel(r"temperature [GeV]")
    axb.set_xlim(1e11, 1e17 * 1.2); axb.set_ylim(2e1, 3e17)
    axb.legend(loc="upper left", fontsize=5.8, bbox_to_anchor=(0.0, 1.0))
    axb.text(0.985, 0.03, "(b)", transform=axb.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")
    axb.text(0.30, 0.36, "cold bounce:\n" + r"$T_{\rm rh}\leq\Lambda_{\min}$" + "\n(delayed reheating)", transform=axb.transAxes, fontsize=6.3, ha="center")
    return save(fig, "fig4_strong_coupling_eb_window")


# ====================================================================================================================== Fig. 5
def _trajectory(M11, PI, **kw):
    """one DOP853 plug-in trajectory with its dense diagnostics (phi_c-dot and the Friedmann constraint)."""
    import scipy.integrate as si
    rec = {}
    orig = si.solve_ivp

    def spy(*a, **k):
        s = orig(*a, **k); rec["sol"] = s; return s
    si.solve_ivp = spy
    try:
        d = PI.run(**kw)
    finally:
        si.solve_ivp = orig
    s = rec["sol"]
    om = [kw.get("Om_r", 0.0), kw.get("Om_s", 0.0), kw.get("Om_m", 0.0), kw.get("Om_sig", 0.0)]
    H0b = PI.Hb(-PI.Tm); rho0 = 3 * H0b**2
    fl = [om[0] * rho0, om[1] * rho0, om[2] * rho0, om[3] * rho0]
    PI._vg = d["phc0"] + PI.Tm
    pdot, cons, tt = [], [], []
    for i in range(len(s.t)):
        pdot.append(PI.phidot(s.t[i], s.y[:, i], fl)[0]); cons.append(PI.constraint(s.t[i], s.y[:, i], fl)); tt.append(s.t[i] - PI.Tm)
    return np.array(tt), np.array(pdot), np.array(cons), d


def fig5():
    M11 = _load_m11()
    m9, m11 = J(9), J(11)
    EQ = M11.plugin_equations(); Bk = M11.B1KBackground(); PI = M11.PlugInB1K(Bk, EQ)
    cases = [(dict(), "no stress", C["black"]), (dict(Om_r=0.3), r"radiation $\Omega_r=0.3$", C["blue"]),
             (dict(Om_sig=0.3), r"shear $\Omega_\sigma=0.3$", C["verm"]), (dict(Om_r=0.1, Om_sig=0.1), r"$\Omega_r=\Omega_\sigma=0.1$", C["green"])]
    fig = plt.figure(figsize=(7.0, 5.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.05])
    left = gs[0].subgridspec(2, 1, height_ratios=[1.3, 1.0]); right = gs[1].subgridspec(3, 1, height_ratios=[1, 1, 1])
    a1 = fig.add_subplot(left[0]); a2 = fig.add_subplot(left[1], sharex=a1)
    stats = []
    for kw, lab, c_ in cases:
        with warnings.catch_warnings():              # 0/0 of the underflowing kappa, mu^2 factors inside the M11 clock solver; outputs are asserted finite below
            warnings.simplefilter("ignore", RuntimeWarning)
            tt, pd_, cs, d = _trajectory(M11, PI, **kw)
        fin(tt, pd_, cs, name=f"fig5a {lab}")
        assert pd_.min() > 0 and d["bounce"] and cs.max() < 1e-11, (lab, pd_.min(), cs.max())
        a1.plot(tt, pd_, color=c_, label=lab); a2.semilogy(tt, np.maximum(cs, 1e-20), color=c_)
        stats.append((pd_.min(), pd_.max(), cs.max()))
    a1.axhline(1.0, color=C["grey"], lw=0.6, ls=":"); a1.set_ylabel(r"$\dot\phi_c(t)$"); a1.legend(loc="lower left", fontsize=6.0)
    a1.set_ylim(0.9, 1.06); plt.setp(a1.get_xticklabels(), visible=False)
    a1.text(0.98, 0.04, rf"$\dot\phi_c\in[{min(s[0] for s in stats):.3f},\,{max(s[1] for s in stats):.3f}]>0$ (no cusp)", transform=a1.transAxes, ha="right", fontsize=6.3)
    a2.axhline(1e-11, color=C["verm"], ls="--", lw=0.9); a2.text(-29, 2e-11, r"$10^{-11}$", fontsize=6.3, color=C["verm"], va="bottom")
    a2.set_ylim(1e-19, 1e-9); a2.set_ylabel("Friedmann constraint"); a2.set_xlabel(r"$t/t_B$ (module time)")
    tag(a1, "(a)", x=0.01, y=0.99)
    # ---- (b) Regime A / B / BGV at E_B = 1e15 GeV
    EBk = "1e+15"
    b1 = fig.add_subplot(right[0]); b2 = fig.add_subplot(right[1]); b3 = fig.add_subplot(right[2])
    rA = m9["part4"]["regimeA"][EBk]["rows"]
    mm = np.array([r["m"] for r in rA], float); gr = np.array([float(r["OmGW_ratio_vs_m1"]) for r in rA]); npk = np.array([float(r["n_peak"]) for r in rA])
    okA = np.isfinite(gr) & (gr > 0) & (mm <= 100)                    # beyond the destruction cycle the numerics overflow (inf/nan): not plotted
    assert okA.sum() >= 5 and mm[okA].max() >= M["m9.regimeA_m.1e15"] - 1
    mm, gr, npk = mm[okA], gr[okA], npk[okA]
    fin(mm, gr, npk, name="fig5b1")
    b1.semilogy(mm, gr, "o-", color=C["verm"], ms=3); b1.set_ylabel(r"$\Omega_{\rm GW}(m)/\Omega_{\rm GW}(1)$")
    mf = M["m9.regimeA_m.1e15"]; b1.axvline(mf, color=C["black"], ls="--", lw=0.9)
    b1.text(mf + 1.0, 0.12, rf"bounce destroyed at $m={int(mf)}$", ha="left", va="center", fontsize=6.3, transform=b1.get_xaxis_transform())
    b1.yaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10, numticks=6)); b1.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    b1.set_xlabel("cycles $m$ of stimulated growth (Regime A, $\\Delta N_{\\rm cyc}=0$)", fontsize=6.8)
    tag(b1, "(b-i)", x=0.01, y=0.99)
    rB = m9["part4"]["regimeB"][EBk]["rows"]
    dN = np.array([r["dN"] for r in rB], float); Om = np.array([float(r["OmGW_inf_h2"]) for r in rB], float)
    ok = np.isfinite(Om) & (Om > 0)
    b2.loglog(dN[ok], Om[ok], "o-", color=C["blue"], ms=3)
    b2.axhline(M["obs.OmGW_bbn"], color=C["grey"], ls=":", lw=1.0); b2.text(dN[ok].min(), M["obs.OmGW_bbn"] * 2, "BBN", fontsize=6.3, color=C["grey"])
    dmin = M["m9.dNmin.1e15"]; b2.axvline(dmin, color=C["black"], ls="--", lw=0.9)
    b2.text(dmin * 1.1, 0.97, rf"$\Delta N_{{\min}}={dmin:.3f}$", rotation=90, fontsize=6.3, va="top", transform=b2.get_xaxis_transform())
    b2.set_ylim(1e-19, 1e30)
    b2.set_ylabel(r"$\Omega_{\rm GW}^\infty h^2$ (Regime B)"); b2.set_xlabel(r"$\Delta N_{\rm cyc}$", fontsize=7)
    tag(b2, "(b-ii)", x=0.01, y=0.99)
    dl = M["m9.dlam_cycle.1e15"]; tP = 6.582119569e-25 / M["conv.M_GeV"]
    dg = np.geomspace(0.05, 80, 200); lam = dl / (-np.expm1(-dg)) * tP
    fin(lam, name="fig5b3")
    b3.loglog(dg, lam, color=C["purple"])
    b3.plot(M["m9.dN.1e15"], M["m9.lambda_past.1e15"], "o", color=C["green"], ms=4.5, mec="k", mew=0.4, label=rf"actual $\Delta N_{{\rm cyc}}={M['m9.dN.1e15']:.1f}$: $\lambda_{{\rm past}}={sci(M['m9.lambda_past.1e15'], 2)}$ s")
    b3.plot(dmin, M["m9.lambda_past_dNmin.1e15"], "s", color=C["orange"], ms=4.5, mec="k", mew=0.4, label=rf"$\Delta N_{{\min}}$: ${sci(M['m9.lambda_past_dNmin.1e15'], 2)}$ s")
    b3.set_xlabel(r"$\Delta N_{\rm cyc}$"); b3.set_ylabel(r"BGV $\lambda_{\rm past}$ [s]")
    b3.legend(loc="upper right", fontsize=5.8); b3.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    tag(b3, "(b-iii)", x=0.01, y=0.99)
    return save(fig, "fig5_cyclic_regime_and_bgv")


# ====================================================================================================================== Fig. 6
def fig6():
    fig = plt.figure(figsize=(7.0, 4.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0])
    ax = fig.add_subplot(gs[0]); right = gs[1].subgridspec(2, 1, height_ratios=[1, 1])
    zr = TAB["zscores"]
    obs_order = ["n_s", "alpha_s", "f_NL^local", "f_NL^equil", "N_eff (Planck)", "N_eff (P-ACT-LB)", "PPN gamma-1", "PPN beta-1", "WEP eta"]
    pretty = {"n_s": r"$n_s$ (P-ACT-LB / Planck)", "alpha_s": r"$\alpha_s$ (P-ACT-LB / Planck)", "f_NL^local": r"$f_{\rm NL}^{\rm local}$", "f_NL^equil": r"$f_{\rm NL}^{\rm equil}$",
              "N_eff (Planck)": r"$N_{\rm eff}$ (Planck 2018)", "N_eff (P-ACT-LB)": r"$N_{\rm eff}$ (P-ACT-LB 2025)", "PPN gamma-1": r"PPN $\gamma-1$", "PPN beta-1": r"PPN $\beta-1$", "WEP eta": r"WEP $\eta$"}
    mcol = {"B1+K (M11)": (MARK["b1k"], "o"), "canonical cuscuton (M10)": (MARK["cusc"], "s"), "DHOST Ia (M8/M9)": (MARK["dhost"], "^"), "DHOST Ia (M9)": (MARK["dhost"], "^"), "LQC gamma=0.2375 (M7)": (MARK["lqc"], "D")}
    ax.axvspan(-2, 2, color=C["sky"], alpha=0.18, lw=0); ax.axvspan(-1, 1, color=C["sky"], alpha=0.18, lw=0)
    xmax = 6.0
    seen = set()
    for yi, o in enumerate(obs_order[::-1]):
        rows = [r for r in zr if r["obs"] == o]
        for r in rows:
            c_, mk = mcol[r["model"]]
            z = r["z"]
            canon = "DHOST Ia (M8/M9)" if r["model"].startswith("DHOST") else r["model"]
            lab = canon if canon not in seen else None
            seen.add(canon)
            off = {"B1+K (M11)": 0.0, "canonical cuscuton (M10)": 0.2, "DHOST Ia (M8/M9)": -0.2, "DHOST Ia (M9)": -0.2, "LQC gamma=0.2375 (M7)": 0.0}[r["model"]]
            if r["obs"] == "n_s" or r["obs"] == "alpha_s":
                off += 0.18 if "Planck" in r["label"] else -0.18
            if abs(z) > xmax:
                ax.annotate("", xy=(xmax - 0.1, yi + off), xytext=(xmax - 0.9, yi + off), arrowprops=dict(arrowstyle="-|>", color=c_, lw=1.0))
                ax.text(xmax - 0.05, yi + off + 0.22, rf"$z={z:.0f}$", fontsize=5.8, color=c_, ha="right")
            else:
                ax.plot(z, yi + off, mk, color=c_, ms=4.2, mec="k", mew=0.35, mfc=(c_ if r["status"] != "FIT" else "white"), label=lab)
    ax.set_yticks(range(len(obs_order))); ax.set_yticklabels([pretty[o] for o in obs_order[::-1]])
    ax.set_xlim(-xmax, xmax); ax.set_xlabel(r"$z=(\mathrm{prediction}-\mathrm{observation})/\sigma_{\rm obs}$  (2026 benchmark table)")
    ax.axvline(0, color="k", lw=0.5)
    h, l = ax.get_legend_handles_labels()
    h.append(plt.Line2D([], [], marker="D", ls="", color=MARK["lqc"], mec="k", mew=0.35, ms=4)); l.append("LQC $\\gamma=0.2375$ (M7, off scale)")
    ax.legend(h, l, loc="lower right", fontsize=5.8)
    ax.text(0.685, 0.985, "open markers: $n_s$ is fitted\n(input), not predicted.\n"
            + "PPN/WEP: predicted 0 (GR value),\n" + rf"$z={M['z.ppn_gamma']:+.2f},\,{M['z.ppn_beta']:+.2f},\,{M['z.wep_eta']:+.2f}$;" + "\n"
            + rf"deviation $\leq\mu^2(t_0)\sim10^{{{sci(M['m11.late.log10_mu2'], 1)}}}$." + "\n"
            + r"$N_{\rm eff}$: $E_B=10^{15}$ GeV," + "\ncyclic Regime B", transform=ax.transAxes, fontsize=5.8, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.75", lw=0.5))
    tag(ax, "(a)", x=0.005, y=0.995) if False else ax.text(0.005, 0.0, "", transform=ax.transAxes)
    ax.text(-0.17, 1.0, "(a)", transform=ax.transAxes, fontsize=9, fontweight="bold", va="top")
    # (b) future tests
    r_ax = fig.add_subplot(right[0]); f_ax = fig.add_subplot(right[1])
    rr = M["m11.relic_r"]; bk = M["obs.r_bk18"]; so = M["obs.so_sigma_r"]
    r_ax.set_xscale("log"); r_ax.set_xlim(1e-66, 1.0)
    r_ax.axvline(bk, color=C["grey"], ls="--", lw=1.0, label=f"BK18 bound $r<{bk}$")
    r_ax.axvline(so, color=C["verm"], ls="--", lw=1.0, label=rf"SO/LiteBIRD $\sigma(r)\sim{sci(so, 0)}$")
    r_ax.legend(loc="upper left", fontsize=6.0, bbox_to_anchor=(0.0, 0.86))
    r_ax.plot(rr, 0.35, "o", color=MARK["b1k"], ms=5.5, mec="k", mew=0.4)
    r_ax.text(rr * 8e3, 0.35, rf"B1+K relic: $r={sci(rr, 1)}$" + "\n" + r"$\Rightarrow r\ll\sigma(r)$: no detection expected", fontsize=6.2, color=MARK["b1k"], va="center")
    r_ax.set_ylim(0, 0.8); r_ax.set_yticks([]); r_ax.set_xlabel(r"tensor-to-scalar ratio $r_{0.05}$")
    r_ax.text(0.01, 0.97, "(b-i)", transform=r_ax.transAxes, fontsize=9, fontweight="bold", va="top")
    fl, sg = -1.25, M["obs.spherex_sigma_fnl"]
    f_ax.errorbar([M["obs.fnl_loc.val"]], [0.7], xerr=[M["obs.fnl_loc.err"]], fmt="o", color=C["grey"], ms=4, capsize=2, lw=1.0)
    f_ax.text(M["obs.fnl_loc.val"], 0.82, "Planck 2018 (68%)", fontsize=6.0, color=C["grey"], ha="center", va="bottom")
    f_ax.errorbar([fl], [0.3], xerr=[sg], fmt="s", color=MARK["b1k"], ms=4.5, capsize=2, lw=1.4)
    f_ax.text(fl, 0.42, rf"B1+K $f_{{\rm NL}}^{{\rm local}}={fl}$, SPHEREx $\pm{sg}$ ($1\sigma$)", fontsize=6.0, color=MARK["b1k"], ha="center", va="bottom")
    f_ax.axvline(0, color="k", lw=0.5, ls=":"); f_ax.text(0.2, 0.05, rf"$f_{{\rm NL}}=0$ is $|{fl}|/{sg}={abs(M['m11.fnl_loc_over_spherex']):.1f}\sigma$ away", fontsize=6.0, va="bottom")
    f_ax.set_xlim(-8, 8); f_ax.set_ylim(0, 1.15); f_ax.set_yticks([]); f_ax.set_xlabel(r"$f_{\rm NL}^{\rm local}$")
    f_ax.text(0.01, 0.97, "(b-ii)", transform=f_ax.transAxes, fontsize=9, fontweight="bold", va="top")
    return save(fig, "fig6_observational_scorecard_2026")


FIGS = dict(fig1=fig1, fig2=fig2, fig3=fig3, fig4=fig4, fig5=fig5, fig6=fig6)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--only", default="")
    args = ap.parse_args()
    names = [n for n in FIGS if not args.only or n in args.only.split(",")]
    done = []
    for n in names:
        t0 = time.time()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            out = FIGS[n]()
        bad = [x for x in w if issubclass(x.category, (RuntimeWarning, UserWarning)) and not any(s in str(x.message) for s in ("Matplotlib is building the font cache",))]
        assert not bad, f"{n}: warnings -> " + "; ".join(f"{x.category.__name__}: {str(x.message)[:120]}" for x in bad[:4])
        done.append(out)
        print(f"[v1-figures] {out}.pdf/.png written ({time.time() - t0:.0f}s, 0 warnings)")
    if not args.only:
        assert len(done) == 6
        for ext in ("pdf", "png"):
            fs = sorted(FIG.glob(f"fig[1-6]_*.{ext}")); assert len(fs) == 6, (ext, fs)
    print(f"[v1-figures] OK: {len(done)} figures")


if __name__ == "__main__":
    main()
