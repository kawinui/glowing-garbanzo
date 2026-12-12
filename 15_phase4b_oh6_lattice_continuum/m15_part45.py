"""m15_part45.py -- Parts 4 and 5 of M15: T_c^EW inversion, six-source budget, z-scores, cross-over
width and slope, FP-1/FP-2 implications; head-to-head table, OH-6 scorecard, convergence table and
the v2.2 verdict.  All rules are the pre-registered ones (results/preregistration_M15.json).
"""
import json
import math
import os

import numpy as np

import m15_dr as DRM

HERE = os.path.dirname(os.path.abspath(__file__))
REGISTRY = os.path.join(HERE, "inputs", "v2_1_master_metrics.json")
DR16_FIGS = os.path.join(HERE, "inputs", "dr16_figs_digitized.json")
T_OBS, T_OBS_ERR = 159.5, 1.5            # registry obs.T_EW (= DR16 abstract value)
DR16_TC_CONT = (159.58, 0.06)            # DR16 Sec. 4 continuum fit (printed)
DIM6_DY = 0.0027                         # pre-registered dim-6 estimate in y
X_ENDPOINT = 0.0983                      # SU(2)+Higgs first-order endpoint x_c (registry context value)
# statements quoted from the DR16 TeX source (arXiv:1508.07161; abstract, Sec. 1, Sec. 4, Sec. 6) for the head-to-head
DR16_QUOTED = dict(T_c=159.5, T_c_err=1.5, T_c_intro=159.6, T_c_intro_stat=0.1, T_c_intro_sys=1.5, T_c_cont_fit=159.58,
                   T_c_cont_fit_err=0.06, width_GeV=5.0, region_lo_GeV=157.0, region_hi_GeV=162.0, T_at_y0_GeV=162.1,
                   vol_beta_G=9.0, vol_L_over_a=[24, 32, 60])
C_MU_GRID = [1.0, 1.25, 1.5, 1.75, 2.0, DRM.C_MU_CENTRAL, 2.25, 2.5, 2.75, 3.0, 3.25, 3.5, 3.75, 4.0]


def registry():
    return json.load(open(REGISTRY))["metrics"]


def dydx_from_pairs(p3):
    """dy_c/dx at beta_G = 8 from (x_phys vs x = 0.30) at L = 12, 16, 20."""
    rows = []
    for L in (12, 16, 20):
        a = p3["ens"].get("3B|8|%d|x_phys" % L)
        b = p3["ens"].get("P3x|8|%d" % L)
        if a and b and a.get("complete") and b.get("complete"):
            dx = a["x"] - b["x"]
            d = (a["peaks"]["y_chi"] - b["peaks"]["y_chi"]) / dx
            e = math.hypot(a["peaks_err"]["y_chi"], b["peaks_err"]["y_chi"]) / abs(dx)
            rows.append(dict(L=L, slope=d, err=e))
    lit = dict(value=(-0.16 + 0.066) / (0.624 - 0.274),
               source="hep-lat/9612006 (KLRS 1997), caption of Fig. 'xyz': z = 0 cross-over values from "
                      "max(chi_R2): y_c(0.274, 0) = -0.066, y_c(0.624, 0) = -0.16 (finite lattice; cross-check only)")
    if not rows:
        return dict(rows=[], slope=None, err=None, literature=lit)
    w = np.array([1 / r["err"] ** 2 for r in rows])
    s = float((w * np.array([r["slope"] for r in rows])).sum() / w.sum())
    return dict(rows=rows, slope=s, err=float(1 / math.sqrt(w.sum())), literature=lit)


def invert(y_c, u1_f2m, x_phys, dydx, **kw):
    """T at which y_DR(T) equals the lattice y_c, with the x-correction y_c(x_var) = y_c + dydx (x_var - x_phys)."""
    d = DRM.DR(u1_f2m=u1_f2m, **kw)
    T = d.T_of_y(y_c)
    for _ in range(3):
        xv = d.at(T)["x"]
        T = d.T_of_y(y_c + dydx * (xv - x_phys))
    return T, d


def budget(label, y_c, sig_stat_y, sig_L_y, sig_a_y, u1_f2m, x_phys, dydx, quick=False):
    Tc, d = invert(y_c, u1_f2m, x_phys, dydx)
    dydT = d.dy_dT(Tc)
    out = dict(label=label, y_c=y_c, T_c=Tc, dy_dT=dydT)
    s = {}
    s["stat_reweight"] = sig_stat_y / dydT
    s["L_to_inf"] = sig_L_y / dydT
    s["a_to_0"] = sig_a_y / dydT
    # mu_4D in [pi T, 4 pi T]
    grid = C_MU_GRID if not quick else [1.0, DRM.C_MU_CENTRAL, 4.0]
    mus = []
    for cm in grid:
        Tm, _ = invert(y_c, u1_f2m, x_phys, dydx, c_mu=cm)
        mus.append(dict(c_mu=cm, mu_over_T=cm * math.pi, T_c=Tm, dT=Tm - Tc))
    s["mu_4D"] = max(abs(m["dT"]) for m in mus)
    # SM inputs (one at a time, symmetric FD) and matching variants
    inp = {}
    tot2 = 0.0
    for k, sg in DRM.INPUT_ERR.items():
        if sg == 0:
            inp[k] = 0.0
            continue
        Tp, _ = invert(y_c, u1_f2m, x_phys, dydx, inp=dict(DRM.INPUTS, **{k: DRM.INPUTS[k] + 0.25 * sg}))
        Tm_, _ = invert(y_c, u1_f2m, x_phys, dydx, inp=dict(DRM.INPUTS, **{k: DRM.INPUTS[k] - 0.25 * sg}))
        inp[k] = (Tp - Tm_) / 0.5
        tot2 += inp[k] ** 2
    var = {}
    for name, kw in (("NNLO", dict(scheme="nnlo")), ("mu0=M_t", dict(mu0=DRM.INPUTS["mt"]))):
        Tv, dv = invert(y_c, u1_f2m, x_phys, dydx, **kw)
        var[name] = dict(T_c=Tv, dT=Tv - Tc, x_at_Tc=dv.at(Tv)["x"])
    T1, _ = invert(y_c, u1_f2m, x_phys, dydx, loops=1)
    s_inputs = math.sqrt(tot2)
    s_match = max(abs(v["dT"]) for v in var.values())
    s["SM_inputs_matching"] = math.hypot(s_inputs, s_match)
    s["dim6"] = DIM6_DY / dydT
    tot = math.sqrt(sum(v * v for v in s.values()))
    out.update(sources=s, total=tot, mu_scan=mus, dim6_dy=DIM6_DY, inputs=inp, inputs_total=s_inputs, matching=var,
               matching_total=s_match, one_loop_running_diag=dict(T_c=T1, dT=T1 - Tc),
               z_obs=(Tc - T_OBS) / tot, z_comb=(Tc - T_OBS) / math.hypot(tot, T_OBS_ERR))
    z = abs(out["z_comb"])
    out["z_class"] = "PASS" if z <= 2 else ("TENSION" if z <= 5 else "FALSIFIED")
    return out


def part4(p2, p3, quick=False):
    x_phys = p2["x_phys_prereg"]
    dydx = dydx_from_pairs(p3)
    slope = dydx["slope"] if dydx["slope"] is not None else dydx["literature"]["value"]
    out = dict(dydx=dydx, dydx_used=slope)
    c = p3["cont"]
    if "y_cont" not in c:
        out["status"] = "insufficient data for the continuum limit"
        return out
    su2 = budget("SU(2)+Higgs (z = 0)", c["y_cont"], c["y_cont_stat"], c["sigma_Linf"], c["sigma_a"], False, x_phys,
                 slope, quick)
    out["su2"] = su2
    u1 = p3.get("u1", {})
    if u1.get("rows"):
        if "cont_lin" in u1:
            dy = u1["cont_lin"]["c"][0]
            dy_stat = u1["cont_lin"]["err"]
            dy_a = abs(u1["cont_lin"]["c"][0] - u1["mean_dy"])
        else:
            dy, dy_stat, dy_a = u1["mean_dy"], u1["mean_dy_err"], 0.0
        # volume dependence of the shift: Lg2 = 10 vs Lg2 = 8 weighted means
        byv = {}
        for r in u1["rows"]:
            byv.setdefault(round(r["Lg2"], 3), []).append(r)
        mv = {}
        for k, rr in byv.items():
            w = np.array([1 / max(r["dy_err"], 1e-6) ** 2 for r in rr])
            mv[k] = float((w * np.array([r["dy"] for r in rr])).sum() / w.sum())
        dy_L = abs(mv[max(mv)] - mv[min(mv)]) if len(mv) >= 2 else 0.0
        yc_u1 = c["y_cont"] + dy
        full = budget("SU(2)xU(1)+Higgs (z_phys)", yc_u1, math.hypot(c["y_cont_stat"], dy_stat),
                      math.hypot(c["sigma_Linf"], dy_L), math.hypot(c["sigma_a"], dy_a), True, x_phys, slope, quick)
        full["dy_u1_cont"] = dy
        full["dy_u1_stat"] = dy_stat
        full["dy_u1_a"] = dy_a
        full["dy_u1_L"] = dy_L
        out["su2u1"] = full
        # significance of SU(2) vs SU(2)xU(1) (statistical + lattice parts of the shift only)
        sig = math.sqrt(dy_stat ** 2 + dy_a ** 2 + dy_L ** 2)
        dT = full["T_c"] - su2["T_c"]
        out["su2_vs_su2u1"] = dict(dT=dT, dy=dy, sigma_dy=sig, z=dy / sig if sig > 0 else float("inf"),
                                   significant=bool(abs(dy) > 2 * sig))
    # cross-over width and condensate slope (largest volume per beta_G)
    widths = []
    for key, r in p3["ens"].items():
        if not key.startswith("3B|") or not r.get("complete"):
            continue
        widths.append(dict(beta_G=r["bG"], L=r["L"], Lg2=r["Lg2"], hwhm_sym=r.get("hwhm_sym"),
                           chi_max=r["peaks"]["chi_max"], chi_err=r["peaks_err"]["chi_max"],
                           chi_edge_broken_over_max=r.get("chi_edge_broken_over_max")))
    big = {}
    for w in widths:
        if w["beta_G"] not in big or w["Lg2"] > big[w["beta_G"]]["Lg2"]:
            big[w["beta_G"]] = w
    ref = out.get("su2u1", su2)
    d = DRM.DR(u1_f2m=True)
    g3T = d.at(ref["T_c"])["g3sq"] / ref["T_c"]
    hw = [b["hwhm_sym"] for b in big.values() if b["hwhm_sym"] is not None]
    out["width"] = dict(per_beta_G=sorted(big.values(), key=lambda b: b["beta_G"]),
                        hwhm_sym_mean_y=float(np.mean(hw)) if hw else None,
                        fwhm_proxy_T=(2 * float(np.mean(hw)) / ref["dy_dT"]) if hw else None,
                        fwhm_proxy_T_spread=(2 * (max(hw) - min(hw)) / ref["dy_dT"]) if len(hw) > 1 else None,
                        g3sq_over_T=g3T)
    chis = [b["chi_max"] for b in big.values()]
    out["slope"] = dict(chi_max_largest=chis, max_dphi2_dT_per_GeV=[g3T * cm * ref["dy_dT"] for cm in chis],
                        chi_DR16_units=[cm / g3T for cm in chis])
    # decomposition of T_c(M15) - T_c(DR16) into a lattice part and a DR part: DR16's continuum T_c is mapped to
    # their y_c through their own y(T) (digitized params.eps), moved to our x with the measured dy_c/dx, and
    # converted back to T with our DR.
    ref_b = out.get("su2u1")
    if ref_b:
        par = json.load(open(os.path.join(HERE, "inputs", "dr16_params_digitized.json")))["curves"]
        cy, cx = np.array(par["y"]), np.array(par["x"])
        T16 = DR16_TC_CONT[0]
        y16 = float(np.interp(T16, cy[:, 0], cy[:, 1]))
        x16 = float(np.interp(T16, cx[:, 0], cx[:, 1]))
        y16x = y16 + slope * (x_phys - x16)
        T_map, _ = invert(y16x, True, x_phys, slope)
        out["dr16_decomp"] = dict(T_DR16=T16, y_c_DR16=y16, x_DR16=x16, y_c_DR16_at_x_phys=y16x, T_ourDR_of_DR16_yc=T_map,
                                  y_c_M15=ref_b["y_c"], T_M15=ref_b["T_c"], dT_total=ref_b["T_c"] - T16,
                                  dT_lattice=ref_b["T_c"] - T_map, dT_DR=T_map - T16, dy_lattice=ref_b["y_c"] - y16x)
    # T_c at each finite beta_G (L -> infinity), compared with DR16's T_c(beta_G) (digitized Fig. phi22_max_cont)
    dig = json.load(open(DR16_FIGS))["phi22_max_cont.eps"]["data"]
    fl = dig["fit_line"]
    u1pb = {round(b, 6): (d_, e_) for b, d_, e_ in (p3.get("u1", {}) or {}).get("per_beta_G", [])}
    tcb = []
    for bkey, f in sorted((p3.get("inf") or {}).items(), key=lambda kv: float(kv[0])):
        bG = float(bkey)
        T2, d2 = invert(f["y_inf"], False, x_phys, slope)
        row = dict(beta_G=bG, y_inf=f["y_inf"], y_inf_err=f["y_inf_err"], T_su2=T2, T_su2_err=f["y_inf_err"] / d2.dy_dT(T2),
                   DR16_fit_line=fl["T_at_0"] + fl["slope_per_inv_beta_G"] / bG)
        if round(bG, 6) in u1pb:
            dyu, dye = u1pb[round(bG, 6)]
            T3, d3 = invert(f["y_inf"] + dyu, True, x_phys, slope)
            row.update(dy_u1=dyu, T_su2u1=T3, T_su2u1_err=math.hypot(f["y_inf_err"], dye) / d3.dy_dT(T3),
                       diff_vs_DR16_fit_line=T3 - row["DR16_fit_line"])
        tcb.append(row)
    out["tc_beta"] = dict(rows=tcb, DR16_points=dig["points"], DR16_fit_line=fl, DR16_continuum=dig["continuum"])
    # FP-1 / FP-2 implications
    m = registry()
    Trh = {"FP-1 (T_rh, m9.Trh.1e14)": m.get("m9.Trh.1e14"), "FP-2 (T_rh, m9.Trh.1e15)": m.get("m9.Trh.1e15")}
    out["fp"] = dict(T_rh=Trh, ratio=[dict(model=k, T_rh=v, T_rh_over_Tc=v / ref["T_c"]) for k, v in Trh.items() if v],
                     x_phys=x_phys, x_endpoint=X_ENDPOINT, x_over_endpoint=x_phys / X_ENDPOINT)
    return out


def part5(p1, p2, p3, p4):
    m = registry()
    dr = json.load(open(DR16_FIGS))
    tcfig = dr["phi22_max_cont.eps"]["data"]
    vol = dr["phi22_vol_zoom.eps"]["data"]
    rows = []
    rows.append(dict(name="Phase 3 (v2.1, single a)", x="0.30 / 0.0675", T_c=None,
                     chi=[m.get("p3.oh6.x03.L%d.chi" % L) for L in (12, 16, 20)],
                     fss=m.get("p3.oh6.x03.fss_direct"), fss_FS=m.get("p3.oh6.x03.fss_FS"),
                     note="beta_G and chi normalisation not recorded in the registry"))
    for k, lab in (("su2", "M15 SU(2)+Higgs"), ("su2u1", "M15 SU(2)xU(1)+Higgs")):
        if k in p4:
            b = p4[k]
            rows.append(dict(name=lab, x=p2["x_phys_prereg"], T_c=b["T_c"], err=b["total"], y_c=b["y_c"],
                             z_comb=b["z_comb"], z_class=b["z_class"]))
    hw16 = []
    for c in vol["curves"]:
        sy = sorted(vol["symbols"][str(c["L_over_a"])])
        half = 0.5 * c["chi_peak"]
        th = None
        for (t1, c1), (t2, c2) in zip(sy, sy[1:]):
            if t1 >= c["T_peak"] and c1 >= half > c2:
                th = t1 + (c1 - half) / (c1 - c2) * (t2 - t1)
                break
        hw16.append(dict(L_over_a=c["L_over_a"], T_peak=c["T_peak"], chi_peak=c["chi_peak"],
                         T_half_high=th, hwhm_sym_GeV=(th - c["T_peak"]) if th is not None else None,
                         chi_low_T_end_over_peak=sy[0][1] / c["chi_peak"], T_low_end=sy[0][0]))
    rows.append(dict(name="DR16 (1508.07161)", x=p2["dr16"]["rows"][[r["T"] for r in p2["dr16"]["rows"]].index(160)]["x_DR16"],
                     T_c=DR16_TC_CONT[0], err=math.hypot(DR16_TC_CONT[1], 1.5),
                     T_c_beta=[(p["beta_G"], p["T_c"], p["err"]) for p in tcfig["points"]],
                     chi_vol=[(c["L_over_a"], c["chi_peak"]) for c in vol["curves"]], hwhm=hw16))
    # scorecard
    sc = []

    def add(item, ok, detail):
        sc.append(dict(item=item, status=("PASS" if ok is True else ("FAIL" if ok is False else ok)), detail=detail))

    add("SymPy residuals (map, beta fns, counterterms)", p1.get("proofs_all_zero"), "all residuals '0'")
    add("Watson Sigma to 30 digits (3 methods)", p1.get("watson_ok"), p1.get("watson_value"))
    add("1A C vs Python < 1e-13", p1.get("t1A_pass"), "max diff %s" % p1.get("t1A_maxdiff"))
    add("1B Schwinger-Dyson 4/site < 2 sigma", p1.get("t1B_pass"), p1.get("t1B_detail"))
    add("1C hot/cold crossover agree; first-order hysteresis", p3.get("t1C_pass"), p3.get("t1C_detail"))
    add("1D tau_int / N_eff / blocking / FS validation", p3.get("t1D_pass"), p3.get("t1D_detail"))
    c = p3.get("cont", {})
    add("Continuum chi2/dof (linear) <= 3", (c.get("chi2dof_lin", 99) <= 3) if c else None,
        "chi2/dof lin %.2f, quad %.2f" % (c.get("chi2dof_lin", float("nan")), c.get("chi2dof_quad", float("nan"))) if c else "")
    add("Cross-over: FSS exponent ~ 0 at the largest volumes", p3.get("fss_ok"), p3.get("fss_detail"))
    add("Cross-over: B4_min -> 2/3", p3.get("b4_ok"), p3.get("b4_detail"))
    add("First-order control x = 0.0675: gamma/nu ~ 3, double peak, B4 < 2/3", p3.get("fo_ok"), p3.get("fo_detail"))
    if "su2u1" in p4:
        add("T_c^EW vs 159.5 +- 1.5 (z_comb <= 2)", abs(p4["su2u1"]["z_comb"]) <= 2,
            "T_c = %.2f +- %.2f GeV, z_comb = %.2f" % (p4["su2u1"]["T_c"], p4["su2u1"]["total"], p4["su2u1"]["z_comb"]))
    if "su2_vs_su2u1" in p4:
        add("SU(2) vs SU(2)xU(1) not significantly different", not p4["su2_vs_su2u1"]["significant"],
            "Delta y = %.4f +- %.4f" % (p4["su2_vs_su2u1"]["dy"], p4["su2_vs_su2u1"]["sigma_dy"]))
    # verdict
    flags = []
    if "su2u1" in p4 and abs(p4["su2u1"]["z_comb"]) > 2:
        flags.append("TENSION (|z_comb| = %.2f > 2)" % abs(p4["su2u1"]["z_comb"]))
    if c and c.get("chi2dof_lin", 0) > 3:
        flags.append("SYSTEMATIC LIMIT (continuum chi2/dof = %.2f > 3)" % c["chi2dof_lin"])
    if p4.get("su2_vs_su2u1", {}).get("significant"):
        flags.append("SYSTEMATIC LIMIT (SU(2) vs SU(2)xU(1) differ by %.1f sigma)" % abs(p4["su2_vs_su2u1"]["z"]))
    if p3.get("fss_ok") is False:
        flags.append("SYSTEMATIC LIMIT (cross-over FSS not converged at the largest volumes)")
    if not flags and "su2u1" in p4:
        verdict = "CLOSED (continuum crossover & T_c^EW verified; pure-SM EWBG excluded)"
    elif "su2u1" in p4:
        verdict = "; ".join(flags)
    else:
        verdict = "INCOMPLETE (SU(2)xU(1) result missing)"
    return dict(head_to_head=rows, scorecard=sc, flags=flags, verdict=verdict, dr16_quoted=DR16_QUOTED,
                t_obs=dict(val=T_OBS, err=T_OBS_ERR, registry_val=m.get("obs.T_EW.val"), registry_err=m.get("obs.T_EW.err")))
