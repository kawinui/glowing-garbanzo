"""Values for the {{placeholders}} of M8_report_template.md — every entry is read (and only formatted) from results/M8_results.json."""
import math


def _e(x, d=2):
    return "—" if x is None or (isinstance(x, float) and not math.isfinite(x)) else f"{x:.{d}e}"


def _f(x, fmt):
    return "—" if x is None or (isinstance(x, float) and not math.isfinite(x)) else fmt.format(x)


def values(R):
    P1, P2, P3, P4, P5 = (R.get(k, {}) for k in ("part1", "part2", "part3", "part4", "part5"))
    V = {}
    V["tg"] = P1["t_gamma"][:24]
    br = P1["background_residuals"]
    V["bg_res_max"] = _e(max(br.values()), 1)
    V["bg_res_tuned_max"] = _e(max(P2["tuned_background_residuals"].values()), 1)
    V["id_max"] = _e(max(max(v for k_, v in r.items() if k_.endswith("_identity") or k_ in ("sqrtg", "full_Lagrangian"))
                         for r in P1["covariant_identity_rows"]), 1)
    fd = P2.get("fd", [])
    for i, r in enumerate(fd, 1):
        V[f"fd{i}_S2"] = _e(r["S2_rel"], 1); V[f"fd{i}_S3"] = _e(r["S3_rel"], 1); V[f"fd{i}_S1"] = _e(abs(r["S1_cov"]), 1)
        V[f"fd{i}_win"] = f"({r['tc']}, {r['sig']})"
    V["fd_S3_max"] = _e(max(r["S3_rel"] for r in fd), 1) if fd else "—"
    V["fd_S2_max"] = _e(max(r["S2_rel"] for r in fd), 1) if fd else "—"
    V["ward_max"] = _e(max(r["rel"] for r in P2["ward"]), 1)
    La = P2["laurent_minimal"]
    sl = La["local_slopes"]["equilateral"]
    for p, tag in (("(1, 1, 1)", "111"), ("(1, 1, 0)", "110"), ("(1, 0, 0)", "100"), ("(0, 0, 0)", "000")):
        V[f"ord{tag}"] = _f(sum(x[1] for x in sl[p]) / len(sl[p]), "{:.3f}")
    ib = P2["ibp_minimal"]
    V["ibp_min_eq"] = _e(ib["equilateral"]["relative_residual"])
    V["ibp_min_min"] = _e(min(v["relative_residual"] for v in ib.values()))
    V["ibp_min_max"] = _e(max(v["relative_residual"] for v in ib.values()))
    tu = P2["tuning"]
    V["res_none"] = _e(tu["none"]["residual_all_shapes"])
    V["res_p3"] = _e(tu["p3"]["residual_all_shapes"], 1)
    V["res_all"] = _e(tu["p3,q3,f3,q2,f2"]["residual_all_shapes"], 1)
    V["rank_p3"] = f"{tu['p3']['rank_all'][0]}/{tu['p3']['rank_all'][1]}"
    V["rank_all"] = f"{tu['p3,q3,f3,q2,f2']['rank_all'][0]}/{tu['p3,q3,f3,q2,f2']['rank_all'][1]}"
    pc = P2["p3_conditions"]
    for m in range(3):
        V[f"p3c{m}"] = pc["taylor"][f"p3^({m})(t_gamma)"]
        V[f"p3c{m}s"] = pc["taylor"][f"p3^({m})(t_gamma)"][:12]
        V[f"PXXX{m}s"] = _f(6 * float(pc["taylor"][f"p3^({m})(t_gamma)"]), "{:.10f}")
    V["p3res"] = _e(pc["residual"], 1)
    V["p3sigma"] = _f(pc["sigma"], "{:.1f}")
    ibt = P2["ibp_tuned"]
    V["ibp_tuned_max"] = _e(max(v["relative_residual"] for v in ibt.values()), 1)
    V["ibp_tuned_s2"] = _e(ibt["scalene-2"]["relative_residual"], 1)
    rvx = P2["regular_vertex"]["equilateral"]
    vals = [max(v.values()) for v in rvx.values()]
    V["rv_lo"] = _f(min(vals), "{:.6e}"); V["rv_hi"] = _f(max(vals), "{:.6e}")
    V["rv_ibp"] = _e(P2["regular_vertex_ibp_residual_max"], 1)
    mi = P4["inin_minimal"]
    for sh, tag in (("equilateral", "eq"), ("squeezed", "sq"), ("folded", "fo")):
        V[f"C_{tag}"] = _f(mi[sh]["C_leading"], "{:+.4e}")
        V[f"p_{tag}"] = _f(-mi[sh]["divergence_exponent"], "{:.4f}")
    V["inin_res2"] = _e(mi["convergence"]["res2_rel"], 1); V["inin_radau"] = _e(mi["convergence"]["radau_rel"], 1)
    V["Ck_pow"] = _f(mi["superhorizon"]["C_kappa_power"], "{:.2f}")
    tu4 = P4["inin_tuned"]
    for sh, tag in (("equilateral", "eq"), ("squeezed", "sq"), ("folded", "fo")):
        V[f"fnlt_{tag}"] = _f(tu4[sh]["fNL"], "{:+.4e}")
        V[f"fnlt_{tag}_r2"] = _e(abs(tu4[sh]["fNL_res2"] / tu4[sh]["fNL"] - 1), 1)
    V["fnlt_eq_radau"] = _e(abs(tu4["equilateral"]["fNL_Radau"] / tu4["equilateral"]["fNL"] - 1), 1)
    pk = P3["scalar_power"]
    V["Phat_max"] = _e(max(r["P_hat"] for r in pk), 3)
    V["Phat_k"] = _f(max(pk, key=lambda r: r["P_hat"])["k"], "{:g}")
    sm, st = P3["minimal"]["EB"], P3["tuned"]["EB"]
    for k_ in st:
        tag = k_.replace("e+", "e").replace(".", "p")
        V[f"Lt_{tag}"] = _e(st[k_]["min_Lambda_over_HB"]); V[f"Lm_{tag}"] = _e(sm[k_]["min_Lambda_over_HB"])
        V[f"Ltg_{tag}"] = _e(st[k_]["Lambda_over_HB_tgamma_grid"]); V[f"Tb_{tag}"] = _e(st[k_]["T_b_over_H_B"])
        V[f"tmin_{tag}"] = _f(st[k_]["t_at_min"], "{:+.3f}")
    V["Lfar_min"] = _f(P3["min_far_from_tgamma"], "{:.2f}")
    W = P5["eb_window_tuned"]
    for k_, w in W.items():
        tag = k_.replace("e+", "e").replace(".", "p")
        V[f"Trh_{tag}"] = _e(w["T_rh_max_GeV"]); V[f"Lgev_{tag}"] = _e(w["Lambda_min_GeV"]); V[f"TbG_{tag}"] = _e(w["T_b_GeV"])
        V[f"fBr_{tag}"] = _e(w["f_B_Hz_rad"]); V[f"fBm_{tag}"] = _e(w["f_B_Hz_matter_int"]); V[f"dil_{tag}"] = _e(w["OmGW_dilution_matter_int"])
    em = P5.get("E_B_max_crit1", {})
    V["EBmax"] = _e(em.get("E_B_max")); V["EBmax_ekp"] = _e(P5.get("E_B_max_crit1_ekp", {}).get("E_B_max"))
    V["EBmax_far"] = _e(P5.get("E_B_max_far", {}).get("E_B_max"))
    V["EBmax_br"] = _e(P5.get("E_B_max_bounce_region", {}).get("E_B_max"))
    V["EBmax_br_ekp"] = _e(P5.get("E_B_max_bounce_region_ekp", {}).get("E_B_max"))
    br_ = P5.get("bounce_region_tuned", {}); bre = P5.get("bounce_region_ekp", {})
    for k_ in br_:
        tag = k_.replace("e+", "e").replace(".", "p")
        V[f"locH_{tag}"] = _e(br_[k_]["min_Lambda_over_localH_outside"]); V[f"locHe_{tag}"] = _e(bre.get(k_, {}).get("min_Lambda_over_localH_outside"))
        V[f"Lbre_{tag}"] = _e(bre.get(k_, {}).get("min_Lambda_over_HB"))
    fr = P5.get("far_region", {})
    for k_ in fr:
        V[f"Lfar_{k_.replace('e+', 'e').replace('.', 'p')}"] = _e(fr[k_]["min_Lambda_over_HB"])
    V["tfar"] = _f(fr.get("1e+15", {}).get("t_at_min"), "{:+.2f}")
    V["n_pass"] = str(sum(1 for w in W.values() if w["crit1"]))
    V["n_crit2"] = str(sum(1 for w in W.values() if w["crit2"]))
    eb = P4["ekp_background"]
    V["w_early"] = _f(eb["w_early"], "{:.4f}"); V["w_late"] = _f(eb["w_late"], "{:.4f}"); V["ekp_minGS"] = _f(eb["min_GS"], "{:.4f}")
    V["tg_ekp"] = eb["t_gamma"][:14]
    epc = P4["ekp_p3_conditions"]
    for m in range(3):
        V[f"ep3c{m}s"] = epc["taylor"][f"p3^({m})(t_gamma)"][:12]
    V["ep3res"] = _e(epc["residual"], 1); V["ep3rv"] = _e(epc["rv_ibp_residual_max"], 1)
    es = P4["ekp_strong_coupling"]["EB"]
    for k_ in es:
        V[f"Le_{k_.replace('e+', 'e').replace('.', 'p')}"] = _e(es[k_]["min_Lambda_over_HB"])
    zt = P4["zeta_transfer"]
    V["zt_max"] = _e(max(abs(v["T_minus_1"]) for v in zt.values()), 1)
    V["zt_radau"] = _e(max(abs(v["T_Radau"] - v["T_DOP853"]) for v in zt.values()), 1)
    ch = P4["chi"]
    V["ns_before"] = _f(ch["ns_before"], "{:.5f}"); V["ns_after"] = _f(ch["ns_after"], "{:.5f}"); V["ns_radau"] = _f(ch["ns_after_Radau"], "{:.5f}")
    V["ns_shift"] = _e(ch["ns_after"] - ch["ns_before"], 1); V["chi_wr"] = _e(ch["wronskian"], 1)
    V["z_ns_pact"] = _f((ch["ns_after"] - 0.9743) / 0.0034, "{:+.2f}"); V["z_ns_planck"] = _f((ch["ns_after"] - 0.9649) / 0.0042, "{:+.2f}")
    c2 = P4["c2"]
    V["fnl_c2"] = _f(c2["fnl_r1"], "{:.4f}"); V["z_fnl_loc"] = _f((c2["fnl_r1"] + 0.9) / 5.1, "{:+.2f}")
    V["fnl_c2_expr"] = c2["fnl_r"]
    for k_, v in P4["tensor"].items():
        V[f"Om_{k_.replace('+', '')}"] = _e(v["OmGW_h2"])
    V["Om_pass"] = ", ".join(k_ for k_, v in P4["tensor"].items() if v["OmGW_h2"] <= 1.232e-6)
    V["Om_fail"] = ", ".join(k_ for k_, v in P4["tensor"].items() if v["OmGW_h2"] > 1.232e-6) or "ไม่มี"
    V["wall_min"] = _f(R.get("wall_total_s", float("nan")) / 60, "{:.0f}")
    return V
