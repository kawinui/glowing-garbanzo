"""m15_part3.py -- Part 3 (Monte Carlo analysis) for M15, plus the data-driven kernel tests 1C, 1D and
the FS leave-one-out validation.  Reads the pre-registered production plans and the raw job files.

Ensembles (one (beta_G, L, x, z, u1) at several y):
  3B / 3B-ext : SU(2)+Higgs at x_phys            -> y_c(beta_G, L) -> L->inf -> continuum
  P3x         : x = 0.30, beta_G = 8, L = 12,16,20 (Phase 3 cross-check; dy_c/dx with 3B)
  3C          : SU(2)xU(1)+Higgs at (x_phys, z_phys) -> Delta y_c (U(1) shift)
  3A          : x = 0.0675, beta_G = 8 first-order control (FS where the runs tunnel)
"""
import json
import math
import os

import numpy as np

import m15_analysis as A
import m15_lattice_map as LM
import m15_mc as MC
import m15_stats as ST

HERE = os.path.dirname(os.path.abspath(__file__))
PLANS = os.path.join(HERE, "results", "raw", "plans")
PREREG = os.path.join(HERE, "results", "preregistration_M15.json")


def plan_jobs():
    out = []
    for name in ("prodA", "prodB"):
        p = os.path.join(PLANS, name + ".json")
        if os.path.exists(p):
            for kind, s in json.load(open(p))["items"]:
                out.append(s)
    return out


def have(s):
    ident = MC.job_id(s)
    return os.path.exists(os.path.join(A.RAW, ident + ".json")) and os.path.exists(os.path.join(A.RAW, ident + ".npz"))


def ens_key(s):
    return (s["group"] if s["group"] in ("3A", "3C", "P3x") else "3B", float(s["bG"]), int(s["L"]),
            round(float(s["x"]), 5), round(float(s["z"]), 5), bool(s["u1"]))


def collect():
    """Group the plan's jobs into ensembles; 1C/1D extra runs are kept apart."""
    ens, extra = {}, []
    for s in plan_jobs():
        if s["group"] in ("1C", "1D"):
            extra.append(s)
            continue
        ens.setdefault(ens_key(s), []).append(s)
    return ens, extra


def choose_nblk(idents, nmax=20, nmin=8):
    """20 blocks unless that makes a block shorter than 10 tau_int of the slowest run (then fewer)."""
    taus, ns = [], []
    for i in idents:
        j = A.load_job(i)
        O = j["series"][:, 0] / j["V"]
        taus.append(ST.tau_int(O)[0])
        ns.append(len(O))
    nb = nmax
    while nb > nmin and min(ns) // nb < 10 * max(taus):
        nb -= 1
    return nb, max(taus), min(ns)


def analyse_ensemble(specs, quick=False):
    ids = [MC.job_id(s) for s in specs if have(s)]
    missing = [MC.job_id(s) for s in specs if not have(s)]
    if len(ids) < max(2, len(specs)) or missing:
        return dict(complete=False, n_have=len(ids), n_plan=len(specs), missing=missing)
    nb, tmax, nmin = choose_nblk(ids, nmax=10 if quick else 20)
    E = A.Ensemble(ids, nblk=nb)
    r = E.analyze(ngrid_curve=31 if quick else 61)
    r.update(complete=True, nblk=nb, tau_max=tmax, block_over_tau_min=(nmin // nb) / tmax,
             block_rule_ok=bool((nmin // nb) >= 10 * tmax))
    # FS leave-one-run-out validation (interior runs only)
    loo = []
    for k in range(1, len(E.runs) - 1):
        runs = [rr for i, rr in enumerate(E.runs) if i != k]
        fs = A.FS(E.a, runs)
        m1, m2c, m2, m4, hc = fs.obs(E.runs[k]["y"])
        d = [x for x in r["runs"] if abs(x["y"] - E.runs[k]["y"]) < 1e-12][0]
        loo.append(dict(y=E.runs[k]["y"], phi2_rw=m1 - E.off, phi2_direct=d["phi2"], phi2_err=d["phi2_err"],
                        pull_phi2=(m1 - E.off - d["phi2"]) / d["phi2_err"],
                        chi_rw=E.vp * m2c, chi_direct=d["chi"], chi_err=d["chi_err"],
                        pull_chi=(E.vp * m2c - d["chi"]) / d["chi_err"], kish=fs.kish(E.runs[k]["y"])))
    r["fs_loo"] = loo
    return r


# ------------------------------------------------------------------ 3A first-order control
def tunnelling(O, lo, hi):
    """Number of full passages between the two phases (hysteresis thresholds lo < hi)."""
    state, n = None, 0
    for v in O:
        if v < lo:
            if state == "b":
                n += 1
            state = "s"
        elif v > hi:
            if state == "s":
                n += 1
            state = "b"
    return n


def analyse_3A(ens, quick=False):
    out = {}
    for key, specs in sorted(ens.items(), key=lambda kv: kv[0][2]):
        if key[0] != "3A":
            continue
        L = key[2]
        ok = [s for s in specs if have(s)]
        if len(ok) < len(specs):
            out[L] = dict(complete=False, n_have=len(ok), n_plan=len(specs))
            continue
        jobs = [A.load_job(MC.job_id(s)) for s in ok]
        V = jobs[0]["V"]
        vp = LM.phys_volume(L, 8.0)
        allO = np.concatenate([j["series"][:, 0] / V for j in jobs])
        # phase thresholds from the pooled distribution (two-cluster split at the histogram minimum)
        h, edges = np.histogram(allO, bins=80)
        cen = 0.5 * (edges[1:] + edges[:-1])
        sm = np.convolve(h, np.ones(5) / 5, mode="same")
        i1 = int(np.argmax(sm[:40]))
        i2 = 40 + int(np.argmax(sm[40:]))
        imin = i1 + int(np.argmin(sm[i1:i2 + 1])) if i2 > i1 else 40
        cut = float(cen[imin])
        width = float(edges[1] - edges[0])
        lo, hi = cut - 3 * width, cut + 3 * width
        runs = []
        for s, j in zip(ok, jobs):
            O = j["series"][:, 0] / V
            tau = ST.tau_int(O)[0]
            runs.append(dict(y=s["y"], start=s["start"], mean=float(O.mean() - LM.phi2_offset(8.0, 0.0)),
                             frac_broken=float((O > cut).mean()), n_tunnel=tunnelling(O, lo, hi), tau=tau,
                             n=len(O), chi_direct=float(vp * O.var())))
        # hysteresis: hot vs cold at equal y
        hyst = []
        for y in sorted({r["y"] for r in runs}):
            hc = {r["start"]: r for r in runs if abs(r["y"] - y) < 1e-12}
            if "hot" in hc and "cold" in hc:
                a, b = hc["hot"], hc["cold"]
                ea = math.sqrt(2 * a["tau"] / a["n"]) * math.sqrt(a["chi_direct"] / vp)
                eb = math.sqrt(2 * b["tau"] / b["n"]) * math.sqrt(b["chi_direct"] / vp)
                hyst.append(dict(y=y, hot=a["mean"], cold=b["mean"], split_sigma=abs(b["mean"] - a["mean"])
                                 / math.sqrt(ea ** 2 + eb ** 2), tunnels_hot=a["n_tunnel"], tunnels_cold=b["n_tunnel"]))
        tunnels = sum(r["n_tunnel"] for r in runs)
        res = dict(complete=True, L=L, Lg2=4 * L / 8.0, V=V, cut=cut, runs=runs, hysteresis=hyst,
                   total_tunnellings=tunnels)
        # FS over all runs is valid only if every run samples both phases (tunnels at least twice)
        fs_ok = all(r["n_tunnel"] >= 2 for r in runs)
        res["fs_valid"] = fs_ok
        ids = [MC.job_id(s) for s in ok]
        if fs_ok or L <= 16:
            nb, tmax, nmin = choose_nblk(ids, nmax=10 if quick else 20, nmin=5)
            E = A.Ensemble(ids, nblk=nb)
            r = E.analyze(ngrid_curve=31 if quick else 81)
            # reweighted histogram of Rbar^2 at the chi peak: double-peak structure
            fs = A.FS(E.a, E.runs)
            w = fs.w(r["peaks"]["y_chi"])
            hh, ee = np.histogram(fs.O, bins=60, weights=w)
            hh = hh / hh.sum()
            smh = np.convolve(hh, np.ones(3) / 3, mode="same")
            mx = [k for k in range(2, len(smh) - 2) if smh[k] == max(smh[k - 2:k + 3]) and smh[k] > 0.2 * smh.max()]
            dip = None
            if len(mx) >= 2:
                a_, b_ = mx[0], mx[-1]
                dip = float(min(smh[a_:b_ + 1]) / min(smh[a_], smh[b_]))
            r.update(nblk=nb, tau_max=tmax, hist=dict(edges=ee.tolist(), p=hh.tolist(), maxima=[float(0.5 * (ee[k] + ee[k + 1])) for k in mx],
                                                      dip_ratio=dip))
            res["fs"] = {k: r[k] for k in ("peaks", "peaks_err", "N_meas_total", "N_eff_total", "nblk", "tau_max",
                                           "hist", "window", "runs")}
        out[L] = res
    # FSS of chi_max (gamma/nu) and B4_min over the FS-valid volumes
    Ls = [L for L, r in out.items() if r.get("complete") and "fs" in r]
    if len(Ls) >= 2:
        chis = [out[L]["fs"]["peaks"]["chi_max"] for L in Ls]
        errs = [max(out[L]["fs"]["peaks_err"]["chi_max"], 1e-6) for L in Ls]
        # chi here is per physical volume; the lattice susceptibility V Var ~ L^(gamma/nu)
        p, dp, c2, dof = ST.fit_powerlaw(Ls, chis, errs)
        out["fss"] = dict(Ls=Ls, chi_max=chis, chi_err=errs, gamma_over_nu=p, err=dp, chi2=c2, dof=dof,
                          B4_min=[out[L]["fs"]["peaks"]["B4_min"] for L in Ls],
                          y_c=[out[L]["fs"]["peaks"]["y_chi"] for L in Ls],
                          y_c_err=[out[L]["fs"]["peaks_err"]["y_chi"] for L in Ls])
    return out


# ------------------------------------------------------------------ fits across volumes and spacings
def volume_and_continuum(res3B, x_tag):
    """res3B: dict key -> ensemble result for SU(2) at x = x_tag. Returns L->inf and continuum fits."""
    by_bG = {}
    for key, r in res3B.items():
        if not r.get("complete") or abs(key[3] - x_tag) > 1e-9:
            continue
        by_bG.setdefault(key[1], []).append(r)
    inf, fss = {}, {}
    for bG, rs in sorted(by_bG.items()):
        rs = sorted(rs, key=lambda r: r["L"])
        Lg2 = [r["Lg2"] for r in rs]
        yc = [r["peaks"]["y_chi"] for r in rs]
        ye = [max(r["peaks_err"]["y_chi"], 1e-6) for r in rs]
        cm = [r["peaks"]["chi_max"] for r in rs]
        ce = [max(r["peaks_err"]["chi_max"], 1e-6) for r in rs]
        f = A.fit_inf_volume(Lg2, yc, ye)
        prim = f.get("lin_invV", f["const_2largest"])
        alt = f["const_2largest"]
        inf[bG] = dict(Lg2=Lg2, L=[r["L"] for r in rs], y_c=yc, y_err=ye, fits=f, y_inf=prim["c"][0],
                       y_inf_err=prim["err"], y_alt=alt["c"][0], y_alt_err=alt["err"],
                       sigma_L=abs(prim["c"][0] - alt["c"][0]),
                       y_chiL=[r["peaks"]["y_chiL"] for r in rs], y_slope=[r["peaks"]["y_slope"] for r in rs])
        if len(rs) >= 2:
            p, dp, c2, dof = ST.fit_powerlaw([r["L"] for r in rs], cm, ce)
            # local exponents between successive volumes
            loc = [math.log(cm[i + 1] / cm[i]) / math.log(rs[i + 1]["L"] / rs[i]["L"]) for i in range(len(rs) - 1)]
            fss[bG] = dict(L=[r["L"] for r in rs], Lg2=Lg2, chi_max=cm, chi_err=ce, exponent=p, exponent_err=dp,
                           chi2=c2, dof=dof, local_exponents=loc,
                           B4_min=[r["peaks"]["B4_min"] for r in rs],
                           V_times_B4_deficit=[(4 * r["L"] / bG) ** 3 * (2.0 / 3.0 - r["peaks"]["B4_min"]) for r in rs])
    out = dict(inf=inf, fss=fss)
    bGs = sorted(inf)
    if len(bGs) >= 3:
        for lab, key, ekey in (("primary", "y_inf", "y_inf_err"), ("alt_L", "y_alt", "y_alt_err")):
            ys = [inf[b][key] for b in bGs]
            es = [inf[b][ekey] for b in bGs]
            out["cont_lin_" + lab] = A.fit_continuum(bGs, ys, es, 1)
            out["cont_quad_" + lab] = A.fit_continuum(bGs, ys, es, 2)
        out["y_cont"] = out["cont_lin_primary"]["c"][0]
        out["y_cont_stat"] = out["cont_lin_primary"]["err"]
        out["sigma_a"] = abs(out["cont_lin_primary"]["c"][0] - out["cont_quad_primary"]["c"][0])
        out["sigma_Linf"] = abs(out["cont_lin_primary"]["c"][0] - out["cont_lin_alt_L"]["c"][0])
        out["chi2dof_lin"] = out["cont_lin_primary"]["chi2_dof"]
        out["chi2dof_quad"] = out["cont_quad_primary"]["chi2_dof"]
    # continuum at fixed physical volume (Lg2 = 8, 10)
    fixed = {}
    for Lg2t in (8.0, 10.0):
        pts = [(bG, r) for bG, rs in by_bG.items() for r in rs if abs(r["Lg2"] - Lg2t) < 1e-9]
        if len(pts) >= 3:
            bg = [p[0] for p in pts]
            fixed[str(Lg2t)] = dict(beta_G=bg, y_c=[p[1]["peaks"]["y_chi"] for p in pts],
                                    lin=A.fit_continuum(bg, [p[1]["peaks"]["y_chi"] for p in pts],
                                                        [max(p[1]["peaks_err"]["y_chi"], 1e-6) for p in pts], 1),
                                    chi_max=[p[1]["peaks"]["chi_max"] for p in pts],
                                    chi_lin=A.fit_continuum(bg, [p[1]["peaks"]["chi_max"] for p in pts],
                                                            [max(p[1]["peaks_err"]["chi_max"], 1e-6) for p in pts], 1))
    out["fixed_volume"] = fixed
    return out


def u1_shift(res3B, res3C, x_phys):
    rows = []
    for key, r in res3C.items():
        if not r.get("complete"):
            continue
        k2 = ("3B", key[1], key[2], key[3], 0.0, False)
        r2 = res3B.get(k2)
        if not r2 or not r2.get("complete"):
            continue
        d = r["peaks"]["y_chi"] - r2["peaks"]["y_chi"]
        e = math.hypot(r["peaks_err"]["y_chi"], r2["peaks_err"]["y_chi"])
        w1 = width_sym(r)
        w2 = width_sym(r2)
        rows.append(dict(beta_G=key[1], L=key[2], Lg2=4 * key[2] / key[1], y_su2u1=r["peaks"]["y_chi"],
                         y_su2=r2["peaks"]["y_chi"], dy=d, dy_err=e, chi_su2u1=r["peaks"]["chi_max"],
                         chi_su2=r2["peaks"]["chi_max"], chi_ratio=r["peaks"]["chi_max"] / r2["peaks"]["chi_max"],
                         chi_ratio_err=math.hypot(r["peaks_err"]["chi_max"] / r2["peaks"]["chi_max"],
                                                  r["peaks"]["chi_max"] * r2["peaks_err"]["chi_max"] / r2["peaks"]["chi_max"] ** 2),
                         width_su2u1=w1, width_su2=w2))
    out = dict(rows=rows)
    if rows:
        w = np.array([1 / max(r["dy_err"], 1e-6) ** 2 for r in rows])
        d = np.array([r["dy"] for r in rows])
        out["mean_dy"] = float((w * d).sum() / w.sum())
        out["mean_dy_err"] = float(1 / math.sqrt(w.sum()))
        out["chi2_const"] = float((w * (d - out["mean_dy"]) ** 2).sum())
        out["dof_const"] = len(rows) - 1
        bgs = sorted({r["beta_G"] for r in rows})
        if len(bgs) >= 2:
            # continuum of the shift: per beta_G weighted mean over volumes, then linear in 1/beta_G
            per = []
            for b in bgs:
                rr = [r for r in rows if r["beta_G"] == b]
                ww = np.array([1 / max(r["dy_err"], 1e-6) ** 2 for r in rr])
                dd = np.array([r["dy"] for r in rr])
                per.append((b, float((ww * dd).sum() / ww.sum()), float(1 / math.sqrt(ww.sum()))))
            out["per_beta_G"] = per
            if len(per) >= 3:
                out["cont_lin"] = A.fit_continuum([p[0] for p in per], [p[1] for p in per], [p[2] for p in per], 1)
    return out


def width_sym(r):
    """Distance from the chi peak to the half-maximum point on the symmetric (large-y) side, from the
    FS curve (None if not reached inside the reweighting window)."""
    cur = np.array(r["curve"])
    yk, ck = cur[:, 0], cur[:, 2]
    pk = r["peaks"]["y_chi"]
    half = 0.5 * r["peaks"]["chi_max"]
    sel = yk > pk
    ys, cs = yk[sel], ck[sel]
    for i in range(1, len(ys)):
        if cs[i - 1] >= half > cs[i]:
            t = (cs[i - 1] - half) / (cs[i - 1] - cs[i])
            return float(ys[i - 1] + t * (ys[i] - ys[i - 1]) - pk)
    return None


# ------------------------------------------------------------------ tests 1C and 1D from production data
def tests_1C_1D(extra, res3B, res3A):
    out = {}
    # 1C crossover: hot start vs the cold-start 3B run at the same (beta_G = 8, L = 16, y)
    c = [s for s in extra if s["group"] == "1C"]
    rows = []
    for s in c:
        partner = None
        for key, r in res3B.items():
            if r.get("complete") and key[1] == s["bG"] and key[2] == s["L"] and abs(key[3] - s["x"]) < 1e-9:
                partner = [x for x in r["runs"] if abs(x["y"] - s["y"]) < 1e-9]
        if not have(s) or not partner:
            continue
        a = A.run_record(A.load_job(MC.job_id(s)))
        b = A.run_record(A.load_job(partner[0]["id"]))
        ea = a["O"].std(ddof=1) * math.sqrt(2 * a["tau"] / a["n"])
        eb = b["O"].std(ddof=1) * math.sqrt(2 * b["tau"] / b["n"])
        rows.append(dict(beta_G=s["bG"], L=s["L"], y=s["y"], hot=float(a["O"].mean()), cold=float(b["O"].mean()),
                         err_hot=float(ea), err_cold=float(eb), tau_hot=a["tau"], tau_cold=b["tau"],
                         split_sigma=float(abs(a["O"].mean() - b["O"].mean()) / math.hypot(ea, eb))))
    out["1C_crossover"] = dict(rows=rows, pass_=bool(rows) and all(r["split_sigma"] < 2.0 for r in rows))
    fo = []
    for L, r in res3A.items():
        if isinstance(L, int) and r.get("complete"):
            for h in r["hysteresis"]:
                fo.append(dict(L=L, **h))
    out["1C_first_order"] = dict(rows=fo, max_split_sigma=max([h["split_sigma"] for h in fo], default=None))
    # 1D: tau_int (HB only vs HB + 4 OR) per update and per CPU time
    d = [s for s in extra if s["group"] == "1D"]
    rows = []
    for s in d:
        partner = None
        for key, r in res3B.items():
            if r.get("complete") and key[1] == s["bG"] and key[2] == s["L"]:
                partner = [x for x in r["runs"] if abs(x["y"] - s["y"]) < 1e-9]
        if not have(s) or not partner:
            continue
        j0 = A.load_job(MC.job_id(s))
        r0 = A.run_record(j0)
        j4 = A.load_job(partner[0]["id"])
        r4 = A.run_record(j4)
        t0 = j0["meta"]["t_meas"] / j0["meta"]["spec"]["n_meas"]
        t4 = j4["meta"]["t_meas"] / j4["meta"]["spec"]["n_meas"]
        rows.append(dict(beta_G=s["bG"], L=s["L"], y=s["y"], tau_HB=r0["tau"], dtau_HB=r0["dtau"], tau_HBOR=r4["tau"],
                         dtau_HBOR=r4["dtau"], sec_per_update_HB=t0, sec_per_update_HBOR=t4,
                         cost_per_indep_HB=2 * r0["tau"] * t0, cost_per_indep_HBOR=2 * r4["tau"] * t4,
                         gain=(2 * r0["tau"] * t0) / (2 * r4["tau"] * t4)))
    out["1D_tau"] = rows
    return out
