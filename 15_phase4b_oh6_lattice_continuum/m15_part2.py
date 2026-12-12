"""m15_part2.py -- Part 2: 4D -> 3D dimensional reduction for M15 (functions called by the main script).

Central chain (pre-registered, see results/preregistration_M15.json): KLRS 1996 one-loop on-shell ->
MS-bar at mu_0 = m_Z, two-loop SM running to mu_4D = 2 pi T e^{-gamma_E}, KLRS superheavy + heavy
reduction, U(1) KLRS-literal (g_3'^2 = g'^2 T).  Variants: NNLO inputs (Buttazzo et al.), matching at
mu_0 = M_t, one-loop running, U(1) run+matched, mu_4D in [pi T, 4 pi T].
"""
import json
import math
import os

import numpy as np

import m15_dr as DRM

HERE = os.path.dirname(os.path.abspath(__file__))
REGISTRY = os.path.join(HERE, "inputs", "v2_1_master_metrics.json")
DR16_DIG = os.path.join(HERE, "inputs", "dr16_params_digitized.json")

USER_HINTS = dict(x=(0.25, 0.26), z=(0.30, 0.30), g3sq_over_T=(0.39, 0.40), y=(-0.01, 0.02))


def registry_check():
    """Search the v2.1 registry for the SM inputs (by value window and by key name)."""
    d = json.load(open(REGISTRY))

    def walk(o, p=""):
        if isinstance(o, dict):
            for k, v in o.items():
                yield from walk(v, p + "." + k if p else k)
        elif isinstance(o, list):
            for i, v in enumerate(o):
                yield from walk(v, p + "[%d]" % i)
        else:
            yield p, o

    leaves = list(walk(d))
    out = {}
    windows = dict(mH=(124.5, 126.0), mW=(80.30, 80.45), mZ=(91.15, 91.21), mt=(172.0, 173.5),
                   alphas=(0.1175, 0.1185), GF=(1.16e-5, 1.17e-5))
    names = dict(mH=("m_h", "mh", "higgs_mass", "m_higgs"), mW=("m_w", "mw"), mZ=("m_z", "mz"),
                 mt=("m_t", "mt", "top_mass", "m_top"), alphas=("alpha_s", "alphas"), GF=("g_f", "gf", "fermi"))
    isnum = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
    for k, (lo, hi) in windows.items():
        hits_val = [p for p, v in leaves if isnum(v) and lo <= v <= hi]
        hits_key = [p for p, v in leaves if any(n == p.split(".")[-1].lower() for n in names[k])]
        # a registry entry for the SM input must carry its name AND a value in the physical window
        # (e.g. M13's heavy-mediator mass "MH" ~ 3-120 in Planck-scale units is a different quantity)
        genuine = [p for p, v in leaves if p in hits_key and isnum(v) and lo <= v <= hi]
        out[k] = dict(spec_value=DRM.INPUTS[k], spec_err=DRM.INPUT_ERR[k], n_name_hits=len(hits_key),
                      name_hits_examples=hits_key[:3], value_window_hits=hits_val, genuine=genuine,
                      in_registry=bool(genuine))
    m = d["metrics"]
    return dict(n_leaves=len(leaves), inputs=out, T_EW=dict(val=m["obs.T_EW.val"], err=m["obs.T_EW.err"]),
                verdict="SM inputs NOT recorded in the v2.1 registry (only obs.T_EW); spec values used as given")


def couplings_table(dr):
    c0 = dr.c0
    out = dict(mu0=c0["mu"], g=math.sqrt(c0["g2"]), gp=math.sqrt(c0["gp2"]), gS=math.sqrt(c0["gS2"]),
               gY=math.sqrt(c0["gY2"]), lam=c0["lam"], m=math.sqrt(2 * c0["nu2"]))
    if "parts" in c0:
        out.update({k: v for k, v in c0["parts"].items()})
    return out


def dr_table(dr, Ts):
    rows = []
    for T in Ts:
        r = dr.at(T, details=True)
        rows.append(dict(T=T, x=r["x"], y=r["y"], z=r["z"], g3sq_over_T=r["g3sq"] / T,
                         mD_over_T=r["mD"] / T, mDp_over_T=r["mDp"] / T, h3_over_g3sq=r["h3"] / r["g3sq"],
                         dy_dT=dr.dy_dT(T)))
    return rows


def mu_scan(cmus, T_ref=160.0, y_targets=(-0.05, -0.075, -0.10), loops=2):
    out = []
    for cm in cmus:
        d = DRM.DR(c_mu=cm, loops=loops)
        r = d.at(T_ref, details=True)
        row = dict(c_mu=cm, mu_over_T=cm * math.pi, x=r["x"], y=r["y"], z=r["z"], g3sq_over_T=r["g3sq"] / T_ref,
                   gY2t_over_T=r["gY2t"] / T_ref)
        for yt in y_targets:
            row["T_at_y%+.3f" % yt] = d.T_of_y(yt)
        out.append(row)
    return out


def input_propagation(y_target, T_guess=160.0, rel=0.25):
    """dT(y_target)/d input x sigma_input (central chain), one input at a time (symmetric FD)."""
    base = DRM.DR().T_of_y(y_target)
    rows = {}
    tot2 = 0.0
    for k, s in DRM.INPUT_ERR.items():
        if s == 0:
            rows[k] = dict(sigma=0.0, dT=0.0)
            continue
        Tp = DRM.DR(inp=dict(DRM.INPUTS, **{k: DRM.INPUTS[k] + rel * s})).T_of_y(y_target)
        Tm = DRM.DR(inp=dict(DRM.INPUTS, **{k: DRM.INPUTS[k] - rel * s})).T_of_y(y_target)
        dT = (Tp - Tm) / (2 * rel)
        rows[k] = dict(sigma=s, dT=dT)
        tot2 += dT * dT
    return dict(y_target=y_target, T_central=base, per_input=rows, total=math.sqrt(tot2))


def variants(T_ref=160.0, y_targets=(-0.05, -0.075, -0.10)):
    specs = {
        "central (KLRS 1L @ mZ, 2L run, U(1) tree)": dict(),
        "U(1) run + 1L abelian matching": dict(u1_mode="run_1loop"),
        "no U(1) part in f_2m (pure SU(2) inversion)": dict(u1_f2m=False),
        "NNLO MS-bar inputs (Buttazzo)": dict(scheme="nnlo"),
        "KLRS matching at mu0 = M_t": dict(mu0=DRM.INPUTS["mt"]),
        "1-loop running": dict(loops=1),
    }
    out = {}
    for name, kw in specs.items():
        d = DRM.DR(**kw)
        r = d.at(T_ref)
        row = dict(x=r["x"], y=r["y"], z=r["z"], g3sq_over_T=r["g3sq"] / T_ref, kw=kw)
        for yt in y_targets:
            row["T_at_y%+.3f" % yt] = d.T_of_y(yt)
        out[name] = row
    return out


def dr16_compare(dr, Ts=(140, 145, 150, 155, 160, 165, 170)):
    dig = json.load(open(DR16_DIG))
    cur = {k: np.array(v) for k, v in dig["curves"].items()}
    rows = []
    for T in Ts:
        r = dr.at(T)
        row = dict(T=T)
        for k, mine in (("x", r["x"]), ("y", r["y"]), ("z", r["z"]), ("g3sq_over_T", r["g3sq"] / T)):
            theirs = float(np.interp(T, cur[k][:, 0], cur[k][:, 1]))
            row[k + "_M15"] = mine
            row[k + "_DR16"] = theirs
            row[k + "_diff"] = mine - theirs
        rows.append(row)
    return dict(eps_sha256=dig["eps_sha256"], source=dig["source"], rows=rows)


def user_hint_check(dr, T=160.0):
    """The values suggested in the mission text are checked, not assumed: inside the hinted range,
    and the relative distance to the nearest edge of that range."""
    r = dr.at(T)
    vals = dict(x=r["x"], y=r["y"], z=r["z"], g3sq_over_T=r["g3sq"] / T)
    dig = json.load(open(DR16_DIG))
    out = {}
    for k, (lo, hi) in USER_HINTS.items():
        v = vals[k]
        inside = bool(lo <= v <= hi)
        dist = 0.0 if inside else (v - hi if v > hi else v - lo)
        c = np.array(dig["curves"][k])
        out[k] = dict(value=v, hint=[lo, hi], inside=inside, dist_to_range=dist,
                      rel_dist=dist / abs(v) if v != 0 else float("nan"),
                      DR16_digitized=float(np.interp(T, c[:, 0], c[:, 1])))
    return out


def run_part2(quick=False):
    dr = DRM.DR()
    Ts = list(np.arange(130.0, 190.0 + 1e-9, 10.0 if quick else 2.5))
    cm = [1.0, 1.5, 2.0, DRM.C_MU_CENTRAL, 2.5, 3.0, 3.5, 4.0] if not quick else [1.0, DRM.C_MU_CENTRAL, 4.0]
    res = dict(inputs=DRM.INPUTS, input_err=DRM.INPUT_ERR, c_mu_central=DRM.C_MU_CENTRAL,
               mu4D_central_over_T=DRM.C_MU_CENTRAL * math.pi,
               registry=registry_check(), msbar_mZ=couplings_table(dr),
               msbar_nnlo_Mt=couplings_table(DRM.DR(scheme="nnlo")),
               table=dr_table(dr, Ts))
    r160 = dr.at(160.0, details=True)
    res["at_160"] = {k: (v if not isinstance(v, float) else float(v)) for k, v in r160.items()}
    res["x_phys"] = r160["x"]
    res["z_phys"] = r160["z"]
    res["mu_scan_2loop"] = mu_scan(cm)
    res["mu_scan_1loop"] = mu_scan(cm, loops=1)
    res["variants"] = variants()
    res["input_propagation"] = [input_propagation(yt) for yt in ((-0.05, -0.10) if not quick else (-0.075,))]
    res["dr16"] = dr16_compare(dr)
    res["user_hints"] = user_hint_check(dr)
    return res
