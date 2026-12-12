"""plan_production.py -- writes the M15 production Monte Carlo plans and the pre-registration record.

Everything that could be tuned after seeing production results is fixed here, BEFORE any production
run is analysed: x_phys, z_phys (central DR at T = 160 GeV), the (beta_G, L, y) grids, N_meas,
seeds (sha256 of the job tag), the analysis estimators, the fit forms and the systematic rules.

Pilot information used (x = 0.30, 13-point scans, 1500 meas/point; x = 0.0675 hot+cold scans):
only to centre the y grids and to set the y spacing. Grid centres for x_phys are the pilot peak
positions shifted by dy_c/dx * (x_phys - 0.30) with the literature slope dy_c/dx ~ -0.27
(KLRS 1997 crossover values y_c(0.274) = -0.066, y_c(0.624) = -0.16).

Usage: python3 tools/plan_production.py   (writes results/raw/plans/prodA.json, prodB.json and
       results/preregistration_M15.json; refuses to overwrite an existing pre-registration)
"""
import datetime
import hashlib
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import m15_dr as DRM          # noqa: E402
import m15_kernel as K        # noqa: E402

PLANS = os.path.join(HERE, "results", "raw", "plans")
PREREG = os.path.join(HERE, "results", "preregistration_M15.json")


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def seed(tag):
    return int(hashlib.sha256(("M15-prod|" + tag).encode()).hexdigest()[:12], 16)


def job(bG, L, x, y, z, u1, start, n_meas, n_therm, n_or=4, phi0=None, group=""):
    y = round(y, 6)
    tag = "%s|b%g|L%d|x%.5f|z%.5f|y%+.6f|%s|nor%d" % ("u1" if u1 else "su2", bG, L, x, z, y, start, n_or)
    s = dict(bG=bG, L=L, x=x, y=y, z=z if u1 else 0.0, u1=u1, start=start, seed=seed(tag),
             n_meas=n_meas, n_therm=n_therm, n_or=n_or, group=group)
    if phi0 is not None:
        s["phi0"] = phi0
    return ["job", s]


def ygrid(c, h, n):
    return [round(c + (k - (n - 1) / 2.0) * h, 6) for k in range(n)]


def main():
    if os.path.exists(PREREG):
        sys.exit("pre-registration exists; refusing to overwrite " + PREREG)
    dr = DRM.DR()
    r160 = dr.at(160.0)
    x_phys, z_phys = round(r160["x"], 4), round(r160["z"], 4)
    slope_lit = (-0.16 - (-0.066)) / (0.624 - 0.274)
    dshift = slope_lit * (x_phys - 0.30)
    # pilot peak positions at x = 0.30 (FS on 7 central points of each scan), averaged by volume class
    pilot_center = {6: -0.113, 8: -0.094, 10: -0.092, 12: -0.092, 13: -0.090, 14: -0.090, 16: -0.090, 18: -0.090}

    def centre(Lg2, x):
        key = min(pilot_center, key=lambda k: abs(k - Lg2))
        return pilot_center[key] + (dshift if abs(x - 0.30) > 1e-9 else 0.0)

    def spacing(Lg2):
        # adjacent histograms of Rbar^2 shifted by <= 1.5 sigma: h <= 1.5 / sqrt((Lg2)^3 chi), chi ~ 3.5
        return min(0.02, round(1.5 / math.sqrt(Lg2 ** 3 * 3.5) / 0.0025) * 0.0025)

    phi0 = {6: 1.0, 8: 1.12, 12: 1.30, 16: 1.50}      # ~ sqrt(<R^2>) near the crossover (pilot)
    A, B = [], []
    grid3B = {6: [12, 16, 20], 8: [12, 16, 20, 24], 12: [18, 24, 30], 16: [24, 32, 40]}
    ext3B = {6: [24, 28], 8: [28]}
    NM, NT = 20000, 3000
    for bG, Ls in grid3B.items():
        for L in Ls:
            Lg2 = 4.0 * L / bG
            for y in ygrid(centre(Lg2, x_phys), spacing(Lg2), 5):
                A.append(job(bG, L, x_phys, y, 0.0, False, "cold", NM, NT, phi0=phi0[bG], group="3B"))
    for bG, Ls in ext3B.items():
        for L in Ls:
            Lg2 = 4.0 * L / bG
            for y in ygrid(centre(Lg2, x_phys), spacing(Lg2), 5):
                B.append(job(bG, L, x_phys, y, 0.0, False, "cold", NM, NT, phi0=phi0[bG], group="3B-ext"))
    # Phase 3 cross-check: x = 0.30, beta_G = 8, L = 12, 16, 20
    for L in (12, 16, 20):
        Lg2 = 4.0 * L / 8
        for y in ygrid(centre(Lg2, 0.30), spacing(Lg2), 5):
            A.append(job(8, L, 0.30, y, 0.0, False, "cold", NM, NT, phi0=phi0[8], group="P3x"))
    # 3A: x = 0.0675, beta_G = 8 (first-order control)
    c3A = {12: (-0.0140, 0.005, 5, ("hot",), 50000), 16: (-0.0110, 0.003, 5, ("hot",), 50000),
           20: (-0.0098, 0.002, 3, ("hot", "cold"), 20000), 24: (-0.0092, 0.0015, 3, ("hot", "cold"), 20000)}
    for L, (c, h, n, starts, nm) in c3A.items():
        for y in ygrid(c, h, n):
            for st in starts:
                A.append(job(8, L, 0.0675, y, 0.0, False, st, nm, 5000, phi0=1.35, group="3A"))
    # 1C crossover control: hot start at the centre of the beta_G = 8, L = 16 x_phys grid (cold is in 3B)
    A.append(job(8, 16, x_phys, centre(8.0, x_phys), 0.0, False, "hot", NM, NT, group="1C"))
    # 1D: tau_int of HB only vs HB + 4 OR at two lattices (centre of the grid)
    for bG, L in ((8, 12), (16, 24)):
        for nor in (0, 4):
            A.append(job(bG, L, x_phys, centre(4.0 * L / bG, x_phys), 0.0, False, "cold", NM, NT, n_or=nor,
                         phi0=phi0[bG], group="1D"))
    # 3C: SU(2) x U(1) at z_phys
    grid3C = {8: [16, 20], 12: [24, 30], 16: [32, 40]}
    for bG, Ls in grid3C.items():
        for L in Ls:
            Lg2 = 4.0 * L / bG
            for y in ygrid(centre(Lg2, x_phys) + 0.005, 0.02, 3):
                B.append(job(bG, L, x_phys, y, z_phys, True, "cold", NM, NT, phi0=phi0[bG], group="3C"))

    def cpu(items):
        return sum((s["n_meas"] + s["n_therm"]) * s["L"] ** 3 * (2.2 if s["u1"] else 1.25) * 1e-6
                   * ((1 + s["n_or"]) / 5.0 if s["n_or"] != 4 else 1.0) for _, s in items)

    os.makedirs(PLANS, exist_ok=True)
    for name, items in (("prodA", A), ("prodB", B)):
        # drop exact duplicates (1D n_or = 4 at beta_G = 8 coincides with nothing in 3B: different L)
        seen, uniq = set(), []
        for it in items:
            key = json.dumps({k: v for k, v in it[1].items() if k != "group"}, sort_keys=True)
            if key not in seen:
                seen.add(key)
                uniq.append(it)
        json.dump(dict(items=uniq, log=os.path.join(HERE, "results", "raw", name + ".log")),
                  open(os.path.join(PLANS, name + ".json"), "w"), indent=1)
        print(name, len(uniq), "jobs, est. CPU %.2f h" % (cpu(uniq) / 3600))
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    prereg = dict(
        created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        git_head_at_creation=head,
        statement="Fixed before any production Monte Carlo result was generated or analysed. Code may later "
                  "receive bug fixes (each listed in the report); the estimators, grids, fit forms and "
                  "systematic rules recorded here are not changed after production results are seen.",
        source_sha256={f: sha(os.path.join(HERE, f)) for f in
                       ("src/su2u1_higgs_3d.c", "m15_kernel.py", "m15_lattice_map.py", "m15_dr.py", "m15_mc.py",
                        "m15_stats.py", "m15_analysis.py", "tools/plan_production.py")},
        dimensional_reduction=dict(
            central="KLRS 1996 one-loop on-shell->MS-bar at mu0 = m_Z; two-loop SM running (Buttazzo App. B); "
                    "mu_4D = 2 pi T exp(-gamma_E); KLRS superheavy+heavy reduction; U(1) KLRS-literal g3'^2 = g'^2 T",
            inputs=DRM.INPUTS, input_err=DRM.INPUT_ERR, x_phys=x_phys, z_phys=z_phys, T_ref=160.0,
            mu4D_scan="c_mu in [1, 4] (mu_4D in [pi T, 4 pi T]); sigma_mu = max |T_c(c_mu) - T_c(central)|",
            matching_variants="NNLO MS-bar inputs (Buttazzo Sec. 3) and KLRS matching at mu0 = M_t: "
                              "sigma_match = max |Delta T_c| over the two, combined in quadrature with the "
                              "SM-input propagation (source 5)",
            one_loop_running="diagnostic only (not in the budget)",
            inversion="SU(2): y(T) with u1_f2m = False against y_c^cont(z = 0); SU(2)xU(1): u1_f2m = True "
                      "against y_c^cont(z_phys)",
            x_correction="dy_c/dx from the beta_G = 8 pairs x = 0.30 vs x_phys (L = 12, 16, 20); literature "
                         "slope -0.27 as cross-check; applied only to DR variants whose x differs"),
        monte_carlo=dict(N_meas_per_run=NM, N_therm=NT, n_or=4, measure_every_update=True,
                         grid_3B=grid3B, ext_3B=ext3B, grid_3C=grid3C, y_centres=pilot_center,
                         x_shift_of_centres=dshift, spacing_rule="h = min(0.02, 1.5/sqrt((Lg2)^3*3.5)) rounded",
                         grid_3A={str(k): v for k, v in c3A.items()}, seeds="sha256('M15-prod|'+tag)[:12]"),
        analysis=dict(
            primary_observable="chi = (4L/beta_G)^3 Var(Rbar^2): peak of the FS (MBAR) curve; secondary: "
                               "slope -d<phi^dag phi>/dy (identical by the fluctuation-dissipation identity, "
                               "evaluated by finite differences as a code check) and chi_L (hopping)",
            errors="blocked jackknife, 20 blocks per run (deleted simultaneously in all runs of an ensemble); "
                   "tau_int Madras-Sokal (c = 6); N_eff = N/(2 tau); FS weights N_k/g_k, g_k = 2 tau_k",
            B4="1 - <O^4>/(3<O^2>^2), O = Rbar^2 (CLB form): min over y; crossover test V(2/3 - B4min) ~ const",
            L_to_infinity="per beta_G: y_c(L) = y_inf + c/(L g^2)^3 over all volumes (primary); alternative = "
                          "weighted mean of the two largest volumes; sigma_L = |primary - alternative|",
            continuum="y_inf(beta_G) = y_cont + c1/beta_G (primary, linear) and + c2/beta_G^2 (quadratic); "
                      "sigma_a = |linear - quadratic|; flag SYSTEMATIC LIMIT if chi2/dof(linear) > 3",
            u1_shift="Delta y_c = y_c(SU2xU1) - y_c(SU2) at matched (beta_G, L); continuum by the same rules",
            dim6="delta y = 0.0027 (top-induced phi^6, 24 c, c ~ 1.1e-4) converted with dy/dT",
            zscores="z_obs = (T_c - 159.5)/sigma_M15; z_comb = (T_c - 159.5)/sqrt(sigma_M15^2 + 1.5^2); "
                    "PASS <= 2, TENSION 2-5, FALSIFIED > 5",
            flags="TENSION/SYSTEMATIC LIMIT if |z_comb| > 2, chi2/dof(continuum) > 3, or |T_c(SU2) - "
                  "T_c(SU2xU1)| > 2 sigma (combined statistical+lattice)",
            fs_validation="leave-one-run-out: reweight the other runs to y_k and compare <O>, chi with run k"),
        kernel_build=dict(flags="-std=c99 -O3 -fopenmp -ffp-contract=off", src_sha256=sha(K.SRC)),
    )
    json.dump(prereg, open(PREREG, "w"), indent=1)
    os.chmod(PREREG, 0o444)
    print("pre-registration written", PREREG, sha(PREREG))


if __name__ == "__main__":
    main()
