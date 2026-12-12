"""m15_analysis.py -- Part 3 analysis for M15: per-ensemble Ferrenberg-Swendsen (MBAR form, Newton
solver) reweighting in y, blocked jackknife, susceptibility / slope / hopping-susceptibility peaks,
Binder-type cumulant, L -> infinity and beta_G -> infinity fits.

Conventions (see m15_lattice_map, m15_stats):
  O = Rbar^2 = sum_x R_x^2 / V ;  <phi^dag phi>/g_3^2 = <O> - phi2_offset(beta_G, z)
  chi   = (4L/beta_G)^3 Var(O)             (dimensionless, continuum normalised)
  slope = d<phi^dag phi/g_3^2>/dy          (= -chi exactly; evaluated by finite differences of the
                                            reweighted mean as an independent check of the code)
  chi_L = (4L/beta_G)^3 Var(hop / 3V)      (hopping-term susceptibility)
  B4    = 1 - <O^4> / (3 <O^2>^2)          (Challa-Landau-Binder form; 2/3 for a crossover)
A sample from run k carries the FS weight 1/g_k (g_k = 2 tau_int,k of O) in the density of states
and N_k -> N_k / g_k in the denominator.
"""
import json
import math
import os

import numpy as np
from scipy.optimize import minimize_scalar

import m15_lattice_map as LM
import m15_stats as ST

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "results", "raw")


# ------------------------------------------------------------------ loading
def load_job(ident, raw=RAW):
    meta = json.load(open(os.path.join(raw, ident + ".json")))
    npz = os.path.join(raw, ident + ".npz")
    d = np.load(npz)
    ser = d["series"]
    th = d["therm"]
    return dict(id=ident, spec=meta["spec"], V=meta["V"], series=ser, therm=th, meta=meta)


def run_record(job, nblk=20):
    s, V = job["spec"], job["V"]
    ser = job["series"]
    O = ser[:, 0] / V
    hop = ser[:, 2] / (3 * V)
    tau, dtau, W = ST.tau_int(O)
    tauL, dtauL, WL = ST.tau_int(hop)
    n = len(O)
    bl = n // nblk
    return dict(id=job["id"], y=float(s["y"]), E=ser[:, 0].astype(float), O=O, hop=hop,
                R4=ser[:, 1] / V, plaq=ser[:, 3] / (3 * V), aP2=ser[:, 4] / (3 * V), cosY=ser[:, 5] / (3 * V),
                tau=tau, dtau=dtau, W=W, tauL=tauL, n=n, neff=n / (2 * tau), block=bl,
                block_over_tau=bl / max(tau, 0.5), start=s["start"], seed=s["seed"])


# ------------------------------------------------------------------ MBAR / FS solver (Newton)
class FS:
    def __init__(self, a, runs, masks=None, f0=None, tol=1e-12, maxit=200):
        self.a = a
        self.K = len(runs)
        self.ys = np.array([r["y"] for r in runs], float)
        if masks is None:
            masks = [np.ones(r["n"], bool) for r in runs]
        g = np.array([max(2.0 * r["tau"], 1.0) for r in runs])
        self.idx = []
        e_list, s_list, O_list, H_list = [], [], [], []
        Nt = []
        for k, r in enumerate(runs):
            m = masks[k]
            e_list.append(r["E"][m])
            s_list.append(np.full(int(m.sum()), 1.0 / g[k]))
            O_list.append(r["O"][m])
            H_list.append(r["hop"][m])
            Nt.append(m.sum() / g[k])
        self.Nt = np.array(Nt)
        E = np.concatenate(e_list)
        self.E0 = float(E.mean())
        self.e = E - self.E0
        self.lns = np.log(np.concatenate(s_list))
        self.O = np.concatenate(O_list)
        self.H = np.concatenate(H_list)
        self.f = self._newton(np.zeros(self.K) if f0 is None else np.array(f0, float), tol, maxit)

    def _logp(self, f):
        A = np.log(self.Nt)[None, :] + f[None, :] - self.a * self.ys[None, :] * self.e[:, None]
        mx = A.max(1)
        ld = mx + np.log(np.exp(A - mx[:, None]).sum(1))
        return A - ld[:, None], ld

    def _obj(self, f):
        _, ld = self._logp(f)
        s = np.exp(self.lns)
        return float((s * ld).sum() - (self.Nt * f).sum())

    def _newton(self, f, tol, maxit):
        s = np.exp(self.lns)
        for it in range(maxit):
            lp, ld = self._logp(f)
            p = np.exp(lp)
            grad = (s[:, None] * p).sum(0) - self.Nt
            H = np.diag((s[:, None] * p).sum(0)) - (p * s[:, None]).T @ p
            gr, Hr = grad[1:], H[1:, 1:]
            step = np.zeros(self.K)
            step[1:] = -np.linalg.solve(Hr, gr)
            # backtracking line search on the convex objective
            F0, t = self._obj(f), 1.0
            while t > 1e-6:
                fn = f + t * step
                if self._obj(fn) <= F0 + 1e-4 * t * float(grad @ step):
                    break
                t *= 0.5
            f = fn - fn[0]
            if np.max(np.abs(t * step)) < tol:
                break
        self.iters = it + 1
        lp, ld = self._logp(f)
        self._ld = ld
        self.grad_norm = float(np.max(np.abs((np.exp(self.lns)[:, None] * np.exp(lp)).sum(0) - self.Nt)))
        return f

    def w(self, y):
        lw = self.lns - self.a * y * self.e - self._ld
        lw -= lw.max()
        w = np.exp(lw)
        return w / w.sum()

    def kish(self, y):
        w = self.w(y)
        return float(1.0 / (w * w).sum())

    def obs(self, y):
        w = self.w(y)
        m1 = float((w * self.O).sum())
        d = self.O - m1
        m2c = float((w * d * d).sum())
        m2 = float((w * self.O ** 2).sum())
        m4 = float((w * self.O ** 4).sum())
        h1 = float((w * self.H).sum())
        hc = float((w * (self.H - h1) ** 2).sum())
        return m1, m2c, m2, m4, hc


# ------------------------------------------------------------------ peak finder
def _peak(fun, lo, hi, ngrid=97):
    ys = np.linspace(lo, hi, ngrid)
    v = np.array([fun(t) for t in ys])
    k = int(np.argmax(v))
    a, b = ys[max(k - 1, 0)], ys[min(k + 1, ngrid - 1)]
    r = minimize_scalar(lambda t: -fun(t), bounds=(a, b), method="bounded", options={"xatol": 1e-8})
    return float(r.x), float(-r.fun), bool(k == 0 or k == ngrid - 1)


def scan_jobs(scan_ident, ysel=None, raw=RAW):
    """Split a pilot scan (sequential y values on one chain) into job-like records."""
    meta = json.load(open(os.path.join(raw, scan_ident + ".json")))
    d = np.load(os.path.join(raw, scan_ident + ".npz"))
    s = meta["spec"]
    out = []
    for k, y in enumerate(s["ys"]):
        if ysel is not None and not any(abs(y - t) < 1e-12 for t in ysel):
            continue
        spec = dict(s, y=y, seed=meta["seed"])
        spec.pop("ys", None)
        out.append(dict(id="%s#y%d" % (scan_ident, k), spec=spec, V=meta["V"], series=d["y%d" % k],
                        therm=None, meta=meta))
    return out


class Ensemble:
    """All runs of one (beta_G, L, x, z, u1) at several y."""

    def __init__(self, idents=None, nblk=20, raw=RAW, jobs=None):
        jobs = [load_job(i, raw) for i in idents] if jobs is None else jobs
        s0 = jobs[0]["spec"]
        self.bG, self.L, self.x = float(s0["bG"]), int(s0["L"]), float(s0["x"])
        self.u1 = bool(s0["u1"])
        self.z = float(s0["z"]) if self.u1 else 0.0
        self.V = jobs[0]["V"]
        self.vp = LM.phys_volume(self.L, self.bG)
        self.a = LM.dS_dy(self.bG)
        self.nblk = nblk
        self.runs = sorted([run_record(j, nblk) for j in jobs], key=lambda r: r["y"])
        self.off = LM.phi2_offset(self.bG, self.z)
        ys = [r["y"] for r in self.runs]
        h = (max(ys) - min(ys)) / max(len(ys) - 1, 1)
        self.lo, self.hi = min(ys) - 0.5 * h, max(ys) + 0.5 * h

    # -- curves from a solved FS object
    def _peaks(self, fs):
        vp = self.vp
        chi = lambda t: vp * fs.obs(t)[1]
        chiL = lambda t: vp * fs.obs(t)[4]
        B4 = lambda t: 1.0 - fs.obs(t)[3] / (3.0 * fs.obs(t)[2] ** 2)
        hstep = 1e-5
        slope = lambda t: -(fs.obs(t + hstep)[0] - fs.obs(t - hstep)[0]) / (2 * hstep)   # -d<phi2>/dy
        yc, cm, e1 = _peak(chi, self.lo, self.hi)
        ys, sm, e2 = _peak(slope, self.lo, self.hi)
        yl, lm, e3 = _peak(chiL, self.lo, self.hi)
        yb, bm, e4 = _peak(lambda t: -B4(t), self.lo, self.hi)
        return dict(y_chi=yc, chi_max=cm, y_slope=ys, slope_max=sm, y_chiL=yl, chiL_max=lm,
                    y_B4=yb, B4_min=-bm, phi2_at_yc=fs.obs(yc)[0] - self.off,
                    edge=dict(chi=e1, slope=e2, chiL=e3, B4=e4),
                    fdt_residual=abs(sm - cm) / cm)

    def curve(self, fs, ygrid):
        out = []
        for t in ygrid:
            m1, m2c, m2, m4, hc = fs.obs(t)
            out.append([t, m1 - self.off, self.vp * m2c, 1 - m4 / (3 * m2 * m2), self.vp * hc, fs.kish(t)])
        return np.array(out)

    def analyze(self, ngrid_curve=61):
        fs = FS(self.a, self.runs)
        full = self._peaks(fs)
        jk = []
        for b in range(self.nblk):
            masks = []
            for r in self.runs:
                m = np.ones(r["n"], bool)
                m[b * r["block"]:(b + 1) * r["block"]] = False
                masks.append(m)
            fsb = FS(self.a, self.runs, masks=masks, f0=fs.f)
            jk.append(self._peaks(fsb))
        err = {}
        for key in ("y_chi", "chi_max", "y_slope", "slope_max", "y_chiL", "chiL_max", "y_B4", "B4_min",
                    "phi2_at_yc"):
            err[key] = ST.jackknife([j[key] for j in jk], full[key])
        ygrid = np.linspace(self.lo, self.hi, ngrid_curve)
        cur = self.curve(fs, ygrid)
        # per-y direct estimates (no reweighting) for the convergence table
        direct = []
        for r in self.runs:
            O = r["O"]
            ids, bl = ST.block_ids(len(O), self.nblk)
            chis = []
            for b in range(self.nblk):
                sel = (ids != b) & (ids >= 0)
                chis.append(self.vp * O[sel].var())
            direct.append(dict(y=r["y"], n=r["n"], tau=r["tau"], dtau=r["dtau"], neff=r["neff"],
                               block=r["block"], block_over_tau=r["block_over_tau"],
                               phi2=float(O.mean() - self.off),
                               phi2_err=float(O.std(ddof=1) * math.sqrt(2 * r["tau"] / r["n"])),
                               chi=float(self.vp * O.var()), chi_err=ST.jackknife(chis, self.vp * O.var()),
                               B4=float(1 - (O ** 4).mean() / (3 * (O ** 2).mean() ** 2)),
                               tau_hop=r["tauL"], start=r["start"], id=r["id"]))
        return dict(bG=self.bG, L=self.L, Lg2=4 * self.L / self.bG, x=self.x, z=self.z, u1=self.u1,
                    V=self.V, vphys=self.vp, n_runs=len(self.runs), ys=[r["y"] for r in self.runs],
                    N_meas_total=int(sum(r["n"] for r in self.runs)),
                    N_eff_total=float(sum(r["neff"] for r in self.runs)),
                    min_block_over_tau=float(min(r["block_over_tau"] for r in self.runs)),
                    fs_iters=fs.iters, fs_grad=fs.grad_norm, fs_f=list(map(float, fs.f)),
                    peaks=full, peaks_err=err, curve=cur.tolist(), runs=direct,
                    window=[self.lo, self.hi])


# ------------------------------------------------------------------ fits
def fit_inf_volume(Lg2s, vals, errs):
    """y_c(L) = y_c(inf) + c / (L g^2)^3 (linear in 1/V_phys); also the constant fit over the two
    largest volumes. Returns dict."""
    v = 1.0 / np.asarray(Lg2s, float) ** 3
    out = {}
    if len(v) >= 3:
        c, cov, chi2, dof = ST.wlsq(v, vals, errs, 1)
        out["lin_invV"] = dict(c=list(map(float, c)), err=float(math.sqrt(cov[0, 0])), chi2=chi2, dof=dof)
    order = np.argsort(Lg2s)[::-1][:2]
    w = 1.0 / np.asarray(errs, float)[order] ** 2
    m = float((np.asarray(vals, float)[order] * w).sum() / w.sum())
    out["const_2largest"] = dict(c=[m], err=float(1 / math.sqrt(w.sum())))
    return out


def fit_continuum(bGs, vals, errs, deg):
    c, cov, chi2, dof = ST.wlsq(1.0 / np.asarray(bGs, float), vals, errs, deg)
    return dict(c=list(map(float, c)), err=float(math.sqrt(cov[0, 0])), cov=cov.tolist(), chi2=chi2, dof=dof,
                chi2_dof=(chi2 / dof if dof > 0 else float("nan")))
