"""m15_stats.py -- statistics for M15: Madras-Sokal tau_int, blocked jackknife, Ferrenberg-Swendsen
multi-histogram reweighting in y, susceptibility peaks, Binder cumulant, FSS and continuum fits.

Reweighting variable.  y enters the lattice action only through beta_2 sum_x R^2 with
d beta_2/dy = 64/beta_G^3, so a configuration with E = sum_x R^2 generated at y_k carries the
weight exp(-a (y - y_k) E), a = 64/beta_G^3 (m15_lattice_map.dS_dy).
Observables: O = Rbar^2 = E/V;  chi = (4L/beta_G)^3 Var(O)  (= V g_3^6 Var(phi^dag phi/g_3^2));
d<O>/dy = -a V Var(O) = -chi exactly (fluctuation-dissipation);  chi_L = (4L/beta_G)^3 Var(hop/3V);
B_4 = 1 - <O^4>/(3 <O^2>^2).
"""
import math

import numpy as np
from scipy.optimize import minimize_scalar


# ------------------------------------------------------------------ autocorrelation
def tau_int(x, c=6.0, wmax=None):
    """Madras-Sokal integrated autocorrelation time with automatic window W >= c tau_int(W).
    Returns (tau, dtau, W)."""
    x = np.asarray(x, float)
    n = len(x)
    y = x - x.mean()
    v = y.var()
    if v == 0 or n < 8:
        return 0.5, 0.0, 0
    m = 1 << int(math.ceil(math.log2(2 * n)))
    f = np.fft.rfft(y, m)
    acf = np.fft.irfft(f * np.conj(f), m)[:n] / (v * np.arange(n, 0, -1))
    wmax = n // 4 if wmax is None else wmax
    tau = 0.5
    W = 0
    for W in range(1, wmax):
        tau += acf[W]
        if W >= c * tau:
            break
    dtau = tau * math.sqrt(2.0 * (2 * W + 1) / n)
    return float(tau), float(dtau), int(W)


def block_ids(n, nblk):
    """Assign n consecutive measurements to nblk contiguous blocks (equal size, remainder dropped)."""
    bl = n // nblk
    ids = np.full(n, -1, dtype=int)
    ids[: bl * nblk] = np.repeat(np.arange(nblk), bl)
    return ids, bl


def jackknife(samples, full):
    s = np.asarray(samples, float)
    n = len(s)
    return float(math.sqrt((n - 1) / n * ((s - s.mean(0)) ** 2).sum(0))) if s.ndim == 1 else \
        np.sqrt((n - 1) / n * ((s - s.mean(0)) ** 2).sum(0))


# ------------------------------------------------------------------ multi-histogram
class MultiHist:
    """Ferrenberg-Swendsen multi-histogram (WHAM) in y for one (beta_G, L, x, z) ensemble set.

    runs: list of dicts with keys y, E (array of sum_x R^2), O (dict of extra observables arrays),
    g (statistical inefficiency 2 tau_int of E; N_k -> N_k/g_k)."""

    def __init__(self, a, runs, mask=None, f0=None, tol=1e-12, maxit=20000):
        self.a = a
        self.ys = np.array([r["y"] for r in runs])
        self.E = [np.asarray(r["E"], float) for r in runs]
        self.extra = [r.get("O", {}) for r in runs]
        self.g = np.array([max(r.get("g", 1.0), 1.0) for r in runs])
        self.mask = mask
        sel = (lambda k, arr: arr) if mask is None else (lambda k, arr: arr[mask[k]])
        self.Eall = np.concatenate([sel(k, e) for k, e in enumerate(self.E)])
        self.Ek = [sel(k, e) for k, e in enumerate(self.E)]
        self.Nk = np.array([len(e) for e in self.Ek], float) / self.g
        self.Oall = {}
        if self.extra and self.extra[0]:
            for key in self.extra[0]:
                self.Oall[key] = np.concatenate([sel(k, ex[key]) for k, ex in enumerate(self.extra)])
        self.E0 = self.Eall.mean()
        self.e = self.Eall - self.E0             # shift for numerical range
        self.f = self._solve(f0, tol, maxit)

    def _logden(self, f):
        # log sum_m N_m exp(f_m - a y_m e_i)
        A = np.log(self.Nk)[None, :] + f[None, :] - self.a * self.ys[None, :] * self.e[:, None]
        mx = A.max(1)
        return mx + np.log(np.exp(A - mx[:, None]).sum(1))

    def _solve(self, f0, tol, maxit):
        K = len(self.ys)
        f = np.zeros(K) if f0 is None else np.array(f0, float)
        for it in range(maxit):
            ld = self._logden(f)
            B = -self.a * self.ys[None, :] * self.e[:, None] - ld[:, None]
            mx = B.max(0)
            fn = -(mx + np.log(np.exp(B - mx[None, :]).sum(0)))
            fn -= fn[0]
            if np.max(np.abs(fn - f)) < tol:
                f = fn
                break
            f = fn
        self.iters = it + 1
        self._ld = self._logden(f)
        return f

    def weights(self, y):
        lw = -self.a * y * self.e - self._ld
        lw -= lw.max()
        w = np.exp(lw)
        return w / w.sum()

    def moments(self, y, V):
        w = self.weights(y)
        O = self.Eall / V
        m1 = (w * O).sum()
        d = O - m1
        m2c = (w * d * d).sum()
        m2 = (w * O * O).sum()
        m4 = (w * O ** 4).sum()
        return m1, m2c, m2, m4

    def expect(self, y, key):
        return float((self.weights(y) * self.Oall[key]).sum())

    def var(self, y, key):
        w = self.weights(y)
        o = self.Oall[key]
        m = (w * o).sum()
        return float((w * (o - m) ** 2).sum())

    def neff_at(self, y):
        """Kish effective sample size of the reweighted ensemble at y (reweighting quality)."""
        w = self.weights(y)
        return float(1.0 / (w * w).sum())


def chi_curve(mh, y, V, vphys):
    return vphys * mh.moments(y, V)[1]


def find_peak(fun, lo, hi, ngrid=81):
    ys = np.linspace(lo, hi, ngrid)
    vals = np.array([fun(v) for v in ys])
    k = int(np.argmax(vals))
    a, b = ys[max(k - 1, 0)], ys[min(k + 1, ngrid - 1)]
    res = minimize_scalar(lambda v: -fun(v), bounds=(a, b), method="bounded",
                          options={"xatol": 1e-7 * max(1.0, abs(hi - lo))})
    edge = (k == 0) or (k == ngrid - 1)
    return float(res.x), float(-res.fun), edge


def find_min(fun, lo, hi, ngrid=81):
    y, v, edge = find_peak(lambda t: -fun(t), lo, hi, ngrid)
    return y, -v, edge


# ------------------------------------------------------------------ fits
def wlsq(xv, yv, sv, deg):
    """Weighted least squares polynomial fit; returns coeffs (low->high), cov, chi2, dof."""
    xv, yv, sv = map(lambda a: np.asarray(a, float), (xv, yv, sv))
    A = np.vander(xv, deg + 1, increasing=True)
    W = 1.0 / sv ** 2
    M = A.T @ (A * W[:, None])
    cov = np.linalg.inv(M)
    c = cov @ (A.T @ (W * yv))
    r = (yv - A @ c) / sv
    chi2 = float((r * r).sum())
    dof = len(xv) - (deg + 1)
    return c, cov, chi2, dof


def fit_powerlaw(Ls, vals, errs):
    """ln(chi_max) = c0 + p ln L  (FSS exponent p)."""
    lv = np.log(np.asarray(vals, float))
    le = np.asarray(errs, float) / np.asarray(vals, float)
    c, cov, chi2, dof = wlsq(np.log(np.asarray(Ls, float)), lv, le, 1)
    return float(c[1]), float(math.sqrt(cov[1, 1])), chi2, dof
