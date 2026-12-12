"""m15_kernel.py -- ctypes wrapper for src/su2u1_higgs_3d.c and a pure-Python reference.

The pure-Python reference (class PyRef) re-implements every update and measurement of the C
kernel with the same floating-point operations in the same order and the same per-site
xoshiro256++ streams, so that a C sweep and a Python sweep from the same state agree exactly
(kernel test 1A).
"""
import ctypes
import hashlib
import math
import os
import subprocess

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "src", "su2u1_higgs_3d.c")
LIB = os.path.join(HERE, "build", "libsu2u1_3d.so")
CFLAGS = ["-std=c99", "-O3", "-fopenmp", "-ffp-contract=off", "-shared", "-fPIC"]
NOBS = 6
OBS_NAMES = ["sum_R2", "sum_R4", "sum_hop", "sum_plaqG", "sum_alphaP2", "sum_cosalphaP"]
MASK = (1 << 64) - 1
TWO_PI = 6.283185307179586


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_lib(force=False):
    """Compile the kernel (gcc -O3 -fopenmp -shared -fPIC); returns build info."""
    os.makedirs(os.path.dirname(LIB), exist_ok=True)
    stamp = LIB + ".srcsha256"
    src_sha = sha256_file(SRC)
    if force or not os.path.exists(LIB) or not os.path.exists(stamp) or open(stamp).read().strip() != src_sha:
        cmd = ["gcc"] + CFLAGS + ["-o", LIB, SRC, "-lm"]
        subprocess.run(cmd, check=True)
        with open(stamp, "w") as f:
            f.write(src_sha + "\n")
    gccv = subprocess.run(["gcc", "--version"], capture_output=True, text=True).stdout.splitlines()[0]
    return {"cmd": " ".join(["gcc"] + CFLAGS + ["-o", "build/libsu2u1_3d.so", "src/su2u1_higgs_3d.c", "-lm"]),
            "src_sha256": src_sha, "gcc": gccv}


_lib = None


def lib():
    global _lib
    if _lib is None:
        build_lib()
        L = ctypes.CDLL(LIB)
        P = ctypes.POINTER
        dp, ip, up_, lp = P(ctypes.c_double), P(ctypes.c_int), P(ctypes.c_uint64), P(ctypes.c_long)
        L.m15_seed_rng.argtypes = [ctypes.c_int, ctypes.c_uint64, up_]
        L.m15_rng_draw.argtypes = [up_, ctypes.c_int, up_]
        L.m15_sweep.argtypes = [ctypes.c_int, ctypes.c_int, ip, ip, ip, ctypes.c_int, dp, dp, dp, dp, up_, dp,
                                ctypes.c_int, ctypes.c_int, lp]
        L.m15_measure.argtypes = [ctypes.c_int, ip, dp, dp, dp, dp, ctypes.c_int, ctypes.c_int, dp]
        L.m15_run.argtypes = [ctypes.c_int, ip, ip, ip, ctypes.c_int, dp, dp, dp, dp, up_, dp, ctypes.c_int,
                              ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, lp]
        L.m15_init_cs.argtypes = [ctypes.c_int, dp, dp]
        L.m15_nobs.restype = ctypes.c_int
        assert L.m15_nobs() == NOBS
        _lib = L
    return _lib


def _p(a, ct):
    return a.ctypes.data_as(ctypes.POINTER(ct))


class Lattice:
    """State of one L^3 periodic lattice (all arrays owned by numpy)."""

    def __init__(self, L, seed, u1=True):
        assert L % 2 == 0 and L >= 4
        self.L, self.V, self.u1 = L, L ** 3, int(bool(u1))
        V = self.V
        idx = np.arange(V)
        x, y, z = idx % L, (idx // L) % L, idx // (L * L)
        up = np.empty((V, 3), dtype=np.int32)
        dn = np.empty((V, 3), dtype=np.int32)
        for i, (dx, dy, dz) in enumerate([(1, 0, 0), (0, 1, 0), (0, 0, 1)]):
            up[:, i] = ((x + dx) % L) + L * (((y + dy) % L) + L * ((z + dz) % L))
            dn[:, i] = ((x - dx) % L) + L * (((y - dy) % L) + L * ((z - dz) % L))
        self.up = np.ascontiguousarray(up.ravel())
        self.dn = np.ascontiguousarray(dn.ravel())
        par = (x + y + z) % 2
        self.psites = np.ascontiguousarray(np.concatenate([idx[par == 0], idx[par == 1]]).astype(np.int32))
        self.npar0 = int((par == 0).sum())
        self.U = np.zeros(V * 3 * 4)
        self.A = np.zeros(V * 3)
        self.CS = np.zeros(V * 3 * 2)
        self.P = np.zeros(V * 4)
        self.rng = np.zeros(V * 4, dtype=np.uint64)
        self.seed = int(seed) & MASK
        lib().m15_seed_rng(V, ctypes.c_uint64(self.seed), _p(self.rng, ctypes.c_uint64))
        self.stats = np.zeros(10, dtype=np.int64)
        self.init_cs()

    def init_cs(self):
        lib().m15_init_cs(self.V * 3, _p(self.A, ctypes.c_double), _p(self.CS, ctypes.c_double))

    # ---------------------------------------------------------------- starts
    def cold(self, phi0=1.0):
        self.U[:] = 0.0
        self.U[0::4] = 1.0
        self.A[:] = 0.0
        self.P[:] = 0.0
        self.P[0::4] = phi0
        self.init_cs()

    def hot(self, seed, phi_sd=0.3, alpha_sd=0.0):
        g = np.random.Generator(np.random.PCG64(seed))
        u = g.normal(size=(self.V * 3, 4))
        u /= np.linalg.norm(u, axis=1)[:, None]
        self.U[:] = u.ravel()
        self.A[:] = alpha_sd * g.normal(size=self.V * 3) if self.u1 else 0.0
        self.P[:] = phi_sd * g.normal(size=self.V * 4)
        self.init_cs()

    # ---------------------------------------------------------------- kernel calls
    def sweep(self, mode, pars, nthreads=4):
        pars = np.ascontiguousarray(pars, dtype=np.float64)
        st = np.zeros(10, dtype=np.int64)
        lib().m15_sweep(int(mode), self.V, _p(self.up, ctypes.c_int), _p(self.dn, ctypes.c_int),
                        _p(self.psites, ctypes.c_int), self.npar0, _p(self.U, ctypes.c_double),
                        _p(self.A, ctypes.c_double), _p(self.CS, ctypes.c_double), _p(self.P, ctypes.c_double),
                        _p(self.rng, ctypes.c_uint64), _p(pars, ctypes.c_double), self.u1, int(nthreads),
                        _p(st, ctypes.c_long))
        self.stats += st
        return st

    def measure(self, nthreads=4):
        out = np.zeros(NOBS)
        lib().m15_measure(self.L, _p(self.up, ctypes.c_int), _p(self.U, ctypes.c_double),
                          _p(self.A, ctypes.c_double), _p(self.CS, ctypes.c_double), _p(self.P, ctypes.c_double),
                          self.u1, int(nthreads), _p(out, ctypes.c_double))
        return out

    def run(self, pars, n_meas, n_or, nthreads=4):
        pars = np.ascontiguousarray(pars, dtype=np.float64)
        series = np.zeros(n_meas * NOBS)
        st = np.zeros(10, dtype=np.int64)
        lib().m15_run(self.L, _p(self.up, ctypes.c_int), _p(self.dn, ctypes.c_int),
                      _p(self.psites, ctypes.c_int), self.npar0, _p(self.U, ctypes.c_double),
                      _p(self.A, ctypes.c_double), _p(self.CS, ctypes.c_double), _p(self.P, ctypes.c_double),
                      _p(self.rng, ctypes.c_uint64),
                      _p(pars, ctypes.c_double), self.u1, int(n_meas), int(n_or), int(nthreads),
                      _p(series, ctypes.c_double), _p(st, ctypes.c_long))
        self.stats += st
        return series.reshape(n_meas, NOBS)

    def state(self):
        return {"U": self.U.copy(), "A": self.A.copy(), "CS": self.CS.copy(), "P": self.P.copy(),
                "rng": self.rng.copy()}

    def set_state(self, st):
        self.U[:] = st["U"]
        self.A[:] = st["A"]
        self.CS[:] = st["CS"]
        self.P[:] = st["P"]
        self.rng[:] = st["rng"]


def action_from_sums(sums, V, pars):
    """S = beta_G (3V - sum P) + beta_Y/2 sum alpha_P^2 - beta_H sum hop + beta_2 sum R^2 + beta_4 sum R^4."""
    bG, bY, bH, b2, b4 = pars
    s = bG * (3 * V - sums[3]) - bH * sums[2] + b2 * sums[0] + b4 * sums[1]
    if bY > 0 and math.isfinite(bY):
        s += 0.5 * bY * sums[4]
    return s


def sd_identity(sums, V, pars):
    """Higgs Schwinger-Dyson observable per site: (1/V) sum_x phi.dS/dphi, exact expectation 4."""
    bG, bY, bH, b2, b4 = pars
    return (-2.0 * bH * sums[..., 2] + 2.0 * b2 * sums[..., 0] + 4.0 * b4 * sums[..., 1]) / V


# =====================================================================================
# Pure-Python reference implementation (same operations, same order, same RNG streams)
# =====================================================================================
def _rotl(x, k):
    return ((x << k) | (x >> (64 - k))) & MASK


def py_xo_next(s):
    result = (_rotl((s[0] + s[3]) & MASK, 23) + s[0]) & MASK
    t = (s[1] << 17) & MASK
    s[2] ^= s[0]
    s[3] ^= s[1]
    s[1] ^= s[2]
    s[0] ^= s[3]
    s[2] ^= t
    s[3] = _rotl(s[3], 45)
    return result


def py_splitmix64(state):
    state[0] = (state[0] + 0x9E3779B97F4A7C15) & MASK
    z = state[0]
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return z ^ (z >> 31)


def py_seed_rng(V, seed):
    out = []
    for s in range(V):
        sm = [(seed ^ ((0xD1B54A32D192ED03 * (s + 1)) & MASK)) & MASK]
        out.append([py_splitmix64(sm) for _ in range(4)])
    return out


def py_u01(s):
    return (py_xo_next(s) >> 11) * 2.0 ** -53


def py_gauss2(s):
    u1 = 1.0 - py_u01(s)
    u2 = py_u01(s)
    r = math.sqrt(-2.0 * math.log(u1))
    th = TWO_PI * u2
    return r * math.cos(th), r * math.sin(th)


def qmul(a, b):
    c0 = a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    c1 = a[0] * b[1] + b[0] * a[1] - (a[2] * b[3] - a[3] * b[2])
    c2 = a[0] * b[2] + b[0] * a[2] - (a[3] * b[1] - a[1] * b[3])
    c3 = a[0] * b[3] + b[0] * a[3] - (a[1] * b[2] - a[2] * b[1])
    return [c0, c1, c2, c3]


def qmul_ad(a, b):
    c0 = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
    c1 = a[0] * b[1] - b[0] * a[1] + (a[2] * b[3] - a[3] * b[2])
    c2 = a[0] * b[2] - b[0] * a[2] + (a[3] * b[1] - a[1] * b[3])
    c3 = a[0] * b[3] - b[0] * a[3] + (a[1] * b[2] - a[2] * b[1])
    return [c0, c1, c2, c3]


def qmul_bd(a, b):
    c0 = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
    c1 = b[0] * a[1] - a[0] * b[1] + (a[2] * b[3] - a[3] * b[2])
    c2 = b[0] * a[2] - a[0] * b[2] + (a[3] * b[1] - a[1] * b[3])
    c3 = b[0] * a[3] - a[0] * b[3] + (a[1] * b[2] - a[2] * b[1])
    return [c0, c1, c2, c3]


def qnormalize(q):
    n = math.sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3])
    return [q[0] / n, q[1] / n, q[2] / n, q[3] / n]


class PyRef:
    """Pure-Python mirror of the C kernel, operating on Python lists copied from a Lattice."""

    def __init__(self, lat):
        self.L, self.V, self.u1 = lat.L, lat.V, lat.u1
        self.up = [int(v) for v in lat.up]
        self.dn = [int(v) for v in lat.dn]
        self.psites = [int(v) for v in lat.psites]
        self.npar0 = lat.npar0
        V = self.V
        self.U = [[float(lat.U[4 * (3 * s + i) + k]) for k in range(4)] for s in range(V) for i in range(3)]
        self.A = [float(v) for v in lat.A]
        self.CS = [[math.cos(a), math.sin(a)] for a in self.A]
        self.P = [[float(lat.P[4 * s + k]) for k in range(4)] for s in range(V)]
        self.rng = [[int(lat.rng[4 * s + k]) for k in range(4)] for s in range(V)]

    def Ul(self, s, i):
        return self.U[3 * s + i]

    def staple_sum(self, s, i):
        St = [0.0, 0.0, 0.0, 0.0]
        up, dn = self.up, self.dn
        xpi = up[3 * s + i]
        for j in range(3):
            if j == i:
                continue
            xpj = up[3 * s + j]
            xmj = dn[3 * s + j]
            xpimj = dn[3 * xpi + j]
            t1 = qmul_bd(self.Ul(xpi, j), self.Ul(xpj, i))
            t2 = qmul_bd(t1, self.Ul(s, j))
            St = [St[k] + t2[k] for k in range(4)]
            t1 = qmul(self.Ul(xmj, i), self.Ul(xpimj, j))
            t2 = qmul_ad(t1, self.Ul(xmj, j))
            St = [St[k] + t2[k] for k in range(4)]
        return St

    def link_M(self, s, i, bG, bH):
        St = self.staple_sum(s, i)
        xpi = self.up[3 * s + i]
        if self.u1:
            cs = self.CS[3 * s + i]
            E = [cs[0], 0.0, 0.0, -cs[1]]
            t = qmul(self.P[xpi], E)
            H = qmul_bd(t, self.P[s])
        else:
            H = qmul_bd(self.P[xpi], self.P[s])
        return [bG * St[k] + bH * H[k] for k in range(4)]

    def su2_hb(self, s, i, bG, bH):
        M = self.link_M(s, i, bG, bH)
        k = math.sqrt(M[0] * M[0] + M[1] * M[1] + M[2] * M[2] + M[3] * M[3])
        V0 = [M[0] / k, M[1] / k, M[2] / k, M[3] / k]
        rng = self.rng[s]
        trials = 0
        while True:
            trials += 1
            r1 = 1.0 - py_u01(rng)
            r2 = py_u01(rng)
            r3 = 1.0 - py_u01(rng)
            r4 = py_u01(rng)
            c = math.cos(TWO_PI * r2)
            lam2 = -(math.log(r1) + c * c * math.log(r3)) / (2.0 * k)
            if r4 * r4 <= 1.0 - lam2:
                break
        w0 = 1.0 - 2.0 * lam2
        ct = 2.0 * py_u01(rng) - 1.0
        ph = TWO_PI * py_u01(rng)
        st = math.sqrt(1.0 - ct * ct)
        wr = math.sqrt(1.0 - w0 * w0)
        W = [w0, wr * st * math.cos(ph), wr * st * math.sin(ph), wr * ct]
        self.U[3 * s + i] = qnormalize(qmul_bd(W, V0))
        return trials

    def su2_or(self, s, i, bG, bH):
        M = self.link_M(s, i, bG, bH)
        k = math.sqrt(M[0] * M[0] + M[1] * M[1] + M[2] * M[2] + M[3] * M[3])
        V0 = [M[0] / k, M[1] / k, M[2] / k, M[3] / k]
        W = qmul(self.U[3 * s + i], V0)
        q = qmul(V0, W)
        q = [q[0], -q[1], -q[2], -q[3]]
        self.U[3 * s + i] = qnormalize(q)

    def u1_local(self, s, i, bY):
        up, dn, A = self.up, self.dn, self.A
        xpi = up[3 * s + i]
        B = 0.0
        for j in range(3):
            if j == i:
                continue
            xpj = up[3 * s + j]
            xmj = dn[3 * s + j]
            xpimj = dn[3 * xpi + j]
            c1 = A[3 * xpi + j] - A[3 * xpj + i] - A[3 * s + j]
            c2 = A[3 * xmj + i] + A[3 * xpimj + j] - A[3 * xmj + j]
            B = B + (c1 - c2)
        mu = -0.25 * B
        sig = 0.5 / math.sqrt(bY)
        t = qmul_ad(self.P[s], self.U[3 * s + i])
        Q = qmul(t, self.P[xpi])
        return mu, sig, Q[0], Q[3]

    def u1_hb(self, s, i, bY, bH):
        mu, sig, q0, q3 = self.u1_local(s, i, bY)
        C = math.sqrt(q0 * q0 + q3 * q3)
        rng = self.rng[s]
        trials = 0
        while True:
            trials += 1
            g1, g2 = py_gauss2(rng)
            an = mu + sig * g1
            ca = math.cos(an)
            sa = math.sin(an)
            u = py_u01(rng)
            if u < math.exp(bH * (q0 * ca + q3 * sa - C)):
                break
        self.A[3 * s + i] = an
        self.CS[3 * s + i] = [ca, sa]
        return trials

    def u1_or(self, s, i, bY, bH):
        mu, sig, q0, q3 = self.u1_local(s, i, bY)
        ao = self.A[3 * s + i]
        an = 2.0 * mu - ao
        ca, sa = math.cos(an), math.sin(an)
        cso = self.CS[3 * s + i]
        dS = -bH * ((q0 * ca + q3 * sa) - (q0 * cso[0] + q3 * cso[1]))
        u = py_u01(self.rng[s])
        if u < math.exp(-dS):
            self.A[3 * s + i] = an
            self.CS[3 * s + i] = [ca, sa]
            return 1
        return 0

    def higgs_F(self, s):
        F = [0.0, 0.0, 0.0, 0.0]
        for i in range(3):
            xp = self.up[3 * s + i]
            xm = self.dn[3 * s + i]
            if self.u1:
                cs = self.CS[3 * s + i]
                E = [cs[0], 0.0, 0.0, -cs[1]]
                t = qmul(self.U[3 * s + i], self.P[xp])
                f = qmul(t, E)
            else:
                f = qmul(self.U[3 * s + i], self.P[xp])
            F = [F[k] + f[k] for k in range(4)]
            if self.u1:
                cs = self.CS[3 * xm + i]
                E = [cs[0], 0.0, 0.0, -cs[1]]
                t = qmul_ad(self.U[3 * xm + i], self.P[xm])
                f = qmul_bd(t, E)
            else:
                f = qmul_ad(self.U[3 * xm + i], self.P[xm])
            F = [F[k] + f[k] for k in range(4)]
        return F

    def higgs_hb(self, s, bH, b2, b4):
        F = self.higgs_F(s)
        c = 0.5 * bH / b2
        m = [c * F[0], c * F[1], c * F[2], c * F[3]]
        sd = math.sqrt(0.5 / b2)
        rng = self.rng[s]
        trials = 0
        while True:
            trials += 1
            g0, g1 = py_gauss2(rng)
            g2, g3 = py_gauss2(rng)
            p = [m[0] + sd * g0, m[1] + sd * g1, m[2] + sd * g2, m[3] + sd * g3]
            r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2] + p[3] * p[3]
            u = py_u01(rng)
            if u < math.exp(-b4 * r2 * r2):
                break
        self.P[s] = p
        return trials

    def higgs_or(self, s, bH, b2, b4):
        F = self.higgs_F(s)
        c = 0.5 * bH / b2
        m = [c * F[0], c * F[1], c * F[2], c * F[3]]
        q = self.P[s]
        p = [2.0 * m[0] - q[0], 2.0 * m[1] - q[1], 2.0 * m[2] - q[2], 2.0 * m[3] - q[3]]
        r2n = p[0] * p[0] + p[1] * p[1] + p[2] * p[2] + p[3] * p[3]
        r2o = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]
        dS = b4 * (r2n * r2n - r2o * r2o)
        u = py_u01(self.rng[s])
        if u < math.exp(-dS):
            self.P[s] = p
            return 1
        return 0

    def sweep(self, mode, pars):
        bG, bY, bH, b2, b4 = [float(v) for v in pars]
        V, n0 = self.V, self.npar0
        groups = [self.psites[:n0], self.psites[n0:]]
        st = [0] * 10
        for i in range(3):
            for g in groups:
                for s in g:
                    if mode == 0:
                        st[0] += self.su2_hb(s, i, bG, bH)
                    else:
                        self.su2_or(s, i, bG, bH)
                st[1] += len(g)
        if self.u1:
            for i in range(3):
                for g in groups:
                    for s in g:
                        if mode == 0:
                            st[2] += self.u1_hb(s, i, bY, bH)
                        else:
                            st[4] += self.u1_or(s, i, bY, bH)
                    if mode == 0:
                        st[3] += len(g)
                    else:
                        st[5] += len(g)
        for g in groups:
            for s in g:
                if mode == 0:
                    st[6] += self.higgs_hb(s, bH, b2, b4)
                else:
                    st[8] += self.higgs_or(s, bH, b2, b4)
            if mode == 0:
                st[7] += len(g)
            else:
                st[9] += len(g)
        return st

    def measure(self):
        L, L2 = self.L, self.L * self.L
        planes = []
        for z in range(L):
            sR2 = sR4 = sH = sP = sA2 = sC = 0.0
            for s in range(z * L2, (z + 1) * L2):
                q = self.P[s]
                r2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]
                sR2 = sR2 + r2
                sR4 = sR4 + r2 * r2
                for i in range(3):
                    xp = self.up[3 * s + i]
                    t = qmul_ad(q, self.U[3 * s + i])
                    t2 = qmul(t, self.P[xp])
                    if self.u1:
                        cs = self.CS[3 * s + i]
                        h = t2[0] * cs[0] + t2[3] * cs[1]
                    else:
                        h = t2[0]
                    sH = sH + h
                for i in range(2):
                    for j in range(i + 1, 3):
                        xpi, xpj = self.up[3 * s + i], self.up[3 * s + j]
                        t = qmul(self.U[3 * s + i], self.U[3 * xpi + j])
                        t2 = qmul_bd(t, self.U[3 * xpj + i])
                        t3 = qmul_bd(t2, self.U[3 * s + j])
                        sP = sP + t3[0]
                        if self.u1:
                            ap = self.A[3 * s + i] + self.A[3 * xpi + j] - self.A[3 * xpj + i] - self.A[3 * s + j]
                            sA2 = sA2 + ap * ap
                            sC = sC + math.cos(ap)
            planes.append([sR2, sR4, sH, sP, sA2, sC])
        out = [0.0] * NOBS
        for z in range(L):
            for k in range(NOBS):
                out[k] = out[k] + planes[z][k]
        return out

    def arrays(self):
        U = np.array([c for q in self.U for c in q])
        P = np.array([c for q in self.P for c in q])
        A = np.array(self.A)
        rng = np.array([c for r in self.rng for c in r], dtype=np.uint64)
        CS = np.array([c for q in self.CS for c in q])
        return U, A, P, rng, CS
