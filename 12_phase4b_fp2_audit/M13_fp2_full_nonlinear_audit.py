#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Phase 4B - Mission 8 (M13): full nonlinear audit of the heavy-mediator image FP-2.

    S = int sqrt(-g) [ R/2 - mu0 sech^4(phi_c) sqrt(-X_c) + P(phi_c, Phi, X) ]
    FP-2:  P = -X/2 + c2 X^2 + s_g sqrt(2 c2 kap) X U + (3/5) mu0 h0 sech^5 phi_c + V0 sech(c Phi) + (kap/2) U^2,
           U = sech^n(phi_c) (Phi - lam phi_c),  n = 4 (fiducial)
    FP-1:  P = -L4 (sqrt(1 + X/L4) - 1) + (3/5) mu0 h0 sech^5 + V0 sech(c Phi) + (kap/2) sech^6 (Phi - lam phi_c)^2

Conventions: signature (-,+,+,+); X = g^{mu nu} d_mu Phi d_nu Phi < 0 on the background; rho + p = 2 X P_X;
c_Phi^2 = P_X / (P_X + 2 X P_XX).  Units: H_B = 1, M_Pl,red = 1 for the classical background; the action is
multiplied by mu^2 with mu = M_Pl/H_B = (sqrt(3)/2) (M_Pl/E_B)^2.

Everything is a FORWARD integration of the closed-form action from ekpyrotic initial data (constraint-exact,
phi_c used as the clock).  No reconstruction of any function from a target background is performed
(see the static zero-reconstruction audit in Part 1).  M8-M12 code is not present in this repository;
M13 is self-contained and is calibrated against the M12 registry values that were published for FP-1/FP-2.

Usage:  python M13_fp2_full_nonlinear_audit.py [--parts 1,2,3,4,5] [--quick]
"""
import os, sys, re, json, time, math, itertools, argparse, pickle, ast
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results')
os.makedirs(RES, exist_ok=True)
JSON_PATH = os.path.join(RES, 'M13_results.json')
LOG_PATH = os.path.join(RES, 'M13_log.txt')
CACHE = os.path.join(RES, 'cache')
os.makedirs(CACHE, exist_ok=True)
T_START = time.time()

# ----------------------------------------------------------------------------------------------
# 0. results store / log
# ----------------------------------------------------------------------------------------------
R = {}
if os.path.exists(JSON_PATH):
    try:
        R = json.load(open(JSON_PATH))
    except Exception:
        R = {}


def _conv(v):
    if isinstance(v, dict):
        return {str(k): _conv(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_conv(x) for x in v]
    if isinstance(v, (np.floating,)):
        return float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, np.ndarray):
        return [_conv(x) for x in v.tolist()]
    if isinstance(v, (mp.mpf,)):
        return float(v)
    if isinstance(v, float) and (math.isnan(v) or math.isinf(v)):
        return str(v)
    return v


PARTIALS = os.path.join(RES, 'partials')
os.makedirs(PARTIALS, exist_ok=True)
MY_KEYS = set()
PART_TAG = ['misc']


def put(key, val):
    R[key] = _conv(val)
    MY_KEYS.add(key)


def save():
    """each part writes its own partial file (parts may run as separate processes); merge_results() assembles the registry."""
    mine = {k_: R[k_] for k_ in sorted(MY_KEYS)}
    mine['meta.wall_s.%s' % PART_TAG[0]] = time.time() - T_START
    path = os.path.join(PARTIALS, 'part_%s.json' % PART_TAG[0])
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(mine, f, indent=1, sort_keys=True)
    os.replace(tmp, path)


def merge_results():
    out = {}
    for fn in sorted(os.listdir(PARTIALS)):
        if fn.endswith('.json'):
            out.update(json.load(open(os.path.join(PARTIALS, fn))))
    tmp = JSON_PATH + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True)
    os.replace(tmp, JSON_PATH)
    R.update(out)
    return out


def load_merged():
    for fn in sorted(os.listdir(PARTIALS)):
        if fn.endswith('.json'):
            for k_, v in json.load(open(os.path.join(PARTIALS, fn))).items():
                R.setdefault(k_, v)


def log(msg):
    line = '[%8.1fs] %s' % (time.time() - T_START, msg)
    print(line, flush=True)
    with open(LOG_PATH, 'a') as f:
        f.write(line + '\n')


# ----------------------------------------------------------------------------------------------
# 1. truncated Taylor series (jets); coefficients may be float, numpy arrays, mpf or mpc
# ----------------------------------------------------------------------------------------------
class Jet:
    __slots__ = ('c',)

    def __init__(self, c):
        self.c = list(c)

    @property
    def n(self):
        return len(self.c)

    @staticmethod
    def const(v, n):
        z = v * 0
        return Jet([v] + [z] * (n - 1))

    def cut(self, n=None):
        return Jet(self.c[:-1] if n is None else self.c[:n])

    def _co(self, o):
        return o if isinstance(o, Jet) else Jet.const(o, self.n)

    def __add__(self, o):
        o = self._co(o); m = min(self.n, o.n)
        return Jet([self.c[i] + o.c[i] for i in range(m)])
    __radd__ = __add__

    def __neg__(self):
        return Jet([-x for x in self.c])

    def __sub__(self, o):
        o = self._co(o); m = min(self.n, o.n)
        return Jet([self.c[i] - o.c[i] for i in range(m)])

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet([x * o for x in self.c])
        m = min(self.n, o.n); a, b = self.c, o.c
        out = []
        for k in range(m):
            s = a[0] * b[k]
            for i in range(1, k + 1):
                s = s + a[i] * b[k - i]
            out.append(s)
        return Jet(out)
    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, Jet):
            return Jet([x / o for x in self.c])
        m = min(self.n, o.n); a, b = self.c, o.c
        out = []
        for k in range(m):
            s = a[k]
            for i in range(1, k + 1):
                s = s - b[i] * out[k - i]
            out.append(s / b[0])
        return Jet(out)

    def __rtruediv__(self, o):
        return self._co(o) / self

    def __pow__(self, p):
        if isinstance(p, (int, np.integer)) or (isinstance(p, float) and p == int(p)) or \
                (isinstance(p, sp.Integer)):
            p = int(p)
            if p == 0:
                return Jet.const(self.c[0] * 0 + 1, self.n)
            if p < 0:
                return 1 / (self ** (-p))
            r = None; b = self
            while p:
                if p & 1:
                    r = b if r is None else r * b
                p >>= 1
                if p:
                    b = b * b
            return r
        if p == 0.5:
            return jsqrt(self)
        return jexp(jlog(self) * p)

    def deriv(self):
        return Jet([self.c[k] * k for k in range(1, self.n)])


def _isnum(x):
    return isinstance(x, (np.ndarray, float, int, np.floating, np.complexfloating, complex))


def _fn(x, name):
    if _isnum(x):
        return getattr(np, name)(x)
    return getattr(mp, name)(x)


def jexp(x):
    if not isinstance(x, Jet):
        return _fn(x, 'exp')
    a = x.c; n = x.n
    y = [_fn(a[0], 'exp')]
    for k in range(1, n):
        s = a[1] * y[k - 1]
        for i in range(2, k + 1):
            s = s + a[i] * y[k - i] * i
        y.append(s / k)
    return Jet(y)


def jlog(x):
    if not isinstance(x, Jet):
        return _fn(x, 'log')
    a = x.c; n = x.n
    y = [_fn(a[0], 'log')]
    for k in range(1, n):
        s = a[k] * k
        for i in range(1, k):
            s = s - y[i] * a[k - i] * i
        y.append(s / (a[0] * k))
    return Jet(y)


def jsqrt(x):
    if not isinstance(x, Jet):
        return _fn(x, 'sqrt')
    a = x.c; n = x.n
    y = [_fn(a[0], 'sqrt')]
    for k in range(1, n):
        s = a[k]
        for i in range(1, k):
            s = s - y[i] * y[k - i]
        y.append(s / (2 * y[0]))
    return Jet(y)


def _sgn(v):
    if isinstance(v, np.ndarray):
        return np.where(np.real(v) >= 0, 1.0, -1.0)
    if isinstance(v, (float, int, np.floating)):
        return 1.0 if v >= 0 else -1.0
    if isinstance(v, (complex, np.complexfloating)):
        return 1.0 if v.real >= 0 else -1.0
    if isinstance(v, mp.mpc):
        return mp.mpf(1) if v.real >= 0 else mp.mpf(-1)
    return mp.mpf(1) if v >= 0 else mp.mpf(-1)


def jcosh(x):
    e = jexp(x); return (e + 1 / e) / 2


def jsinh(x):
    e = jexp(x); return (e - 1 / e) / 2


def jtanh(x):
    if not isinstance(x, Jet):
        if _isnum(x):
            return np.tanh(x)
        return mp.tanh(x)
    s = _sgn(x.c[0]); sx = Jet([s * c for c in x.c])
    e = jexp(-2 * sx)
    r = (1 - e) / (1 + e)
    return Jet([s * c for c in r.c])


def jsech(x):
    if not isinstance(x, Jet):
        if _isnum(x):
            return 1 / np.cosh(x)
        return mp.sech(x)
    s = _sgn(x.c[0]); sx = Jet([s * c for c in x.c])
    e = jexp(-sx)
    return 2 * e / (1 + e * e)


JET_MODULE = {'exp': jexp, 'log': jlog, 'sqrt': jsqrt, 'cosh': jcosh, 'sinh': jsinh, 'tanh': jtanh, 'sech': jsech}


def _mp_wrap(jf, name):
    # exact integers such as sqrt(2) must be evaluated by mpmath on the high-precision path
    return lambda x: jf(x) if isinstance(x, Jet) else getattr(mp, name)(x)


JET_MODULE_MP = {k_: _mp_wrap(v, k_) for k_, v in JET_MODULE.items()}
MODS_NP = [JET_MODULE, 'numpy']
MODS_MP = [JET_MODULE_MP, 'mpmath']


def asjet(x, like):
    return x if isinstance(x, Jet) else Jet.const(like.c[0] * 0 + x, like.n)


# ----------------------------------------------------------------------------------------------
# 2. symbolic layer: closed-form families, reduced constraint-exact system, ADM expansion
# ----------------------------------------------------------------------------------------------
phi, F, X, lna = sp.symbols('phi F X lna', real=True)
r0, s0 = sp.symbols('r0 s0', real=True)
Hs, Xs, Fd, PD = sp.symbols('Hs Xs Fd PD', real=True)
MU0, H0S, V0S, CS = sp.symbols('mu0 h0 V0 c', positive=True)


def family(name, n=4):
    """closed-form covariant action of a family; returns P(phi_c, Phi, X), mu(phi_c), Mu = int mu dphi."""
    if name == 'fp1':
        L4, kap, lam = sp.symbols('L4 kap lam', positive=True)
        P = -L4 * (sp.sqrt(1 + X / L4) - 1) + sp.Rational(3, 5) * MU0 * H0S * sp.sech(phi) ** 5 + \
            V0S * sp.sech(CS * F) + kap / 2 * sp.sech(phi) ** 6 * (F - lam * phi) ** 2
        pars = (MU0, H0S, V0S, CS, L4, kap, lam)
        U = sp.sech(phi) ** 3 * (F - lam * phi); g = sp.Integer(0)
    elif name == 'fp2':
        c2, kap, lam, sg = sp.symbols('c2 kap lam sg', real=True)
        U = sp.sech(phi) ** n * (F - lam * phi)
        g = sg * sp.sqrt(2 * c2 * kap)
        P = -X / 2 + c2 * X ** 2 + g * X * U + sp.Rational(3, 5) * MU0 * H0S * sp.sech(phi) ** 5 + \
            V0S * sp.sech(CS * F) + kap / 2 * U ** 2
        pars = (MU0, H0S, V0S, CS, c2, kap, lam, sg)
    elif name == 'test':
        c2, kap, lam, gg, dd = sp.symbols('c2 kap lam g d', real=True)
        U = sp.sech(phi) ** n * (F - lam * phi)
        g = gg
        P = -X / 2 + c2 * X ** 2 + gg * X * U + dd * X ** 2 * sp.sech(phi) ** 2 + \
            sp.Rational(3, 5) * MU0 * H0S * sp.sech(phi) ** 5 + V0S * sp.sech(CS * F) + kap / 2 * U ** 2
        pars = (MU0, H0S, V0S, CS, c2, kap, lam, gg, dd)
    else:
        raise ValueError(name)
    mu = MU0 * sp.sech(phi) ** 4
    Mu = MU0 * (sp.tanh(phi) - sp.tanh(phi) ** 3 / 3)
    return dict(name=name, n=n, P=P, mu=mu, Mu=Mu, pars=pars, U=U, g=g)


def fluid_exprs():
    rho_f = r0 * sp.exp(-4 * lna) + s0 * sp.exp(-6 * lna)
    rpp_f = sp.Rational(4, 3) * r0 * sp.exp(-4 * lna) + 2 * s0 * sp.exp(-6 * lna)
    return rho_f, rpp_f


def reduced_exprs(fam):
    """closed-form solution of the two constraints C1: 3 mu H + P_phi = 0, C2: 3H^2 = 2 X P_X - P + rho_f."""
    P, mu = fam['P'], fam['mu']
    rho_f, rpp_f = fluid_exprs()
    if fam['name'] == 'fp1':
        Pphi = sp.diff(P, phi)
        Hexpr = -Pphi / (3 * mu)              # P_phi has no X dependence in FP-1
        L4 = fam['pars'][4]
        Vt = P.subs(X, 0)
        rho_kin = 3 * Hexpr ** 2 + Vt - rho_f
        rr = rho_kin / L4
        Xexpr = -L4 * rr * (2 + rr) / (1 + rr) ** 2   # cancellation-free DBI inversion
        disc = sp.Integer(1)
    else:
        U, g = fam['U'], fam['g']
        Pphi0 = sp.diff(P.subs(X, 0), phi)
        A = -Pphi0 / (3 * mu); B = -g * sp.diff(U, phi) / (3 * mu)
        c2 = fam['pars'][4]
        Vt = P.subs(X, 0)
        qa = 3 * c2 - 3 * B ** 2; qb = g * U - sp.Rational(1, 2) - 6 * A * B; qc = rho_f - Vt - 3 * A ** 2
        disc = qb ** 2 - 4 * qa * qc
        Xexpr = 2 * qc / (-qb + sp.sqrt(disc))        # branch continuously connected to X -> 0
        Hexpr = A + B * Xexpr
    return dict(H=Hexpr, X=Xexpr, rho_f=rho_f, rpp_f=rpp_f, disc=disc)


def phidot_exprs(fam):
    """phi_c-dot from d/dt of C1 (constraint consistency); Num/Dc with symbols Hs, Xs, Fd (= Phi-dot)."""
    P, mu = fam['P'], fam['mu']
    d = lambda *v: sp.diff(P, *v)
    PX, PXX, PF, PXF, PXp, Pp, Ppp, PpF = d(X), d(X, X), d(F), d(X, F), d(X, phi), d(phi), d(phi, phi), d(phi, F)
    _, rpp_f = fluid_exprs()
    cK = PX + 2 * X * PXX
    AF = -(PF + 2 * Fd * (PXF * Fd + 3 * Hs * PX)) / (2 * cK)
    BF = -Fd * PXp / cK
    Dc = 3 * sp.diff(mu, phi) * Hs + sp.Rational(3, 2) * mu ** 2 + Ppp - 2 * Fd * PXp * BF
    Num = 3 * mu * (X * PX + rpp_f / 2) - PpF * Fd + 2 * Fd * PXp * AF
    Hdot = -X * PX + mu * PD / 2 - rpp_f / 2
    sub = {X: Xs}
    return Num.subs(sub), Dc.subs(sub), Hdot.subs(sub), cK.subs(sub)


# ---- ADM expansion in Phi-comoving gauge (delta Phi = 0), fields zeta, alpha (N = 1 + alpha), psi (N_i = d_i psi),
#      pi (phi_c = phibar(t + pi)); M-trick removes pi-dot at quadratic order (total derivative d_t(sqrt(h) M)).
EPS = sp.Symbol('eps')
FZ, FZD, FAL, FPI, FPID, FD2Z, FD2P = sp.symbols('z zd al pi pid d2z d2p')
FGZZ, FGZP, FQP, FGPQ, FGQQ, FZPP, FGG = sp.symbols('gzz gzp Qp gpq gqq zpp gzzgpp')
AS, HSY = sp.symbols('a H', real=True)
NM = 5
MS = sp.symbols('M0:%d' % NM)
PS = {(i, j): sp.Symbol('p%d%d' % (i, j)) for i in range(5) for j in range(5) if i + j <= 4}
K2S = sp.Symbol('k2')
FIELD_SYMS = [FZ, FZD, FAL, FPI, FPID, FD2Z, FD2P, FGZZ, FGZP, FQP, FGPQ, FGQQ, FZPP, FGG]


def adm_nonlinear(z, zd, al, pi, pid, d2z, d2p, gzz, gzp, Qp, gpq, gqq, zpp, gzzgpp, a, H, Mfun, mfun, Pfun):
    """full nonlinear ADM Lagrangian (pointwise; no integration by parts), M-trick applied:
       sqrt(-g)[R/2 - mu sqrt(-X_c) + P] = Lg + Lc + Lp + (total derivatives)."""
    E3 = sp.exp(3 * z); E1 = sp.exp(z); q = sp.exp(-2 * z) / a ** 2
    N = 1 + al
    Lg = -a * E1 * N * (2 * d2z + gzz) + a ** 3 * E3 / N / 2 * (
        -6 * (H + zd) ** 2 + 4 * (H + zd) * q * (d2p + gzp) + q ** 2 * (Qp - 4 * zpp + 2 * gzzgpp))
    u = pid - q * gpq
    w = N ** 2 * q * gqq
    Lc = 3 * a ** 3 * E3 * (H + zd) * Mfun - a ** 3 * E3 * mfun * (sp.sqrt((1 + u) ** 2 - w) - (1 + pid))
    Lp = N * a ** 3 * E3 * Pfun
    return Lg + Lc + Lp


def adm_expand():
    """Taylor expansion to 4th order in (zeta, alpha, psi, pi, y = 1 - N^-2) with generic atoms; returns L_n."""
    e = EPS
    ser = lambda ex: sp.series(ex, e, 0, 5).removeO()
    S = {FZ: e * FZ, FZD: e * FZD, FAL: e * FAL, FPI: e * FPI, FPID: e * FPID, FD2Z: e * FD2Z, FD2P: e * FD2P,
         FGZZ: e ** 2 * FGZZ, FGZP: e ** 2 * FGZP, FQP: e ** 2 * FQP, FGPQ: e ** 2 * FGPQ, FGQQ: e ** 2 * FGQQ,
         FZPP: e ** 3 * FZPP, FGG: e ** 4 * FGG}
    z, zd, al, pi, pid = [S[s] for s in (FZ, FZD, FAL, FPI, FPID)]
    E3 = ser(sp.exp(3 * z)); E1 = ser(sp.exp(z)); Em2 = ser(sp.exp(-2 * z))
    invN = ser(1 / (1 + al))
    q = Em2 / AS ** 2
    Lg = -AS * E1 * (1 + al) * (2 * S[FD2Z] + S[FGZZ]) + AS ** 3 * E3 * invN / 2 * (
        -6 * (HSY + zd) ** 2 + 4 * (HSY + zd) * q * (S[FD2P] + S[FGZP]) + q ** 2 * (S[FQP] - 4 * S[FZPP] + 2 * S[FGG]))
    Mser = sum(MS[i] * pi ** i / sp.factorial(i) for i in range(NM))
    mser = sum(MS[i + 1] * pi ** i / sp.factorial(i) for i in range(NM - 1))
    u = pid - q * S[FGPQ]
    w = (1 + al) ** 2 * q * S[FGQQ]
    sq = ser((1 + u) * sp.sqrt(1 - w / (1 + u) ** 2) - (1 + pid))
    Lc = 3 * AS ** 3 * E3 * (HSY + zd) * Mser - AS ** 3 * E3 * mser * sq
    y = ser(1 - 1 / (1 + al) ** 2)
    Pser = sum(PS[(i, j)] * pi ** i * y ** j / (sp.factorial(i) * sp.factorial(j)) for (i, j) in PS)
    Lp = (1 + al) * AS ** 3 * E3 * Pser
    L = sp.expand(Lg + Lc + Lp)
    return [sp.expand(L.coeff(e, n)) for n in range(5)]


def quad_kernels(L2):
    ps = sp.Symbol('psi')
    L2k = sp.expand(L2.subs({FD2Z: -K2S * FZ, FD2P: -K2S * ps, FGZZ: K2S * FZ * FZ, FGZP: K2S * FZ * ps,
                             FGPQ: K2S * ps * FPI, FGQQ: K2S * FPI * FPI, FQP: 0}))
    v = [FAL, ps, FPI]; s = [FZ, FZD]
    K = sp.Matrix(3, 3, lambda i, j: sp.diff(L2k, v[i], v[j]))
    J = sp.Matrix(3, 2, lambda i, j: sp.diff(L2k, v[i], s[j]))
    Q = sp.Matrix(2, 2, lambda i, j: sp.diff(L2k, s[i], s[j]))
    return K, J, Q, L2k


_SYM = {}


def symbolic():
    if _SYM:
        return _SYM
    t0 = time.time()
    cp = os.path.join(CACHE, 'adm_symbolic.pkl')
    if os.path.exists(cp):
        Ln, KJQ = pickle.load(open(cp, 'rb'))
    else:
        Ln = adm_expand()
        K, J, Q, _ = quad_kernels(Ln[2])
        KJQ = (K, J, Q)
        pickle.dump((Ln, KJQ), open(cp, 'wb'))
    allsyms = sorted(set().union(*[e.free_symbols for e in Ln] + [m.free_symbols for m in KJQ]), key=str)
    fnames = {str(s) for s in FIELD_SYMS}
    coefsyms = [s for s in allsyms if str(s) not in fnames and str(s) != 'k2']
    _SYM.update(Ln=Ln, KJQ=KJQ, COEFSYMS=coefsyms, t=time.time() - t0)
    for tag, mods in (('np', MODS_NP), ('mp', MODS_MP)):
        _SYM['fK_' + tag] = sp.lambdify(coefsyms + [K2S], KJQ[0].tolist(), modules=mods)
        _SYM['fJ_' + tag] = sp.lambdify(coefsyms + [K2S], KJQ[1].tolist(), modules=mods)
        _SYM['fQ_' + tag] = sp.lambdify(coefsyms + [K2S], KJQ[2].tolist(), modules=mods)
    return _SYM


# ----------------------------------------------------------------------------------------------
# 3. forward model: constraint-exact reduced system with phi_c as the clock
# ----------------------------------------------------------------------------------------------
FP1 = dict(mu0=1.5, h0=1 / 6, V0=1.0, c=5.0, L4=1.0, kap=200.0, lam=1 / 3)
FP2 = dict(mu0=1.5, h0=0.3184913418441052, V0=0.22264431744924584, c=5.0, c2=16.10116356503025,
           kap=9.31002391091917, lam=0.8381022894074874, sg=1.0)
FP1_STR = dict(mu0='1.5', h0='1/6', V0='1', c='5', L4='1', kap='200', lam='1/3')
PHI_I, PHI_F = -20.0, 12.0


def mpval(v):
    if isinstance(v, str) and '/' in v:
        a, b = v.split('/')
        return mp.mpf(a) / mp.mpf(b)
    return mp.mpf(repr(v)) if not isinstance(v, str) else mp.mpf(v)


class Model:
    def __init__(self, name, pv, n=4, label=None):
        self.name, self.n = name, n
        self.pv = dict(pv)
        self.label = label or name
        fam = family(name, n)
        self.fam = fam
        self.pars = fam['pars']
        self.pvals = [float(self.pv[str(p)]) for p in self.pars]
        self.r0 = 0.0; self.s0 = 0.0
        if name in ('fp1', 'fp2'):
            ex = reduced_exprs(fam)
            Num, Dc, Hd, cK = phidot_exprs(fam)
            a5 = (phi, F, lna, r0, s0) + tuple(self.pars)
            a8 = (phi, F, lna, r0, s0, Hs, Xs, Fd) + tuple(self.pars)
            a9 = a8 + (PD,)
            self.ex = ex
            self.f = {}
            for tag, mods in (('np', 'numpy'), ('jet', MODS_NP), ('mp', MODS_MP)):
                self.f[tag] = dict(H=sp.lambdify(a5, ex['H'], modules=mods), X=sp.lambdify(a5, ex['X'], modules=mods),
                                   disc=sp.lambdify(a5, ex['disc'], modules=mods),
                                   Num=sp.lambdify(a8, Num, modules=mods), Dc=sp.lambdify(a8, Dc, modules=mods),
                                   Hd=sp.lambdify(a9, Hd, modules=mods), cK=sp.lambdify(a8, cK, modules=mods))
        P = fam['P']
        a3 = (phi, F, X) + tuple(self.pars)
        self.dP = {'np': {}, 'mp': {}}
        for i in range(5):
            for j in range(5 - i):
                ex_ = sp.diff(P, *([phi] * i + [X] * j)) if i + j > 0 else P
                self.dP['np'][(i, j)] = sp.lambdify(a3, ex_, modules=MODS_NP)
                self.dP['mp'][(i, j)] = sp.lambdify(a3, ex_, modules=MODS_MP)
        self.dPF = {'np': {}, 'mp': {}}
        for key, ex_ in (('F', sp.diff(P, F)), ('FF', sp.diff(P, F, F)), ('pF', sp.diff(P, phi, F)), ('XF', sp.diff(P, X, F)),
                         ('X', sp.diff(P, X)), ('XX', sp.diff(P, X, X)), ('pp', sp.diff(P, phi, phi)), ('p', sp.diff(P, phi))):
            self.dPF['np'][key] = sp.lambdify(a3, ex_, modules=MODS_NP)
            self.dPF['mp'][key] = sp.lambdify(a3, ex_, modules=MODS_MP)
        self.fMu = {'np': sp.lambdify((phi,) + tuple(self.pars), fam['Mu'], modules=MODS_NP),
                    'mp': sp.lambdify((phi,) + tuple(self.pars), fam['Mu'], modules=MODS_MP)}
        self.fmu = {'np': sp.lambdify((phi,) + tuple(self.pars), fam['mu'], modules=MODS_NP),
                    'mp': sp.lambdify((phi,) + tuple(self.pars), fam['mu'], modules=MODS_MP)}
        self.fdmu = {'np': sp.lambdify((phi,) + tuple(self.pars), sp.diff(fam['mu'], phi), modules=MODS_NP),
                     'mp': sp.lambdify((phi,) + tuple(self.pars), sp.diff(fam['mu'], phi), modules=MODS_MP)}
        self.fU = sp.lambdify((phi, F) + tuple(self.pars), fam['U'], modules=MODS_NP)
        self.fUd = sp.lambdify((phi, F) + tuple(self.pars), [sp.diff(fam['U'], phi), sp.diff(fam['U'], F)], modules=MODS_NP)
        self._mpv = None

    def mp_pvals(self):
        src = FP1_STR if (self.name == 'fp1' and self.pv == FP1) else self.pv
        return [mpval(src[str(p)]) if isinstance(src[str(p)], str) else mp.mpf(repr(float(src[str(p)])))
                for p in self.pars]

    # ---- state on the constraint surface
    def state(self, ph, Fv, la, tag='np', pv=None, r0v=None, s0v=None):
        f = self.f[tag]; pv = self.pvals if pv is None else pv
        r0v = self.r0 if r0v is None else r0v; s0v = self.s0 if s0v is None else s0v
        H = f['H'](ph, Fv, la, r0v, s0v, *pv); Xv = f['X'](ph, Fv, la, r0v, s0v, *pv)
        if tag == 'np':
            Fdv = np.sqrt(-Xv)
        else:
            Fdv = jsqrt(-Xv) if isinstance(Xv, Jet) else mp.sqrt(-Xv)
        Nm = f['Num'](ph, Fv, la, r0v, s0v, H, Xv, Fdv, *pv)
        D = f['Dc'](ph, Fv, la, r0v, s0v, H, Xv, Fdv, *pv)
        pd = Nm / D
        return H, Xv, Fdv, pd, Nm, D

    def Hdot(self, ph, Fv, la, tag='np'):
        H, Xv, Fdv, pd, Nm, D = self.state(ph, Fv, la, tag)
        return self.f[tag]['Hd'](ph, Fv, la, self.r0, self.s0, H, Xv, Fdv, *self.pvals, pd)

    def rhs_phi(self, ph, y):
        Fv, t, la = y
        H, Xv, Fdv, pd, _, _ = self.state(ph, Fv, la)
        return [Fdv / pd, 1.0 / pd, H / pd]

    def run(self, x0, F0, x1=PHI_F, method='DOP853', rtol=1e-13, atol=1e-15, r0v=0.0, s0v=0.0, max_step=np.inf):
        self.r0, self.s0 = r0v, s0v
        ev_fold = lambda x, y: self.state(x, y[0], y[2])[5]
        ev_fold.terminal = True
        ev_cusp = lambda x, y: self.state(x, y[0], y[2])[4]
        ev_cusp.terminal = True
        ev_disc = lambda x, y: self.f['np']['disc'](x, y[0], y[2], self.r0, self.s0, *self.pvals)
        ev_disc.terminal = True
        with np.errstate(all='ignore'):
            sol = solve_ivp(self.rhs_phi, (x0, x1), [F0, 0.0, 0.0], method=method, rtol=rtol, atol=atol,
                            dense_output=True, events=[ev_fold, ev_cusp, ev_disc], max_step=max_step)
        return sol

    # ---- Taylor-mode jets of the t-ODE (phi_c, Phi, ln a)
    def rhs_t_jet(self, y, tag):
        ph, Fv, la = y
        pv = self.pvals if tag == 'np' else self._mpv
        H, Xv, Fdv, pd, _, _ = self.state(ph, Fv, la, 'jet' if tag == 'np' else 'mp', pv=pv)
        return [pd, Fdv, H]

    def state_jet(self, y0, K, tag='np'):
        if tag == 'mp' and self._mpv is None:
            self._mpv = self.mp_pvals()
        ys = [[v] for v in y0]
        for n in range(K):
            J = [Jet(c) for c in ys]
            f = self.rhs_t_jet(J, tag)
            for i in range(3):
                fi = f[i]
                cn = fi.c[n] if isinstance(fi, Jet) else (fi if n == 0 else 0 * y0[i])
                ys[i].append(cn / (n + 1))
        return [Jet(c) for c in ys]


def attractor_F(pv, x0):
    """ekpyrotic scaling attractor at phi_c = x0 (portal and cuscuton terms exponentially small)."""
    c = pv['c']; p = 2 / c ** 2
    eF0 = (c ** 2 - 6) / (pv['V0'] * c ** 4)
    F0 = np.log(eF0) / c
    return F0 - (2 / c) * np.log(p / (2 * pv['h0'])) + (2 / c) * x0


def mp_params_of(model):
    return model.mp_pvals()


# ----------------------------------------------------------------------------------------------
# 4. atoms (Faa di Bruno), quadratic kernels, constraint legs, multilinear vertex engine
# ----------------------------------------------------------------------------------------------
def atoms_from_jets(model, ph, Fv, la, K, tag='np', pv=None):
    """atom jets of order K (K+1 coefficients) from jets of (phi_c, Phi, ln a) of order >= K+5."""
    pv = (model.pvals if tag == 'np' else model.mp_pvals()) if pv is None else pv
    dP = model.dP[tag]
    f = [ph]
    for m in range(4):
        f.append(f[-1].deriv())
    Fdot = Fv.deriv(); Xj = -(Fdot * Fdot)
    cut = lambda j: Jet(j.c[:K + 1])
    A = {}
    A['a'] = cut(jexp(la))
    A['H'] = cut(la.deriv())
    Mj = model.fMu[tag](ph, *pv)
    for i in range(5):
        A['M%d' % i] = cut(Mj)
        Mj = Mj.deriv()
    phc, Fc, Xc = cut(ph), cut(Fv), cut(Xj)
    f1, f2, f3, f4 = [cut(f[m]) for m in range(1, 5)]
    bell = {(1, 1): f1, (2, 1): f2, (2, 2): f1 * f1, (3, 1): f3, (3, 2): 3 * f1 * f2, (3, 3): f1 * f1 * f1,
            (4, 1): f4, (4, 2): 4 * f1 * f3 + 3 * f2 * f2, (4, 3): 6 * f1 * f1 * f2, (4, 4): f1 * f1 * f1 * f1}
    mX = -Xc
    for i in range(5):
        for j in range(5 - i):
            pw = mX ** j if j > 0 else 1
            if i == 0:
                s = dP[(0, j)](phc, Fc, Xc, *pv) * pw
            else:
                s = None
                for k in range(1, i + 1):
                    term = dP[(k, j)](phc, Fc, Xc, *pv) * bell[(i, k)]
                    s = term if s is None else s + term
                s = s * pw
            A['p%d%d' % (i, j)] = asjet(s, phc)
    A['_phi'] = phc; A['_F'] = Fc; A['_X'] = Xc
    return A


def model_atoms(model, y0, K, tag='np'):
    ph, Fv, la = model.state_jet(y0, K + 5, tag)
    return atoms_from_jets(model, ph, Fv, la, K, tag)


def inv3(M):
    a, b, c = M[0]; d, e, f = M[1]; g, h, i = M[2]
    A = e * i - f * h; Bc = -(d * i - f * g); C = d * h - e * g
    D = -(b * i - c * h); E = a * i - c * g; Fc = -(a * h - b * g)
    G = b * f - c * e; Hh = -(a * f - c * d); I = a * e - b * d
    det = a * A + b * Bc + c * C
    return [[A, D, G], [Bc, E, Hh], [C, Fc, I]], det


def atomvals(A):
    return [A[str(s)] for s in symbolic()['COEFSYMS']]


def leg_data(A, k2, tag='np'):
    """constraint solutions per leg in the (zeta, zeta-dot) basis + G_S, F_S, E0, E1 (jets lose one order)."""
    S = symbolic()
    av = atomvals(A); like = A['a']
    k2j = Jet.const(like.c[0] * 0 + k2, like.n)
    Km = S['fK_' + tag](*av, k2j); Jm = S['fJ_' + tag](*av, k2j); Qm = S['fQ_' + tag](*av, k2j)
    Km = [[asjet(Km[i][j], like) for j in range(3)] for i in range(3)]
    Jm = [[asjet(Jm[i][j], like) for j in range(2)] for i in range(3)]
    Qm = [[asjet(Qm[i][j], like) for j in range(2)] for i in range(2)]
    adj, det = inv3(Km)
    zero = Jet.const(like.c[0] * 0, like.n)
    KiJ = [[sum((adj[i][j] * Jm[j][b] for j in range(3)), zero) / det for b in range(2)] for i in range(3)]
    c = {u: [-KiJ[i][0], -KiJ[i][1]] for i, u in enumerate(['al', 'ps', 'pi'])}
    Mr = [[None, None], [None, None]]
    for p in range(2):
        for q in range(2):
            s = Qm[p][q]
            for i in range(3):
                s = s - Jm[i][p] * KiJ[i][q]
            Mr[p][q] = s
    Acoef = Mr[1][1] * 0.5; Bcoef = Mr[0][1] * 0.5; Ccoef = Mr[0][0] * 0.5
    a = A['a']
    G = Acoef / (a * a * a)
    FK = (Bcoef.deriv() - Ccoef.cut()) / k2j.cut() / a.cut()
    Gs = G.cut()
    Hc = A['H'].cut(); Gd = G.deriv()
    E1 = 3 * Hc + Gd / Gs
    E0 = FK * k2j.cut() / (Gs * (a * a).cut())
    cpz, cpzd = c['pi']
    cpz_, cpzd_ = cpz.cut(), cpzd.cut()
    pidz = cpz.deriv() - cpzd_ * E0
    pidzd = cpz_ + cpzd.deriv() - cpzd_ * E1
    one = Jet.const(like.c[0] * 0 + 1, like.n - 1); zz = Jet.const(like.c[0] * 0, like.n - 1)
    vec = {'z': [one, zz], 'zd': [zz, one], 'al': [c['al'][0].cut(), c['al'][1].cut()],
           'ps': [c['ps'][0].cut(), c['ps'][1].cut()], 'pi': [cpz_, cpzd_], 'pid': [pidz, pidzd]}
    return dict(vec=vec, G=Gs, F=FK, E0=E0, E1=E1, det=det, Mred=Mr, K=Km, Kinv=(adj, det), A=Acoef, B=Bcoef, C=Ccoef)


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


ATOMS = {
    'z': (['z'], lambda k: 1), 'zd': (['zd'], lambda k: 1), 'al': (['al'], lambda k: 1), 'pi': (['pi'], lambda k: 1),
    'pid': (['pid'], lambda k: 1),
    'd2z': (['z'], lambda k: -_dot(k[0], k[0])), 'd2p': (['ps'], lambda k: -_dot(k[0], k[0])),
    'gzz': (['z', 'z'], lambda k: -_dot(k[0], k[1])), 'gzp': (['z', 'ps'], lambda k: -_dot(k[0], k[1])),
    'Qp': (['ps', 'ps'], lambda k: _dot(k[0], k[1]) ** 2 - _dot(k[0], k[0]) * _dot(k[1], k[1])),
    'gpq': (['ps', 'pi'], lambda k: -_dot(k[0], k[1])), 'gqq': (['pi', 'pi'], lambda k: -_dot(k[0], k[1])),
    'zpp': (['z', 'ps', 'ps'], lambda k: _dot(k[0], k[1]) * _dot(k[1], k[2])),
    'gzzgpp': (['z', 'z', 'ps', 'ps'], lambda k: _dot(k[0], k[1]) * _dot(k[2], k[3])),
}


def parse_monomials(Ln_n):
    mons = []
    for term in sp.Add.make_args(sp.expand(Ln_n)):
        coef = sp.Integer(1); facs = []
        for base, e in term.as_powers_dict().items():
            nm = str(base)
            if nm in ATOMS:
                facs += [nm] * int(e)
            else:
                coef *= base ** e
        slots = []
        for f_ in facs:
            slots += ATOMS[f_][0]
        mons.append((coef, facs, slots))
    return mons


class VertexEngine:
    """multilinear Fourier-space vertices generated from the SymPy L_n (code generation by lambdify)."""

    def __init__(self):
        S = symbolic()
        self.mons = {n: parse_monomials(S['Ln'][n]) for n in (1, 2, 3, 4)}
        cs = S['COEFSYMS']
        self.fc = {(n, tag): [sp.lambdify(cs, c, modules=mods) for (c, f_, s_) in self.mons[n]]
                   for n in self.mons for tag, mods in (('np', MODS_NP), ('mp', MODS_MP))}

    def coefs(self, n, A, tag='np'):
        av = atomvals(A)
        return [f_(*av) for f_ in self.fc[(n, tag)]]

    def W(self, n, cvals, legs, nbasis):
        """sum over slot assignments (permutations) of legs; legs = [(kvec, {slot: [component per basis]})]."""
        res = {}
        perms = list(itertools.permutations(range(n)))
        for (coef, facs, slots), cv in zip(self.mons[n], cvals):
            for perm in perms:
                mf = 1; s0_ = 0
                for f_ in facs:
                    ns = len(ATOMS[f_][0])
                    mf = mf * ATOMS[f_][1]([legs[perm[s0_ + j]][0] for j in range(ns)])
                    s0_ += ns
                if isinstance(mf, (int, float)) and mf == 0:
                    continue
                vecs = [None] * n
                skip = False
                for s in range(n):
                    leg = perm[s]
                    v = legs[leg][1].get(slots[s])
                    if v is None:
                        skip = True; break
                    vecs[leg] = v
                if skip:
                    continue
                for idx in itertools.product(*[range(nb) for nb in nbasis]):
                    prod = None
                    for leg in range(n):
                        x_ = vecs[leg][idx[leg]]
                        prod = x_ if prod is None else prod * x_
                    term = prod * (cv * mf)
                    res[idx] = term if idx not in res else res[idx] + term
        return res


_VE = []


def VE():
    if not _VE:
        _VE.append(VertexEngine())
    return _VE[0]


S3R = math.sqrt(3.0)
EQUIL = [np.array([1, 0, 0.]), np.array([-0.5, S3R / 2, 0]), np.array([-0.5, -S3R / 2, 0])]
Q1 = [np.array([0, 0, 1.]), np.array([2 * math.sqrt(2) / 3, 0, -1 / 3]),
      np.array([-math.sqrt(2) / 3, math.sqrt(2 / 3), -1 / 3]), np.array([-math.sqrt(2) / 3, -math.sqrt(2 / 3), -1 / 3])]


def mp_vecs(which):
    s3 = mp.sqrt(3); s2 = mp.sqrt(2)
    if which == 'equil':
        return [[mp.mpf(1), 0, 0], [-mp.mpf(1) / 2, s3 / 2, 0], [-mp.mpf(1) / 2, -s3 / 2, 0]]
    return [[0, 0, mp.mpf(1)], [2 * s2 / 3, 0, -mp.mpf(1) / 3], [-s2 / 3, mp.sqrt(mp.mpf(2) / 3), -mp.mpf(1) / 3],
            [-s2 / 3, -mp.sqrt(mp.mpf(2) / 3), -mp.mpf(1) / 3]]


def tensor_ddt(T, E0i, E1i, E0j, E1j):
    d = lambda x: x.deriv()
    c = lambda x: x.cut()
    T00, T01, T10, T11 = T[(0, 0)], T[(0, 1)], T[(1, 0)], T[(1, 1)]
    E0i, E1i, E0j, E1j = c(E0i), c(E1i), c(E0j), c(E1j)
    N = {}
    N[(0, 0)] = d(T00) - c(T01) * E0j - c(T10) * E0i
    N[(0, 1)] = d(T01) + c(T00) - c(T01) * E1j - c(T11) * E0i
    N[(1, 0)] = d(T10) + c(T00) - c(T10) * E1i - c(T11) * E0j
    N[(1, 1)] = d(T11) + c(T01) + c(T10) - c(T11) * (E1i + E1j)
    return N


def source_B(cv3, kvi, kvj, LDi, LDj, like):
    ve = VE()
    p = [-(kvi[m] + kvj[m]) for m in range(3)]
    one = Jet.const(like.c[0] * 0 + 1, like.n)
    zero = Jet.const(like.c[0] * 0, like.n)
    B = {}
    for u in ('al', 'ps', 'pi', 'pid'):
        W = ve.W(3, cv3, [(p, {u: [one]}), (kvi, LDi['vec']), (kvj, LDj['vec'])], [1, 2, 2])
        B[u] = {(bi, bj): W.get((0, bi, bj), zero) for bi in range(2) for bj in range(2)}
    dT = tensor_ddt(B['pid'], LDi['E0'], LDi['E1'], LDj['E0'], LDj['E1'])
    cut = lambda x: x.cut()
    return {'al': {b: cut(B['al'][b]) for b in B['al']}, 'ps': {b: cut(B['ps'][b]) for b in B['ps']},
            'pi': {b: cut(B['pi'][b]) - dT[b] for b in B['pi']}}


def kinv_value(LDq):
    adj, det = LDq['Kinv']
    return [[adj[i][j].c[0] / det.c[0] for j in range(3)] for i in range(3)]


def quartic_tensor(cv3, cv4, kvecs, LDs, LDq_fn):
    """on-shell quartic multilinear tensor (values): contact W4 and constraint exchange -B K^-1 B."""
    ve = VE()
    like = LDs[0]['vec']['z'][0]
    v1 = [{key: [Jet(x_.c[:1]) for x_ in comp] for key, comp in LDs[i]['vec'].items()} for i in range(4)]
    cv4v = [Jet(c_.c[:1]) if isinstance(c_, Jet) else c_ for c_ in cv4]
    W4 = ve.W(4, cv4v, [(kvecs[i], v1[i]) for i in range(4)], [2, 2, 2, 2])
    C = {b: W4[b].c[0] for b in W4}
    Cx = {b: 0 * C[b] for b in C}
    U = ['al', 'ps', 'pi']
    for (i, j), (k, l) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        q = [kvecs[i][m] + kvecs[j][m] for m in range(3)]
        Ki = kinv_value(LDq_fn(_dot(q, q)))
        Bij = source_B(cv3, kvecs[i], kvecs[j], LDs[i], LDs[j], like)
        Bkl = source_B(cv3, kvecs[k], kvecs[l], LDs[k], LDs[l], like)
        for b in C:
            s = 0
            for ui, u in enumerate(U):
                for vi, v in enumerate(U):
                    s = s + Bij[u][(b[i], b[j])].c[0] * Ki[ui][vi] * Bkl[v][(b[k], b[l])].c[0]
            Cx[b] = Cx[b] - s
    return C, Cx


# ----------------------------------------------------------------------------------------------
# 5. background analysis (bounce, Hdot = 0 instants, fold / cusp monitors) and S2 scans
# ----------------------------------------------------------------------------------------------
class Background:
    def __init__(self, model, x0=PHI_I, F0=None, r0v=0.0, s0v=0.0, method='DOP853', rtol=1e-13, atol=1e-15,
                 nfine=200001, x1=PHI_F):
        self.model = model
        self.x0 = x0
        self.F0 = attractor_F(model.pv, x0) if F0 is None else F0
        self.r0, self.s0 = r0v, s0v
        t0 = time.time()
        self.sol = model.run(x0, self.F0, x1, method, rtol, atol, r0v, s0v)
        self.wall = time.time() - t0
        sol = self.sol
        self.event = None
        if sol.status == 1:
            for nm, ev in zip(('fold', 'cusp', 'disc'), sol.t_events):
                if len(ev):
                    self.event = nm
        self.ok_run = sol.status == 0
        self.ok = False
        if sol.status < 0 or len(sol.t) < 3:
            self.reason = 'integration failure: ' + str(sol.message)
            return
        self._activate()
        xs = np.linspace(x0, sol.t[-1], nfine)
        Y = sol.sol(xs)
        with np.errstate(all='ignore'):
            H, Xv, Fdv, pd, Nm, D = model.state(xs, Y[0], Y[2])
        self.xs, self.Y, self.H, self.pd, self.D, self.Nm = xs, Y, H, pd, D, Nm
        good = np.isfinite(H)
        ic = np.where((H[:-1] < 0) & (H[1:] >= 0) & good[:-1] & good[1:])[0]
        self.n_bounce = len(ic)
        if len(ic) == 0:
            self.reason = 'no bounce' + ('' if self.event is None else ' (%s before H = 0)' % self.event)
            return
        i = ic[0]
        fH = lambda x: model.state(x, *self.sol.sol(x)[[0, 2]])[0]
        self.xB = brentq(fH, xs[i], xs[i + 1], xtol=1e-15, rtol=1e-15)
        yB = sol.sol(self.xB)
        self.tB, self.lnaB, self.FB = yB[1], yB[2], yB[0]
        self.tt = Y[1] - self.tB
        self.trange = (self.tt[0], self.tt[-1])
        with np.errstate(all='ignore'):
            Hd = model.f['np']['Hd'](xs, Y[0], Y[2], self.r0, self.s0, H, Xv, Fdv, *model.pvals, pd)
        self.Hd = Hd
        win = np.abs(self.tt) <= 5
        jj = np.where(win[:-1] & (np.sign(Hd[:-1]) != np.sign(Hd[1:])))[0]
        fHd = lambda x: model.Hdot(x, *self.sol.sol(x)[[0, 2]])
        self.xHd0 = [brentq(fHd, xs[j], xs[j + 1], xtol=1e-15, rtol=1e-15) for j in jj]
        self.tHd0 = [self.sol.sol(x)[1] - self.tB for x in self.xHd0]
        w20 = np.abs(self.tt) <= 20
        self.min_pd = np.nanmin(pd[w20]); self.min_D = np.nanmin(D[w20])
        mu = model.fmu['np'](xs, *model.pvals)
        self.min_Dhat = np.nanmin((D / (1.5 * mu ** 2))[w20])
        self.max_pd = np.nanmax(pd[w20])
        self.covers = self.trange[0] <= -20 and self.trange[1] >= 20
        self.ok = self.covers and self.n_bounce == 1 and self.min_pd > 0 and self.min_D > 0
        self.reason = 'ok' if self.ok else ('window |t - t_B| <= 20 not reached' + ('' if self.event is None else ' (%s)' % self.event)
                                            if not self.covers else ('fold' if self.min_D <= 0 else ('cusp' if self.min_pd <= 0 else 'multiple bounces')))

    def _activate(self):
        self.model.r0, self.model.s0 = self.r0, self.s0

    def phis_at(self, tgrid):
        self._activate()
        phis = np.interp(tgrid, self.tt, self.xs)
        for _ in range(4):
            Yp = self.sol.sol(phis)
            pdv = self.model.state(phis, Yp[0], Yp[2])[3]
            phis = phis - (Yp[1] - self.tB - tgrid) * pdv
        Yp = self.sol.sol(phis)
        return phis, Yp

    def y0_at(self, tgrid):
        phis, Yp = self.phis_at(np.atleast_1d(np.asarray(tgrid, float)))
        return [phis, Yp[0], Yp[2] - self.lnaB]

    def atoms(self, tgrid, K):
        self._activate()
        return model_atoms(self.model, self.y0_at(tgrid), K)

    def atoms_mp(self, t, K, dps=50):
        """high-precision atoms at one instant: the double-precision state is taken as exact input."""
        self._activate()
        y0 = self.y0_at([t])
        with mp.workdps(dps):
            y = [mp.mpf(repr(float(v[0]))) for v in y0]
            self.model._mpv = None
            A = model_atoms(self.model, y, K, 'mp')
        return A

    def H_of_t(self, tgrid):
        phis, Yp = self.phis_at(np.atleast_1d(np.asarray(tgrid, float)))
        return self.model.state(phis, Yp[0], Yp[2])[0]


def _bcast(A, shape_t):
    out = {}
    for k_, j in A.items():
        out[k_] = Jet([np.asarray(c, float).reshape(-1, 1) if np.ndim(c) else np.full((shape_t, 1), float(c)) for c in j.c])
    return out


def s2_scan(bg, nt, nk, tmax=20.0, kmin=1e-4, kmax=1e2, chunk=None, top=0):
    """G_S, F_S, c_s^2 on the (t, k) specification grid, chunked; returns extrema and optional top-c_s^2 points."""
    tgrid = np.linspace(-tmax, tmax, nt); kgrid = np.geomspace(kmin, kmax, nk)
    chunk = chunk or max(50, int(4e5 // nk))
    out = dict(GS_min=np.inf, FS_min=np.inf, cs2_min=np.inf, cs2_max=-np.inf, omc_min=np.inf, n_super=0, n_ghost=0,
               n_grad=0, detK_min_abs=np.inf, nt=nt, nk=nk)
    tops = []
    for i0 in range(0, nt, chunk):
        tg = tgrid[i0:i0 + chunk]
        A = _bcast(bg.atoms(tg, 2), len(tg))
        LD = leg_data(A, kgrid[None, :] ** 2)
        G = LD['G'].c[0]; Fv = LD['F'].c[0]
        G = np.broadcast_to(G, (len(tg), nk)); Fv = np.broadcast_to(Fv, (len(tg), nk))
        cs2 = Fv / G
        omc = (G - Fv) / G
        out['GS_min'] = min(out['GS_min'], float(np.nanmin(G))); out['FS_min'] = min(out['FS_min'], float(np.nanmin(Fv)))
        out['cs2_min'] = min(out['cs2_min'], float(np.nanmin(cs2))); out['cs2_max'] = max(out['cs2_max'], float(np.nanmax(cs2)))
        out['omc_min'] = min(out['omc_min'], float(np.nanmin(omc)))
        out['n_super'] += int(np.sum(cs2 >= 1)); out['n_ghost'] += int(np.sum(~(G > 0))); out['n_grad'] += int(np.sum(~(Fv > 0)))
        out['detK_min_abs'] = min(out['detK_min_abs'], float(np.nanmin(np.abs(LD['det'].c[0] / kgrid[None, :] ** 4))))
        if top:
            flat = np.argsort(cs2, axis=None)[-top:]
            for f_ in flat:
                it_, ik_ = np.unravel_index(f_, cs2.shape)
                tops.append((float(cs2[it_, ik_]), float(tg[it_]), float(kgrid[ik_])))
            tops = sorted(tops)[-top:]
    out['healthy'] = bool(out['GS_min'] > 0 and out['FS_min'] > 0 and out['cs2_min'] > 0 and out['cs2_max'] < 1 and
                          out['n_super'] == 0 and out['n_ghost'] == 0 and out['n_grad'] == 0)
    if top:
        out['tops'] = tops
    return out


def cs2_mp_check(bg, tops, dps=50):
    """recompute 1 - c_s^2 at the top points with dps-digit arithmetic (cancellation-free difference)."""
    byt = {}
    for cs2, t, k in tops:
        byt.setdefault(t, []).append((k, cs2))
    worst = mp.inf; maxdiff = 0.0
    with mp.workdps(dps):
        for t, lst in byt.items():
            A = bg.atoms_mp(t, 2, dps)
            for k, cs2f in lst:
                LD = leg_data(A, mp.mpf(repr(k)) ** 2, 'mp')
                G = LD['G'].c[0]; Fv = LD['F'].c[0]
                omc = (G - Fv) / G
                worst = min(worst, omc)
                maxdiff = max(maxdiff, abs(float(omc) - (1 - cs2f)))
    return float(worst), maxdiff, len(tops), len(byt)


# ----------------------------------------------------------------------------------------------
# 6. PART 1 - vertex-engine verification
# ----------------------------------------------------------------------------------------------
import gmpy2
from gmpy2 import mpfr

TEST_PV = dict(mu0='3/2', h0='3/10', V0='1/4', c='5', c2='2', kap='3', lam='4/5', g='13/10', d='7/10')
# closed-form test background (not a solution: the identities below are off-shell identities)
TB = dict(b2='3/5', b3='-1/10', p0='1/10', p1='11/10', p2='3/10', f0='1/5', f1='7/10', f2='-1/5')


def tb_funcs(lib):
    """closed-form test background functions of t: ln a, phibar, Phibar (polynomials)."""
    q = {k: (lib(v) if lib is not None else sp.Rational(v)) for k, v in TB.items()}
    la = lambda t: q['b2'] * t * t / 2 + q['b3'] * t * t * t / 3
    ph = lambda t: q['p0'] + q['p1'] * t + q['p2'] * t * t / 2
    Fb = lambda t: q['f0'] + q['f1'] * t + q['f2'] * t * t / 2
    return la, ph, Fb, q


def mpq(v):
    if '/' in v:
        a, b = v.split('/'); return mp.mpf(a) / mp.mpf(b)
    return mp.mpf(v)


def test_model():
    m = Model('test', {k: float(sp.Rational(v)) for k, v in TEST_PV.items()})
    m.mp_pvals = lambda: [mpq(TEST_PV[str(p)]) for p in m.pars]
    return m


def test_atoms_mp(m, t, K):
    la, ph, Fb, _ = tb_funcs(mpq)
    tj = Jet([mp.mpf(t) if not isinstance(t, (mp.mpf, mp.mpc)) else t, mp.mpf(1)] + [mp.mpf(0)] * (K + 5))
    return atoms_from_jets(m, ph(tj), Fb(tj), la(tj), K, 'mp')


def part1_symbolic():
    S = symbolic(); Ln = S['Ln']; K, J, Q = S['KJQ']
    out = {}
    out['L_terms'] = [len(sp.Add.make_args(l)) for l in Ln]
    out['L0_identity'] = sp.simplify(Ln[0] - AS ** 3 * (-3 * HSY ** 2 + 3 * HSY * MS[0] + PS[(0, 0)])) == 0
    L1 = Ln[1]
    out['tadpole_alpha_is_C2'] = sp.simplify(sp.diff(L1, FAL) - AS ** 3 * (3 * HSY ** 2 + PS[(0, 0)] + 2 * PS[(0, 1)])) == 0
    out['tadpole_pi_is_phidot_C1'] = sp.simplify(sp.diff(L1, FPI) - AS ** 3 * (3 * HSY * MS[1] + PS[(1, 0)])) == 0
    out['tadpole_pidot_zero'] = sp.diff(L1, FPID) == 0
    # zeta tadpole: 3 L0 - d/dt(dL1/dzeta-dot) = 3 [L0 - d/dt(a^3 (M0 - 2H))]  (Ward combination)
    out['tadpole_zeta'] = str(sp.factor(sp.diff(L1, FZ))) + ' ; d L1/d zeta-dot = ' + str(sp.factor(sp.diff(L1, FZD)))
    out['no_pidot2_in_L2'] = not Ln[2].has(FPID)
    pid3 = [t_ for t_ in sp.Add.make_args(Ln[3]) if t_.has(FPID)]
    out['pidot_terms_L3'] = len(pid3)
    out['K22_zero'] = sp.simplify(K[1, 1]) == 0
    detK = sp.factor(sp.expand(K.det()))
    det0 = sp.factor(detK.subs(HSY, 0))
    out['detK_H0'] = str(det0)
    out['detK_H0_expected'] = sp.simplify(det0 - 2 * MS[1] ** 2 * AS ** 5 * K2S ** 2 * (PS[(0, 1)] - 2 * PS[(0, 2)])) == 0
    # reduced kernel: no bare 1/mu^2 (the denominator det K is not divisible by M1)
    Kinv = K.adjugate() / detK
    Mred = Q - J.T * Kinv * J
    Aex = sp.together(Mred[1, 1] / 2)
    num, den = sp.fraction(sp.factor(Aex))
    out['GS_den'] = str(sp.factor(den))
    out['no_bare_inv_mu2'] = bool(sp.Poly(sp.expand(den), MS[1]).eval(0) != 0)
    # Faa di Bruno: p_ij = d_pi^i d_y^j P(phibar(t+pi), Phibar, Xbar(1-y)) against Bell polynomials
    t, pi_, y = sp.symbols('t pi_ y')
    fph = sp.Function('f')
    fam = family('test')
    P = fam['P']
    Xb = sp.Symbol('Xb', negative=True); Fb = sp.Symbol('Fb')
    Pt = P.subs({X: Xb * (1 - y), F: Fb}).subs(phi, fph(t + pi_))
    resid = []
    fd = [sp.diff(fph(t), t, m) for m in range(5)]
    bell = lambda i, k: sp.bell(i, k, fd[1:i - k + 2])
    for i in range(5):
        for j in range(5 - i):
            direct = (sp.diff(Pt, *([pi_] * i + [y] * j)) if i + j else Pt).subs({pi_: 0, y: 0}).doit()
            if i == 0:
                fdb = sp.diff(P, *([X] * j)) * (-Xb) ** j if j else P
                fdb = fdb.subs({X: Xb, F: Fb}).subs(phi, fph(t))
            else:
                fdb = sum(sp.diff(P, *([phi] * k + [X] * j)).subs({X: Xb, F: Fb}).subs(phi, fph(t)) * bell(i, k)
                          for k in range(1, i + 1)) * (-Xb) ** j
            resid.append(sp.simplify(direct - fdb))
    out['faa_di_bruno_zero'] = all(r == 0 for r in resid)
    out['faa_di_bruno_n'] = len(resid)
    return out


def part1_jet_check():
    """Taylor-mode jets of closed-form functions against SymPy series at 30 digits."""
    m = test_model()
    t = sp.Symbol('t')
    la, ph, Fb, _ = tb_funcs(None)
    fam = m.fam
    expr = fam['P'].subs({phi: ph(t), F: Fb(t), X: -sp.diff(Fb(t), t) ** 2}).subs({p: sp.Rational(TEST_PV[str(p)]) for p in m.pars})
    t0 = sp.Rational(3, 7); K = 8
    ser = [sp.N(sp.diff(expr, t, k).subs(t, t0) / sp.factorial(k), 35) for k in range(K)]
    with mp.workdps(35):
        laj, phj, Fbj, _ = tb_funcs(mpq)
        tj = Jet([mp.mpf(3) / 7, mp.mpf(1)] + [mp.mpf(0)] * (K - 2))
        Fj = Fbj(tj)
        val = m.dP['mp'][(0, 0)](phj(tj), Fj, -(Fj.deriv() * Fj.deriv()), *m.mp_pvals())
        err = max(abs(mp.mpf(str(ser[k])) - val.c[k]) / (1 + abs(val.c[k])) for k in range(K - 1))
    return float(err)


def part1_s2_crosscheck(npts=12, dps=30):
    """closed-form SymPy (G_S, F_S) [symbolic constraint inversion + chain rule of explicit atoms]
       against the numerical engine [adjugate inversion + Taylor-mode jets + Faa di Bruno]."""
    S = symbolic(); K, J, Q = S['KJQ']
    Kinv = K.inv()
    Mred = Q - J.T * Kinv * J
    Aex = Mred[1, 1] / 2; Bex = Mred[0, 1] / 2; Cex = Mred[0, 0] / 2
    atoms = sorted((Aex.free_symbols | Bex.free_symbols | Cex.free_symbols) - {K2S}, key=str)
    t, pi_, y = sp.symbols('t pi_ y')
    m = test_model()
    la, ph, Fb, _ = tb_funcs(None)
    sub = {p: sp.Rational(TEST_PV[str(p)]) for p in m.pars}
    P = m.fam['P'].subs(sub)
    Xbar = -sp.diff(Fb(t), t) ** 2
    Pt = P.subs({X: Xbar * (1 - y), F: Fb(t)}).subs(phi, ph(t + pi_))
    Mu = m.fam['Mu'].subs(sub).subs(phi, ph(t))
    expl = {'a': sp.exp(la(t)), 'H': sp.diff(la(t), t)}
    for i in range(5):
        expl['M%d' % i] = sp.diff(Mu, t, i)
    for (i, j) in PS:
        expl['p%d%d' % (i, j)] = (sp.diff(Pt, *([pi_] * i + [y] * j)) if i + j else Pt).subs({pi_: 0, y: 0})
    atom_t = [expl[str(s)] for s in atoms]
    datom_t = [sp.diff(e, t) for e in atom_t]
    fA = sp.lambdify(atoms + [K2S], Aex, 'mpmath'); fB = sp.lambdify(atoms + [K2S], Bex, 'mpmath')
    fC = sp.lambdify(atoms + [K2S], Cex, 'mpmath')
    dB = [sp.lambdify(atoms + [K2S], sp.diff(Bex, s), 'mpmath') for s in atoms]
    fat = sp.lambdify(t, atom_t, 'mpmath'); fdat = sp.lambdify(t, datom_t, 'mpmath')
    rng = np.random.default_rng(20261203)
    worst = 0.0; rows = []
    with mp.workdps(dps + 10):
        for n in range(npts):
            tv = mp.mpf(repr(float(rng.uniform(-0.9, 0.9)))); kv = mp.mpf(repr(float(10 ** rng.uniform(-2, 1.5))))
            av = fat(tv); dav = fdat(tv); k2 = kv * kv
            a_ = av[[str(s) for s in atoms].index('a')]
            GS1 = fA(*av, k2) / a_ ** 3
            Bd = sum(dB[i](*av, k2) * dav[i] for i in range(len(atoms)))
            FS1 = (Bd - fC(*av, k2)) / (a_ * k2)
            A = test_atoms_mp(m, tv, 2)
            LD = leg_data(A, k2, 'mp')
            GS2, FS2 = LD['G'].c[0], LD['F'].c[0]
            e = max(abs(GS1 - GS2) / abs(GS1), abs(FS1 - FS2) / abs(FS1))
            worst = max(worst, float(e))
            rows.append((float(tv), float(kv), float(GS1), float(FS1), float(e)))
    return worst, rows


# ---- Taylor objects for the covariant evaluation (value, gradient, Hessian in (t, x, y)); gmpy2 object arrays
class T2:
    __slots__ = ('v', 'g', 'h')

    def __init__(self, v, g, h=None):
        self.v, self.g, self.h = v, g, h

    def _c(self, o):
        if isinstance(o, T2):
            return o
        z = self.v * 0
        return T2(self.v * 0 + o, [z, z, z], None if self.h is None else [[z] * 3 for _ in range(3)])

    def __add__(self, o):
        o = self._c(o)
        h = None if (self.h is None or o.h is None) else [[self.h[i][j] + o.h[i][j] for j in range(3)] for i in range(3)]
        return T2(self.v + o.v, [self.g[i] + o.g[i] for i in range(3)], h)
    __radd__ = __add__

    def __neg__(self):
        return T2(-self.v, [-x for x in self.g], None if self.h is None else [[-x for x in r] for r in self.h])

    def __sub__(self, o):
        return self + (-self._c(o))

    def __rsub__(self, o):
        return self._c(o) - self

    def __mul__(self, o):
        if not isinstance(o, T2):
            return T2(self.v * o, [x * o for x in self.g], None if self.h is None else [[x * o for x in r] for r in self.h])
        h = None
        if self.h is not None and o.h is not None:
            h = [[self.h[i][j] * o.v + self.v * o.h[i][j] + self.g[i] * o.g[j] + self.g[j] * o.g[i] for j in range(3)] for i in range(3)]
        return T2(self.v * o.v, [self.g[i] * o.v + self.v * o.g[i] for i in range(3)], h)
    __rmul__ = __mul__

    def apply(self, f0, f1, f2=None):
        h = None if self.h is None else [[f1 * self.h[i][j] + f2 * self.g[i] * self.g[j] for j in range(3)] for i in range(3)]
        return T2(f0, [f1 * x for x in self.g], h)

    def __truediv__(self, o):
        if not isinstance(o, T2):
            return self * (1 / o)
        return self * o.inv()

    def __rtruediv__(self, o):
        return self.inv() * o

    def inv(self):
        r = 1 / self.v
        return self.apply(r, -r * r, 2 * r * r * r)

    def d(self, i):
        """derivative along coordinate i as an order-1 object."""
        return T2(self.g[i], [self.h[i][j] for j in range(3)], None)


_gexp = np.frompyfunc(gmpy2.exp, 1, 1); _gsqrt = np.frompyfunc(gmpy2.sqrt, 1, 1)
_gcosh = np.frompyfunc(gmpy2.cosh, 1, 1); _gtanh = np.frompyfunc(gmpy2.tanh, 1, 1)
_gcos = np.frompyfunc(gmpy2.cos, 1, 1); _gsin = np.frompyfunc(gmpy2.sin, 1, 1)


def t2exp(u):
    e = _gexp(u.v); return u.apply(e, e, e)


def t2sqrt(u):
    s = _gsqrt(u.v); return u.apply(s, 1 / (2 * s), -1 / (4 * s * s * s))


def gsech(v):
    return 1 / _gcosh(v)


def P_test_g(ph, Fv, Xv, q):
    """test-family P with gmpy2 arrays (P_phiX, P_phiphiX, P_phiXX all non-zero)."""
    s = gsech(ph)
    U = s ** 4 * (Fv - q['lam'] * ph)
    return (-Xv / 2 + q['c2'] * Xv * Xv + q['g'] * Xv * U + q['d'] * Xv * Xv * s * s + 3 * q['mu0'] * q['h0'] * s ** 5 / 5 +
            q['V0'] * gsech(q['c'] * Fv) + q['kap'] / 2 * U * U)


def covariant_density(E, N, Ni, pi_, tt, bgq, q, return_parts=False):
    """sqrt(-g)[R/2 - mu sqrt(-X_c) + P] from the 4-metric by Christoffel symbols (no ADM split used for R).
       E = ln a + zeta, N = 1 + alpha, Ni = [N_x, N_y] (T2 objects, order 2), pi_ (T2), tt = coordinate time."""
    z0 = E.v * 0
    zero2 = T2(z0, [z0, z0, z0], [[z0] * 3 for _ in range(3)])
    e2 = t2exp(E * 2); em2 = t2exp(E * (-2))
    Nl = [Ni[0], Ni[1], zero2]
    g = [[None] * 4 for _ in range(4)]
    g[0][0] = -(N * N) + em2 * (Nl[0] * Nl[0] + Nl[1] * Nl[1])
    for i in range(3):
        g[0][i + 1] = g[i + 1][0] = Nl[i]
        for j in range(3):
            g[i + 1][j + 1] = e2 if i == j else zero2
    # numeric arrays of g, dg, ddg (4th coordinate z: derivatives vanish)
    D = 4

    def dg(m, n, l):
        return g[m][n].g[l] if l < 3 else z0

    def ddg(m, n, l, s):
        return g[m][n].h[l][s] if (l < 3 and s < 3) else z0
    # inverse metric (exact algebraic inverse of the block form) and its derivative
    Nv = N.v; hinv = em2.v
    Nup = [hinv * Nl[i].v for i in range(3)]
    gi = [[None] * 4 for _ in range(4)]
    gi[0][0] = -1 / (Nv * Nv)
    for i in range(3):
        gi[0][i + 1] = gi[i + 1][0] = Nup[i] / (Nv * Nv)
        for j in range(3):
            gi[i + 1][j + 1] = (hinv if i == j else z0) - Nup[i] * Nup[j] / (Nv * Nv)
    dgi = [[[sum(-gi[m][a] * dg(a, b, l) * gi[b][n] for a in range(D) for b in range(D)) for l in range(D)]
            for n in range(D)] for m in range(D)]
    Gam = [[[sum(gi[r][s] * (dg(s, n, m) + dg(s, m, n) - dg(m, n, s)) for s in range(D)) / 2 for n in range(D)]
            for m in range(D)] for r in range(D)]
    dGam = [[[[sum(dgi[r][s][l] * (dg(s, n, m) + dg(s, m, n) - dg(m, n, s)) +
                   gi[r][s] * (ddg(s, n, m, l) + ddg(s, m, n, l) - ddg(m, n, s, l)) for s in range(D)) / 2
               for l in range(D)] for n in range(D)] for m in range(D)] for r in range(D)]
    Rs = z0
    for m in range(D):
        for n in range(m, D):
            Rmn = sum(dGam[r][m][n][r] for r in range(D)) - sum(dGam[r][m][r][n] for r in range(D))
            Rmn = Rmn + sum(Gam[r][r][l] * Gam[l][m][n] for r in range(D) for l in range(D)) - \
                sum(Gam[r][n][l] * Gam[l][m][r] for r in range(D) for l in range(D))
            Rs = Rs + (1 if m == n else 2) * gi[m][n] * Rmn
    sqg = Nv * _gexp(3 * E.v)
    # clock and k-essence fields
    tp = tt + pi_.v
    php = bgq['p0'] + bgq['p1'] * tp + bgq['p2'] * tp * tp / 2
    dphp = bgq['p1'] + bgq['p2'] * tp
    dphc = [dphp * (1 + pi_.g[0]), dphp * pi_.g[1], dphp * pi_.g[2], z0]
    Xc = sum(gi[m][n] * dphc[m] * dphc[n] for m in range(D) for n in range(D))
    Fv = bgq['f0'] + bgq['f1'] * tt + bgq['f2'] * tt * tt / 2
    Fdot = bgq['f1'] + bgq['f2'] * tt
    Xv = gi[0][0] * Fdot * Fdot
    mu = q['mu0'] * gsech(php) ** 4
    L = sqg * (Rs / 2 - mu * _gsqrt(-Xc) + P_test_g(php, Fv, Xv, q))
    if return_parts:
        return L, dict(sqg=sqg, R=Rs, Xc=Xc, Xv=Xv, php=php, dphp=dphp)
    return L


def adm_density_num(f, a, H, Mf, mf, Pf, lib_exp, lib_sqrt):
    E3 = lib_exp(3 * f['z']); E1 = lib_exp(f['z']); q = lib_exp(-2 * f['z']) / (a * a)
    N = 1 + f['al']
    Lg = -a * E1 * N * (2 * f['d2z'] + f['gzz']) + a ** 3 * E3 / N / 2 * (
        -6 * (H + f['zd']) ** 2 + 4 * (H + f['zd']) * q * (f['d2p'] + f['gzp']) + q * q * (f['Qp'] - 4 * f['zpp'] + 2 * f['gzzgpp']))
    u = f['pid'] - q * f['gpq']
    w = N * N * q * f['gqq']
    Lc = 3 * a ** 3 * E3 * (H + f['zd']) * Mf - a ** 3 * E3 * mf * (lib_sqrt((1 + u) ** 2 - w) - (1 + f['pid']))
    Lp = N * a ** 3 * E3 * Pf
    return Lg + Lc + Lp


def set_gprec(dps):
    gmpy2.get_context().precision = int(dps * 3.33) + 16


def gl_nodes(n, dps):
    """Gauss-Legendre nodes/weights on [-1, 1] at dps digits (Newton on the Legendre recurrence)."""
    with mp.workdps(dps + 10):
        xs, ws = [], []
        for i in range(1, n // 2 + 1):
            x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
            for _ in range(100):
                p0, p1 = mp.mpf(1), x
                for k in range(2, n + 1):
                    p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                dp = n * (x * p1 - p0) / (x * x - 1)
                dx = p1 / dp; x -= dx
                if abs(dx) < mp.mpf(10) ** (-(dps + 8)):
                    break
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            w = 2 / ((1 - x * x) * dp * dp)
            xs += [x, -x]; ws += [w, w]
        if n % 2:
            p0, p1 = mp.mpf(1), mp.mpf(0)
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * 0 * p1 - (k - 1) * p0) / k
            dp = n * (0 * p1 - p0) / (0 - 1)
            xs.append(mp.mpf(0)); ws.append(2 / (dp * dp))
        return xs, ws


KAP0 = '13/10'
MODES = [(1, 0), (0, 1), (-1, -1)]          # integer wave vectors (units of KAP0): a closed triangle
AMP = {  # (c_re, c_im, d_re, d_im) per mode j = 0 (homogeneous, real) .. 3, in units of 1/10
    'z': [(3, 0, 1, 0), (2, 1, -1, 2), (-1, 2, 1, 1), (1, -2, 2, -1)],
    'al': [(-2, 0, 1, 0), (1, 1, 2, -1), (2, -1, -1, 1), (-1, 1, 1, 2)],
    'ps': [(1, 0, -2, 0), (3, -1, 1, 1), (-2, 1, 2, 1), (1, 2, -1, 1)],
    'pi': [(2, 0, 1, 0), (-1, 2, 1, -1), (1, 1, -2, 1), (2, -1, 1, 1)]}


def _window(t, use):
    if not use:
        return 1, 0, 0
    s = 1 - t * t
    return s ** 4, -8 * t * s ** 3, -8 * s ** 3 + 48 * t * t * s ** 2


def mode_amps(fname, j, t, scale, use_window):
    """A(t) = scale w(t) (c + d t), with A', A''; t is an mp number; returns complex mp triplets."""
    cr, ci, dr, di = AMP[fname][j]
    c = mp.mpc(cr, ci if j else 0) / 10; d = mp.mpc(dr, di if j else 0) / 10
    w, w1, w2 = _window(t, use_window)
    A = scale * w * (c + d * t); A1 = scale * (w1 * (c + d * t) + w * d); A2 = scale * (w2 * (c + d * t) + 2 * w1 * d)
    return A, A1, A2


def _g(x):
    return mpfr(mp.nstr(x, mp.mp.dps + 8, strip_zeros=False)) if not isinstance(x, (int,)) else mpfr(x)


def _garr(vals, reps):
    return np.repeat(np.array([_g(v) for v in vals], dtype=object), reps)


def build_fields(tnodes, xs, ys, scale, use_window):
    """T2 objects for zeta, alpha, N_x, N_y, pi on the product grid (t-nodes x spatial points)."""
    kap0 = mpq(KAP0)
    nsp = len(xs)
    tt = _garr(tnodes, nsp)
    X_ = np.tile(np.array(xs, dtype=object), len(tnodes)); Y_ = np.tile(np.array(ys, dtype=object), len(tnodes))
    z0 = tt * 0
    out = {}
    for fname in ('z', 'al', 'ps', 'pi'):
        # homogeneous mode
        a0 = [mode_amps(fname, 0, t, scale, use_window) for t in tnodes]
        v = _garr([a[0].real for a in a0], nsp); vt = _garr([a[1].real for a in a0], nsp); vtt = _garr([a[2].real for a in a0], nsp)
        T = T2(v, [vt, z0, z0], [[vtt, z0, z0], [z0, z0, z0], [z0, z0, z0]])
        Nx = T2(z0, [z0, z0, z0], [[z0] * 3 for _ in range(3)]); Ny = T2(z0, [z0, z0, z0], [[z0] * 3 for _ in range(3)])
        for j, (mx, my) in enumerate(MODES, start=1):
            kx = _g(kap0 * mx); ky = _g(kap0 * my); kk = [None, kx, ky]
            th = X_ * kx + Y_ * ky
            C = _gcos(th); S = _gsin(th)
            am = [mode_amps(fname, j, t, scale, use_window) for t in tnodes]
            Ar, Ai = _garr([a[0].real for a in am], nsp), _garr([a[0].imag for a in am], nsp)
            Ar1, Ai1 = _garr([a[1].real for a in am], nsp), _garr([a[1].imag for a in am], nsp)
            Ar2, Ai2 = _garr([a[2].real for a in am], nsp), _garr([a[2].imag for a in am], nsp)
            u = 2 * (Ar * C - Ai * S); ut = 2 * (Ar1 * C - Ai1 * S); utt = 2 * (Ar2 * C - Ai2 * S)
            V = 2 * (-Ar * S - Ai * C); Vt = 2 * (-Ar1 * S - Ai1 * C); Vtt = 2 * (-Ar2 * S - Ai2 * C)
            hu = [[utt, kx * Vt, ky * Vt], [kx * Vt, -kx * kx * u, -kx * ky * u], [ky * Vt, -kx * ky * u, -ky * ky * u]]
            T = T + T2(u, [ut, kx * V, ky * V], hu)
            if fname == 'ps':
                for comp, ka in ((0, kx), (1, ky)):
                    g_ = [ka * Vt, -ka * kx * u, -ka * ky * u]
                    h_ = [[ka * Vtt, -ka * kx * ut, -ka * ky * ut], [-ka * kx * ut, -ka * kx * kx * V, -ka * kx * ky * V],
                          [-ka * ky * ut, -ka * kx * ky * V, -ka * ky * ky * V]]
                    term = T2(ka * V, g_, h_)
                    if comp == 0:
                        Nx = Nx + term
                    else:
                        Ny = Ny + term
        out[fname] = T
        if fname == 'ps':
            out['Nx'], out['Ny'] = Nx, Ny
    return tt, out


def bg_T2(tt):
    q = {k: _g(mpq(v)) for k, v in TB.items()}
    la = q['b2'] * tt * tt / 2 + q['b3'] * tt * tt * tt / 3
    la1 = q['b2'] * tt + q['b3'] * tt * tt
    la2 = q['b2'] + 2 * q['b3'] * tt
    z0 = tt * 0
    return T2(la, [la1, z0, z0], [[la2, z0, z0], [z0, z0, z0], [z0, z0, z0]]), q


def covariant_total(tnodes, xs, ys, scale, use_window):
    tt, f = build_fields(tnodes, xs, ys, scale, use_window)
    LA, bq = bg_T2(tt)
    E = LA + f['z']; N = f['al'] + 1
    qp = {k: _g(mpq(v)) for k, v in TEST_PV.items()}
    return covariant_density(E, N, [f['Nx'], f['Ny']], f['pi'], tt, bq, qp), (tt, f, LA, bq, qp)


_DEBUG_SIGNS = False


def part1_pointwise_identity(dps=40):
    """40-digit pointwise identity: covariant density = ADM density + d_t(..) + d_i(..) at finite amplitude."""
    set_gprec(dps + 8)
    pts = [('-0.37', '0.4', '1.1'), ('0.21', '2.3', '-0.7'), ('0.55', '-1.2', '0.3'), ('-0.8', '0.9', '2.0')]
    res = []
    with mp.workdps(dps + 8):
        for (ts, xs_, ys_) in pts:
            tnode = [mp.mpf(ts)]
            L, (tt, f, LA, bq, qp) = covariant_total(tnode, [_g(mp.mpf(xs_))], [_g(mp.mpf(ys_))], mp.mpf('0.3'), False)
            z, al, Nx, Ny, pi_ = f['z'], f['al'], f['Nx'], f['Ny'], f['pi']
            E = LA + z; N = al + 1
            Nl = [Nx, Ny]
            fa = dict(z=z.v, zd=z.g[0], al=al.v, pi=pi_.v, pid=pi_.g[0], d2z=z.h[1][1] + z.h[2][2], d2p=Nx.g[1] + Ny.g[2],
                      gzz=z.g[1] ** 2 + z.g[2] ** 2, gzp=z.g[1] * Nx.v + z.g[2] * Ny.v,
                      Qp=sum(Nl[b].g[a + 1] ** 2 for a in range(2) for b in range(2)) - (Nx.g[1] + Ny.g[2]) ** 2,
                      gpq=Nx.v * pi_.g[1] + Ny.v * pi_.g[2], gqq=pi_.g[1] ** 2 + pi_.g[2] ** 2,
                      zpp=sum(z.g[b + 1] * Nl[b].g[a + 1] * Nl[a].v for a in range(2) for b in range(2)),
                      gzzgpp=(z.g[1] ** 2 + z.g[2] ** 2) * (Nx.v ** 2 + Ny.v ** 2))
            a = _gexp(LA.v); H = LA.g[0]
            sarg = tt + pi_.v
            php = bq['p0'] + bq['p1'] * sarg + bq['p2'] * sarg * sarg / 2
            dphp = bq['p1'] + bq['p2'] * sarg
            mu = qp['mu0'] * gsech(php) ** 4
            th = _gtanh(php)
            Mf = qp['mu0'] * (th - th ** 3 / 3)
            mf = mu * dphp
            Fv = bq['f0'] + bq['f1'] * tt + bq['f2'] * tt * tt / 2; Fdot = bq['f1'] + bq['f2'] * tt
            Pf = P_test_g(php, Fv, -Fdot * Fdot / (N.v * N.v), qp)
            Ladm = adm_density_num(fa, a, H, Mf, mf, Pf, _gexp, _gsqrt)
            # total derivatives
            e3 = t2exp(E * 3); em2 = t2exp(E * (-2))
            Kt = (E.d(0) * 3 - em2 * (Nx.d(1) + Ny.d(2) + z.d(1) * Nx + z.d(2) * Ny)) / N
            TDt = (e3 * Kt).g[0]
            divKN = sum((e3 * (Kt * (em2 * Nl[i]))).g[i + 1] for i in range(2))
            divDN = sum((e3 * (em2 * al.d(i + 1))).g[i + 1] for i in range(2))
            phc = T2(sarg, [1 + pi_.g[0], pi_.g[1], pi_.g[2]], pi_.h)
            phc = phc.apply(php, dphp, bq['p2'] + 0 * dphp)
            sech4 = gsech(php) ** 4
            dmu = qp['mu0'] * (-4) * sech4 * th
            MuT = phc.apply(Mf, mu, dmu)
            TDM = (e3 * MuT).g[0]
            parts = dict(Ladm=Ladm[0], TDt=TDt[0], divKN=divKN[0], divDN=divDN[0], TDM=TDM[0], L=L[0])
            if _DEBUG_SIGNS:
                return parts
            rhs = Ladm + TDt - divKN - divDN - TDM
            r = abs(L[0] - rhs[0]) / abs(L[0])
            res.append(float(r))
    return max(res), res


def part1_fd(nnodes=192, dps=50, h='1e-3', nsp=9):
    """50-digit covariant finite differences of S(eps) (Richardson h, h/2) against the SymPy vertex engine."""
    set_gprec(dps + 10)
    t0 = time.time()
    with mp.workdps(dps + 10):
        kap0 = mpq(KAP0)
        Lbox = 2 * mp.pi / kap0
        g1 = [Lbox * i / nsp for i in range(nsp)]
        xs = [_g(x) for x in g1 for y in g1]; ys = [_g(y) for x in g1 for y in g1]
        tn, wn = gl_nodes(nnodes, dps + 10)
        hh = mp.mpf(h)
        epss = sorted({mp.mpf(0)} | {s * k * hh for s in (1, -1) for k in (mp.mpf(1) / 2, 1, mp.mpf(3) / 2, 2, 3)})
        Svals = {}
        wg = np.repeat(np.array([_g(w) for w in wn], dtype=object), nsp * nsp)
        for e in epss:
            L, _ = covariant_total(tn, xs, ys, e, True)
            Svals[mp.nstr(e, 20)] = mp.mpf(str(np.sum(L * wg))) / (nsp * nsp)
        tcov = time.time() - t0
        S_ = lambda e: Svals[mp.nstr(e, 20)]

        def extract(hx):
            ev = [(S_(k * hx) + S_(-k * hx)) / 2 - S_(mp.mpf(0)) for k in (1, 2, 3)]
            od = [(S_(k * hx) - S_(-k * hx)) / 2 for k in (1, 2, 3)]
            Me = mp.matrix([[(k * hx) ** 2, (k * hx) ** 4, (k * hx) ** 6] for k in (1, 2, 3)])
            Mo = mp.matrix([[(k * hx), (k * hx) ** 3, (k * hx) ** 5] for k in (1, 2, 3)])
            ce = mp.lu_solve(Me, mp.matrix(ev)); co = mp.lu_solve(Mo, mp.matrix(od))
            return {1: co[0], 2: ce[0], 3: co[1], 4: ce[1]}
        c_h = extract(hh); c_h2 = extract(hh / 2)
        pw = {1: 4, 2: 6, 3: 4, 4: 4}
        c_R = {n: (2 ** pw[n] * c_h2[n] - c_h[n]) / (2 ** pw[n] - 1) for n in c_h}
        # vertex engine
        t1 = time.time()
        m = test_model()
        ve = VE()
        legs_modes = [(0, 0)] + MODES + [(-a, -b) for (a, b) in MODES]
        S_ve = {1: 0, 2: 0, 3: 0, 4: 0}
        for t, w in zip(tn, wn):
            A = test_atoms_mp(m, t, 0)
            A0 = {k: v.c[0] for k, v in A.items()}
            legs = []
            for li, (mx, my) in enumerate(legs_modes):
                j = 0 if li == 0 else (li if li <= 3 else li - 3)
                d = {}
                for fname, key in (('z', 'z'), ('al', 'al'), ('ps', 'ps'), ('pi', 'pi')):
                    Am, A1, _ = mode_amps(fname, j, t, 1, True)
                    if li > 3:
                        Am, A1 = mp.conj(Am), mp.conj(A1)
                    if li == 0:
                        Am, A1 = Am.real, A1.real
                    d[key] = [Am]
                    if key == 'z':
                        d['zd'] = [A1]
                    if key == 'pi':
                        d['pid'] = [A1]
                legs.append(([kap0 * mx, kap0 * my, mp.mpf(0)], d))
            for n in (1, 2, 3, 4):
                cv = ve.coefs(n, A0, 'mp')
                tot = 0
                for combo in itertools.combinations_with_replacement(range(len(legs)), n):
                    if sum(legs_modes[i][0] for i in combo) != 0 or sum(legs_modes[i][1] for i in combo) != 0:
                        continue
                    Wn = ve.W(n, cv, [legs[i] for i in combo], [1] * n)
                    mult = 1
                    for i in set(combo):
                        mult *= math.factorial(combo.count(i))
                    tot += Wn.get((0,) * n, 0) / mult
                S_ve[n] += w * tot
        tve = time.time() - t1
        out = {}
        for n in (1, 2, 3, 4):
            v = S_ve[n].real if isinstance(S_ve[n], mp.mpc) else S_ve[n]
            out[n] = dict(fd=float(c_R[n]), ve=float(v), rel=float(abs(c_R[n] - v) / abs(v)),
                          rel_h=float(abs(c_h[n] - v) / abs(v)), imag_ve=float(abs(mp.im(S_ve[n]))) if isinstance(S_ve[n], mp.mpc) else 0.0)
    return out, dict(t_cov=tcov, t_ve=tve, nnodes=nnodes, nsp=nsp, h=h, dps=dps)


FORBIDDEN = ['reconstruct', 'reconstruction_', 'inverse_problem', 'invert_background', 'target_background', 'target_a',
             'target_H', 'Vek_from', 'mu2_from', 'Phibar_from', 'fit_potential', 'from_scale_factor']


def part1_static_source_audit():
    """static AST audit: no identifier of a reconstruction routine, no import of M8-M12 modules."""
    src = open(os.path.abspath(__file__)).read()
    tree = ast.parse(src)
    hits = []
    imports = []
    for node in ast.walk(tree):
        names = []
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            names.append(node.name)
        elif isinstance(node, ast.Name):
            names.append(node.id)
        elif isinstance(node, ast.Attribute):
            names.append(node.attr)
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            mod = getattr(node, 'module', None) or ''
            for a in node.names:
                imports.append((mod + '.' + a.name).strip('.'))
        for nm in names:
            for fb in FORBIDDEN:
                if fb.lower() in nm.lower() and nm != 'FORBIDDEN':
                    hits.append((nm, getattr(node, 'lineno', -1)))
    bad_imports = [i for i in imports if any(tag in i for tag in ('M8', 'M9', 'M10', 'M11', 'M12', '08_', '09_', '10_', '11_'))]
    return dict(clean=not hits and not bad_imports, hits=hits, imports=sorted(set(imports)), bad_imports=bad_imports,
                n_nodes=sum(1 for _ in ast.walk(tree)))


def run_part1(quick=False):
    log('PART 1: vertex-engine extension to P(phi_c, Phi, X) and verification')
    t0 = time.time()
    o = part1_symbolic()
    for k_, v in o.items():
        put('p1.sym.' + k_, v if not isinstance(v, (sp.Basic,)) else str(v))
    log('  symbolic: L_n terms %s; L0 identity %s; tadpoles (alpha->C2 %s, pi->phidot C1 %s, pidot %s); no pidot^2 in L2 %s; '
        'K22 = 0 %s; det K(H=0) = %s; no bare 1/mu^2 %s; Faa di Bruno %d identities zero: %s  (%.1fs)' % (
            o['L_terms'], o['L0_identity'], o['tadpole_alpha_is_C2'], o['tadpole_pi_is_phidot_C1'], o['tadpole_pidot_zero'],
            o['no_pidot2_in_L2'], o['K22_zero'], o['detK_H0'], o['no_bare_inv_mu2'], o['faa_di_bruno_n'], o['faa_di_bruno_zero'], time.time() - t0))
    put('p1.jet_vs_sympy_30d', part1_jet_check())
    log('  Taylor-mode jets vs SymPy series (35 digits): %.2e' % R['p1.jet_vs_sympy_30d'])
    w, rows = part1_s2_crosscheck(12, 30)
    put('p1.s2x.max_rel', w); put('p1.s2x.rows', rows)
    log('  (G_S, F_S): symbolic closed form vs engine at 12 random points, 30(+10) digits: max rel %.2e' % w)
    w, res = part1_pointwise_identity(40)
    put('p1.cov_adm.max_rel', w); put('p1.cov_adm.points', res)
    log('  covariant-to-ADM pointwise identity at 4 finite-amplitude points (40 digits): max rel %.2e' % w)
    za = part1_static_source_audit()
    put('p1.zero_reconstruction', za)
    log('  zero-reconstruction static audit: %s (%d AST nodes, %d imports, hits %s)' % (
        'CLEAN' if za['clean'] else 'VIOLATION', za['n_nodes'], len(za['imports']), za['hits']))
    save()
    for nn in ((48,) if quick else (192, 384)):
        t1 = time.time()
        out, meta = part1_fd(nnodes=nn, nsp=9)
        for n_ in out:
            put('p1.fd.%d.S%d' % (nn, n_), out[n_])
        put('p1.fd.%d.meta' % nn, meta)
        log('  50-digit covariant FD (Richardson h, h/2; %d GL nodes, 9x9 periodic box): ' % nn +
            '; '.join('S%d rel %.2e' % (n_, out[n_]['rel']) for n_ in (1, 2, 3, 4)) + '  (%.0fs)' % (time.time() - t1))
        save()
    log('PART 1 done (%.0fs)' % (time.time() - t0))


# ----------------------------------------------------------------------------------------------
# 7. strong-coupling machinery (used by Parts 2 and 3)
# ----------------------------------------------------------------------------------------------
MPL_GEV = 2.4353232e18
G_STAR = 106.75


def mu_of_EB(EB):
    return math.sqrt(3) / 2 * (MPL_GEV / EB) ** 2


def lam_curves(bg, tgrid, kgrid, kq=None):
    """R3(t, E) = |A3(equilateral, on-shell)| / (a^3 (2 G_S)^{3/2} E) and R4(t, E) = |A4(Q1, contact + exchange)| /
       (a^3 (2 G_S)^2), E = c_s k / a; strong coupling where R3 = mu (cubic) or R4 = mu^2 (quartic)."""
    A = bg.atoms(tgrid, 3)
    Acut = {k_: v.cut() for k_, v in A.items()}
    ve = VE()
    cv3 = ve.coefs(3, Acut)
    a = A['a'].c[0]
    nt = len(tgrid)
    R3 = np.zeros((nt, len(kgrid))); E3 = np.zeros_like(R3)
    for j, k in enumerate(kgrid):
        LD = leg_data(A, k * k)
        G = LD['G'].c[0]; Fv = LD['F'].c[0]; om = np.sqrt(Fv / G) * k / a
        kv = [k * e for e in EQUIL]
        W3 = ve.W(3, cv3, [(kv[i], LD['vec']) for i in range(3)], [2, 2, 2])
        amp = sum(W3[b].c[0] * (-1j * om) ** sum(b) for b in W3)
        R3[:, j] = np.abs(amp) / (a ** 3 * (2 * G) ** 1.5 * om); E3[:, j] = om
    out = dict(R3=R3, E3=E3, t=tgrid, k=kgrid, H=A['H'].c[0], a=a)
    if kq is not None:
        cv4 = ve.coefs(4, Acut)
        R4 = np.zeros((nt, len(kq))); E4 = np.zeros_like(R4); R4c = np.zeros_like(R4)
        for j, k in enumerate(kq):
            LD = leg_data(A, k * k)
            G = LD['G'].c[0]; Fv = LD['F'].c[0]; om = np.sqrt(Fv / G) * k / a
            kv = [k * v for v in Q1]
            C, Cx = quartic_tensor(cv3, cv4, kv, [LD] * 4, lambda q2: leg_data(A, q2))
            ac = sum(C[b] * (-1j * om) ** sum(b) for b in C); ax = sum(Cx[b] * (-1j * om) ** sum(b) for b in Cx)
            R4[:, j] = np.abs(ac + ax) / (a ** 3 * (2 * G) ** 2); R4c[:, j] = np.abs(ac) / (a ** 3 * (2 * G) ** 2); E4[:, j] = om
        out.update(R4=R4, E4=E4, R4c=R4c, kq=kq)
    return out


def lam_from(R, E, target):
    """UV crossing energy of R(E) = target for every t (log interpolation; power-law extrapolation beyond the grid)."""
    L = np.full(R.shape[0], np.nan); flag = np.zeros(R.shape[0], int)
    for i in range(R.shape[0]):
        r = np.log(R[i] / target); e = np.log(E[i])
        idx = np.where((r[:-1] < 0) & (r[1:] >= 0))[0]
        if len(idx):
            j = idx[-1]
            L[i] = math.exp(e[j] + (e[j + 1] - e[j]) * (0 - r[j]) / (r[j + 1] - r[j]))
        elif r[-1] < 0:
            s = np.polyfit(e[-4:], r[-4:], 1)[0]
            L[i] = math.exp(e[-1] + (0 - r[-1]) / s); flag[i] = 1
        else:
            L[i] = math.exp(e[0]); flag[i] = 2
    return L, flag


def EB_root(fun, lo=1e10, hi=1e19):
    """largest E_B with fun(E_B) >= 0 (fun decreasing in E_B)."""
    a, b = math.log10(lo), math.log10(hi)
    fa, fb = fun(10 ** a), fun(10 ** b)
    if fa < 0:
        return lo
    if fb >= 0:
        return hi
    r = brentq(lambda x: fun(10 ** x), a, b, xtol=1e-12)
    return 10 ** r


def lam_profile(cur, EB, which=3):
    mu = mu_of_EB(EB)
    if which == 3:
        return lam_from(cur['R3'], cur['E3'], mu)[0]
    return lam_from(cur['R4'], cur['E4'], mu ** 2)[0]


def EBmax_from(cur_in, cur_far=None, which=3, factor=10.0):
    f_in = lambda EB: np.nanmin(lam_profile(cur_in, EB, which)) / factor - 1
    e_in = EB_root(f_in)
    e_far = None
    if cur_far is not None:
        f_far = lambda EB: np.nanmin(lam_profile(cur_far, EB, which) / (factor * np.abs(cur_far['H']))) - 1
        e_far = EB_root(f_far)
    return e_in, e_far


def lam_code(cur, which=3, EB=1e15):
    """mu-independent strong-coupling number: min_t Lambda / H_B at E_B (and normalised by mu^(1/4) or mu^(2/7))."""
    L = lam_profile(cur, EB, which)
    return float(np.nanmin(L)), float(cur['t'][np.nanargmin(L)])


def quick_lambda3(bg, nt=41, nk=36, EB=1e15):
    tg = np.linspace(-2, 2, nt); kg = np.geomspace(1e-1, 1e4, nk)
    cur = lam_curves(bg, tg, kg)
    return lam_code(cur, 3, EB)[0]


# ----------------------------------------------------------------------------------------------
# 8. PART 2 - FP-2 fiducial (forward, constraint-exact), grids, basin, robustness, edges, FP-2b
# ----------------------------------------------------------------------------------------------
def minisuperspace_EL():
    """independent minisuperspace Euler-Lagrange equations (SymPy) for N, a, phi_c, Phi with test fluids."""
    t = sp.Symbol('t')
    Nf, af, pf, Ff = [sp.Function(n_)(t) for n_ in ('N', 'a', 'p', 'F')]
    return t, Nf, af, pf, Ff


def el_residuals(model, bg, ts, dps=40, K=4):
    """EL residuals of L = -3 a adot^2/N - a^3 mu(phi) phidot + N a^3 P(phi, Phi, -Phidot^2/N^2) - N a^3 rho_f(a)
       evaluated on 40-digit Taylor jets generated by the constraint-exact reduced system."""
    t = sp.Symbol('t')
    q = sp.symbols('N a p F'); qd = sp.symbols('Nd ad pd Fd'); qdd = sp.symbols('Ndd add pdd Fdd')
    N_, a_, p_, F_ = q; Nd, ad, pdd_, Fd_ = qd
    fam = model.fam
    P = fam['P'].subs({phi: p_, F: F_, X: -Fd_ ** 2 / N_ ** 2})
    mu = fam['mu'].subs(phi, p_)
    rho = r0 / a_ ** 4 + s0 / a_ ** 6
    L = -3 * a_ * ad ** 2 / N_ - a_ ** 3 * mu * pdd_ + N_ * a_ ** 3 * P - N_ * a_ ** 3 * rho
    EL = []
    for i in range(4):
        dLdqd = sp.diff(L, qd[i])
        # total time derivative of dL/dqdot
        tot = sum(sp.diff(dLdqd, q[j]) * qd[j] + sp.diff(dLdqd, qd[j]) * qdd[j] for j in range(4))
        EL.append(sp.expand(tot - sp.diff(L, q[i])))
    args = list(q) + list(qd) + list(qdd) + [r0, s0] + list(model.pars)
    fEL = [sp.lambdify(args, e, 'mpmath') for e in EL]
    # scale: sum of absolute values of the individual terms
    fTerms = [[sp.lambdify(args, tm, 'mpmath') for tm in sp.Add.make_args(e)] for e in EL]
    worst = 0.0; rows = []
    with mp.workdps(dps + 5):
        pv = model.mp_pvals()
        for tv in ts:
            y0 = bg.y0_at([tv])
            y = [mp.mpf(repr(float(v[0]))) for v in y0]
            bg._activate(); model._mpv = None
            ph, Fv, la = model.state_jet(y, K, 'mp')
            aj = jexp(la)
            vals = [mp.mpf(1), aj.c[0], ph.c[0], Fv.c[0], mp.mpf(0), aj.c[1], ph.c[1], Fv.c[1],
                    mp.mpf(0), 2 * aj.c[2], 2 * ph.c[2], 2 * Fv.c[2]]
            # fluids: r0, s0 defined w.r.t. a(start) = 1; the jets use ln a relative to a(t_B) = 1
            sh = mp.exp(mp.mpf(repr(float(bg.lnaB))))
            rr = mp.mpf(repr(float(bg.r0))) * sh ** -4; ss = mp.mpf(repr(float(bg.s0))) * sh ** -6
            vals += [rr, ss] + list(pv)
            for i in range(4):
                r_ = fEL[i](*vals); sc = sum(abs(f_(*vals)) for f_ in fTerms[i])
                e = float(abs(r_) / sc) if sc != 0 else float(abs(r_))
                worst = max(worst, e); rows.append((float(tv), i, e))
    return worst, rows


def halton(n, d, skip=20):
    primes = [2, 3, 5, 7, 11, 13][:d]
    out = np.zeros((n, d))
    for j, b in enumerate(primes):
        for i in range(n):
            f, r, k = 1.0, 0.0, i + skip
            while k > 0:
                f /= b; r += f * (k % b); k //= b
            out[i, j] = r
    return out


def basin_initial(model, xi, dF, Om_r, Om_s):
    F0 = attractor_F(model.pv, xi) + dF
    r0v = s0v = 0.0
    for _ in range(60):
        H = model.f['np']['H'](xi, F0, 0.0, r0v, s0v, *model.pvals)
        r0v, s0v = Om_r * 3 * H * H, Om_s * 3 * H * H
    return F0, r0v, s0v


def evaluate_point(model, x0=PHI_I, F0=None, r0v=0.0, s0v=0.0, grids=((801, 41),), mp_top=0, lam=False):
    """forward run + all quadratic-order criteria; returns a compact record."""
    rec = dict()
    try:
        bg = Background(model, x0=x0, F0=F0, r0v=r0v, s0v=s0v, nfine=40001)
    except Exception as e:
        return dict(ok=False, reason='integration exception: %s' % e)
    rec['event'] = bg.event
    if not bg.ok:
        rec.update(ok=False, reason=bg.reason)
        return rec
    rec.update(tB=bg.tB, xB=bg.xB, min_pd=bg.min_pd, max_pd=bg.max_pd, min_Dhat=bg.min_Dhat, tHd0=bg.tHd0)
    ok = True; reasons = []
    for (nt, nk) in grids:
        o = s2_scan(bg, nt, nk, top=max(mp_top, 1))
        rec['s2_%dx%d' % (nt, nk)] = {k_: v for k_, v in o.items() if k_ != 'tops'}
        if mp_top:
            w, md, n_, nt_ = cs2_mp_check(bg, o['tops'][-mp_top:])
            rec['s2_%dx%d' % (nt, nk)]['omc_50d'] = w
            if w <= 0:
                ok = False; reasons.append('superluminal (50 digits)')
        if not o['healthy']:
            ok = False
            if o['n_ghost'] or o['n_grad']:
                reasons.append('ghost/gradient')
            if o['n_super'] or o['cs2_max'] >= 1:
                reasons.append('superluminal')
            if o['cs2_min'] <= 0:
                reasons.append('negative cs2')
    if lam and ok:
        rec['lam3_1e15'] = quick_lambda3(bg)
    rec['ok'] = ok
    rec['reason'] = 'pass' if ok else '+'.join(sorted(set(reasons)))
    rec['bg'] = bg
    return rec


def classify(rec):
    if rec.get('ok'):
        return 'pass'
    r = rec.get('reason', '')
    ev = rec.get('event')
    if ev == 'fold':
        return 'fold (D_c -> 0)'
    if ev == 'cusp':
        return 'cusp (phidot_c -> 0)'
    if ev == 'disc':
        return 'no real X (speed limit)'
    return r


def _strip(rec):
    return {k_: v for k_, v in rec.items() if k_ != 'bg'}


def _basin_worker(args):
    model_spec, i, xi, dF, Om_r, Om_s, grids, mp_top = args
    m = _model_cache(model_spec)
    F0, r0v, s0v = basin_initial(m, xi, dF, Om_r, Om_s)
    rec = evaluate_point(m, x0=xi, F0=F0, r0v=r0v, s0v=s0v, grids=grids, mp_top=mp_top)
    rec = _strip(rec)
    rec.update(i=i, xi=xi, dF=dF, Om_r=Om_r, Om_s=Om_s)
    return rec


_MODELS = {}


def _model_cache(spec):
    key = json.dumps(spec, sort_keys=True)
    if key not in _MODELS:
        _MODELS[key] = Model(spec['name'], spec['pv'], spec.get('n', 4))
    return _MODELS[key]


def _eval_worker(args):
    spec, label = args
    m = _model_cache(spec)
    rec = _strip(evaluate_point(m, lam=spec.get('lam', False)))
    rec['label'] = label
    rec['class'] = classify(rec)
    return rec


def pmap(fn, items, nproc=3):
    import multiprocessing as mpc
    ctx = mpc.get_context('fork')
    with ctx.Pool(nproc) as pool:
        return pool.map(fn, items, chunksize=1)


def cphi2_at(model, bg, t=0.0):
    y0 = bg.y0_at([t])
    ph, Fv, la = y0[0][0], y0[1][0], y0[2][0]
    H, Xv, Fdv, pd, _, _ = model.state(ph, Fv, la + bg.lnaB)
    PX = model.dPF['np']['X'](ph, Fv, Xv, *model.pvals); PXX = model.dPF['np']['XX'](ph, Fv, Xv, *model.pvals)
    return float(PX / (PX + 2 * Xv * PXX)), float(Xv)


def MH_min(model, bg):
    if model.name == 'fp1':
        return math.sqrt(model.pv['kap'] / math.cosh(bg.xB) ** 6)
    return math.sqrt(model.pv['kap'] / math.cosh(bg.xB) ** (2 * model.n))


def run_part2(quick=False):
    log('PART 2: FP-2 fiducial forward integration, grids, basin, robustness, edges, FP-2b')
    t0 = time.time()
    m2 = Model('fp2', FP2)
    bgD = Background(m2, method='DOP853')
    bgR = Background(m2, method='Radau')
    tg = np.linspace(-20, 20, 4001)
    dH = np.max(np.abs(bgD.H_of_t(tg) - bgR.H_of_t(tg)))
    put('p2.fid.ok', bgD.ok); put('p2.fid.reason', bgD.reason)
    put('p2.fid.tB_minus_t0', bgD.tB); put('p2.fid.phiB', bgD.xB); put('p2.fid.PhiB', bgD.FB)
    put('p2.fid.tHd0', bgD.tHd0); put('p2.fid.min_phidot', bgD.min_pd); put('p2.fid.max_phidot', bgD.max_pd)
    put('p2.fid.min_Dhat', bgD.min_Dhat); put('p2.fid.min_Dc', bgD.min_D); put('p2.fid.nfev_DOP', bgD.sol.nfev); put('p2.fid.nfev_Radau', bgR.sol.nfev)
    put('p2.fid.DOP_vs_Radau_H', dH); put('p2.fid.DOP_vs_Radau_phiB', abs(bgD.xB - bgR.xB))
    put('p2.fid.DOP_vs_Radau_dlna', abs((bgD.sol.y[2, -1] - bgD.lnaB) - (bgR.sol.y[2, -1] - bgR.lnaB)))
    # constraints on the trajectory (exact by construction) - monitored with the independent C1, C2 expressions
    cp, cX = cphi2_at(m2, bgD, 0.0)
    put('p2.fid.cphi2_tB', cp); put('p2.fid.X_tB', cX)
    put('p2.fid.MH_min', MH_min(m2, bgD)); put('p2.fid.MH_min_sqrt_kap', math.sqrt(FP2['kap']))
    log('  fiducial: phi_B = %.6f, Hdot = 0 at t - t_B = %s, min phidot_c = %.4e, min D_c/(1.5 mu^2) = %.4e; DOP853 vs Radau: '
        'max|dH| = %.2e, |dphi_B| = %.2e; c_Phi^2(t_B) = %.5f; M_H,min = %.4f H_B' % (
            bgD.xB, ['%.4f' % x for x in bgD.tHd0], bgD.min_pd, bgD.min_Dhat, dH, abs(bgD.xB - bgR.xB), cp, R['p2.fid.MH_min']))
    ts = [0.0] + list(bgD.tHd0) + [-10.0, -5.0, -2.0, -1.0, -0.5, 0.5, 1.0, 2.0, 5.0, 10.0]
    w, rows = el_residuals(m2, bgD, ts, 40)
    put('p2.fid.el40_max', w); put('p2.fid.el40_n', len(rows))
    log('  independent minisuperspace Euler-Lagrange residuals on 40-digit jets (%d checks): max %.2e' % (len(rows), w))
    save()
    # specification grids
    for (nt, nk) in ((801, 41), (8001, 121), (16001, 241)):
        t1 = time.time()
        o = s2_scan(bgD, nt, nk, top=400 if nt == 16001 else 20)
        rec = {k_: v for k_, v in o.items() if k_ != 'tops'}
        w50, md, ntop, ntt = cs2_mp_check(bgD, o['tops'])
        rec.update(omc_50d=w50, mp_vs_double=md, n_mp=ntop, n_mp_t=ntt)
        put('p2.s2.%dx%d' % (nt, nk), rec)
        log('  S2 %dx%d: min G_S %.10g, min F_S %.10g, c_s^2 in [%.10g, %.10g], #(c_s^2 >= 1) = %d, ghosts %d, gradient %d; '
            'min(1 - c_s^2) at 50 digits over the top-%d points = %.6e (|50d - double| <= %.1e) (%.0fs)' % (
                nt, nk, o['GS_min'], o['FS_min'], o['cs2_min'], o['cs2_max'], o['n_super'], o['n_ghost'], o['n_grad'], ntop, w50, md,
                time.time() - t1))
        save()
    # FP-1 recomputed with the same code (calibration)
    m1 = Model('fp1', FP1)
    bg1 = Background(m1)
    o1 = s2_scan(bg1, 8001, 121, top=20)
    put('p2.fp1.s2.8001x121', {k_: v for k_, v in o1.items() if k_ != 'tops'}); put('p2.fp1.phiB', bg1.xB)
    put('p2.fp1.tHd0', bg1.tHd0); put('p2.fp1.min_phidot', bg1.min_pd); put('p2.fp1.MH_min', MH_min(m1, bg1))
    log('  FP-1 recomputed (calibration vs M12): min G_S %.10g, min F_S %.10g, c_s^2 in [%.10g, %.10g]' % (
        o1['GS_min'], o1['FS_min'], o1['cs2_min'], o1['cs2_max']))
    save()
    # basin: 60 ekpyrotic initial data (Halton): phi_c,i in [-22, -18], dPhi in [-0.25, 0.25], Omega_r, Omega_sigma in [0, 0.3]
    H_ = halton(60, 4)
    spec = dict(name='fp2', pv=FP2, n=4)
    items = []
    for i in range(60):
        xi = -22 + 4 * H_[i, 0]; dF = -0.25 + 0.5 * H_[i, 1]; Or = 0.3 * H_[i, 2]; Os = 0.3 * H_[i, 3]
        items.append((spec, i, xi, dF, Or, Os, ((801, 41),) if quick else ((801, 41), (8001, 121), (16001, 241)), 1))
    t1 = time.time()
    recs = pmap(_basin_worker, items)
    put('p2.basin.records', recs)
    for g in ((801, 41), (8001, 121), (16001, 241)):
        key = 's2_%dx%d' % g
        n_pass = sum(1 for r in recs if r.get('ok') and key in r) if not quick or g == (801, 41) else None
        npg = sum(1 for r in recs if key in r and r[key]['healthy'] and r[key].get('omc_50d', 1) > 0 and r.get('event') is None)
        put('p2.basin.pass_%dx%d' % g, npg)
    put('p2.basin.pass_all', sum(1 for r in recs if r.get('ok')))
    put('p2.basin.fail_reasons', [(r['i'], r.get('reason')) for r in recs if not r.get('ok')])
    log('  basin (60 Halton initial data): pass 801x41 %s, 8001x121 %s, 16001x241 %s; all criteria (all grids + 50 digits) %d/60; '
        'failures %s (%.0fs)' % (R['p2.basin.pass_801x41'], R['p2.basin.pass_8001x121'], R['p2.basin.pass_16001x241'],
                                 R['p2.basin.pass_all'], R['p2.basin.fail_reasons'], time.time() - t1))
    save()
    # 5D robustness box
    names5 = ['h0', 'V0', 'c2', 'kap', 'lam']
    items = []
    for lv in itertools.product((0.75, 1.0, 1.25), repeat=5):
        pv = dict(FP2)
        for nm, f_ in zip(names5, lv):
            pv[nm] = FP2[nm] * f_
        items.append((dict(name='fp2', pv=pv, n=4), lv))
    t1 = time.time()
    recs5 = pmap(_eval_worker, items)
    n5 = sum(1 for r in recs5 if r['ok'])
    cls5 = {}
    for r in recs5:
        cls5[r['class']] = cls5.get(r['class'], 0) + 1
    put('p2.box5.pass', n5); put('p2.box5.total', len(recs5)); put('p2.box5.classes', cls5)
    put('p2.box5.records', [(r['label'], r['class']) for r in recs5])
    log('  5D +-25%% box (h0, V0, c2, kap, lam; 801x41): %d/243 pass; classes %s (%.0fs)' % (n5, cls5, time.time() - t1))
    save()
    # 1D edges
    sweeps = {'h0': np.geomspace(1 / 3, 3, 15), 'V0': np.geomspace(1 / 3, 3, 15), 'c2': np.geomspace(1 / 3, 3, 15),
              'kap': np.geomspace(1 / 3, 3, 15), 'lam': np.geomspace(1 / 3, 3, 15), 'c': np.linspace(3.0, 8.0, 13) / 5.0,
              'mu0': np.linspace(0.5, 3.0, 13) / 1.5}
    items = []
    for nm, fs in sweeps.items():
        for f_ in fs:
            pv = dict(FP2); pv[nm] = FP2[nm] * f_
            items.append((dict(name='fp2', pv=pv, n=4), (nm, float(pv[nm]))))
    t1 = time.time()
    recsE = pmap(_eval_worker, items)
    edges = {}
    for r in recsE:
        nm, v = r['label']
        e = edges.setdefault(nm, dict(n=0, n_pass=0, passing=[], classes={}))
        e['n'] += 1
        e['classes'][r['class']] = e['classes'].get(r['class'], 0) + 1
        if r['ok']:
            e['n_pass'] += 1; e['passing'].append(v)
    for nm, e in edges.items():
        e['range'] = [min(e['passing']), max(e['passing'])] if e['passing'] else None
        del e['passing']
    nfold = sum(e['classes'].get('fold (D_c -> 0)', 0) for e in edges.values())
    ncusp = sum(e['classes'].get('cusp (phidot_c -> 0)', 0) for e in edges.values())
    put('p2.edges', edges); put('p2.edges.n_fold', nfold); put('p2.edges.n_cusp', ncusp)
    put('p2.edges.records', [(r['label'], r['class']) for r in recsE])
    log('  1D edges: ' + '; '.join('%s %d/%d %s' % (nm, e['n_pass'], e['n'], e['range']) for nm, e in edges.items()) +
        '; clock stops: folds %d, cusps %d (%.0fs)' % (nfold, ncusp, time.time() - t1))
    save()
    run_fp2b(quick)
    log('PART 2 done (%.0fs)' % (time.time() - t0))


def _fp2b_worker(args):
    spec, label = args
    m = _model_cache(spec)
    rec = evaluate_point(m, lam=True)
    bg = rec.get('bg')
    out = _strip(rec)
    out['label'] = label
    if rec.get('ok'):
        out['MH_min'] = MH_min(m, bg)
        out['cphi2_tB'] = cphi2_at(m, bg)[0]
        out['ratio'] = out['lam3_1e15'] / out['MH_min']
        out['omc'] = out['s2_801x41']['omc_min']
    return out


def run_fp2b(quick=False):
    """FP-2b: lower c2 / raise c_Phi^2(t_B) to raise Lambda_sc / M_H,min; the FP-2 fiducial is always reported first."""
    t1 = time.time()
    items = []
    for c2 in (2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, FP2['c2']):
        for kap in (2.0, 4.0, 6.0, FP2['kap'], 14.0, 20.0):
            pv = dict(FP2); pv['c2'] = c2; pv['kap'] = kap
            items.append((dict(name='fp2', pv=pv, n=4), ('grid', c2, kap)))
    recs = pmap(_fp2b_worker, items)
    good = [r for r in recs if r.get('ok') and r['omc'] >= 0.01]
    best = max(good, key=lambda r: r['ratio']) if good else None
    stage2 = []
    if best is not None:
        c2b, kb = best['label'][1], best['label'][2]
        Hh = halton(24 if quick else 60, 5, skip=7)
        items = []
        for i in range(len(Hh)):
            pv = dict(FP2); pv['c2'] = c2b * (0.7 + 0.6 * Hh[i, 0]); pv['kap'] = kb * (0.7 + 0.6 * Hh[i, 1])
            pv['lam'] = FP2['lam'] * (0.8 + 0.4 * Hh[i, 2]); pv['h0'] = FP2['h0'] * (0.8 + 0.4 * Hh[i, 3])
            pv['V0'] = FP2['V0'] * (0.8 + 0.4 * Hh[i, 4])
            items.append((dict(name='fp2', pv=pv, n=4), ('local', i, pv)))
        stage2 = pmap(_fp2b_worker, items)
    allr = recs + stage2
    good = [r for r in allr if r.get('ok') and r['omc'] >= 0.01]
    fid = [r for r in recs if r['label'][1] == FP2['c2'] and r['label'][2] == FP2['kap']][0]
    put('p2.fp2b.n_scanned', len(allr)); put('p2.fp2b.n_healthy', len(good))
    put('p2.fp2b.fiducial', {k_: fid.get(k_) for k_ in ('ok', 'reason', 'lam3_1e15', 'MH_min', 'cphi2_tB', 'ratio', 'omc')})
    put('p2.fp2b.grid', [(r['label'], r.get('ok'), r.get('reason'), r.get('ratio'), r.get('cphi2_tB'), r.get('omc')) for r in recs])
    if good:
        b = max(good, key=lambda r: r['ratio'])
        lab = b['label']
        pvb = dict(FP2)
        if lab[0] == 'grid':
            pvb['c2'], pvb['kap'] = lab[1], lab[2]
        else:
            pvb = lab[2]
        put('p2.fp2b.best_pv', pvb)
        put('p2.fp2b.best', {k_: b.get(k_) for k_ in ('lam3_1e15', 'MH_min', 'cphi2_tB', 'ratio', 'omc')})
        log('  FP-2b search: %d scanned, %d healthy (margin >= 0.01); fiducial ratio Lambda3(1e15)/M_H,min = %.3f; best ratio %.3f at %s '
            '(%.0fs)' % (len(allr), len(good), fid.get('ratio') or float('nan'), b['ratio'],
                         {k_: round(v, 4) for k_, v in pvb.items()}, time.time() - t1))
    # n = 5 brief
    rec5 = _fp2b_worker((dict(name='fp2', pv=FP2, n=5), ('n5',)))
    put('p2.fp2_n5', {k_: rec5.get(k_) for k_ in ('ok', 'reason', 'lam3_1e15', 'MH_min', 'cphi2_tB', 'ratio', 'omc', 'event')})
    log('  FP-2 with n = 5 (same constants): %s' % R['p2.fp2_n5'])
    save()

# ----------------------------------------------------------------------------------------------
# 9. PART 3 - analyticity, Ward identity, strong coupling, heavy-mediator self-consistency, Hessian, one loop
# ----------------------------------------------------------------------------------------------
def series_centre(bg, t, NS=72, dps=50):
    y0 = bg.y0_at([t])
    with mp.workdps(dps + 10):
        y = [mp.mpf(repr(float(v[0]))) for v in y0]
        bg._activate(); bg.model._mpv = None
        jets = bg.model.state_jet(y, NS, 'mp')
    return [j.c for j in jets]


def shift_series(c, d, K):
    """Taylor coefficients at t* + d of the polynomial sum c_n s^n, orders 0..K."""
    out = []
    for m in range(K + 1):
        s = 0
        for n in range(len(c) - 1, m - 1, -1):
            s = s * d + c[n] * mp.binomial(n, m)
        out.append(s)
    return out


def vertex_vector(model, ph, Fv, la, kmag=1):
    """constraint coefficients + on-shell S3 (equilateral) + S4 (Q1, contact + exchange) tensors at one instant."""
    A = atoms_from_jets(model, ph, Fv, la, 3, 'mp')
    Acut = {k_: v.cut() for k_, v in A.items()}
    LD = leg_data(A, mp.mpf(kmag) ** 2, 'mp')
    out = []
    for u in ('al', 'ps', 'pi', 'pid'):
        out += [LD['vec'][u][0].c[0], LD['vec'][u][1].c[0]]
    ve = VE()
    cv3 = ve.coefs(3, Acut, 'mp'); cv4 = ve.coefs(4, Acut, 'mp')
    ke = [[kmag * x_ for x_ in v] for v in mp_vecs('equil')]
    W3 = ve.W(3, cv3, [(ke[i], LD['vec']) for i in range(3)], [2, 2, 2])
    out += [W3[b].c[0] for b in sorted(W3)]
    kq = [[kmag * x_ for x_ in v] for v in mp_vecs('q1')]
    C, Cx = quartic_tensor(cv3, cv4, kq, [LD] * 4, lambda q2: leg_data(A, q2, 'mp'))
    out += [C[b] + Cx[b] for b in sorted(C)]
    return out


def _contour_worker(args):
    spec, tc_label, tc, r, nodes, NS = args
    m = _model_cache(spec)
    bg = Background(m)
    with mp.workdps(60):
        cs = series_centre(bg, tc, NS, 50)
        vals = []
        for j in range(nodes):
            d = mp.mpf(r) * mp.expjpi(mp.mpf(2 * j) / nodes)
            sh = [shift_series(c, d, 8) for c in cs]
            vals.append(vertex_vector(m, Jet(sh[0]), Jet(sh[1]), Jet(sh[2])))
        # series truncation check: same at order NS - 12 on 4 nodes
        cs2 = [c[:NS - 11] for c in cs]
        trunc = 0
        for j in range(0, nodes, nodes // 4):
            d = mp.mpf(r) * mp.expjpi(mp.mpf(2 * j) / nodes)
            sh = [shift_series(c, d, 8) for c in cs2]
            v2 = vertex_vector(m, Jet(sh[0]), Jet(sh[1]), Jet(sh[2]))
            trunc = max(trunc, max(float(abs(a_ - b_) / (abs(a_) + 1e-300)) for a_, b_ in zip(vals[j], v2)))
        res = {}
        for N_ in (nodes, nodes // 2):
            step = nodes // N_
            sub = vals[::step]
            worst = 0
            for comp in range(len(sub[0])):
                fmax = max(abs(v[comp]) for v in sub)
                if fmax == 0:
                    continue
                for mneg in range(1, 5):
                    pp = abs(sum(sub[j][comp] * mp.expjpi(mp.mpf(2 * mneg * j) / N_) for j in range(N_))) / N_
                    worst = max(worst, float(pp / fmax))
            res[N_] = worst
    return dict(label=tc_label, t=tc, r=r, pp=res, ncomp=len(vals[0]), trunc=trunc)


def ward_check(bg, ts, ks=(1e-2, 1e-3, 1e-4)):
    """constant-zeta Ward identity: W3_000(k -> 0) = 27 L0 and L0 = d/dt[a^3 (M0 - 2H)] on shell."""
    A = bg.atoms(np.asarray(ts, float), 3)
    Acut = {k_: v.cut() for k_, v in A.items()}
    ve = VE()
    cv3 = ve.coefs(3, Acut)
    L0 = A['a'] ** 3 * (-3 * A['H'] * A['H'] + 3 * A['H'] * A['M0'] + A['p00'])
    TD = (A['a'] ** 3 * (A['M0'] - 2 * A['H'])).deriv()
    shell = np.max(np.abs(L0.c[0] - TD.c[0]) / np.maximum(np.abs(L0.c[0]), np.abs(A['a'].c[0] ** 3 * A['H'].c[0] ** 2) + 1e-300))
    vals = []
    for k in ks:
        LD = leg_data(A, k * k)
        kv = [k * e for e in EQUIL]
        W3 = ve.W(3, cv3, [(kv[i], LD['vec']) for i in range(3)], [2, 2, 2])
        vals.append(W3[(0, 0, 0)].c[0])
    # Richardson in k^2 between the two smallest k
    k1, k2_ = ks[-2], ks[-1]
    w0 = (vals[-1] * k1 ** 2 - vals[-2] * k2_ ** 2) / (k1 ** 2 - k2_ ** 2)
    ref = 27 * L0.c[0]
    scale = 27 * np.abs(A['a'].c[0] ** 3) * (3 * A['H'].c[0] ** 2 + np.abs(3 * A['H'].c[0] * A['M0'].c[0]) + np.abs(A['p00'].c[0]))
    ward = np.max(np.abs(w0 - ref) / scale)
    return float(ward), float(shell), [float(x) for x in np.atleast_1d(ref)], [float(x) for x in np.atleast_1d(w0)]


def hessian_profile(model, bg, tg):
    phis, Yp = bg.phis_at(tg)
    la = Yp[2]
    H, Xv, Fdv, pd, _, _ = model.state(phis, Yp[0], la)
    d = model.dPF['np']; pv = model.pvals
    PFF = d['FF'](phis, Yp[0], Xv, *pv); PpF = d['pF'](phis, Yp[0], Xv, *pv); Ppp = d['pp'](phis, Yp[0], Xv, *pv)
    dmu = model.fdmu['np'](phis, *pv)
    Cphi = 3 * dmu * H + Ppp
    VPP = -PFF
    meff2 = VPP + PpF ** 2 / Cphi
    return VPP, meff2, Cphi


def heavy_mediator(model, bg, tg, MH_list):
    """J~ = sqrt(2 c2) X + s_g sqrt(kap) U (FP-2) or sqrt(kap) sech^3 (Phi - lam phi_c) (FP-1 portal); L_eff = J~^2/2 and
       the first dropped term of the heavy-field expansion is -(dJ)^2/(2 M_H^4) -> R_42 = J~dot^2/(M_H^2 J~^2)."""
    A = bg.atoms(tg, 2)
    ph, Fv, Xj = A['_phi'], A['_F'], A['_X']
    pv = model.pv
    if model.name == 'fp2':
        U = jsech(ph) ** model.n * (Fv - pv['lam'] * ph)
        J = math.sqrt(2 * pv['c2']) * Xj + pv['sg'] * math.sqrt(pv['kap']) * U
        sn = jsech(ph) ** (2 * model.n)
        epsX = np.max(2 * pv['c2'] * np.abs(Xj.c[0]))
    else:
        J = math.sqrt(pv['kap']) * jsech(ph) ** 3 * (Fv - pv['lam'] * ph)
        sn = jsech(ph) ** 6
        epsX = float('nan')
    J0, J1, J2 = J.c[0], J.c[1], 2 * J.c[2]
    out = dict(epsX=float(epsX), Jmax=float(np.max(np.abs(J0))), Jdmax=float(np.max(np.abs(J1))), Jddmax=float(np.max(np.abs(J2))),
               n_zero_cross=int(np.sum(np.sign(J0[:-1]) != np.sign(J0[1:]))), smax=float(np.max(sn.c[0])))
    res = {}
    big = np.abs(J0) > 1e-2 * np.max(np.abs(J0))
    for lab, MH in MH_list:
        res[lab] = dict(MH=MH, R42_sup=float(np.max(J1 ** 2) / (MH ** 2 * np.max(J0 ** 2))),
                        R42_pt=float(np.max(J1[big] ** 2 / (MH ** 2 * J0[big] ** 2))),
                        Jdd_pt=float(np.max(np.abs(J2[big]) / (MH ** 2 * np.abs(J0[big])))),
                        chiH_max=float(np.max(np.abs(J0)) / MH),
                        MHeff2_min=float(np.min(MH ** 2 - pv['kap'] * sn.c[0])))
    out['MH'] = res
    return out


def one_loop(model, lam_min, EB):
    """power counting at cut-off Lambda = Lambda_sc,min (code units H_B = 1, mu = M_Pl / H_B)."""
    mu = mu_of_EB(EB); L = lam_min
    pv = model.pv
    c = pv['c']
    o = dict(grav=L ** 2 / (16 * math.pi ** 2 * mu ** 2), dV=L ** 2 * c ** 2 / (32 * math.pi ** 2 * mu ** 2))
    if model.name == 'fp2':
        o['dc2'] = pv['c2'] * L ** 4 / (16 * math.pi ** 2 * mu ** 2)
        o['dPphiX'] = math.sqrt(2 * pv['c2'] * pv['kap']) * L ** 4 / (16 * math.pi ** 2 * mu ** 2)
        o['dKeff'] = (pv['c2'] * L ** 4 + pv['kap'] * L ** 2) / (16 * math.pi ** 2 * mu ** 2)
    else:
        o['dDBI'] = L ** 4 / (16 * math.pi ** 2 * mu ** 2 * pv['L4'])
        o['dKeff'] = pv['kap'] * L ** 2 / (16 * math.pi ** 2 * mu ** 2)
    o['max'] = max(v for v in o.values())
    return o


EB_LIST = [1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17]


def strong_coupling_block(name, model, bg, grid=1, quick=False):
    nt_in = 41 if quick else (81 if grid == 1 else 161)
    nk = 41 if quick else (71 if grid == 1 else 141)
    nq = 13 if quick else (29 if grid == 1 else 57)
    tin = np.linspace(-2, 2, nt_in)
    kg = np.geomspace(1e-2, 1e5, nk); kq = np.geomspace(1e-1, 1e4, nq)
    t0 = time.time()
    cur = lam_curves(bg, tin, kg, kq)
    tfar = np.concatenate([np.linspace(-20, -2.25, 15 if not quick else 6), np.linspace(2.25, 20, 15 if not quick else 6)])
    curf = lam_curves(bg, tfar, kg, kq if not quick else None)
    out = {}
    e3, e3f = EBmax_from(cur, curf, 3)
    out['EBmax3'], out['EBmax3_far'] = e3, e3f
    if 'R4' in cur:
        e4, e4f = EBmax_from(cur, curf if 'R4' in curf else None, 4)
        out['EBmax4'], out['EBmax4_far'] = e4, e4f
    for EB in EB_LIST:
        L3 = lam_profile(cur, EB, 3); L4 = lam_profile(cur, EB, 4)
        out['L3min.%g' % EB] = float(np.nanmin(L3)); out['L4min.%g' % EB] = float(np.nanmin(L4))
        out['L3argmin.%g' % EB] = float(tin[np.nanargmin(L3)]); out['L4argmin.%g' % EB] = float(tin[np.nanargmin(L4)])
        out['L3_tB.%g' % EB] = float(L3[np.argmin(np.abs(tin))]); out['L4_tB.%g' % EB] = float(L4[np.argmin(np.abs(tin))])
    i0 = np.argmin(np.abs(tin))
    out['slope3_UV'] = float(np.polyfit(np.log(cur['E3'][i0, -8:]), np.log(cur['R3'][i0, -8:]), 1)[0])
    out['slope3_IR'] = float(np.polyfit(np.log(cur['E3'][i0, :5]), np.log(cur['R3'][i0, :5]), 1)[0])
    out['slope4_UV'] = float(np.polyfit(np.log(cur['E4'][i0, -6:]), np.log(cur['R4'][i0, -6:]), 1)[0])
    out['wall'] = time.time() - t0
    out['grid'] = [nt_in, nk, nq]
    return out, cur, curf


def run_part3(quick=False):
    log('PART 3: 50-digit analyticity, Ward identity, strong coupling, heavy-mediator self-consistency, Hessian, one loop')
    t0 = time.time()
    models = {'fp1': Model('fp1', FP1), 'fp2': Model('fp2', FP2)}
    if 'p2.fp2b.best_pv' in R:
        models['fp2b'] = Model('fp2', R['p2.fp2b.best_pv'])
    bgs = {k_: Background(m) for k_, m in models.items()}
    # --- analyticity on 50-digit series centres (t_B and both Hdot = 0 instants), 96 vs 48 nodes
    items = []
    for nm in ('fp2', 'fp1'):
        bg = bgs[nm]
        spec = dict(name=models[nm].name, pv=models[nm].pv, n=4)
        for lab, tc in [('t_B', 0.0)] + [('Hdot=0 #%d' % (i + 1), float(x)) for i, x in enumerate(bg.tHd0)]:
            items.append((spec, '%s %s' % (nm, lab), tc, 0.1, 24 if quick else 96, 40 if quick else 72))
    t1 = time.time()
    regs = pmap(_contour_worker, items, nproc=3)
    for r_ in regs:
        put('p3.reg.%s' % r_['label'], r_)
    for nm in ('fp2', 'fp1'):
        rr = [r_ for r_ in regs if r_['label'].startswith(nm + ' ')]
        nn = max(rr[0]['pp'].keys(), key=int)
        put('p3.reg.%s.max_%s' % (nm, nn), max(r_['pp'][nn] for r_ in rr))
        put('p3.reg.%s.max_half' % nm, max(r_['pp'][min(r_['pp'].keys(), key=int)] for r_ in rr))
        put('p3.reg.%s.trunc' % nm, max(r_['trunc'] for r_ in rr))
        log('  %s analyticity (%d components: constraints, S3 equil, S4 Q1): principal parts <= %.2e (%s nodes), %.2e (half), '
            'series truncation %.1e (%.0fs)' % (nm, rr[0]['ncomp'], R['p3.reg.%s.max_%s' % (nm, nn)], nn, R['p3.reg.%s.max_half' % nm],
                                                R['p3.reg.%s.trunc' % nm], time.time() - t1))
    save()
    # --- Ward identity
    for nm in ('fp2', 'fp1'):
        bg = bgs[nm]
        ts = [0.0] + list(bg.tHd0) + [-1.5, -0.5, 0.5, 1.5]
        w, sh, ref, w0 = ward_check(bg, ts)
        put('p3.ward.%s' % nm, w); put('p3.ward_shell.%s' % nm, sh)
        log('  %s Ward identity: |W3_000(k->0) - 27 L0| / scale = %.2e; on-shell L0 = d/dt[a^3 (M0 - 2H)] to %.2e' % (nm, w, sh))
    save()
    # --- strong coupling: FP-1 and FP-2 (and FP-2b) on 1x and 2x grids
    SC = {}
    for nm in ([k_ for k_ in ('fp2', 'fp1', 'fp2b') if k_ in models]):
        for grid in ((1,) if (quick or nm == 'fp2b') else (1, 2)):
            out, cur, curf = strong_coupling_block(nm, models[nm], bgs[nm], grid, quick)
            SC[(nm, grid)] = (out, cur, curf)
            for k_, v in out.items():
                put('p3.sc.%s.g%d.%s' % (nm, grid, k_), v)
            log('  %s strong coupling (grid %dx: %s): E_B,max^(3) = %.4e, ^(4) = %.4e GeV (far: %.3e / %s); Lambda_min/H_B at 1e15: '
                '%.4g (cubic, t=%.2f) %.4g (quartic, t=%.2f); UV slopes %.3f / %.3f, IR %.3f (%.0fs)' % (
                    nm, grid, out['grid'], out['EBmax3'], out.get('EBmax4', float('nan')), out['EBmax3_far'],
                    '%.3e' % out['EBmax4_far'] if out.get('EBmax4_far') else 'n/a', out['L3min.1e+15'], out['L3argmin.1e+15'],
                    out['L4min.1e+15'], out['L4argmin.1e+15'], out['slope3_UV'], out['slope4_UV'], out['slope3_IR'], out['wall']))
            save()
    # --- heavy mediator scale ordering + R_42 + chi_H + M_H,eff^2
    for nm in [k_ for k_ in ('fp2', 'fp1', 'fp2b') if k_ in models]:
        m, bg = models[nm], bgs[nm]
        out = SC[(nm, 1)][0]; cur = SC[(nm, 1)][1]
        tg5 = np.linspace(-5, 5, 2001)
        phis, _ = bg.phis_at(tg5)
        nexp = 6 if m.name == 'fp1' else 2 * m.n
        kap = m.pv['kap']
        sB = 1 / math.cosh(bg.xB) ** nexp
        smax = float(np.max(1 / np.cosh(phis) ** nexp))
        MHb = math.sqrt(kap * sB); MHc = math.sqrt(kap * smax)
        put('p3.hm.%s.MH_min_bounce' % nm, MHb); put('p3.hm.%s.MH_min_global' % nm, MHc)
        Lmin = lambda EB: min(np.nanmin(lam_profile(cur, EB, 3)), np.nanmin(lam_profile(cur, EB, 4)))
        for lab, MH in (('bounce', MHb), ('global', MHc)):
            put('p3.hm.%s.EB_close.%s' % (nm, lab), EB_root(lambda EB: Lmin(EB) / MH - 1))
            put('p3.hm.%s.EB_hier3.%s' % (nm, lab), EB_root(lambda EB: Lmin(EB) / (3 * MH) - 1))
        put('p3.hm.%s.ratio_1e15' % nm, Lmin(1e15) / MHc)
        MHl = [('M_H,min', MHc)] + [('Lambda_sc,min(%g)' % EB, Lmin(EB)) for EB in (1e13, 1e14, 1e15, 1e16)]
        hm = heavy_mediator(m, bg, tg5, MHl)
        put('p3.hm.%s.audit' % nm, hm)
        Tb = (30 / (math.pi ** 2 * G_STAR)) ** 0.25
        for EB in EB_LIST:
            HB = MPL_GEV / mu_of_EB(EB)
            put('p3.hm.%s.Tb_over_L.%g' % (nm, EB), Tb * EB / (Lmin(EB) * HB))
            put('p3.hm.%s.Lmin.%g' % (nm, EB), Lmin(EB))
            ol = one_loop(m, Lmin(EB), EB)
            put('p3.loop.%s.%g' % (nm, EB), ol)
        log('  %s heavy mediator: M_H,min = %.4f H_B (bounce %.4f); ordering H_B < M_H <= Lambda_sc closes at E_B = %.4e GeV '
            '(3x hierarchy %.4e); Lambda_sc,min/M_H,min(1e15) = %.3f; R_42 sup (M_H,min) = %.3e, pointwise %.3e; |J~dd|/(M^2 J~) %.3e; '
            'max chi_H = %.3e M_Pl; min M_H,eff^2 = %.3e; eps_X = 2 c2 |X| max %.3e; T_b/Lambda_min(1e15) = %.3f' % (
                nm, MHc, MHb, R['p3.hm.%s.EB_close.global' % nm], R['p3.hm.%s.EB_hier3.global' % nm], R['p3.hm.%s.ratio_1e15' % nm],
                hm['MH']['M_H,min']['R42_sup'], hm['MH']['M_H,min']['R42_pt'], hm['MH']['M_H,min']['Jdd_pt'],
                hm['MH']['M_H,min']['chiH_max'], hm['MH']['M_H,min']['MHeff2_min'], hm['epsX'], R['p3.hm.%s.Tb_over_L.1e+15' % nm]))
        # Hessian screening
        tgh = np.linspace(-3, 3, 6001)
        VPP, meff2, Cphi = hessian_profile(m, bg, tgh)
        i0 = np.argmin(np.abs(tgh))
        pos = meff2 > 0
        j = i0
        while j > 0 and pos[j - 1]:
            j -= 1
        k_ = i0
        while k_ < len(tgh) - 1 and pos[k_ + 1]:
            k_ += 1
        put('p3.hess.%s.VPP_tB' % nm, float(VPP[i0])); put('p3.hess.%s.meff2_tB' % nm, float(meff2[i0]))
        put('p3.hess.%s.window' % nm, [float(tgh[j]), float(tgh[k_])] if pos[i0] else None)
        put('p3.hess.%s.Cphi_min_abs' % nm, float(np.min(np.abs(Cphi))))
        log('  %s screened Hessian: V_PhiPhi(t_B) = %.4f, m_eff^2(t_B) = %.4f, positive on %s' % (
            nm, VPP[i0], meff2[i0], R['p3.hess.%s.window' % nm]))
        save()
    log('PART 3 done (%.0fs)' % (time.time() - t0))

# ----------------------------------------------------------------------------------------------
# 10. PART 4 - minimal matter, absolute in-in f_NL, transfers, tensors, coupled constraint-exact plug-in
# ----------------------------------------------------------------------------------------------
from scipy.interpolate import CubicSpline


def source_grid(t0=-20.0, t1=160.0, factor=1):
    a = np.linspace(t0, 20.0, 8000 * factor + 1)
    b = np.linspace(20.0, t1, 2800 * factor + 1)[1:] if t1 > 20 else np.array([])
    return np.concatenate([a, b])


def leg_tables(bg, tg, ks):
    """tabulate G, F, E0, E1 and the constraint coefficients (with time derivatives) on a source grid."""
    out = {}
    A = bg.atoms(tg, 3)
    for k in ks:
        LD = leg_data(A, k * k)
        d = dict(E0=LD['E0'].c[0], E1=LD['E1'].c[0], G=LD['G'].c[0], F=LD['F'].c[0])
        for u in ('al', 'ps', 'pi'):
            for b in range(2):
                d['%s%d' % (u, b)] = LD['vec'][u][b].c[0]; d['%s%d_d' % (u, b)] = LD['vec'][u][b].c[1]
        out[k] = d
    out['a'] = A['a'].c[0]; out['H'] = A['H'].c[0]; out['M'] = [A['M%d' % i].c[0] for i in range(4)]
    return out, A


def w3_table(A, kvecs):
    """on-shell cubic tensor W3_b(t) (b in {0,1}^3: zeta / zeta-dot) for a fixed triangle."""
    ve = VE()
    Acut = {k_: v.cut() for k_, v in A.items()}
    cv3 = ve.coefs(3, Acut)
    LDs = {}
    for kv in kvecs:
        kk = float(np.dot(kv, kv))
        if kk not in LDs:
            LDs[kk] = leg_data(A, kk)
    W3 = ve.W(3, cv3, [(kvecs[i], LDs[float(np.dot(kvecs[i], kvecs[i]))]['vec']) for i in range(3)], [2, 2, 2])
    return {b: W3[b].c[0] for b in W3}


def mode_solve(tab, tg, k, t_i, t_ends, method='DOP853', mu=1.0, rtol=1e-11, atol=1e-30, W=None, legs=None, tau=1.0, damp=None):
    """zeta_k'' + E1 zeta_k' + E0 zeta_k = 0 with WKB vacuum at t_i; optionally accumulates the in-in integral
       I = int s(t) W3_b(t) prod_i (u_i or u_i-dot) dt for a triangle (legs = mode indices)."""
    sp_ = {key: CubicSpline(tg, tab[kk][key]) for kk in set([k] if np.isscalar(k) else k) for key in ()}
    ks = [k] if np.isscalar(k) else list(k)
    S = {kk: (CubicSpline(tg, tab[kk]['E0']), CubicSpline(tg, tab[kk]['E1'])) for kk in ks}
    a_s = CubicSpline(tg, tab['a']); G_s = {kk: CubicSpline(tg, tab[kk]['G']) for kk in ks}; F_s = {kk: CubicSpline(tg, tab[kk]['F']) for kk in ks}
    Wsp = None
    if W is not None:
        Wsp = {b: CubicSpline(tg, W[b]) for b in W}
    y0 = []
    for kk in ks:
        a = a_s(t_i); G = G_s[kk](t_i); F = F_s[kk](t_i)
        om = math.sqrt(F / G) * kk / a
        dlog = (a_s(t_i, 1) / a * 3 + G_s[kk](t_i, 1) / G + 0.5 * (F_s[kk](t_i, 1) / F - G_s[kk](t_i, 1) / G) - a_s(t_i, 1) / a)
        amp = 1 / math.sqrt(4 * mu ** 2 * a ** 3 * G * om)
        u = amp + 0j; ud = (-1j * om - 0.5 * dlog) * u
        y0 += [u.real, u.imag, ud.real, ud.imag]
    nI = 2 if Wsp is not None else 0
    y0 += [0.0] * nI

    def rhs(t, y):
        out = []
        us = []
        for i_, kk in enumerate(ks):
            u = y[4 * i_] + 1j * y[4 * i_ + 1]; ud = y[4 * i_ + 2] + 1j * y[4 * i_ + 3]
            E0, E1 = S[kk][0](t), S[kk][1](t)
            udd = -E1 * ud - E0 * u
            out += [ud.real, ud.imag, udd.real, udd.imag]
            us.append((u, ud))
        if Wsp is not None:
            s = math.exp(min(0.0, float(damp(t)))) if damp is not None else 0.5 * (1 + math.tanh((t - t_i - 4 * tau) / tau))
            tot = 0
            for b, f_ in Wsp.items():
                pr = f_(t)
                for leg_i, bb in enumerate(b):
                    pr = pr * us[legs[leg_i]][bb]
                tot += pr
            tot *= s
            out += [tot.real, tot.imag]
        return out
    sol = solve_ivp(rhs, (t_i, max(t_ends)), y0, method=method, rtol=rtol, atol=atol, dense_output=True, max_step=0.5)
    return sol, ks


def boundary_w(tab_t, kk_list, legs, t, cpi):
    """multilinear M-trick boundary term B = -a^3 e^{3 zeta} M(t + pi) at cubic order, legs in (zeta, zeta-dot) basis."""
    a, M = tab_t['a'], tab_t['M']
    mons = [(-4.5 * a ** 3 * M[0], 'zzz'), (-4.5 * a ** 3 * M[1], 'zzp'), (-1.5 * a ** 3 * M[2], 'zpp'), (-a ** 3 * M[3] / 6, 'ppp')]
    res = {}
    for c, sl in mons:
        for perm in itertools.permutations(range(3)):
            for b in itertools.product(range(2), repeat=3):
                pr = c
                for s_, leg in zip(sl, perm):
                    vec = [1.0, 0.0] if s_ == 'z' else cpi[legs[leg]]
                    pr = pr * vec[b[leg]]
                res[b] = res.get(b, 0) + pr
    return res


def fnl_compute(bg, kap, shape, t_ends, method='DOP853', factor=1, tau=1.0, eps=0.1, nphase=40.0, t_ref=-2.0, t_legacy=None):
    """tree-level in-in bispectrum with the i-epsilon prescription implemented as the damping exp(-eps Phi(t)),
       Phi(t) = sum_i int_t^{t_ref} omega_i dt'; the start time is chosen so that eps Phi(t_i) >= nphase."""
    cs_est = 0.2
    t_far = -max(40.0, 1.2 * nphase / (eps * 3 * cs_est * kap))
    far = -np.geomspace(-t_far, 20.0, int(1500 * factor))[:-1] if t_far < -20 else np.array([])
    tg = np.concatenate([far, source_grid(factor=factor, t1=max(t_ends) + 1)])
    if t_legacy is not None:     # diagnostic only: the prototype's sudden tanh switch-on at t_i = t_legacy, no i-epsilon damping
        tg = source_grid(t0=t_legacy, factor=factor, t1=max(t_ends) + 1)
    if shape == 'equil':
        kv = [kap * e for e in EQUIL]
    elif shape == 'squeezed':
        kl = kap / 50
        kv = [np.array([0, 0, kl]), np.array([kap * 1.0, 0, -kl / 2]), np.array([-kap * 1.0, 0, -kl / 2])]
    else:   # folded k1 = k2 + k3
        kv = [np.array([kap, 0, 0.]), np.array([-kap / 2, 0, 0.]), np.array([-kap / 2, 0, 0.])]
    kn = [float(np.sqrt(np.dot(v, v))) for v in kv]
    uniq = sorted(set(round(x, 14) for x in kn))
    tab, A = leg_tables(bg, tg, uniq)
    W = w3_table(A, kv)
    legs = [uniq.index(round(x, 14)) for x in kn]
    om = sum(np.sqrt(tab[uniq[l]]['F'] / tab[uniq[l]]['G']) * uniq[l] / tab['a'] for l in legs)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (om[1:] + om[:-1]) * np.diff(tg))])
    iref = np.searchsorted(tg, t_ref)
    Phi_ = np.where(tg < t_ref, cum[iref] - cum, 0.0)
    damp = CubicSpline(tg, -eps * Phi_) if t_legacy is None else None
    i0 = max(0, np.searchsorted(-eps * Phi_, -nphase) - 1) if t_legacy is None else 0
    tg2 = tg[i0:]
    tab2 = {kk: ({key: v[i0:] for key, v in tab[kk].items()} if isinstance(tab[kk], dict) else
                 ([x[i0:] for x in tab[kk]] if isinstance(tab[kk], list) else tab[kk][i0:])) for kk in tab}
    W2 = {b: v[i0:] for b, v in W.items()}
    tab, tg, W = tab2, tg2, W2
    sol, ks = mode_solve(tab, tg, uniq, tg[0], t_ends, method=method, W=W, legs=legs, tau=tau, damp=damp)
    res = {'t_start': float(tg[0])}
    for te in t_ends:
        y = sol.sol(te)
        us = [(y[4 * i] + 1j * y[4 * i + 1], y[4 * i + 2] + 1j * y[4 * i + 3]) for i in range(len(ks))]
        I = y[-2] + 1j * y[-1]
        j = np.searchsorted(tg, te)
        cpi = {i: [np.interp(te, tg, tab[kk]['pi0']), np.interp(te, tg, tab[kk]['pi1'])] for i, kk in enumerate(ks)}
        tt = dict(a=np.interp(te, tg, tab['a']), M=[np.interp(te, tg, m_) for m_ in tab['M']])
        WB = boundary_w(tt, ks, legs, te, cpi)
        WBv = sum(WB[b] * np.prod([us[legs[i]][b[i]] for i in range(3)]) for b in WB)
        pc = np.prod([np.conj(us[legs[i]][0]) for i in range(3)])
        B = 2 * np.imag(pc * (I + WBv))
        Bb = 2 * np.imag(pc * WBv)
        P = [abs(us[legs[i]][0]) ** 2 for i in range(3)]
        f = 5 / 6 * B / (P[0] * P[1] + P[1] * P[2] + P[0] * P[2])
        res[te] = dict(fnl=float(f), boundary_share=float(abs(Bb / B)) if B != 0 else 0.0, P=float(P[0]))
    return res


_REG = []


def registry():
    """M12 / working-paper-v2 master metrics, extracted verbatim from the uploaded WORKING_PAPER_V2_ALL_FILES.md (read-only)."""
    if not _REG:
        with open(os.path.join(HERE, 'inputs', 'v2_master_metrics.json')) as fh:
            _REG.append(json.load(fh))
    return _REG[0]


def _fnl_worker(it):
    m = _model_cache(it['spec'])
    key = json.dumps(it['spec'], sort_keys=True)
    if key not in _BGS:
        _BGS[key] = Background(m)
    bg = _BGS[key]
    t0 = time.time()
    res = fnl_compute(bg, it['kap'], it['shape'], it['tes'], it['method'], it['factor'], eps=it['eps'], nphase=it['nphase'])
    t_start = res.pop('t_start', None)
    return dict(res=res, t_start=t_start, wall=time.time() - t0)


_BGS = {}


def extrapolate_inf(tes, fs):
    """f(t_e) = f_inf + c / t_e fitted on the last three t_e (least squares); also the spread of the last two."""
    x = 1 / np.asarray(tes[-3:], float); y = np.asarray(fs[-3:], float)
    c = np.polyfit(x, y, 1)
    return float(c[1]), float(abs(fs[-1] - fs[-2]))


def matter_run(bg, k, w, tg, tab, method='DOP853'):
    """minimally coupled test fluid (c_m^2 = w) in Newtonian gauge, driven by the Bardeen potentials of the zeta mode."""
    kk = k
    E0 = CubicSpline(tg, tab[kk]['E0']); E1 = CubicSpline(tg, tab[kk]['E1'])
    a_s = CubicSpline(tg, tab['a']); H_s = CubicSpline(tg, tab['H'])
    c = {key: CubicSpline(tg, tab[kk][key]) for key in ('al0', 'al1', 'ps0', 'ps1', 'ps0_d', 'ps1_d')}

    def pots(t, z, zd):
        al = c['al0'](t) * z + c['al1'](t) * zd
        ps = c['ps0'](t) * z + c['ps1'](t) * zd
        psd = (c['ps0_d'](t) - c['ps1'](t) * E0(t)) * z + (c['ps0'](t) + c['ps1_d'](t) - c['ps1'](t) * E1(t)) * zd
        PhiB = al + psd; PsiB = -z - H_s(t) * ps
        return PhiB, PsiB, ps

    def rhs(t, y):
        z, zd, dl, th = y
        zdd = -E1(t) * zd - E0(t) * z
        a = a_s(t); H = H_s(t)
        # Psi-dot by differentiating Psi_B = -z - H psi along the solution (H-dot from the spline)
        ps = c['ps0'](t) * z + c['ps1'](t) * zd
        psd = (c['ps0_d'](t) - c['ps1'](t) * E0(t)) * z + (c['ps0'](t) + c['ps1_d'](t) - c['ps1'](t) * E1(t)) * zd
        PhiB, PsiB, _ = pots(t, z, zd)
        Psid = -zd - H_s(t, 1) * ps - H * psd
        dld = -(1 + w) * (th / a - 3 * Psid)
        thd = -H * (1 - 3 * w) * th + (w * kk ** 2 * dl / (1 + w) + kk ** 2 * PhiB) / a
        return [zd, zdd, dld, thd]
    sol = solve_ivp(rhs, (tg[0], 20.0), [1.0, 0.0, 0.0, 0.0], method=method, rtol=1e-11, atol=1e-14, dense_output=True)

    def obs(t):
        z, zd, dl, th = sol.sol(t)
        PhiB, PsiB, _ = pots(t, z, zd)
        a = a_s(t); H = H_s(t)
        Delta = dl + 3 * a * H * (1 + w) * th / kk ** 2
        return dict(Delta=Delta, PhiB=PhiB, PsiB=PsiB, Weyl=PhiB + PsiB)
    return sol, obs


def local_order(obs, tstar, d1=1e-5, d2=1e-6):
    worst = 0.0
    for key in ('Delta', 'PhiB', 'PsiB', 'Weyl'):
        for sgn in (1, -1):
            f1 = abs(obs(tstar + sgn * d1)[key]); f2 = abs(obs(tstar + sgn * d2)[key])
            if f1 == 0 or f2 == 0:
                continue
            p = -(math.log(f1) - math.log(f2)) / (math.log(d1) - math.log(d2))
            worst = max(worst, abs(p))
    return worst


def tensor_bogoliubov(bg, ks, t_i=-20.0, t_o=20.0):
    tg = np.linspace(t_i, t_o, 16001)
    A = bg.atoms(tg, 1)
    a_s = CubicSpline(tg, A['a'].c[0]); H_s = CubicSpline(tg, A['H'].c[0])
    out = []
    for k in ks:
        def wkb(t):
            a = a_s(t); om = k / a
            f = 1 / math.sqrt(2 * a ** 3 * om)
            fd = (-1j * om - 0.5 * (3 * H_s(t) - H_s(t))) * f
            return f, fd
        f, fd = wkb(t_i)
        rhs = lambda t, y: [y[2], y[3], -3 * H_s(t) * y[2] - (k / a_s(t)) ** 2 * y[0], -3 * H_s(t) * y[3] - (k / a_s(t)) ** 2 * y[1]]
        sol = solve_ivp(rhs, (t_i, t_o), [f.real, f.imag, fd.real, fd.imag], method='DOP853', rtol=1e-11, atol=1e-30)
        u = sol.y[0, -1] + 1j * sol.y[1, -1]; ud = sol.y[2, -1] + 1j * sol.y[3, -1]
        g, gd = wkb(t_o)
        a = a_s(t_o)
        beta = -1j * a ** 3 * (g * ud - gd * u)
        alpha = 1j * a ** 3 * (np.conj(g) * ud - np.conj(gd) * u)
        out.append((k, abs(beta) ** 2, abs(alpha) ** 2 - abs(beta) ** 2))
    return out


def I3_of(spec):
    k = np.array([s[0] for s in spec]); b2 = np.array([s[1] for s in spec])
    y = b2 * k ** 3
    I3 = float(np.trapezoid(y * k, np.log(k)))
    kpk = float(k[np.argmax(b2 * k ** 4)])
    return I3, kpk


class CoupledIntegrator:
    """independent constraint-exact integrator in coordinate time: (H, Phi-dot) from a 2x2 Newton solve of
       C1: 3 mu H + P_phi = 0 and C2: 3 H^2 = 2 X P_X - P + rho_f at every step; phi_c-dot from the same consistency."""

    def __init__(self, model):
        self.m = model
        d = model.dPF['np']; pv = model.pvals
        self.P = lambda ph, F_, X_: model.dP['np'][(0, 0)](ph, F_, X_, *pv)
        self.Pp = lambda ph, F_, X_: d['p'](ph, F_, X_, *pv)
        self.PX = lambda ph, F_, X_: d['X'](ph, F_, X_, *pv)
        self.PXX = lambda ph, F_, X_: d['XX'](ph, F_, X_, *pv)
        self.PpX = lambda ph, F_, X_: model.dP['np'][(1, 1)](ph, F_, X_, *pv)
        self.mu = lambda ph: model.fmu['np'](ph, *pv)
        self.guess = None

    def solve(self, ph, F_, la, r0v, s0v, guess):
        H, v = guess
        rho = r0v * math.exp(-4 * la) + s0v * math.exp(-6 * la)
        for _ in range(50):
            X_ = -v * v
            c1 = 3 * self.mu(ph) * H + self.Pp(ph, F_, X_)
            c2 = 3 * H * H - (2 * X_ * self.PX(ph, F_, X_) - self.P(ph, F_, X_)) - rho
            # Jacobian w.r.t. (H, v): dX/dv = -2 v
            dc1H = 3 * self.mu(ph); dc1v = self.PpX(ph, F_, X_) * (-2 * v)
            dc2H = 6 * H; dc2v = -(2 * self.PX(ph, F_, X_) + 2 * X_ * self.PXX(ph, F_, X_) - self.PX(ph, F_, X_)) * (-2 * v)
            det = dc1H * dc2v - dc1v * dc2H
            dH = (c1 * dc2v - c2 * dc1v) / det; dv = (dc1H * c2 - dc2H * c1) / det
            H -= dH; v -= dv
            if abs(dH) + abs(dv) < 1e-15 * (1 + abs(H) + abs(v)):
                break
        return H, v

    def run(self, y0, t_span, r0v=0.0, s0v=0.0, method='DOP853', guess=None, t_eval=None):
        m = self.m
        self.guess = guess

        def rhs(t, y):
            ph, F_, la = y
            H, v = self.solve(ph, F_, la, r0v, s0v, self.guess)
            self.guess = (H, v)
            X_ = -v * v
            Nm = m.f['np']['Num'](ph, F_, la, r0v, s0v, H, X_, v, *m.pvals)
            D = m.f['np']['Dc'](ph, F_, la, r0v, s0v, H, X_, v, *m.pvals)
            return [Nm / D, v, H]
        sol = solve_ivp(rhs, t_span, y0, method=method, rtol=1e-12, atol=1e-14, dense_output=True, t_eval=t_eval)
        return sol


def plugin_bounce(model, xi, dF, Om_r, Om_s, method='DOP853'):
    F0, r0v, s0v = basin_initial(model, xi, dF, Om_r, Om_s)
    bg = Background(model, x0=xi, F0=F0, r0v=r0v, s0v=s0v, method=method, nfine=40001)
    out = dict(ok=bg.ok, reason=bg.reason)
    if not bg.ok:
        return out, bg
    tg = np.linspace(-20, 20, 801)
    phis, Yp = bg.phis_at(tg)
    bg._activate()
    H, Xv, Fdv, pd, Nm, D = model.state(phis, Yp[0], Yp[2])
    d = model.dPF['np']; pv = model.pvals
    rho_f = r0v * np.exp(-4 * Yp[2]) + s0v * np.exp(-6 * Yp[2])
    C2 = 3 * H ** 2 - (2 * Xv * d['X'](phis, Yp[0], Xv, *pv) - model.dP['np'][(0, 0)](phis, Yp[0], Xv, *pv)) - rho_f
    scale = np.abs(3 * H ** 2) + np.abs(2 * Xv * d['X'](phis, Yp[0], Xv, *pv)) + np.abs(model.dP['np'][(0, 0)](phis, Yp[0], Xv, *pv)) + rho_f
    out.update(friedmann=float(np.max(np.abs(C2) / scale)), pd_min=float(np.min(pd)), pd_max=float(np.max(pd)),
               dlna=float(Yp[2][-1] - Yp[2][0]), Om_s_B=float(s0v * math.exp(-6 * bg.lnaB) / max(1e-300, 3 * 1.0)),
               lnOm_s_supp=float(math.log(max(1e-300, s0v * math.exp(-6 * bg.lnaB))) - math.log(max(1e-300, s0v))) if s0v > 0 else None,
               min_Dhat=float(bg.min_Dhat), xB=float(bg.xB))
    return out, bg


def run_part4(quick=False):
    log('PART 4: minimal matter, absolute in-in f_NL, transfers, tensors, coupled constraint-exact plug-in')
    t0 = time.time()
    models = {'fp2': Model('fp2', FP2), 'fp1': Model('fp1', FP1)}
    if 'p2.fp2b.best_pv' in R:
        models['fp2b'] = Model('fp2', R['p2.fp2b.best_pv'])
    bgs = {k_: Background(m) for k_, m in models.items()}
    # --- minimal matter
    for nm in ('fp2', 'fp1'):
        bg = bgs[nm]
        worst = 0.0; weyl = {}
        for factor in (1, 2):
            tg = source_grid(t1=20.0, factor=factor)
            tab, _ = leg_tables(bg, tg, [1.0, 0.01])
            for k in (1.0, 0.01):
                for w in (1 / 3, 1 / 15):
                    for meth in ('DOP853', 'Radau'):
                        sol, obs = matter_run(bg, k, w, tg, tab, meth)
                        for ts_ in [0.0] + list(bg.tHd0):
                            worst = max(worst, local_order(obs, ts_))
                        tt = np.linspace(-19.5, 19.5, 3901)
                        wv = max(abs(obs(x)['Weyl']) for x in tt)
                        weyl.setdefault('k=%g' % k, []).append(wv)
        put('p4.matter.%s.order_absmax' % nm, worst)
        put('p4.matter.%s.weyl' % nm, {k_: [min(v), max(v)] for k_, v in weyl.items()})
        log('  %s minimal matter (w = 1/3, 1/15; k = 1, 0.01; DOP853 + Radau; 1x and 2x source grids): max |local order| at t_B and '
            'Hdot = 0 = %.2e; max |Phi_B + Psi_B| (zeta_i = 1): %s' % (nm, worst, {k_: '%.4g' % max(v) for k_, v in weyl.items()}))
        save()
    # --- absolute in-in f_NL: i-epsilon damping, start deep inside the sound horizon, epsilon -> 0 extrapolation
    tes = [10.0, 20.0, 40.0, 80.0, 160.0]
    specs = {nm: dict(name=models[nm].name, pv=models[nm].pv, n=models[nm].n) for nm in models}
    items = []
    for nm in [k_ for k_ in ('fp2', 'fp1', 'fp2b') if k_ in models]:
        for kap in (1.0, 0.003):
            for shape in (('equil',) if nm != 'fp2' else ('equil', 'squeezed', 'folded')):
                epss = (0.2, 0.1, 0.05) if (shape == 'equil' and nm in ('fp2', 'fp1')) else (0.1,)
                for eps in epss:
                    items.append(dict(spec=specs[nm], nm=nm, kap=kap, shape=shape, tes=tes, eps=eps, method='DOP853', factor=1, nphase=40.0))
        if nm == 'fp2':
            items.append(dict(spec=specs[nm], nm=nm, kap=1.0, shape='equil', tes=[20.0], eps=0.1, method='Radau', factor=1, nphase=40.0, tag='radau'))
            items.append(dict(spec=specs[nm], nm=nm, kap=1.0, shape='equil', tes=[20.0], eps=0.1, method='DOP853', factor=2, nphase=40.0, tag='grid2x'))
            items.append(dict(spec=specs[nm], nm=nm, kap=1.0, shape='equil', tes=[20.0], eps=0.1, method='DOP853', factor=1, nphase=60.0, tag='nphase60'))
            items.append(dict(spec=specs[nm], nm=nm, kap=0.003, shape='equil', tes=[20.0], eps=0.1, method='DOP853', factor=1, nphase=60.0, tag='nphase60'))
    items.sort(key=lambda it: -(1.0 / (it['eps'] * it['kap'])) * it['factor'] * it['nphase'])   # longest first
    t1 = time.time()
    outs = pmap(_fnl_worker, items, nproc=3)
    FN = {}
    for it, o in zip(items, outs):
        FN[(it['nm'], it['kap'], it['shape'], it['eps'], it.get('tag', ''))] = o
    for nm in [k_ for k_ in ('fp2', 'fp1', 'fp2b') if k_ in models]:
        for kap in (1.0, 0.003):
            for shape in (('equil',) if nm != 'fp2' else ('equil', 'squeezed', 'folded')):
                key = 'p4.fnl.%s.%s.k%g' % (nm, shape, kap)
                r1 = FN[(nm, kap, shape, 0.1, '')]
                fs = [r1['res'][te]['fnl'] for te in tes]
                finf, spread = extrapolate_inf(tes, fs)
                put(key + '.te', {str(te): r1['res'][te] for te in tes}); put(key + '.inf', finf); put(key + '.spread', spread)
                put(key + '.t_start', r1['t_start'])
                extra = ''
                if (nm, kap, shape, 0.05, '') in FN:
                    e = {eps: FN[(nm, kap, shape, eps, '')]['res'] for eps in (0.2, 0.1, 0.05)}
                    for te in (20.0, 160.0):
                        f2, f1, f05 = (e[x][te]['fnl'] for x in (0.2, 0.1, 0.05))
                        f0 = 2 * f05 - f1                       # linear Richardson in eps
                        f0q = (8 * f05 - 6 * f1 + f2) / 3       # quadratic through the three eps
                        put(key + '.eps_scan.%g' % te, [f2, f1, f05]); put(key + '.eps0.%g' % te, f0)
                        put(key + '.eps0_err.%g' % te, abs(f0 - f0q))
                    fs0 = [2 * e[0.05][te]['fnl'] - e[0.1][te]['fnl'] for te in tes]
                    finf0, spread0 = extrapolate_inf(tes, fs0)
                    put(key + '.eps0.inf', finf0); put(key + '.eps0.te', fs0)
                    extra += '; eps = 0.2/0.1/0.05 at t_e = 20: %s -> eps -> 0: %.5g (+- %.1e); t_e -> inf (eps -> 0): %.5g' % (
                        ['%.5g' % x for x in R[key + '.eps_scan.20']], R[key + '.eps0.20'], R[key + '.eps0_err.20'], finf0)
                for tag in ('radau', 'grid2x', 'nphase60'):
                    if (nm, kap, shape, 0.1, tag) in FN:
                        v = FN[(nm, kap, shape, 0.1, tag)]['res'][20.0]['fnl']
                        put(key + '.%s20' % tag, v)
                        extra += '; %s: %.6g' % (tag, v)
                log('  %s f_NL^%s (kappa = %g, eps = 0.1, start t = %.4g): t_e = %s -> %s; t_e -> inf: %.5g (|last two| %.1e)%s' % (
                    nm, shape, kap, r1['t_start'], tes, ['%.5g' % x for x in fs], finf, spread, extra))
    put('p4.fnl.wall', time.time() - t1)
    save()
    # --- transfers: T_zeta - 1 ~ k^2 for super-horizon modes
    for nm in ('fp2', 'fp1'):
        bg = bgs[nm]
        tg = source_grid(t1=161.0)
        kl = [0.001, 0.002, 0.004, 0.008]
        tab, _ = leg_tables(bg, tg, kl)
        Ts = []
        for k in kl:
            E0 = CubicSpline(tg, tab[k]['E0']); E1 = CubicSpline(tg, tab[k]['E1'])
            sol = solve_ivp(lambda t, y: [y[1], -E1(t) * y[1] - E0(t) * y[0]], (tg[0], 160.0), [1.0, 0.0], method='DOP853', rtol=1e-12, atol=1e-16)
            Ts.append(sol.y[0, -1])
        Tm1 = np.abs(np.array(Ts) - 1)
        slope = float(np.polyfit(np.log(kl), np.log(Tm1), 1)[0])
        put('p4.transfer.%s.T_minus_1' % nm, list(Tm1)); put('p4.transfer.%s.slope' % nm, slope)
        put('p4.transfer.%s.coef' % nm, float(Tm1[0] / kl[0] ** 2))
        log('  %s transfer: |T_zeta - 1| = %s at k = %s; log-slope %.4f (k^2 law)' % (nm, ['%.3e' % x for x in Tm1], kl, slope))
    # --- tensors: exact Bogoliubov coefficients through the bounce, 60 vs 120 k
    for nm in ([k_ for k_ in ('fp2', 'fp1', 'fp2b') if k_ in models]):
        bg = bgs[nm]
        res = {}
        for nk in (60, 120):
            spec = tensor_bogoliubov(bg, np.geomspace(1e-2, 30, nk))
            I3, kpk = I3_of(spec)
            res[nk] = dict(I3=I3, kpeak=kpk, norm_err=max(abs(s[2] - 1) for s in spec))
        put('p4.tensor.%s' % nm, res)
        log('  %s tensors: I3 = %.5f (60 k) / %.5f (120 k); k_peak = %.3f; max ||alpha|^2 - |beta|^2 - 1| = %.1e' % (
            nm, res[60]['I3'], res[120]['I3'], res[120]['kpeak'], res[120]['norm_err']))
    save()
    # --- coupled constraint-exact plug-in: 20 cycles + 7 stress tests (bounce segment); 2x2 Newton cross-check; free Radau
    for nm in ('fp2', 'fp1'):
        m = models[nm]
        cyc = []
        dF = 0.2          # cycle 1 enters with the largest stress-test Phi deviation; later cycles inherit the damped exit deviation
        dNc = registry()['metrics']['m12.cyc.dN_cycle_mean.1e15']     # outer-phase e-folds per cycle (M12 registry, read-only)
        bfid = bgs[nm]
        F_exit_fid = float(bfid.sol.sol(bfid.sol.t[-1])[0])
        for c_ in range(20):
            o, bgc = plugin_bounce(m, PHI_I, dF, 0.0, 0.0)
            # exit deviation of Phi at the end of the forward run, fed back through the outer phase as exp(-Delta N_cyc)
            o['dF_in'] = dF
            o['dF_exit'] = float(bgc.sol.sol(bgc.sol.t[-1])[0]) - F_exit_fid if o['ok'] else None
            cyc.append(o)
            dF = (o['dF_exit'] or 0.0) * math.exp(-dNc)
        put('p4.plugin.%s.dN_cyc_registry' % nm, dNc)
        put('p4.plugin.%s.dF_exit_max' % nm, max(abs(o['dF_exit']) for o in cyc if o['ok']))
        stress = []
        for (Or, Os, dF_) in ((0.3, 0.0, 0.0), (0.0, 0.3, 0.0), (0.3, 0.3, 0.0), (0.15, 0.15, 0.1), (0.3, 0.1, -0.1), (0.1, 0.3, 0.2), (0.2, 0.2, -0.2)):
            o, bgc = plugin_bounce(m, PHI_I, dF_, Or, Os)
            o.update(Om_r=Or, Om_s=Os, dF=dF_)
            stress.append(o)
        allc = cyc + stress
        put('p4.plugin.%s.cycles_ok' % nm, sum(1 for o in cyc if o['ok'])); put('p4.plugin.%s.stress_ok' % nm, sum(1 for o in stress if o['ok']))
        put('p4.plugin.%s.friedmann_max' % nm, max(o.get('friedmann', 1) for o in allc))
        put('p4.plugin.%s.pd_range' % nm, [min(o.get('pd_min', -1) for o in allc), max(o.get('pd_max', -1) for o in allc)])
        put('p4.plugin.%s.dlna_spread' % nm, float(np.ptp([o['dlna'] for o in cyc if o['ok']])))
        put('p4.plugin.%s.stress' % nm, stress)
        # independent coupled integrator (2x2 Newton) and free 4-equation Radau integration on the fiducial bounce
        bg = bgs[nm]
        tA = -20.0
        y0 = bg.y0_at([tA])
        ph0, F0_, la0 = y0[0][0], y0[1][0], y0[2][0]
        Hg = bg.H_of_t([tA])[0]
        CI = CoupledIntegrator(m)
        Hs0, vs0 = CI.solve(ph0, F0_, la0 + bg.lnaB, 0.0, 0.0, (Hg, math.sqrt(-m.state(ph0, F0_, la0 + bg.lnaB)[1])))
        tt = np.linspace(-20, 20, 401)
        solN = CI.run([ph0, F0_, la0], (-20.0, 20.0), guess=(Hs0, vs0), t_eval=tt)
        Hn = []
        CI.guess = (Hs0, vs0)
        for i in range(len(tt)):
            Hh, vv = CI.solve(solN.y[0, i], solN.y[1, i], solN.y[2, i] + bg.lnaB, 0.0, 0.0, CI.guess); CI.guess = (Hh, vv); Hn.append(Hh)
        dHN = float(np.max(np.abs(np.array(Hn) - bg.H_of_t(tt))))
        dlnaN = float(abs((solN.y[2, -1] - solN.y[2, 0]) - (bg.y0_at([20.0])[2][0] - bg.y0_at([-20.0])[2][0])))
        put('p4.plugin.%s.newton_vs_clock_H' % nm, dHN); put('p4.plugin.%s.newton_vs_clock_dlna' % nm, dlnaN)
        # free integration of (phi_c, Phi, Phi-dot, ln a, H) with Radau, monitoring C2
        d = m.dPF['np']; pv = m.pvals

        def free_rhs(t, y):
            ph, F_, v, la, H = y
            X_ = -v * v
            Nm = m.f['np']['Num'](ph, F_, la + bg.lnaB, 0.0, 0.0, H, X_, v, *pv)
            D = m.f['np']['Dc'](ph, F_, la + bg.lnaB, 0.0, 0.0, H, X_, v, *pv)
            pdv = Nm / D
            PX = d['X'](ph, F_, X_, *pv); PXX = d['XX'](ph, F_, X_, *pv); PF = d['F'](ph, F_, X_, *pv)
            PXF = d['XF'](ph, F_, X_, *pv); PXp = m.dP['np'][(1, 1)](ph, F_, X_, *pv)
            cK = PX + 2 * X_ * PXX
            AF = -(PF + 2 * v * (PXF * v + 3 * H * PX)) / (2 * cK); BF = -v * PXp / cK
            Hd = -X_ * PX + m.fmu['np'](ph, *pv) * pdv / 2
            return [pdv, v, AF + BF * pdv, H, Hd]
        solF = solve_ivp(free_rhs, (-20.0, 20.0), [ph0, F0_, vs0, la0, Hs0], method='Radau', rtol=1e-12, atol=1e-14, t_eval=tt)
        c2r = []
        for i in range(solF.y.shape[1]):
            ph, F_, v, la, H = solF.y[:, i]; X_ = -v * v
            PXv = d['X'](ph, F_, X_, *pv); Pv = m.dP['np'][(0, 0)](ph, F_, X_, *pv)
            c2r.append(abs(3 * H * H - (2 * X_ * PXv - Pv)) / (abs(2 * X_ * PXv) + abs(Pv) + 3 * H * H))
        put('p4.plugin.%s.free_radau_C2_max' % nm, float(max(c2r)))
        log('  %s plug-in (bounce segment, constraint-exact): cycles %d/20, stress %d/7 bounce; Friedmann <= %.2e; phidot_c in [%.4f, %.4f]; '
            'cycle spread of Delta ln a %.1e; 2x2-Newton integrator vs clock: max|dH| %.1e, |d Delta ln a| %.1e; free Radau drift of C2 %.1e' % (
                nm, R['p4.plugin.%s.cycles_ok' % nm], R['p4.plugin.%s.stress_ok' % nm], R['p4.plugin.%s.friedmann_max' % nm],
                R['p4.plugin.%s.pd_range' % nm][0], R['p4.plugin.%s.pd_range' % nm][1], R['p4.plugin.%s.dlna_spread' % nm], dHN, dlnaN,
                R['p4.plugin.%s.free_radau_C2_max' % nm]))
        save()
    log('PART 4 done (%.0fs)' % (time.time() - t0))

# ----------------------------------------------------------------------------------------------
# 11. PART 5 - head-to-head, Grand Scorecard 2026, convergence table, verdict
# ----------------------------------------------------------------------------------------------
def zstatus(z):
    if z is None:
        return 'INFO'
    a = abs(z)
    return 'PASS' if a <= 2 else ('TENSION' if a <= 5 else 'FALSIFIED')


def _r(key, default=None):
    v = R.get(key, default)
    return default if v is None else v


def _fmt(x, f='%.4g'):
    if x is None:
        return 'n/a'
    if isinstance(x, bool):
        return 'yes' if x else 'no'
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    if isinstance(x, float):
        return f % x
    return str(x)


def run_part5(quick=False):
    log('PART 5: head-to-head, Grand Scorecard 2026, convergence, verdict')
    t0 = time.time()
    REG = registry()
    Mx = REG['metrics']
    Tb = REG['tables']
    # ---- 0. final static audit of this source (the Part 1 run used an earlier revision whose own audit routine carried a
    #         forbidden substring in its *name*; the routine was renamed and the audit is repeated here on the final file)
    za = part1_static_source_audit()
    put('p5.audit', za)
    put('p5.pv.fp2', FP2); put('p5.pv.fp1', FP1); put('p5.n.fp2', 4)
    put('p5.part1_audit_name_hit', [h[0] for h in (R.get('p1.zero_reconstruction') or {}).get('hits', [])])
    log('  zero-reconstruction static audit (final source): %s; %d AST nodes; imports %s; forbidden-name hits %s; M8-M12 imports %s' % (
        'CLEAN' if za['clean'] else 'VIOLATION', za['n_nodes'], len(za['imports']), za['hits'], za['bad_imports']))

    # ---- 1. FP-2b quadratic-order audit on the 8001 x 121 grid (FP-2b found on 801 x 41 in Part 2) + basin subset
    pvb = R.get('p2.fp2b.best_pv')
    # clock speed over the whole forward run (the M12 registry definition; M13 Parts 2-4 use |t - t_B| <= 20)
    for nm_, pv_ in (('fp1', FP1), ('fp2', FP2), ('fp2b', pvb)):
        if not pv_:
            continue
        bg_ = Background(Model('fp1' if nm_ == 'fp1' else 'fp2', pv_))
        pdv = np.asarray(bg_.pd, dtype=float); i_ = int(np.nanargmin(pdv))
        put('p5.min_pd_fullrun.%s' % nm_, dict(min=float(pdv[i_]), t=float(bg_.tt[i_]), t_start=float(bg_.tt[0]),
                                               at_start=bool(i_ == 0), min_w20=float(bg_.min_pd)))
    log('  clock speed over the whole forward run (M12 definition): ' + '; '.join(
        '%s min phidot_c = %.4e at t - t_B = %.4g (%s), |t - t_B| <= 20: %.4g' % (
            nm_, R['p5.min_pd_fullrun.%s' % nm_]['min'], R['p5.min_pd_fullrun.%s' % nm_]['t'],
            'initial point' if R['p5.min_pd_fullrun.%s' % nm_]['at_start'] else 'interior', R['p5.min_pd_fullrun.%s' % nm_]['min_w20'])
        for nm_ in ('fp1', 'fp2', 'fp2b') if 'p5.min_pd_fullrun.%s' % nm_ in R))
    if pvb:
        mb = Model('fp2', pvb)
        bgb = Background(mb)
        o = s2_scan(bgb, 8001, 121, top=20)
        w50, md, _, _ = cs2_mp_check(bgb, o['tops'])
        put('p5.fp2b.s2.8001x121', dict(GS_min=o['GS_min'], FS_min=o['FS_min'], cs2_min=o['cs2_min'], cs2_max=o['cs2_max'],
                                         omc_50d=w50, n_super=o['n_super'], n_ghost=o['n_ghost'], n_grad=o['n_grad']))
        put('p5.fp2b.min_phidot', bgb.min_pd); put('p5.fp2b.min_Dhat', bgb.min_Dhat); put('p5.fp2b.ok', bgb.ok)
        cp, cX = cphi2_at(mb, bgb)
        put('p5.fp2b.cphi2_tB', cp)
        # basin: the first 20 Halton initial data of the Part 2 basin, 801 x 41
        H_ = halton(20, 4)
        spec = dict(name='fp2', pv=pvb, n=4)
        items = [(spec, i_, -22 + 4 * H_[i_, 0], -0.25 + 0.5 * H_[i_, 1], 0.3 * H_[i_, 2], 0.3 * H_[i_, 3], ((801, 41),), 0) for i_ in range(20)]
        recs = [classify(r_) == 'pass' for r_ in pmap(_basin_worker, items)]
        put('p5.fp2b.basin20', int(sum(recs))); put('p5.fp2b.basin_n', len(recs))
        log('  FP-2b on 8001 x 121: min G_S %.6g, min F_S %.6g, c_s^2 in [%.6g, %.8g], 50-digit min 1 - c_s^2 %.4e; min phidot_c %.4g, '
            'min Dhat %.4g, c_Phi^2(t_B) %.4f; basin (20 Halton initial data, 801 x 41) %d/20' % (
                o['GS_min'], o['FS_min'], o['cs2_min'], o['cs2_max'], w50, bgb.min_pd, bgb.min_Dhat, cp, sum(recs)))
    save()

    # ---- 1a'. refined 1D edges for thin coarse windows (FP-2: n_pass <= 1 in the Part 2 sweep; FP-1: n_pass <= 1 in the M12 registry).
    #           Both models are re-swept with the same M13 engine on factors geomspace(1/3, 3, 15) of the fiducial value, the passing
    #           component that contains the fiducial is bracketed by its nearest failing factors, and each bracket is refined by
    #           3 rounds of 6-point multisection (801 x 41, same criteria as Part 2).
    t1 = time.time()
    Mreg = registry()['metrics']
    E2 = R.get('p2.edges') or {}
    targets = [('fp2', p_, FP2) for p_ in sorted(E2) if E2[p_].get('n_pass', 0) <= 1]
    targets += [('fp1', p_, FP1) for p_ in sorted(FP1) if Mreg.get('m12.edge.%s.n_pass' % p_, 99) <= 1]
    fac = [float(x) for x in np.geomspace(1 / 3, 3, 15)]
    fine = {}
    for nm_m, par, base in targets:
        v0 = float(base[par])

        def _items(xs):
            out_ = []
            for x in xs:
                pv = dict(base); pv[par] = v0 * x
                out_.append((dict(name=nm_m, pv=pv, n=4), float(x)))
            return out_
        coarse = {r_['label']: r_ for r_ in pmap(_eval_worker, _items([x for x in fac if abs(x - 1) > 1e-12] + [1.0]))}
        xs = sorted(coarse)
        i1 = xs.index(1.0)
        if not coarse[1.0]['ok']:
            fine['%s.%s' % (nm_m, par)] = dict(fiducial_pass=False, class_fid=coarse[1.0]['class'])
            continue
        il = i1
        while il - 1 >= 0 and coarse[xs[il - 1]]['ok']:
            il -= 1
        ih = i1
        while ih + 1 < len(xs) and coarse[xs[ih + 1]]['ok']:
            ih += 1
        lo = [xs[il - 1] if il > 0 else None, xs[il]]
        hi = [xs[ih], xs[ih + 1] if ih + 1 < len(xs) else None]
        cls_lo = coarse[lo[0]]['class'] if lo[0] is not None else None
        cls_hi = coarse[hi[1]]['class'] if hi[1] is not None else None
        n_eval = len(coarse)
        for rd in range(3):
            xl = list(np.linspace(lo[0], lo[1], 8)[1:-1]) if lo[0] is not None else []
            xh = list(np.linspace(hi[0], hi[1], 8)[1:-1]) if hi[1] is not None else []
            out = pmap(_eval_worker, _items(xl + xh)); n_eval += len(out)
            rl, rh = out[:len(xl)], out[len(xl):]
            fl = [r_ for r_ in rl if not r_['ok']]
            if fl:
                worst = max(fl, key=lambda r_: r_['label']); lo[0] = worst['label']; cls_lo = worst['class']
            lo[1] = min([r_['label'] for r_ in rl if r_['ok'] and r_['label'] > lo[0]] + [lo[1]])
            fh = [r_ for r_ in rh if not r_['ok']]
            if fh:
                worst = min(fh, key=lambda r_: r_['label']); hi[1] = worst['label']; cls_hi = worst['class']
            hi[0] = max([r_['label'] for r_ in rh if r_['ok'] and r_['label'] < hi[1]] + [hi[0]])
        win = [v0 * lo[1], v0 * hi[0]]
        fine['%s.%s' % (nm_m, par)] = dict(
            fiducial_pass=True, fiducial=v0, coarse_pass=sum(1 for r_ in coarse.values() if r_['ok']), coarse_n=len(coarse),
            window=win, window_factor=[lo[1], hi[0]], fail_factor=[lo[0], hi[1]],
            rel_width=(hi[0] - lo[1]), bracket_res=max((lo[1] - lo[0]) if lo[0] is not None else 0.0,
                                                       (hi[1] - hi[0]) if hi[1] is not None else 0.0),
            class_lo=cls_lo, class_hi=cls_hi, n_eval=n_eval)
        log('  refined 1D edge %s %s: pass window %s = fiducial x [%.4f, %.4f] (relative width %.4f; bracket resolution %.1e); '
            'fails below: %s, above: %s; coarse M13 re-sweep %d/%d' % (
                nm_m, par, '[%.6g, %.6g]' % tuple(win), lo[1], hi[0], hi[0] - lo[1], fine['%s.%s' % (nm_m, par)]['bracket_res'],
                cls_lo, cls_hi, fine['%s.%s' % (nm_m, par)]['coarse_pass'], len(coarse)))
    put('p5.edges_fine', fine); put('p5.edges_fine.wall', time.time() - t1)
    save()

    # ---- 1b. trap (e): UV completion above M_H. Integrating the mediator back in, L_UV = -X/2 - (dchi)^2/2 - M_H^2 chi^2/2 + M_H chi J~
    #          gives the Phi kinetic coefficient -1/2 + sqrt(2 c2) M_H chi = P_X on the low-energy branch chi = J~/M_H; it multiplies the
    #          whole X (Lorentz invariant), so c_UV^2 = 1 exactly and ghost freedom needs K_UV = -2 P_X = 1 - 2 sqrt(2 c2) J~ > 0.
    for nm, pv_ in (('fp2', FP2), ('fp2b', pvb)):
        if not pv_:
            continue
        m_ = Model('fp2', pv_)
        bg_ = Background(m_)
        tg5 = np.linspace(-20, 20, 8001)
        A = bg_.atoms(tg5, 1)
        ph, Fv, Xj = A['_phi'].c[0], A['_F'].c[0], A['_X'].c[0]
        U = (1 / np.cosh(ph)) ** m_.n * (Fv - pv_['lam'] * ph)
        J = math.sqrt(2 * pv_['c2']) * Xj + pv_['sg'] * math.sqrt(pv_['kap']) * U
        Kuv = 1 - 2 * math.sqrt(2 * pv_['c2']) * J
        PX = m_.dPF['np']['X'](ph, Fv, Xj, *m_.pvals)
        put('p3.uv.%s' % nm, dict(Kuv_min=float(np.min(Kuv)), Kuv_tB=float(Kuv[np.argmin(np.abs(tg5))]),
                                  identity=float(np.max(np.abs(Kuv + 2 * PX))), cUV2=1.0))
        log('  %s UV completion above M_H: min_{|t|<=20} K_UV = 1 - 2 sqrt(2 c2) J~ = %.5f (t_B: %.5f); |K_UV + 2 P_X| <= %.1e; c_UV^2 = 1' % (
            nm, R['p3.uv.%s' % nm]['Kuv_min'], R['p3.uv.%s' % nm]['Kuv_tB'], R['p3.uv.%s' % nm]['identity']))

    # ---- 1c. why the prototype switch-on was replaced: FP-1, kappa = 1, t_e = 20 with a sudden tanh switch at three start times
    m1 = Model('fp1', FP1); bg1 = Background(m1)
    leg = {}
    for ti in (-20.0, -100.0, -400.0):
        leg[str(ti)] = fnl_compute(bg1, 1.0, 'equil', [20.0], t_legacy=ti)[20.0]['fnl']
    put('p5.fnl_legacy_switch.fp1_k1', leg)
    log('  prototype tanh switch-on (no i-epsilon), FP-1 kappa = 1, t_e = 20: f_NL(t_i) = %s  [not converged in t_i; replaced by i-epsilon]' % (
        {k_: '%.4g' % v for k_, v in leg.items()}))

    # ---- 2. normalisation transfer of Lambda_sc / E_B,max between the M12 and the M13 strong-coupling definitions
    E3 = {nm: _r('p3.sc.%s.g1.EBmax3' % nm) for nm in ('fp1', 'fp2', 'fp2b')}
    E4 = {nm: _r('p3.sc.%s.g1.EBmax4' % nm) for nm in ('fp1', 'fp2', 'fp2b')}
    E3x = {nm: _r('p3.sc.%s.g2.EBmax3' % nm) for nm in ('fp1', 'fp2')}
    E4x = {nm: _r('p3.sc.%s.g2.EBmax4' % nm) for nm in ('fp1', 'fp2')}
    L3 = {nm: _r('p3.sc.%s.g1.L3min.1e+15' % nm) for nm in ('fp1', 'fp2', 'fp2b')}
    L4 = {nm: _r('p3.sc.%s.g1.L4min.1e+15' % nm) for nm in ('fp1', 'fp2', 'fp2b')}
    nE3 = Mx['m12.EBmax3'] / E3['fp1'] if E3['fp1'] else None
    nE4 = Mx['m12.EBmax4'] / E4['fp1'] if E4['fp1'] else None
    nL3 = Mx['m12.sc.min_L3_bounce.1e15'] / L3['fp1'] if L3['fp1'] else None
    nL4 = Mx['m12.sc.min_L4_bounce.1e15'] / L4['fp1'] if L4['fp1'] else None
    put('p5.norm.E3', nE3); put('p5.norm.E4', nE4); put('p5.norm.L3', nL3); put('p5.norm.L4', nL4)
    EBM = {}
    EBT = {}
    for nm in ('fp1', 'fp2', 'fp2b'):
        if E3[nm] is None:
            continue
        EBM[nm] = min(E3[nm], E4[nm] if E4[nm] else E3[nm])
        EBT[nm] = min(E3[nm] * nE3, (E4[nm] if E4[nm] else E3[nm]) * nE4)
        put('p5.EBmax_M13.%s' % nm, EBM[nm]); put('p5.EBmax_transferred.%s' % nm, EBT[nm])
    # sensitivity to the window: the same criterion evaluated at t_B only (Lambda(t_B) >= 10 H_B), log-interpolated over E_B
    for nm in ('fp1', 'fp2', 'fp2b'):
        ebt = []
        for o_ in (3, 4):
            xs_ = [math.log(EB) for EB in EB_LIST]
            ys_ = [math.log(_r('p3.sc.%s.g1.L%d_tB.%g' % (nm, o_, EB), float('nan')) / 10) for EB in EB_LIST]
            if all(np.isfinite(ys_)) and ys_[0] > 0 > ys_[-1]:
                j_ = max(i_ for i_ in range(len(ys_)) if ys_[i_] > 0)
                ebt.append(math.exp(xs_[j_] + (xs_[j_ + 1] - xs_[j_]) * ys_[j_] / (ys_[j_] - ys_[j_ + 1])))
        if ebt:
            put('p5.EBmax_tBonly.%s' % nm, min(ebt))
    put('p5.EB_tBonly_ratio_fp2_fp1', _r('p5.EBmax_tBonly.fp2', 0) / _r('p5.EBmax_tBonly.fp1', 1))
    put('p5.L3tB_ratio_fp2_fp1', _r('p3.sc.fp2.g1.L3_tB.1e+15', 0) / _r('p3.sc.fp1.g1.L3_tB.1e+15', 1))
    log('  window sensitivity: criterion at t_B only gives E_B,max = %.4e (FP-1), %.4e (FP-2), %.4e (FP-2b) GeV; FP-2/FP-1 = %.4f; '
        'Lambda3(t_B, 1e15): FP-2/FP-1 = %.4f' % (_r('p5.EBmax_tBonly.fp1', float('nan')), _r('p5.EBmax_tBonly.fp2', float('nan')),
                                                  _r('p5.EBmax_tBonly.fp2b', float('nan')), R['p5.EB_tBonly_ratio_fp2_fp1'], R['p5.L3tB_ratio_fp2_fp1']))
    ratio_E = EBM['fp2'] / EBM['fp1']
    put('p5.EB_ratio_fp2_fp1', ratio_E)
    if 'fp2b' in EBM:
        put('p5.EB_ratio_fp2b_fp1', EBM['fp2b'] / EBM['fp1'])
    log('  Lambda_sc normalisation (M12 / M13 on FP-1): E_B,max^(3) x %.4f, ^(4) x %.4f; Lambda_min(1e15) x %.4f (cubic), %.4f (quartic); '
        'E-ratio vs Lambda-ratio^2: %.4f / %.4f' % (nE3, nE4, nL3, nL4, nE3, nL3 ** 2))
    log('  E_B,max (M13 definition): FP-1 %.4e, FP-2 %.4e, FP-2b %s GeV; FP-2/FP-1 = %.4f; transferred to the M12 normalisation: '
        'FP-1 %.4e (= M12), FP-2 %.4e, FP-2b %s GeV' % (
            EBM['fp1'], EBM['fp2'], '%.4e' % EBM['fp2b'] if 'fp2b' in EBM else 'n/a', ratio_E, EBT['fp1'], EBT['fp2'],
            '%.4e' % EBT['fp2b'] if 'fp2b' in EBT else 'n/a'))

    # ---- 3. f_NL, perturbativity, transfers of the observational modules
    fkey = 'p4.fnl.fp2.equil.k0.003'
    fnl2 = _r(fkey + '.eps0.inf', _r(fkey + '.inf'))
    fnl1 = _r('p4.fnl.fp1.equil.k0.003.eps0.inf', _r('p4.fnl.fp1.equil.k0.003.inf'))
    fnl2b = _r('p4.fnl.fp2b.equil.k0.003.inf')
    put('p5.fnl_eq.fp2', fnl2); put('p5.fnl_eq.fp1_M13', fnl1); put('p5.fnl_eq.fp2b', fnl2b)
    put('p5.fnl_eq.fp1_M12', Mx['m12.fnl_equil_inf'])
    # perturbativity |f_NL| Delta_zeta at E_B,max (mu = M_Pl / H_B), P from the eps = 0.1 run at t_e = 20 (code normalisation mu = 1)
    pert = {}
    for nm in ('fp2', 'fp1', 'fp2b'):
        te = R.get('p4.fnl.%s.equil.k0.003.te' % nm)
        if te and nm in EBT:
            P = te['20.0']['P']; kap = 0.003
            mu = mu_of_EB(EBT[nm])
            D2 = kap ** 3 * P / (2 * math.pi ** 2 * mu ** 2)
            fmax = max(abs(v['fnl']) for v in te.values())
            pert[nm] = fmax * math.sqrt(D2)
            put('p5.fnl_pert.%s' % nm, pert[nm])
    # tensor / GW transfer through I3 and k_peak ratios (one-bounce spectrum of the cyclic embedding scales with I3)
    I3 = {nm: (R.get('p4.tensor.%s' % nm) or {}).get('120', {}).get('I3') for nm in ('fp1', 'fp2', 'fp2b')}
    kp = {nm: (R.get('p4.tensor.%s' % nm) or {}).get('120', {}).get('kpeak') for nm in ('fp1', 'fp2', 'fp2b')}
    rI3 = I3['fp2'] / I3['fp1'] if I3['fp1'] and I3['fp2'] else None
    rkp = kp['fp2'] / kp['fp1'] if kp['fp1'] and kp['fp2'] else None
    put('p5.I3_ratio', rI3); put('p5.kpeak_ratio', rkp)
    put('p5.I3_vs_M12', I3['fp1'] / Mx['m12.I3'] - 1 if I3['fp1'] else None)
    # transfer function of the entropic spectrum: n_s shift scales with the k^2 coefficient of |T_zeta - 1|
    c1 = _r('p4.transfer.fp1.coef'); c2_ = _r('p4.transfer.fp2.coef')
    rT = c2_ / c1 if c1 and c2_ else None
    put('p5.transfer_ratio', rT)
    ns_fp2 = {}
    for lab, kin, kout in (('pact', 'obs.ns_pact.val', 'm12.ns_after.0.9743'), ('planck', 'obs.ns_planck.val', 'm12.ns_after.0.9649')):
        ns_in = Mx[kin]
        ns_fp2[lab] = ns_in + (Mx[kout] - ns_in) * (rT if rT is not None else 1.0)
        put('p5.ns_after.fp2.%s' % lab, ns_fp2[lab])
    Lfac = (L3['fp1'] / min(L3['fp2'], L4['fp2'])) if (L3['fp1'] and L3['fp2']) else None
    Lfac1 = L3['fp1'] / min(L3['fp1'], L4['fp1']) if L3['fp1'] else None
    put('p5.Lambda_ratio_fp1_fp2', Lfac)

    # ---- 4. Grand Scorecard 2026 (FP-2 fiducial; FP-1 status from the M12 registry for the same row)
    m12rows = {r_['quantity']: r_ for r_ in Tb['scorecard_M12']}
    m12z = {(r_['obs'], r_['model']): r_ for r_ in Tb['zscores']}
    rows = []

    def add(cat, q, pred, obs, z, status, src, fp1=None, note=''):
        rows.append(dict(category=cat, quantity=q, prediction=pred, observation=obs, z=z, status=status, source=src,
                         fp1_M12=fp1, note=note))

    def m12q(prefix):
        # registry row looked up by its text prefix (no number typed by hand in the key)
        hits = [q for q in m12rows if q.startswith(prefix)]
        return hits[0] if hits else None

    def fp1row(q):
        r_ = m12rows.get(q) if q is not None else None
        return None if r_ is None else '%s (%s)' % (_fmt(r_['prediction'] if not isinstance(r_['prediction'], str) else r_['prediction']), r_['status'])

    s2a = R.get('p2.s2.8001x121') or {}; s2b = R.get('p2.s2.16001x241') or {}
    for lab, s2_, q12 in (('8001x121', s2a, '8001x121'), ('16001x241', s2b, '16001x241')):
        add('theory', 'ghost-free: min G_S (%s, |t| <= 20, k/k_B in [1e-4, 1e2])' % lab, s2_.get('GS_min'), '> 0', None,
            'PASS' if s2_.get('GS_min', -1) > 0 else 'PATHOLOGY', 'M13', fp1row('ghost-free: min G_S (%s, |t| <= 20, k/k_B in [1e-4, 1e2])' % q12))
        add('theory', 'gradient-stable: min F_S (%s)' % lab, s2_.get('FS_min'), '> 0', None,
            'PASS' if s2_.get('FS_min', -1) > 0 else 'PATHOLOGY', 'M13', fp1row('gradient-stable: min F_S (%s)' % q12))
        add('theory', 'max c_s^2 (%s; 50-digit min 1 - c_s^2 = %s)' % (lab, _fmt(s2_.get('omc_50d'), '%.4e')), s2_.get('cs2_max'),
            '< 1 (subluminal)', None, 'PASS' if (s2_.get('cs2_max', 2) < 1 and s2_.get('omc_50d', -1) > 0) else 'PATHOLOGY', 'M13',
            fp1row(m12q('max c_s^2 (%s; 50-digit min 1 - c_s^2 = ' % q12)))
        add('theory', 'min c_s^2 (%s)' % lab, s2_.get('cs2_min'), '> 0', None, 'PASS' if s2_.get('cs2_min', -1) > 0 else 'PATHOLOGY', 'M13')
    add('theory', 'constraint determinant min Dhat (|t| <= 20)', _r('p2.fid.min_Dhat'), '> 0 (no pole of the constraint)', None,
        'PASS' if _r('p2.fid.min_Dhat', -1) > 0 else 'PATHOLOGY', 'M13', fp1row('constraint determinant min Dhat/m (8001x121)'))
    fr2 = _r('p5.min_pd_fullrun.fp2') or {}; fr1 = _r('p5.min_pd_fullrun.fp1') or {}
    add('theory', "clock: min phi_c' over the whole forward run (cusp test; M12 definition)", fr2.get('min'), '> 0', None,
        'PASS' if (fr2.get('min') or -1) > 0 else 'PATHOLOGY', 'M13', fp1row("clock: min phi_c' (cusp test)"),
        'minimum at the initial point t - t_B = %s; FP-1 recomputed by M13: %s; |t - t_B| <= 20: FP-2 %s' % (
            _fmt(fr2.get('t'), '%.4g'), _fmt(fr1.get('min'), '%.6e'), _fmt(_r('p2.fid.min_phidot'), '%.4g')))
    add('theory', 'clock fold: min D_c over the whole forward run', _r('p2.fid.min_Dc'), '> 0', None,
        'PASS' if _r('p2.fid.min_Dc', -1) > 0 else 'PATHOLOGY', 'M13', fp1row('clock fold: C_phi sign changes over the whole forward run'))
    add('theory', 'screened Hessian m_eff^2 at t_B (bare V_PhiPhi = %s)' % _fmt(_r('p3.hess.fp2.VPP_tB')), _r('p3.hess.fp2.meff2_tB'), '> 0',
        None, 'PASS' if _r('p3.hess.fp2.meff2_tB', -1) > 0 else 'PATHOLOGY', 'M13',
        fp1row(m12q('screened Hessian m_eff^2 at t_B (bare V_PhiPhi = ')))
    add('theory', 'S3/S4/constraint principal parts at t_B and both Hdot = 0 (50 digits, 96-node contour)', _r('p3.reg.fp2.max_96'),
        '0 (no pole)', None, 'PASS' if _r('p3.reg.fp2.max_96', 1) < 1e-30 else 'PATHOLOGY', 'M13',
        fp1row('S3/S4/constraint principal parts at t_B and both Hdot = 0 (50 digits, 96-node contour)'))
    for nn in (192, 384):
        for n_ in (2, 3, 4):
            v = (R.get('p1.fd.%d.S%d' % (nn, n_)) or {}).get('rel')
            add('theory', 'covariant 50-digit FD vs SymPy (P(phi_c, Phi, X) test family): S%d (%d GL nodes)' % (n_, nn), v, '< 1e-12', None,
                'PASS' if (v is not None and v < 1e-12) else ('MISSING' if v is None else 'PATHOLOGY'), 'M13',
                fp1row('covariant 50-digit FD vs SymPy: S%d%s' % (n_, '' if nn == 192 else ' (2x nodes)')))
    add('theory', 'Ward identity W3_000(k -> 0) = 27 L0', _r('p3.ward.fp2'), '< 1e-10', None,
        'PASS' if _r('p3.ward.fp2', 1) < 1e-10 else 'PATHOLOGY', 'M13')
    for o_ in (3, 4):
        v = E3['fp2'] if o_ == 3 else E4['fp2']
        tr = v * (nE3 if o_ == 3 else nE4) if v else None
        add('strong coupling', 'E_B,max^(%d) (min_{|t|<=2} Lambda^(%d) >= 10 H_B), M13 definition' % (o_, o_), v, '>= 1e15 GeV', None,
            'PASS' if (v or 0) >= 1e15 else 'CONDITIONAL', 'M13', '%s (M13 def.)' % _fmt(E3['fp1'] if o_ == 3 else E4['fp1'], '%.4e'))
        add('strong coupling', 'E_B,max^(%d), transferred to the M12 normalisation (x FP-1 ratio)' % o_, tr, '>= 1e15 GeV', None,
            'PASS' if (tr or 0) >= 1e15 else 'CONDITIONAL', 'M13 x ratio', fp1row('E_B,max^(%d)%s' % (o_, ' (min_{|t|<=2} Lambda^(3) >= 10 H_B)' if o_ == 3 else '')))
    for EB in (1e14, 1e15):
        v = _r('p3.hm.fp2.Tb_over_L.%g' % EB)
        add('strong coupling', 'T_b/Lambda_min at E_B = %g GeV (M13 definition)' % EB, v, '<= 1 (hot bounce)', None,
            'PASS' if (v is not None and v <= 1) else 'CONDITIONAL', 'M13', fp1row('T_b/Lambda_min at E_B = %g GeV' % EB),
            'cold bounce + delayed reheating T_rh <= Lambda_min')
    for EB in EB_LIST[:5]:
        ol = R.get('p3.loop.fp2.%g' % EB) or {}
        add('1-loop', 'max(dc2/c2, dP_phiX, dV/V, dK/K) at E_B = %g (power counting)' % EB, ol.get('max'), '<< 1', None,
            'PASS' if ol.get('max', 1) < 1e-2 else 'CONDITIONAL', 'M13', fp1row('max(dc2/c2, dV/V, dK/K) at E_B = %g (power counting)' % EB))
    MHc = _r('p3.hm.fp2.MH_min_global')
    for EB in EB_LIST[:5]:
        Lm = _r('p3.hm.fp2.Lmin.%g' % EB)
        ok = (Lm is not None and MHc is not None and 1 < MHc <= Lm)
        add('scales', 'H_B < M_H <= Lambda_sc at E_B = %g (heavy-mediator UV completion)' % EB,
            '1 < %s <= %s' % (_fmt(MHc, '%.3g'), _fmt(Lm, '%.3g')), 'ordered', None, 'PASS' if ok else 'CONDITIONAL', 'M13',
            fp1row('H_B < M_H <= Lambda_sc at E_B = %g (heavy-mediator reading of the portal)' % EB))
    cl = _r('p3.hm.fp2.EB_close.global')
    add('scales', 'E_B where H_B < M_H <= Lambda_sc closes (M13 definition)', cl, 'vs E_B,max = %s (M13)' % _fmt(EBM['fp2'], '%.4e'), None,
        'PASS' if (cl or 0) >= EBM['fp2'] else 'CONDITIONAL', 'M13',
        '%s (M13 def.)' % _fmt(_r('p3.hm.fp1.EB_close.global'), '%.4e'))
    hm = (R.get('p3.hm.fp2.audit') or {}).get('MH', {}).get('M_H,min', {})
    hma = R.get('p3.hm.fp2.audit') or {}
    add('heavy mediator', 'R_4/2 = sup J~dot^2/(M_H^2 J~^2) (dropped -(dJ~)^2/(2 M_H^4) vs kept J~^2/2)', hm.get('R42_sup'), '<< 1', None,
        'PASS' if hm.get('R42_sup', 9) < 0.1 else ('CONDITIONAL' if hm.get('R42_sup', 9) < 1 else 'PATHOLOGY'), 'M13')
    add('heavy mediator', 'R_4/2 pointwise max where |J~| > 1% max', hm.get('R42_pt'), '< 1', None,
        'PASS' if hm.get('R42_pt', 9) < 1 else 'CONDITIONAL', 'M13')
    add('heavy mediator', 'max chi_H = |J~|/M_H (M_Pl = 1)', hm.get('chiH_max'), '<< 1', None,
        'PASS' if hm.get('chiH_max', 9) < 0.1 else 'CONDITIONAL', 'M13')
    hmL = (R.get('p3.hm.fp2.audit') or {}).get('MH', {}).get('Lambda_sc,min(1e+15)', {})
    add('heavy mediator', 'min M_H,eff^2 = M_H^2 - kap sech^8 phi_c at M_H = M_H,min (lower edge of the allowed M_H window)', hm.get('MHeff2_min'),
        '>= 0', None, 'PASS' if hm.get('MHeff2_min', -1) >= -1e-9 else 'PATHOLOGY', 'M13', None, 'zero by construction: M_H,min = sqrt(kap max sech^8)')
    add('heavy mediator', 'min M_H,eff^2 at M_H = Lambda_sc,min(1e15) (upper edge of the window)', hmL.get('MHeff2_min'), '> 0', None,
        'PASS' if hmL.get('MHeff2_min', -1) > 0 else 'PATHOLOGY', 'M13')
    l15 = (R.get('p3.loop.fp2.1e+15') or {}).get('max')
    put('p5.X3_radiative', (l15 or 0) * hma.get('epsX', 0))
    add('heavy mediator', 'tree-level X^3: absent in the heavy-mediator completion (J~ linear in X); radiative c3 X^3/(c2 X^2) ~ loop x eps_X at 1e15',
        R['p5.X3_radiative'], '<< 1', None, 'PASS' if R['p5.X3_radiative'] < 1e-2 else 'CONDITIONAL', 'M13')
    add('heavy mediator', 'eps_X = 2 c2 |X| max (= X^3/X^2 ratio of a DBI-like completion with c3 = 2 c2^2)', hma.get('epsX'), '< 1 (only if not heavy-mediator)',
        None, 'PASS' if hma.get('epsX', 9) < 1 else 'CONDITIONAL', 'M13', None,
        'FP-2 is not a small-X EFT: it is valid only in the heavy-mediator completion, not as a truncated DBI/X-expansion')
    uv = R.get('p3.uv.fp2') or {}
    add('heavy mediator', 'UV (E > M_H): Phi kinetic coefficient -2 P_X = 1 - 2 sqrt(2 c2) J~ (min) ; c_UV^2 = 1 exactly',
        uv.get('Kuv_min'), '> 0 (ghost-free, luminal)', None, 'PASS' if uv.get('Kuv_min', -1) > 0 else 'PATHOLOGY', 'M13')
    add('matter coupling', 'minimal test fluids (w = 1/3, 1/15; k = 1, 0.01): local order at t_B and Hdot = 0', _r('p4.matter.fp2.order_absmax'),
        'finite (order 0)', None, 'PASS' if _r('p4.matter.fp2.order_absmax', 9) < 1e-2 else 'PATHOLOGY', 'M13',
        '%s (M13 recomputed)' % _fmt(_r('p4.matter.fp1.order_absmax'), '%.3g'))
    add('cycles', 'plug-in Friedmann constraint (constraint-exact, 20 cycles + 7 stress tests)', _r('p4.plugin.fp2.friedmann_max'), '< 1e-11',
        None, 'PASS' if _r('p4.plugin.fp2.friedmann_max', 1) < 1e-11 else 'PATHOLOGY', 'M13',
        fp1row('plug-in Friedmann constraint (constraint-exact form, E_B = 1e+15, 20 cycles + 7 stress tests)'))
    pdr = _r('p4.plugin.fp2.pd_range', [None, None])
    add('cycles', "plug-in phi_c' > 0, no fold (20 cycles + 7 stress)", pdr[0], '> 0', None,
        'PASS' if (pdr[0] or -1) > 0 and _r('p4.plugin.fp2.cycles_ok') == 20 and _r('p4.plugin.fp2.stress_ok') == 7 else 'PATHOLOGY', 'M13',
        fp1row("plug-in phi_c' > 0, no fold (E_B = 1e+15)"), 'cycles %s/20, stress %s/7' % (_r('p4.plugin.fp2.cycles_ok'), _r('p4.plugin.fp2.stress_ok')))
    nB = len(_r('p2.basin.records') or [])
    add('theory', 'basin: %d Halton initial data on 3 grids + 50 digits' % nB, _r('p2.basin.pass_all'), '%d/%d' % (nB, nB), None,
        'PASS' if (nB > 0 and _r('p2.basin.pass_all') == nB) else 'CONDITIONAL', 'M13')
    # observational rows
    for lab, k_o, nm12 in (('P-ACT-LB', 'pact', 'n_s (P-ACT-LB)'), ('Planck 2018', 'planck', 'n_s (Planck 2018)')):
        ov, oe = Mx['obs.ns_%s.val' % k_o], Mx['obs.ns_%s.err' % k_o]
        z = (ns_fp2[k_o] - ov) / oe
        add('CMB', 'n_s (entropic module tuned to %s) vs %s' % (_fmt(ov), lab), ns_fp2[k_o], '%s+-%s' % (_fmt(ov), _fmt(oe)), z, zstatus(z),
            'transfer through the forward FP-2 bounce (k^2 coefficient ratio x M12 shift)',
            '%s (%s)' % (_fmt(m12z[(nm12, 'FP-1 (M12)')]['pred'], '%.6g'), m12z[(nm12, 'FP-1 (M12)')]['status']), 'kind: fit')
    for lab, k_o, nm12 in (('P-ACT-LB', 'pact', 'alpha_s (P-ACT-LB)'), ('Planck 2018', 'planck', 'alpha_s (Planck 2018)')):
        ov, oe = Mx['obs.as_%s.val' % k_o], Mx['obs.as_%s.err' % k_o]
        pred = m12z[(nm12, 'FP-1 (M12)')]['pred']
        z = (pred - ov) / oe
        add('CMB', 'alpha_s vs %s' % lab, pred, '%s+-%s' % (_fmt(ov), _fmt(oe)), z, zstatus(z), 'inherited (exact power law of the entropic module)',
            '%s (%s)' % (_fmt(pred), m12z[(nm12, 'FP-1 (M12)')]['status']))
    pred = Mx['m12.fnl_local']
    z = (pred - Mx['obs.fnl_loc.val']) / Mx['obs.fnl_loc.err']
    add('CMB', 'f_NL^local (entropic conversion, r_dec -> 1)', pred, '%s+-%s' % (_fmt(Mx['obs.fnl_loc.val']), _fmt(Mx['obs.fnl_loc.err'])), z,
        zstatus(z), 'inherited (bounce-independent conversion)', fp1row('f_NL^local (entropic conversion, r_dec -> 1)'))
    z = (fnl2 - Mx['obs.fnl_eq.val']) / Mx['obs.fnl_eq.err'] if fnl2 is not None else None
    put('p5.z.fnl_eq.fp2', z)
    z1 = (fnl1 - Mx['obs.fnl_eq.val']) / Mx['obs.fnl_eq.err'] if fnl1 is not None else None
    put('p5.z.fnl_eq.fp1_M13', z1)
    add('CMB', 'f_NL^equil (bounce, kappa = 0.003, t_e -> inf, eps -> 0; M13 i-epsilon in-in)', fnl2,
        '%s+-%s' % (_fmt(Mx['obs.fnl_eq.val']), _fmt(Mx['obs.fnl_eq.err'])), z, zstatus(z), 'M13',
        fp1row('f_NL^equil (bounce, super-horizon kappa = 0.003, t_e -> inf)'),
        'FP-1 with the same M13 engine: %s (z = %s)' % (_fmt(fnl1), _fmt(z1, '%.3f')))
    add('theory', 'perturbativity max |f_NL| Delta_zeta at E_B,max (kappa = 0.003)', pert.get('fp2'), '<< 1', None,
        'PASS' if pert.get('fp2', 9) < 1e-2 else 'CONDITIONAL', 'M13', fp1row('perturbativity max |f_NL| sqrt(P_zeta) at E_B,max'))
    add('GW170817', 'c_T^2 - 1', 0.0, '(-3e-15, +7e-16) on c_T - 1', 0.0, 'PASS', 'exact: no tensor operator in the FP-2 action',
        fp1row('c_T^2 - 1'))
    for nm12, okey in (('PPN gamma - 1', 'gamma_ppn'), ('PPN beta - 1', 'beta_ppn'), ('WEP eta', 'wep_eta' if 'obs.wep_eta.val' in Mx else 'eta_wep')):
        ov, oe = Mx['obs.%s.val' % okey], Mx['obs.%s.err' % okey]
        z = (0.0 - ov) / oe
        add('Cassini/LLR/MICROSCOPE', '%s today (GR value; slowest non-GR operator sech^4 phi_c as in FP-1)' % nm12, 0.0,
            '%s+-%s' % (_fmt(ov, '%.2g'), _fmt(oe, '%.2g')), z, zstatus(z), 'inherited late-time bound (M12 10^(%.1f))' % Mx['m12.late.log10_dev.1e15'],
            '%s (%s)' % (_fmt(0.0), m12z[(nm12, 'FP-1 (M12)')]['status']))
    for EB in (1e14, 1e15):
        Om = Mx['m12.OmGW.1e%d' % round(math.log10(EB))] * (rI3 or 1)
        fpk = Mx['m12.fpeak.1e%d' % round(math.log10(EB))] * (rkp or 1)
        add('BBN/N_eff', 'Omega_GW h^2 one bounce (E_B = %g), I3-ratio transfer' % EB, Om, '<= %s' % _fmt(Mx['obs.OmGW_bbn']), None,
            'PASS' if Om <= Mx['obs.OmGW_bbn'] else 'FALSIFIED', 'M13 I3 ratio x M12', fp1row('Omega_GW h^2 one bounce (E_B = %g)' % EB),
            'f_peak = %.3g Hz' % fpk)
        add('BBN/N_eff', 'Regime A (dN = 0) (E_B = %g)' % EB, Mx['m12.regimeA_m.1e%d' % round(math.log10(EB))], 'bounce must survive m -> inf', None, 'FALSIFIED',
            'inherited (cyclic embedding, model-independent)', fp1row('Regime A (dN = 0) (E_B = %g)' % EB))
        add('BGV', 'lambda_past (E_B = %g)' % EB, Mx['m12.lambda_past.1e%d' % round(math.log10(EB))], 'finite => past-incomplete', None, 'CONDITIONAL',
            'inherited', fp1row('lambda_past (E_B = %g)' % EB))
        trl = Mx['m12.TrhLambda.1e%d' % round(math.log10(EB))] * (Lfac or 1) / (Lfac1 or 1)
        add('cycles', 'T_rh/Lambda_min (E_B = %g), Lambda-ratio transfer' % EB, trl, '<= 1', None, 'PASS' if trl <= 1 else 'CONDITIONAL',
            'M12 x Lambda_FP1/Lambda_FP2 (M13)', fp1row('T_rh/Lambda_min (E_B = %g)' % EB))
        add('cycles', 'dN_cyc (E_B = %g)' % EB, Mx['m12.cyc.dN_cycle_mean.1e%d' % round(math.log10(EB))], '> 0 (Regime B)', None, 'PASS', 'inherited',
            fp1row('dN_cyc (E_B = %g)' % EB))
    dNe = Mx['m12.dNeff.1e15'] * (rI3 or 1)
    for lab, k_o, nm12 in (('Planck 2018', 'planck', 'N_eff (Planck 2018)'), ('P-ACT-LB 2025', 'pact', 'N_eff (P-ACT-LB 2025)')):
        pred = Mx['obs.Neff_SM'] + dNe
        ov, oe = Mx['obs.neff_%s.val' % k_o], Mx['obs.neff_%s.err' % k_o]
        z = (pred - ov) / oe
        add('N_eff', 'N_eff vs %s (Regime B, E_B = 1e15, one bounce)' % lab, pred, '%s+-%s' % (_fmt(ov), _fmt(oe)), z, zstatus(z),
            'M13 I3 ratio x M12 dN_eff', '%s (%s)' % (_fmt(m12z[(nm12, 'FP-1 (M12)')]['pred'], '%.6g'), m12z[(nm12, 'FP-1 (M12)')]['status']))
    rr = Mx['m12.relic_r'] * (rI3 or 1)
    add('CMB', 'r_0.05 (relic tensors)', rr, '< %s (BK18)' % _fmt(Mx['obs.r_bk18']), None, 'PASS' if rr < Mx['obs.r_bk18'] else 'FALSIFIED',
        'M13 I3 ratio x M12', fp1row('r_0.05 (relic tensors)'))
    put('p5.scorecard', rows)
    cnt = {}
    for r_ in rows:
        cnt[r_['status']] = cnt.get(r_['status'], 0) + 1
    put('p5.score', cnt); put('p5.score.total', len(rows))
    zs = [abs(r_['z']) for r_ in rows if r_['z'] is not None]
    put('p5.score.max_abs_z', max(zs) if zs else None)
    log('  Grand Scorecard 2026 (FP-2 fiducial): %d rows; %s; max |z| (observational) = %.3f' % (len(rows), cnt, max(zs) if zs else float('nan')))

    # ---- 5. head-to-head: B1+K (M11) / FP-1 (M12 registry, M13 recomputation) / FP-2 / FP-2b
    h2h = []
    hm1 = (R.get('p3.hm.fp1.audit') or {}).get('MH', {}).get('M_H,min', {})
    hmb = (R.get('p3.hm.fp2b.audit') or {}).get('MH', {}).get('M_H,min', {})
    s2f1 = R.get('p2.fp1.s2.8001x121') or {}
    s2bb = R.get('p5.fp2b.s2.8001x121') or {}
    act = {r_['item']: r_ for r_ in Tb['head_to_head_M12']}

    def H(item, m11, fp1a, fp1b, fp2, fp2b, note=''):
        h2h.append(dict(item=item, M11=m11, FP1_M12=fp1a, FP1_M13=fp1b, FP2=fp2, FP2b=fp2b, note=note))
    H('action', act['action']['M11'], act['action']['FP1'], 'same',
      'P = -X/2 + c2 X^2 + sg sqrt(2 c2 kap) X U + (kap/2) U^2 + (3/5) mu0 h0 sech^5 + V0 sech(c Phi) = -X/2 + J~^2/2 + ..., U = sech^4 (Phi - lam phi_c)',
      'FP-2 form, constants of Part 2 search', 'registry text for FP-2: "%s" (potential terms listed as -V)' % act['action']['FP2'])
    H('constant parameters', act['constant parameters']['M11'], act['constant parameters']['FP1'], 'same', act['constant parameters']['FP2'],
      'same 8 (c2 = %s, kap = %s, lam = %s, h0 = %s, V0 = %s)' % tuple(_fmt(pvb[k_], '%.4g') for k_ in ('c2', 'kap', 'lam', 'h0', 'V0')) if pvb else 'n/a')
    H('zero-reconstruction', act['zero-reconstruction']['M11'], act['zero-reconstruction']['FP1'], 'YES (M13 audit %s)' % ('CLEAN' if za['clean'] else 'VIOLATION'),
      'YES (M13 audit %s)' % ('CLEAN' if za['clean'] else 'VIOLATION'), 'YES')
    H('min G_S (8001x121)', Mx.get('m11.s21x.GS_min'), m12rows['ghost-free: min G_S (8001x121, |t| <= 20, k/k_B in [1e-4, 1e2])']['prediction'],
      s2f1.get('GS_min'), s2a.get('GS_min'), s2bb.get('GS_min'))
    H('min F_S (8001x121)', Mx.get('m11.s21x.FS_min'), m12rows['gradient-stable: min F_S (8001x121)']['prediction'], s2f1.get('FS_min'),
      s2a.get('FS_min'), s2bb.get('FS_min'))
    H('c_s^2 range (8001x121)', '[%s, %s]' % (_fmt(Mx.get('m11.s21x.cs2_min')), _fmt(Mx.get('m11.s21x.cs2_max_bounce'))),
      '[n/a, %s]' % _fmt(m12rows[m12q('max c_s^2 (8001x121; 50-digit min 1 - c_s^2 = ')]['prediction']),
      '[%s, %s]' % (_fmt(s2f1.get('cs2_min')), _fmt(s2f1.get('cs2_max'), '%.8g')), '[%s, %s]' % (_fmt(s2a.get('cs2_min')), _fmt(s2a.get('cs2_max'), '%.8g')),
      '[%s, %s]' % (_fmt(s2bb.get('cs2_min')), _fmt(s2bb.get('cs2_max'), '%.8g')))
    q12 = m12q('max c_s^2 (8001x121; 50-digit min 1 - c_s^2 = ')
    omc12 = float(re.search(r'= ([0-9.eE+-]+)\)', q12).group(1))
    H('min 1 - c_s^2 (50 digits; FP-1 M13 column: double precision on 8001x121)', None, omc12, s2f1.get('omc_min'), s2a.get('omc_50d'),
      s2bb.get('omc_50d'), 'M12 value parsed from the registry row text')
    H("min phi_c' (clock), whole forward run (M12 definition)", None, Mx['m12.fid.phidot_min'], (_r('p5.min_pd_fullrun.fp1') or {}).get('min'),
      (_r('p5.min_pd_fullrun.fp2') or {}).get('min'), (_r('p5.min_pd_fullrun.fp2b') or {}).get('min'), 'attained at the initial point of the forward run')
    H("min phi_c' (clock), |t - t_B| <= 20", None, None, _r('p2.fp1.min_phidot'), _r('p2.fid.min_phidot'), _r('p5.fp2b.min_phidot'))
    H('c_Phi^2(t_B)', None, None, None, _r('p2.fid.cphi2_tB'), _r('p5.fp2b.cphi2_tB'))
    H('screened m_eff^2(t_B) (bare V_PhiPhi)', None, m12rows[m12q('screened Hessian m_eff^2 at t_B (bare V_PhiPhi = ')]['prediction'],
      '%s (%s)' % (_fmt(_r('p3.hess.fp1.meff2_tB')), _fmt(_r('p3.hess.fp1.VPP_tB'))), '%s (%s)' % (_fmt(_r('p3.hess.fp2.meff2_tB')), _fmt(_r('p3.hess.fp2.VPP_tB'))),
      '%s (%s)' % (_fmt(_r('p3.hess.fp2b.meff2_tB')), _fmt(_r('p3.hess.fp2b.VPP_tB'))))
    fe_ = _r('p5.edges_fine') or {}

    def _thin(nm_):
        ds = [(k_.split('.', 1)[1], d_) for k_, d_ in fe_.items() if k_.startswith(nm_ + '.') and d_.get('fiducial_pass')]
        if not ds:
            return None
        p_, d_ = min(ds, key=lambda kd: kd[1]['rel_width'])
        return '%s: %.4f' % (p_, d_['rel_width'])
    thin12 = [p_ for p_ in sorted(FP1) if Mx.get('m12.edge.%s.n_pass' % p_, 99) <= 1]
    H('thinnest 1D pass window (refined; relative width of the parameter)', None,
      ', '.join('%s %s/%s coarse' % (p_, Mx['m12.edge.%s.n_pass' % p_], Mx['m12.edge.%s.n' % p_]) for p_ in thin12) or None,
      _thin('fp1'), _thin('fp2'), None, 'fine-tuning measure, not a pass/fail criterion')
    H('basin (pass / tried)', None, 'pass (M12)', None, '%s/%s' % (_r('p2.basin.pass_all'), len(_r('p2.basin.records') or [])),
      '%s/%s' % (_r('p5.fp2b.basin20'), _r('p5.fp2b.basin_n')))
    H('E_B,max (M13 definition) [GeV]', None, None, EBM.get('fp1'), EBM.get('fp2'), EBM.get('fp2b'))
    H('E_B,max (M12 normalisation) [GeV]', Mx['m12.EBmax_M11'], Mx['m12.EBmax'], EBT.get('fp1'), EBT.get('fp2'), EBT.get('fp2b'),
      'M13 values x (M12/M13 on FP-1)')
    H('Lambda_min/H_B at 1e15 (cubic, quartic; M13 def.)', None, '%s, %s' % (_fmt(Mx['m12.sc.min_L3_bounce.1e15']), _fmt(Mx['m12.sc.min_L4_bounce.1e15'])),
      '%s, %s' % (_fmt(L3['fp1']), _fmt(L4['fp1'])), '%s, %s' % (_fmt(L3['fp2']), _fmt(L4['fp2'])), '%s, %s' % (_fmt(L3['fp2b']), _fmt(L4['fp2b'])),
      'M12 column in the M12 definition')
    H('M_H,min/H_B', None, Tb['scale_ordering'][0]['MH'], _r('p3.hm.fp1.MH_min_global'), _r('p3.hm.fp2.MH_min_global'), _r('p3.hm.fp2b.MH_min_global'))
    H('E_B where H_B < M_H <= Lambda_sc closes [GeV] (M13 def.)', None, Mx['m12.EB_ordering_closes'], _r('p3.hm.fp1.EB_close.global'),
      _r('p3.hm.fp2.EB_close.global'), _r('p3.hm.fp2b.EB_close.global'), 'M12 column in the M12 definition')
    H('Lambda_min/M_H,min at 1e15', None, Mx['m12.sc.min_L3_bounce.1e15'] / Tb['scale_ordering'][0]['MH'], _r('p3.hm.fp1.ratio_1e15'),
      _r('p3.hm.fp2.ratio_1e15'), _r('p3.hm.fp2b.ratio_1e15'))
    H('R_4/2 sup (heavy mediator)', None, None, hm1.get('R42_sup'), hm.get('R42_sup'), hmb.get('R42_sup'))
    H('one-loop max at 1e15', None, Tb['scale_ordering'][4]['loop'], (R.get('p3.loop.fp1.1e+15') or {}).get('max'),
      (R.get('p3.loop.fp2.1e+15') or {}).get('max'), (R.get('p3.loop.fp2b.1e+15') or {}).get('max'))
    H('f_NL^equil (kappa = 0.003, t_e -> inf)', m12z[('f_NL^equil', 'B1+K (M11)')]['pred'], Mx['m12.fnl_equil_inf'], fnl1, fnl2, fnl2b,
      'M11/M12 engines vs M13 i-epsilon engine')
    H('tensor I3', None, Mx['m12.I3'], I3['fp1'], I3['fp2'], I3['fp2b'])
    H('plug-in cycles / stress', None, '%d/%d' % (Mx['m12.plugin.ncycles.1e15'], Mx['m12.plugin.nstress.1e15']),
      '%s/%s' % (_r('p4.plugin.fp1.cycles_ok'), _r('p4.plugin.fp1.stress_ok')), '%s/%s' % (_r('p4.plugin.fp2.cycles_ok'), _r('p4.plugin.fp2.stress_ok')), None)
    H('M12 / M13 scorecard', '%s/%s PASS' % (Mx['m11.score.PASS'], Mx['m11.score.total']), '%s/%s PASS' % (Mx['m12.score.PASS'], Mx['m12.score.total']), None,
      '%s/%s PASS' % (cnt.get('PASS', 0), len(rows)), None)
    put('p5.h2h', h2h)

    # ---- 6. convergence table
    conv = []

    def C(item, a, b, note=''):
        rel = abs(a - b) / max(abs(a), abs(b), 1e-300) if (a is not None and b is not None) else None
        conv.append(dict(item=item, value_a=a, value_b=b, rel=rel, note=note))
    for n_ in (2, 3, 4):
        a_ = (R.get('p1.fd.192.S%d' % n_) or {}).get('rel'); b_ = (R.get('p1.fd.384.S%d' % n_) or {}).get('rel')
        C('50-digit covariant FD rel. error S%d: 192 vs 384 GL nodes' % n_, a_, b_, 'Richardson (h, h/2); both << 1e-12')
        a_ = (R.get('p1.fd.384.S%d' % n_) or {}).get('rel_h'); b_ = (R.get('p1.fd.384.S%d' % n_) or {}).get('rel')
        C('S%d: single h vs Richardson (384 nodes)' % n_, a_, b_)
    C('covariant <-> ADM pointwise identity (40 digits)', _r('p1.cov_adm.max_rel'), 0.0)
    C('jets vs SymPy series (35 digits)', _r('p1.jet_vs_sympy_30d'), 0.0)
    C('background DOP853 vs Radau: max |dH|', _r('p2.fid.DOP_vs_Radau_H'), 0.0)
    C('minisuperspace EL residual (40 digits, 52 checks)', _r('p2.fid.el40_max'), 0.0)
    C('min G_S: 8001x121 vs 16001x241', s2a.get('GS_min'), s2b.get('GS_min'))
    C('min F_S: 8001x121 vs 16001x241', s2a.get('FS_min'), s2b.get('FS_min'))
    C('max c_s^2: 8001x121 vs 16001x241', s2a.get('cs2_max'), s2b.get('cs2_max'))
    C('50-digit min 1 - c_s^2: top-20 vs top-400', s2a.get('omc_50d'), s2b.get('omc_50d'))
    C('basin pass: 801x41 vs 16001x241', _r('p2.basin.pass_801x41'), _r('p2.basin.pass_16001x241'))
    for nm in ('fp2', 'fp1'):
        C('%s principal parts: 96 vs 48 nodes (absolute)' % nm, _r('p3.reg.%s.max_96' % nm), _r('p3.reg.%s.max_half' % nm))
        C('%s E_B,max^(3): 1x vs 2x strong-coupling grid' % nm, E3[nm], E3x[nm])
        C('%s E_B,max^(4): 1x vs 2x strong-coupling grid' % nm, E4[nm], E4x[nm])
        C('%s tensor I3: 60 vs 120 k' % nm, (R.get('p4.tensor.%s' % nm) or {}).get('60', {}).get('I3'), I3[nm])
        C('%s plug-in: clock vs 2x2-Newton integrator, max |dH|' % nm, _r('p4.plugin.%s.newton_vs_clock_H' % nm), 0.0)
    k_ = 'p4.fnl.fp2.equil.k1'
    C('f_NL^equil FP-2 kappa = 1, t_e = 20: DOP853 vs Radau', R.get(k_ + '.te', {}).get('20.0', {}).get('fnl'), _r(k_ + '.radau20'))
    C('f_NL^equil FP-2 kappa = 1, t_e = 20: 1x vs 2x source grid', R.get(k_ + '.te', {}).get('20.0', {}).get('fnl'), _r(k_ + '.grid2x20'))
    C('f_NL^equil FP-2 kappa = 1, t_e = 20: 40 vs 60 damping e-folds', R.get(k_ + '.te', {}).get('20.0', {}).get('fnl'), _r(k_ + '.nphase6020'))
    k3 = 'p4.fnl.fp2.equil.k0.003'
    C('f_NL^equil FP-2 kappa = 0.003, t_e = 20: 40 vs 60 damping e-folds', R.get(k3 + '.te', {}).get('20.0', {}).get('fnl'), _r(k3 + '.nphase6020'))
    for kk in (k_, k3, 'p4.fnl.fp1.equil.k1', 'p4.fnl.fp1.equil.k0.003'):
        sc_ = R.get(kk + '.eps_scan.20')
        if sc_:
            C('%s, t_e = 20: eps = 0.1 vs eps -> 0' % kk.replace('p4.fnl.', ''), sc_[1], _r(kk + '.eps0.20'), 'eps-extrapolation uncertainty %.1e' % _r(kk + '.eps0_err.20'))
    put('p5.convergence', conv)

    # ---- 7. verdict
    s2ok = all(R.get('p2.s2.%s' % g_, {}).get('GS_min', -1) > 0 and R.get('p2.s2.%s' % g_, {}).get('FS_min', -1) > 0 and
               0 < R.get('p2.s2.%s' % g_, {}).get('cs2_min', -1) and R.get('p2.s2.%s' % g_, {}).get('cs2_max', 2) < 1 for g_ in ('8001x121', '16001x241'))
    fdok = all(((R.get('p1.fd.%d.S%d' % (nn, n_)) or {}).get('rel', 1) < 1e-12) for nn in (192, 384) for n_ in (2, 3, 4))
    crit = dict(
        zero_reconstruction=za['clean'],
        ghost_gradient_subluminal_50digit=s2ok and s2a.get('omc_50d', -1) > 0,
        no_constraint_pole=_r('p2.fid.min_Dhat', -1) > 0,
        no_clock_fold=_r('p2.fid.min_Dc', -1) > 0,
        no_cusp=_r('p2.fid.min_phidot', -1) > 0 and ((_r('p5.min_pd_fullrun.fp2') or {}).get('min') or -1) > 0,
        no_tachyon_at_bounce=_r('p3.hess.fp2.meff2_tB', -1) > 0,
        S3_S4_regular_96=_r('p3.reg.fp2.max_96', 1) < 1e-30,
        covariant_FD_50digit=fdok,
        Ward=_r('p3.ward.fp2', 1) < 1e-10,
        EB_window_1e15=(EBM.get('fp2', 0) >= 1e15),
        EB_window_not_narrower_than_FP1=(EBM.get('fp2', 0) >= EBM.get('fp1', 1)),
        scale_ordering_1e15=bool(MHc and _r('p3.hm.fp2.Lmin.1e+15') and 1 < MHc <= _r('p3.hm.fp2.Lmin.1e+15')),
        heavy_mediator_R42=hm.get('R42_sup', 9) < 0.1,
        heavy_mediator_MHeff2=(hm.get('MHeff2_min', -1) >= -1e-9 and hmL.get('MHeff2_min', -1) > 0),
        heavy_mediator_X3_radiative=R['p5.X3_radiative'] < 1e-2,
        heavy_mediator_chiH=hm.get('chiH_max', 9) < 0.1,
        UV_luminal_ghost_free=uv.get('Kuv_min', -1) > 0,
        technically_natural=(R.get('p3.loop.fp2.1e+15') or {}).get('max', 1) < 1e-2,
        matter_regular=_r('p4.matter.fp2.order_absmax', 9) < 1e-2,
        fNL_planck=(R.get('p5.z.fnl_eq.fp2') is not None and abs(R['p5.z.fnl_eq.fp2']) <= 2),
        plugin_20_cycles=(_r('p4.plugin.fp2.cycles_ok') == 20 and _r('p4.plugin.fp2.stress_ok') == 7 and _r('p4.plugin.fp2.friedmann_max', 1) < 1e-11),
        basin=(len(_r('p2.basin.records') or []) > 0 and _r('p2.basin.pass_all') == len(_r('p2.basin.records') or [])))
    put('p5.criteria', crit)
    put('p5.criteria_list', [[k_, bool(v)] for k_, v in crit.items()])
    put('p5.criteria_pass', sum(1 for v in crit.values() if v)); put('p5.criteria_n', len(crit))
    failed = [k_ for k_, v in crit.items() if not v]
    put('p5.criteria_failed', failed)
    verdict = 'FP-2 FULL NONLINEAR VERIFIED' if not failed else 'FP-2 NONLINEAR OBSTRUCTION'
    put('p5.verdict', verdict)
    conds = []
    if hma.get('epsX', 0) >= 1:
        conds.append('heavy-mediator completion required (eps_X = %.3g >= 1: no DBI-like/X-expansion reading)' % hma['epsX'])
    if (_r('p3.hm.fp2.Tb_over_L.1e+15') or 0) > 1:
        conds.append('cold bounce + delayed reheating (T_b/Lambda_min(1e15) = %.3g)' % R['p3.hm.fp2.Tb_over_L.1e+15'])
    if _r('p5.EB_tBonly_ratio_fp2_fp1', 1) < 1 <= ratio_E:
        conds.append('the E_B-window comparison with FP-1 depends on the window: x%.4g with the M12 window (min over |t| <= 2) but x%.4g with a '
                     't_B-only criterion (Lambda3(t_B) ratio %.4g)' % (ratio_E, R['p5.EB_tBonly_ratio_fp2_fp1'], R['p5.L3tB_ratio_fp2_fp1']))
    conds.append('outer cyclic embedding, n_s module, GW/N_eff amplitudes transferred from the M12 registry')
    nfals = sum(1 for r_ in rows if r_['status'] == 'FALSIFIED')
    if nfals:
        conds.append('Regime B (dN_cyc > 0) of the outer cyclic embedding is required: %d inherited Regime A (dN = 0) rows are FALSIFIED '
                     '(model-independent, identical for FP-1)' % nfals)
    f1m, f1r = _r('p5.fnl_eq.fp1_M13'), _r('p5.fnl_eq.fp1_M12')
    if f1m is not None and f1r is not None and abs(f1m - f1r) > 0.1 * max(1.0, abs(f1r)):
        conds.append('f_NL^equil engines disagree on FP-1 (M13 i-epsilon %.4g vs M12 %.4g); the Planck verdict does not depend on it '
                     '(|z| = %.3g, %.3g, %.3g for FP-2 M13, FP-1 M13, FP-1 M12)' % (
                         f1m, f1r, abs(_r('p5.z.fnl_eq.fp2', float('nan'))), abs(_r('p5.z.fnl_eq.fp1_M13', float('nan'))),
                         abs((f1r - Mx['obs.fnl_eq.val']) / Mx['obs.fnl_eq.err'])))
    fe5 = _r('p5.edges_fine') or {}
    thin2 = sorted((d_['rel_width'], k_.split('.', 1)[1]) for k_, d_ in fe5.items() if k_.startswith('fp2.') and d_.get('fiducial_pass'))
    thin1 = sorted((d_['rel_width'], k_.split('.', 1)[1]) for k_, d_ in fe5.items() if k_.startswith('fp1.') and d_.get('fiducial_pass'))
    if thin2 and thin1 and thin2[0][0] < thin1[0][0]:
        conds.append('FP-2 is more fine-tuned than FP-1 along 1D directions: %s (FP-1 thinnest: %s); relative pass-window widths' % (
            ', '.join('%s %.3f' % (p_, w_) for w_, p_ in thin2), ', '.join('%s %.3f' % (p_, w_) for w_, p_ in thin1)))
    put('p5.conditions', conds)
    # decisive questions
    put('p5.Q1', all(crit[k_] for k_ in ('S3_S4_regular_96', 'covariant_FD_50digit', 'matter_regular', 'fNL_planck', 'plugin_20_cycles')))
    put('p5.Q2_crushed', not crit['EB_window_not_narrower_than_FP1'])
    put('p5.Q2_R42', hm.get('R42_sup'))
    fp2b_better = bool(EBM.get('fp2b') and EBM['fp2b'] > EBM['fp1'] and (_r('p3.hm.fp2b.EB_close.global') or 0) > (_r('p3.hm.fp1.EB_close.global') or 0)
                       and (_r('p3.hm.fp2b.ratio_1e15') or 0) > (_r('p3.hm.fp1.ratio_1e15') or 0))
    put('p5.Q3_fp2b_beats_fp1', fp2b_better)
    put('p5.Q3_fp2b_beats_fp2', bool(EBM.get('fp2b') and EBM['fp2b'] > EBM['fp2'] and (_r('p3.hm.fp2b.ratio_1e15') or 0) > (_r('p3.hm.fp2.ratio_1e15') or 0)))
    log('  criteria %d/%d; failed: %s' % (R['p5.criteria_pass'], len(crit), failed))
    log('  VERDICT: %s' % verdict)
    log('PART 5 done (%.0fs)' % (time.time() - t0))

if __name__ == '__main__' and os.environ.get('M13_NO_MAIN') is None:
    ap = argparse.ArgumentParser()
    ap.add_argument('--parts', default='1,2,3,4,5')
    ap.add_argument('--quick', action='store_true')
    args = ap.parse_args()
    parts = [int(x) for x in args.parts.split(',') if x]
    log('M13 run: parts %s quick %s' % (parts, args.quick))
    for p_ in parts:
        PART_TAG[0] = str(p_)
        MY_KEYS.clear()
        load_merged()
        globals()['run_part%d' % p_](args.quick)
        save()
    merge_results()
    log('M13 run finished')
