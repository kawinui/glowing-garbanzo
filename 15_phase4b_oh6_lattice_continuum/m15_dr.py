"""m15_dr.py -- 4D Standard Model -> 3D SU(2)xU(1)+Higgs dimensional reduction (Part 2).

Chain (central, fixed before any production lattice result was analysed):
  (0) physical inputs (m_H, m_W, m_Z, m_t, alpha_s(m_Z), G_F)
  (1) one-loop on-shell -> MS-bar at mu_0 = m_Z:  KLRS 1996 (Kajantie, Laine, Rummukainen,
      Shaposhnikov, hep-ph/9508379) Sec. 5 "Relation of the MS-bar scheme and Physics in the SM":
      eq. (fineq) for g^2(mu), eq. (gprim) for g'^2, eqs. (PH),(PW),(PF),(physMS) for
      nu^2(mu), lambda(mu), g_Y^2(mu); the function F(k;m1,m2) of eq. (Fkm) and its special values.
  (2) two-loop SM running mu_0 -> mu_4D = c_mu * pi * T (Buttazzo et al., arXiv:1307.3536,
      Appendix B "SM RGE equations up to three loops", 1- and 2-loop terms; y_b = y_tau = 0).
      Map: g_1^2 = 5 g'^2/3, g_2 = g, g_3 = g_S, y_t = g_Y, lambda = lambda, m^2 = 2 nu^2.
  (3) superheavy scale (n != 0 modes): KLRS 1996 Sec. 4.2, eqs. (g32), h_3, lambda_3,
      nu~^2, g~_Y^2, (m32), m_D^2, m_D'^2, lambda_A; U(1) (central, KLRS-literal): g_3'^2 = g'^2 T
      with g'^2 = g_0^2 (m_Z^2-m_W^2)/m_W^2 (eq. gprim), h_3' = g_3'^2/4; variant "run_1loop":
      g'^2 run to mu_4D + abelian one-loop matching g_3'^2 = g'^2 T [1 - g'^2/(16pi^2)(N_s/6 L_b
      + 20 n_F/9 L_f)] (scalar + fermion vacuum polarisation, mu-independent with b' = 41/6).
  (4) heavy scale (A_0, B_0): KLRS 1996 Sec. 4.3, gbar_3^2, lambdabar_3, eq. (bm32); plus the
      U(1) part of the 3D two-loop mass log (-9/8 g^2 g'^2 - 5/16 g'^4 + 3 lambda g'^2), which makes
      the mu_3 running identical to the lattice counterterm's f_2m (Laine & Rajantie).
  x = lambdabar_3/gbar_3^2, y = mbar_3^2(mu_3 = gbar_3^2)/gbar_3^4, z = g_3'^2/gbar_3^2.

Variant "nnlo": MS-bar couplings at mu = M_t from the NNLO fit formulas of Buttazzo et al.
(Sec. 3 "SM couplings at the electroweak scale": lambda, y_t, g_2, g_Y, g_3, m at mu = M_t),
then the same running and DR.
"""
import math

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi
GAMMA_E = float(mp.euler)
C_B = math.log(4 * PI) - GAMMA_E                      # KLRS: L_b = ln(mu^2/T^2) - 2 c_B
C_F = C_B - 2 * math.log(2.0)                          #       L_f = ln(mu^2/T^2) - 2 c_F
ZP2_OVER_Z2 = float(mp.zeta(2, derivative=1) / mp.zeta(2))
C_3 = 0.5 * (math.log(8 * PI / 9) + ZP2_OVER_Z2 - 2 * GAMMA_E)   # KLRS constant c = -0.348725
LN2 = math.log(2.0)
K16 = 16 * PI ** 2
NF, NS = 3, 1

# ---- physical inputs (M15 specification) ----
INPUTS = dict(mH=125.20, mW=80.3692, mZ=91.1880, mt=172.57, alphas=0.1180, GF=1.1663788e-5)
INPUT_ERR = dict(mH=0.11, mW=0.0133, mZ=0.0020, mt=0.29, alphas=0.0009, GF=0.0)
C_MU_CENTRAL = 2.0 * math.exp(-GAMMA_E)               # mu_4D = 2 pi T e^{-gamma_E} = 3.5277 T


# =============================================================== F(k; m1, m2) (KLRS eq. Fkm)
def F_aab(r):
    """F(m1; m1, m2), r = m2/m1 (0 < r < 2)."""
    if abs(r - 1.0) < 1e-12:
        return 2.0 - PI / math.sqrt(3.0)
    return (1.0 - r * r * (3.0 - r * r) / (1.0 - r * r) * math.log(r)
            - 2.0 * r * math.sqrt(4.0 - r * r) * math.atan(math.sqrt(2.0 - r) / math.sqrt(2.0 + r)))


def F_abb(r):
    """F(m1; m2, m2), r = m2/m1 (4 r^2 > 1)."""
    q = math.sqrt(4.0 * r * r - 1.0)
    return 2.0 - 2.0 * q * math.atan(1.0 / q)


def F_ab0(r):
    """Re F(m1; m2, 0), r = m2/m1 (analytic continuation; real part)."""
    return 1.0 + (r * r - 1.0) * math.log(abs(1.0 - 1.0 / (r * r)))


F_MMM = 2.0 - PI / math.sqrt(3.0)


# =============================================================== step (1): on-shell -> MS-bar
def msbar_from_os(inp, mu):
    """KLRS 1996 Sec. 5 (5.1-5.2): MS-bar parameters at scale mu from physical inputs (one loop)."""
    mH, mW, mZ, mt, GF = inp["mH"], inp["mW"], inp["mZ"], inp["mt"], inp["GF"]
    g0 = 4.0 * math.sqrt(2.0) * GF * mW ** 2
    h, t = mH / mW, mt / mW
    gS2 = 4.0 * PI * inp["alphas"]
    s2 = gS2 / g0
    Lw = math.log(mu ** 2 / mW ** 2)
    k = g0 / K16
    dg = k * ((4 * NF / 3.0 - 43.0 / 6.0) * Lw - 33.0 / 4.0 * F_MMM
              + (h ** 4 - 4 * h ** 2 + 12) / 12.0 * F_aab(h)
              - 0.5 * (t ** 4 + t ** 2 - 2) * F_ab0(t)
              - 2 * math.log(t) - h ** 2 / 24.0 + t ** 2 / 4.0 + 20 * NF / 9.0 - 257.0 / 72.0)
    PH = 3.0 / 8.0 * k * (2 * (h ** 2 + 2 * t ** 2 - 3) * Lw + 3 * h ** 2 * F_MMM
                          + (h ** 4 - 4 * h ** 2 + 12) / h ** 2 * F_abb(1.0 / h)
                          - 4 * t ** 2 * (4 * t ** 2 - h ** 2) / h ** 2 * F_abb(t / h)
                          - 2 * h ** 2 * math.log(h) - 8 * t ** 2 * math.log(t)
                          - 2 * h ** 2 - 2 - 12 / h ** 2 + 16 * t ** 4 / h ** 2)
    PW = 3.0 / 8.0 * k * (2 * ((16 * NF - 59) / 9.0 - h ** 2 - 2 * t ** 2 - 6 / h ** 2 + 8 * t ** 4 / h ** 2) * Lw
                          - 22 * F_MMM + 2.0 / 9.0 * (h ** 4 - 4 * h ** 2 + 12) * F_aab(h)
                          - 4.0 / 3.0 * (t ** 4 + t ** 2 - 2) * F_ab0(t)
                          + 4 * h ** 2 * (h ** 2 - 2) / (h ** 2 - 1) * math.log(h)
                          + 8.0 / 3.0 * (3 * t ** 2 - 2 - 12 * t ** 4 / h ** 2) * math.log(t)
                          - 22.0 / 9.0 * h ** 2 - 4 / h ** 2 - 4.0 / 3.0 * t ** 2 + 16 * t ** 4 / h ** 2
                          + 4.0 / 27.0 * (40 * NF - 17))          # + 8/3(1-4nF/3) Re ln(-1-i0) = 0
    SF = 3.0 / 16.0 * k * (2 * (t ** 2 - h ** 2 - 6 / h ** 2 + 8 * t ** 4 / h ** 2 - 32.0 / 3.0 * s2) * Lw
                           + 2.0 / 3.0 * (4 * t ** 2 - h ** 2) * F_aab(h / t)
                           + 2.0 / 3.0 * (1 - 1 / t ** 2) * F_aab(1.0 / t)
                           + 2.0 / 3.0 * (t ** 2 + 1 - 2 / t ** 2) * F_ab0(1.0 / t)
                           + 4 * h ** 2 * math.log(h) - 32 * t ** 4 / h ** 2 * math.log(t)
                           - 4.0 / 3.0 * t ** 2 * (2 * t ** 2 + h ** 2) / (t ** 2 - h ** 2) * math.log(t / h)
                           + 128.0 / 3.0 * s2 * math.log(t)
                           - 2 + 2 * t ** 2 - 2 * h ** 2 - 4 / h ** 2 + 16 * t ** 4 / h ** 2 - 256.0 / 9.0 * s2)
    return dict(g2=g0 * (1 + dg), gp2=g0 * (mZ ** 2 - mW ** 2) / mW ** 2, gS2=gS2,
                gY2=g0 / 2 * t ** 2 * (1 - PW + dg + 2 * SF), lam=g0 / 8 * h ** 2 * (1 - PW + dg + PH),
                nu2=mH ** 2 / 2 * (1 + PH), mu=mu,
                parts=dict(g0sq=g0, dg=dg, PH=PH, PW=PW, SF=SF, h=h, t=t, s2=s2))


def msbar_nnlo_buttazzo(inp):
    """Buttazzo et al. (1307.3536) Sec. 3: NNLO MS-bar couplings at mu = M_t (their fit formulas)."""
    Mh, Mt, MW, als = inp["mH"], inp["mt"], inp["mW"], inp["alphas"]
    lam = 0.12604 + 0.00206 * (Mh - 125.15) - 0.00004 * (Mt - 173.34)
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    m = 131.55 + 0.94 * (Mh - 125.15) + 0.17 * (Mt - 173.34)
    return dict(g2=g2 ** 2, gp2=gY ** 2, gS2=g3 ** 2, gY2=yt ** 2, lam=lam, nu2=m ** 2 / 2, mu=Mt)


# =============================================================== step (2): 2-loop SM running
def beta(t, v, loops=2):
    """d/d ln(mu^2) of (g1^2, g2^2, g3^2, yt^2, lambda, m^2); Buttazzo et al. App. B (yb = ytau = 0)."""
    g1, g2, g3, yt, lam, m2 = v
    a1 = 1.0 / K16
    b = np.empty(6)
    b[0] = a1 * g1 ** 2 * 41.0 / 10.0
    b[1] = a1 * g2 ** 2 * (-19.0 / 6.0)
    b[2] = a1 * g3 ** 2 * (-7.0)
    b[3] = a1 * yt * (9 * yt / 2 - 8 * g3 - 9 * g2 / 4 - 17 * g1 / 20)
    b[4] = a1 * (lam * (12 * lam + 6 * yt - 9 * g2 / 2 - 9 * g1 / 10) - 3 * yt ** 2
                 + 9 * g2 ** 2 / 16 + 27 * g1 ** 2 / 400 + 9 * g2 * g1 / 40)
    b[5] = a1 * m2 * (6 * lam + 3 * yt - 9 * g2 / 4 - 9 * g1 / 20)
    if loops >= 2:
        a2 = a1 * a1
        b[0] += a2 * g1 ** 2 * (44 * g3 / 5 + 27 * g2 / 10 + 199 * g1 / 50 - 17 * yt / 10)
        b[1] += a2 * g2 ** 2 * (12 * g3 + 35 * g2 / 6 + 9 * g1 / 10 - 3 * yt / 2)
        b[2] += a2 * g3 ** 2 * (-26 * g3 + 9 * g2 / 2 + 11 * g1 / 10 - 2 * yt)
        b[3] += a2 * yt * (yt * (-12 * yt - 12 * lam + 36 * g3 + 225 * g2 / 16 + 393 * g1 / 80)
                           + 6 * lam ** 2 - 108 * g3 ** 2 - 23 * g2 ** 2 / 4 + 1187 * g1 ** 2 / 600
                           + 9 * g3 * g2 + 19 * g3 * g1 / 15 - 9 * g2 * g1 / 20)
        b[4] += a2 * (lam ** 2 * (-156 * lam - 72 * yt + 54 * g2 + 54 * g1 / 5)
                      + lam * yt * (-3 * yt / 2 + 40 * g3 + 45 * g2 / 4 + 17 * g1 / 4)
                      + lam * (-73 * g2 ** 2 / 16 + 1887 * g1 ** 2 / 400 + 117 * g2 * g1 / 40)
                      + yt ** 2 * (15 * yt - 16 * g3 - 4 * g1 / 5)
                      + yt * (-9 * g2 ** 2 / 8 - 171 * g1 ** 2 / 200 + 63 * g2 * g1 / 20)
                      + 305 * g2 ** 3 / 32 - 3411 * g1 ** 3 / 4000 - 289 * g2 ** 2 * g1 / 160
                      - 1677 * g2 * g1 ** 2 / 800)
        b[5] += a2 * m2 * (lam * (-30 * lam - 36 * yt + 36 * g2 + 36 * g1 / 5)
                           + yt * (-27 * yt / 4 + 20 * g3 + 45 * g2 / 8 + 17 * g1 / 8)
                           - 145 * g2 ** 2 / 32 + 1671 * g1 ** 2 / 800 + 9 * g2 * g1 / 16)
    return b


def run(c, mu_to, loops=2):
    """Run the KLRS-normalised couplings dict c (at c['mu']) to mu_to."""
    v0 = np.array([5.0 / 3.0 * c["gp2"], c["g2"], c["gS2"], c["gY2"], c["lam"], 2.0 * c["nu2"]])
    t0, t1 = math.log(c["mu"] ** 2), math.log(mu_to ** 2)
    if abs(t1 - t0) < 1e-15:
        v = v0
    else:
        sol = solve_ivp(lambda t, v: beta(t, v, loops), (t0, t1), v0, method="DOP853",
                        rtol=1e-12, atol=1e-14)
        v = sol.y[:, -1]
    return dict(gp2=0.6 * v[0], g2=v[1], gS2=v[2], gY2=v[3], lam=v[4], nu2=0.5 * v[5], mu=mu_to)


# =============================================================== steps (3)+(4): DR
def dimred(c, T, inp, u1_matching=False, u1_f2m=True, details=False, gp2_fixed=None):
    """3D parameters (x, y, z, gbar_3^2) at temperature T from MS-bar couplings c at mu = c['mu'].
    gp2_fixed: KLRS-literal U(1): g_3'^2 = g'^2 T with g'^2 of eq. (gprim), not run (power counting
    g'^2 ~ g^3); otherwise g'^2(mu) is the run coupling (+ optional one-loop U(1) matching)."""
    g2, gp2, gS2, gY2, lam, nu2, mu = (c[k] for k in ("g2", "gp2", "gS2", "gY2", "lam", "nu2", "mu"))
    if gp2_fixed is not None:
        gp2 = gp2_fixed
    h, t = inp["mH"] / inp["mW"], inp["mt"] / inp["mW"]
    s2 = gS2 / g2
    lmu = math.log(mu ** 2 / T ** 2)
    Lb, Lf = lmu - 2 * C_B, lmu - 2 * C_F
    e = g2 / K16
    g3sq = g2 * T * (1 + e * ((44 - NS) / 6.0 * Lb - 4 * NF / 3.0 * Lf + 2.0 / 3.0))
    h3 = 0.25 * g2 * T * (1 + e * ((44 - NS) / 6.0 * Lb - 4 * NF / 3.0 * Lf + 53.0 / 6.0 - NS / 3.0
                                   + 4 * NF / 3.0 + 1.5 * h ** 2 - 3 * t ** 2))
    lam3 = lam * T * (1 - 0.75 * e * ((6 / h ** 2 - 6 + 2 * h ** 2) * Lb + (4 * t ** 2 - 8 * t ** 4 / h ** 2) * Lf
                                      - 4 / h ** 2))
    nu2t = nu2 * (1 - 0.75 * e * ((h ** 2 - 3) * Lb + 2 * t ** 2 * Lf))
    gY2t = T * gY2 * (1 - 0.375 * e * ((6 * t ** 2 - 6 - 64.0 / 3.0 * s2) * Lf + 2 + 28 * LN2
                                       - 12 * h ** 2 * LN2 + 8 * t ** 2 * LN2
                                       - 64.0 / 9.0 * s2 * (4 * LN2 - 3)))
    if u1_matching:
        gp3sq = gp2 * T * (1 - gp2 / K16 * (NS / 6.0 * Lb + 20 * NF / 9.0 * Lf))
    else:
        gp3sq = gp2 * T
    mD2 = (2.0 / 3.0 + NS / 6.0 + NF / 3.0) * g2 * T ** 2
    mDp2 = (NS / 6.0 + 5 * NF / 9.0) * gp2 * T ** 2
    mD, mDp = math.sqrt(mD2), math.sqrt(mDp2)
    bg3sq = g3sq * (1 - g3sq / (24 * PI * mD))
    blam3 = lam3 - (3 * h3 ** 2 / mD + gp3sq ** 2 / (16 * mDp) + gp3sq * g3sq / (4 * (mD + mDp))) / (8 * PI)
    mu3 = bg3sq
    m_tree = -nu2t + T * (0.5 * lam3 + 3.0 / 16.0 * g3sq + gp3sq / 16.0 + 0.25 * gY2t)
    m_heavy1 = -(3 * h3 * mD + 0.25 * gp3sq * mDp) / (4 * PI)
    m_2l = T ** 2 / K16 * (g2 ** 2 * (137.0 / 96.0 + 1.5 * NF * LN2 + NF / 12.0) + 0.75 * lam * g2)
    m_heavy2 = ((-0.75 * g3sq ** 2 + 12 * h3 * g3sq - 6 * h3 ** 2) * (math.log(3 * T / (2 * mD)) + C_3)
                + 3 * h3 * g3sq - 3 * h3 ** 2) / K16
    f2 = 51.0 / 16.0 * bg3sq ** 2 + 9 * blam3 * bg3sq - 12 * blam3 ** 2
    if u1_f2m:
        f2 += -9.0 / 8.0 * bg3sq * gp3sq - 5.0 / 16.0 * gp3sq ** 2 + 3 * blam3 * gp3sq
    m_log = f2 / K16 * (math.log(3 * T / mu3) + C_3)
    bm3sq = m_tree + m_heavy1 + m_2l + m_heavy2 + m_log
    out = dict(x=blam3 / bg3sq, y=bm3sq / bg3sq ** 2, z=gp3sq / bg3sq, g3sq=bg3sq, T=T)
    if details:
        out.update(dict(g3sq_superheavy=g3sq, h3=h3, lam3=lam3, nu2t=nu2t, gY2t=gY2t, gp3sq=gp3sq,
                        mD=mD, mDp=mDp, m_tree=m_tree, m_heavy1=m_heavy1, m_2l=m_2l, m_heavy2=m_heavy2,
                        m_log=m_log, mbar3sq=bm3sq, Lb=Lb, Lf=Lf))
    return out


class DR:
    """x(T), y(T), z(T) for one set of inputs and options."""

    def __init__(self, inp=None, c_mu=C_MU_CENTRAL, scheme="klrs1l", loops=2, mu0=None,
                 u1_mode="klrs_tree", u1_f2m=True):
        self.inp = dict(INPUTS if inp is None else inp)
        self.c_mu, self.scheme, self.loops = c_mu, scheme, loops
        self.u1_mode, self.u1_f2m = u1_mode, u1_f2m
        if scheme == "klrs1l":
            self.c0 = msbar_from_os(self.inp, self.inp["mZ"] if mu0 is None else mu0)
        elif scheme == "nnlo":
            self.c0 = msbar_nnlo_buttazzo(self.inp)
        else:
            raise ValueError(scheme)

    def at(self, T, details=False):
        c = run(self.c0, self.c_mu * PI * T, self.loops)
        if self.u1_mode == "klrs_tree":          # central: KLRS eq. (gprim), tree-level g_3'^2 = g'^2 T
            return dimred(c, T, self.inp, False, self.u1_f2m, details, gp2_fixed=self.c0["gp2"])
        if self.u1_mode == "run_1loop":          # variant: run g'^2 + abelian one-loop matching
            return dimred(c, T, self.inp, True, self.u1_f2m, details)
        raise ValueError(self.u1_mode)

    def T_of_y(self, y_target, lo=110.0, hi=230.0):
        return brentq(lambda T: self.at(T)["y"] - y_target, lo, hi, xtol=1e-10)

    def dy_dT(self, T, h=0.05):
        return (self.at(T + h)["y"] - self.at(T - h)["y"]) / (2 * h)
