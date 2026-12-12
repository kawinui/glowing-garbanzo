"""m15_lattice_map.py -- lattice <-> continuum (MS-bar) map of the 3D SU(2)xU(1)_Y + Higgs theory.

Lattice action (DR16 = D'Onofrio & Rummukainen, arXiv:1508.07161, Sec. 3; same field content as
KLRS hep-lat/9612006 with a non-compact U(1)_Y):

  S = beta_G sum_{x,i<j} (1 - 1/2 Tr P_ij) + beta_Y/2 sum_{x,i<j} alpha_ij^2
      - beta_H sum_{x,i} 1/2 Tr[Phi^dag(x) U_i(x) Phi(x+i) exp(-i alpha_i(x) sigma_3)]
      + beta_2 sum_x R^2 + beta_4 sum_x R^4 ,            R^2 = 1/2 Tr Phi^dag Phi .

Couplings (lattice spacing a, beta_G = 4/(g_3^2 a)):
  beta_Y = beta_G / z ,  beta_H = 8/beta_G (field normalisation: phi^dag phi / g_3^2 = R^2),
  beta_4 = x beta_H^2 / beta_G = 64 x / beta_G^3 ,
  beta_2 = beta_H (3 + 8 y_bare / beta_G^2) .
(DR16 prints "beta_4 = beta_H^2/beta_G"; the factor x is missing there -- derived in Part 1(a).)

Exact two-loop relation between the bare lattice mass and the MS-bar mass at mu_3 = g_3^2
(Laine, hep-lat/9504001; Laine & Rajantie, hep-lat/9705003, Sec. 5.2 "SU(2)xU(1)", eq. (y), in the
non-compact limit gamma -> infinity):

  y = y_bare + Sigma beta_G/(32 pi) (3 + z + 12 x)
             + 1/(16 pi^2) [ f_2m(x,z) (ln(3 beta_G/2) + zeta) + C(x,z) ] ,
  f_2m = 51/16 - 9 z/8 - 5 z^2/16 + 9 x - 12 x^2 + 3 x z ,
  C    = 3/2 (15 Sigma^2/32 + 5/8 + pi Sigma/6 - 11 delta/4 - 3 rho + 2 kappa_1 - kappa_4)
         + 3/8 z (Sigma^2/4 - 1 - 2 delta) + 1/16 z^2 (Sigma^2/4 - 1 - 2 delta - 8 rho)
         + 9 x (Sigma^2/4 - delta) + 3 x z (Sigma^2/4 - delta)
       = 4.9941 - 0.88600 z + 0.00932 z^2 + 5.2153 x + 1.7384 x z   (Laine & Rajantie, printed).

Order parameter (Laine & Rajantie Sec. 5.2 eq. (su2u1pdp); DR16 Sec. 3 eq. (rl2)):
  <phi^dag phi>/g_3^2 = <R^2> - Sigma beta_G/(8 pi)
                        - (3+z)/(16 pi^2) (ln(3 beta_G/2) + zeta + Sigma^2/4 - delta).
(DR16 prints 0.6678 for zeta + Sigma^2/4 - delta; Laine & Rajantie give 0.66796(1); we use the
exact combination of the constants.)
"""
import math

# ---- lattice constants (Laine & Rajantie hep-lat/9705003, Appendix D "Numerical values";
#      Sigma computed to 30 digits in Part 1) ----
SIGMA = 3.17591153562522      # = (1/pi^2) int_BZ d^3x / sum_i sin^2 x_i  (Watson); 30 digits in Part 1
DELTA = 1.942130              # +-1e-6
RHO = -0.313964               # +-1e-6
KAPPA1 = 0.958382             # +-1e-6
KAPPA4 = 1.204295             # +-1e-6
ZETA = 0.08849                # +-1e-5
CONST_ERR = {"delta": 1e-6, "rho": 1e-6, "kappa1": 1e-6, "kappa4": 1e-6, "zeta": 1e-5}


def f2m(x, z):
    """Coefficient of the 3D two-loop mass log (KLRS hep-lat/9612006 Sec. 2 eq. (f2m); Laine & Rajantie)."""
    return 51.0 / 16.0 - 9.0 * z / 8.0 - 5.0 * z * z / 16.0 + 9.0 * x - 12.0 * x * x + 3.0 * x * z


def c_const(x, z, S=SIGMA, d=DELTA, r=RHO, k1=KAPPA1, k4=KAPPA4):
    """Finite two-loop lattice constant C(x,z) of the counterterm (exact combination)."""
    S2 = S * S
    return (1.5 * (15.0 * S2 / 32.0 + 5.0 / 8.0 + math.pi * S / 6.0 - 11.0 * d / 4.0 - 3.0 * r
                   + 2.0 * k1 - k4)
            + 0.375 * z * (S2 / 4.0 - 1.0 - 2.0 * d)
            + z * z / 16.0 * (S2 / 4.0 - 1.0 - 2.0 * d - 8.0 * r)
            + 9.0 * x * (S2 / 4.0 - d) + 3.0 * x * z * (S2 / 4.0 - d))


def c_const_printed(x, z):
    """Laine & Rajantie's printed numerical form (cross-check)."""
    return 4.9941 - 0.88600 * z + 0.00932 * z * z + 5.2153 * x + 1.7384 * x * z


def y_counterterm(bG, x, z, zeta=ZETA, **kw):
    """y - y_bare at mu_3 = g_3^2 (1-loop linear + exact 2-loop log/constant)."""
    one = SIGMA * bG / (32.0 * math.pi) * (3.0 + z + 12.0 * x)
    two = (f2m(x, z) * (math.log(1.5 * bG) + zeta) + c_const(x, z, **kw)) / (16.0 * math.pi ** 2)
    return one + two


def y_bare(bG, x, y, z):
    return y - y_counterterm(bG, x, z)


def lattice_pars(bG, x, y, z, u1):
    """Kernel parameter vector [beta_G, beta_Y, beta_H, beta_2, beta_4]."""
    zz = z if u1 else 0.0
    bH = 8.0 / bG
    b4 = x * bH * bH / bG
    b2 = bH * (3.0 + 8.0 * y_bare(bG, x, y, zz) / bG ** 2)
    bY = (bG / zz) if u1 else 0.0
    return [bG, bY, bH, b2, b4]


def dS_dy(bG):
    """dS/dy = (dbeta_2/dy) sum_x R^2 = (64/beta_G^3) sum_x R^2  (reweighting in y)."""
    return 64.0 / bG ** 3


def phi2_offset(bG, z):
    """<phi^dag phi>/g_3^2 = <R^2> - phi2_offset(beta_G, z)."""
    return (SIGMA * bG / (8.0 * math.pi)
            + (3.0 + z) / (16.0 * math.pi ** 2) * (math.log(1.5 * bG) + ZETA + SIGMA ** 2 / 4.0 - DELTA))


def phys_volume(L, bG):
    """V g_3^6 = (L a g_3^2)^3 = (4 L / beta_G)^3."""
    return (4.0 * L / bG) ** 3


def klrs_to_dr16(bG, x, bH_K):
    """KLRS form (beta_H^K, beta_R = x beta_H^K^2/beta_G, unit R^2 coefficient 1-2beta_R)
    -> y_bare (the two lattice actions are related by Phi -> c Phi, c^2 = 8/(beta_G beta_H^K))."""
    return bG ** 2 / 8.0 * (1.0 / bH_K - 3.0 - 2.0 * x * bH_K / bG)
