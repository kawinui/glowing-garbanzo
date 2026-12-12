/*
 * su2u1_higgs_3d.c -- M15 (Phase 4B, OH-6) lattice kernel.
 *
 * 3D SU(2)xU(1)_Y + Higgs lattice theory (U(1) non-compact; z = 0 gives pure SU(2)+Higgs).
 *
 *   S = beta_G sum_{x,i<j} [1 - 1/2 Tr P_ij(x)]
 *     + (beta_Y/2) sum_{x,i<j} alpha_ij(x)^2                     (beta_Y = beta_G/z)
 *     - beta_H sum_{x,i} 1/2 Tr[Phi^+(x) U_i(x) Phi(x+i) exp(-i alpha_i(x) sigma_3)]
 *     + beta_2 sum_x R^2(x) + beta_4 sum_x R^4(x),             R^2 = 1/2 Tr Phi^+ Phi
 *
 * (lattice action of D'Onofrio-Rummukainen, arXiv:1508.07161, eq. (lagrangian); with
 *  beta_H = 8/beta_G it reduces to their normalisation; any (beta_H, beta_2, beta_4) is allowed,
 *  e.g. the KLRS form beta_2 = 1 - 2 beta_R, beta_4 = beta_R.)
 *
 * SU(2) links and the Higgs matrix are stored as real quaternions q = q0 + i q.sigma
 * (4 doubles). 1/2 Tr q = q0; 1/2 Tr(a^+ b) = a.b (Euclidean dot product).
 *
 * Updates (checkerboard, OpenMP over sites of one parity):
 *   SU(2) link : Kennedy-Pendleton heatbath on exp(1/2 Tr U M); overrelaxation U -> V0^+ U^+ V0^+
 *   U(1) link  : exact heatbath = Gaussian proposal (plaquette part) + rejection on the hopping
 *                cosine; overrelaxation = reflection about the Gaussian mean + Metropolis
 *   Higgs      : exact heatbath = Gaussian proposal (hopping + beta_2 part) + rejection on
 *                exp(-beta_4 R^4); overrelaxation = reflection about the Gaussian mean + Metropolis
 *
 * The U(1) phases are cached: CS[2l], CS[2l+1] = cos, sin of A[l]; they are recomputed only
 * when a U(1) link changes (m15_init_cs initialises the cache from A).
 *
 * Random numbers: xoshiro256++ (Blackman & Vigna), one independent stream PER SITE, seeded by
 * splitmix64 from (seed, site).  A site's stream is used only when that site (or a link based at
 * that site) is updated, so results are bitwise independent of the number of OpenMP threads and
 * are reproduced exactly by the pure-Python reference implementation (m15_kernel.py).
 *
 * Build: gcc -std=c99 -O3 -fopenmp -ffp-contract=off -shared -fPIC -o libsu2u1_3d.so su2u1_higgs_3d.c -lm
 * (-ffp-contract=off and no -ffast-math: IEEE operations in source order, as in the reference.)
 */
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define TWO_PI 6.283185307179586
#define NOBS 6

/* ------------------------------------------------------------------ RNG */
static inline uint64_t rotl64(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

static inline uint64_t xo_next(uint64_t *s)
{
    const uint64_t result = rotl64(s[0] + s[3], 23) + s[0];
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl64(s[3], 45);
    return result;
}

static inline uint64_t splitmix64(uint64_t *x)
{
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* uniform in [0,1) with 53 random bits */
static inline double u01(uint64_t *s) { return (double)(xo_next(s) >> 11) * 0x1.0p-53; }

/* Box-Muller pair of standard normals */
static inline void gauss2(uint64_t *s, double *g1, double *g2)
{
    double u1 = 1.0 - u01(s);
    double u2 = u01(s);
    double r = sqrt(-2.0 * log(u1));
    double th = TWO_PI * u2;
    *g1 = r * cos(th);
    *g2 = r * sin(th);
}

void m15_seed_rng(int V, uint64_t seed, uint64_t *rng)
{
    for (int s = 0; s < V; s++) {
        uint64_t sm = seed ^ (0xD1B54A32D192ED03ULL * (uint64_t)(s + 1));
        for (int k = 0; k < 4; k++) rng[4 * s + k] = splitmix64(&sm);
    }
}

void m15_rng_draw(uint64_t *state, int n, uint64_t *out)
{
    for (int k = 0; k < n; k++) out[k] = xo_next(state);
}

/* ------------------------------------------------------------ quaternions */
/* c = a*b */
static inline void qmul(const double *a, const double *b, double *c)
{
    double c0 = a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    double c1 = a[0] * b[1] + b[0] * a[1] - (a[2] * b[3] - a[3] * b[2]);
    double c2 = a[0] * b[2] + b[0] * a[2] - (a[3] * b[1] - a[1] * b[3]);
    double c3 = a[0] * b[3] + b[0] * a[3] - (a[1] * b[2] - a[2] * b[1]);
    c[0] = c0; c[1] = c1; c[2] = c2; c[3] = c3;
}
/* c = a^+ * b */
static inline void qmul_ad(const double *a, const double *b, double *c)
{
    double c0 = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    double c1 = a[0] * b[1] - b[0] * a[1] + (a[2] * b[3] - a[3] * b[2]);
    double c2 = a[0] * b[2] - b[0] * a[2] + (a[3] * b[1] - a[1] * b[3]);
    double c3 = a[0] * b[3] - b[0] * a[3] + (a[1] * b[2] - a[2] * b[1]);
    c[0] = c0; c[1] = c1; c[2] = c2; c[3] = c3;
}
/* c = a * b^+ */
static inline void qmul_bd(const double *a, const double *b, double *c)
{
    double c0 = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    double c1 = b[0] * a[1] - a[0] * b[1] + (a[2] * b[3] - a[3] * b[2]);
    double c2 = b[0] * a[2] - a[0] * b[2] + (a[3] * b[1] - a[1] * b[3]);
    double c3 = b[0] * a[3] - a[0] * b[3] + (a[1] * b[2] - a[2] * b[1]);
    c[0] = c0; c[1] = c1; c[2] = c2; c[3] = c3;
}

/* sum of the 4 SU(2) staples of link (s,i): St such that the plaquette part is 1/2 Tr(U_i(s) St) */
static inline void staple_sum(int s, int i, const int *up, const int *dn, const double *U, double *St)
{
    double t1[4], t2[4];
    St[0] = 0.0; St[1] = 0.0; St[2] = 0.0; St[3] = 0.0;
    const int xpi = up[3 * s + i];
    for (int j = 0; j < 3; j++) {
        if (j == i) continue;
        const int xpj = up[3 * s + j];
        const int xmj = dn[3 * s + j];
        const int xpimj = dn[3 * xpi + j];
        /* forward: U_j(x+i) U_i(x+j)^+ U_j(x)^+ */
        qmul_bd(&U[4 * (3 * xpi + j)], &U[4 * (3 * xpj + i)], t1);
        qmul_bd(t1, &U[4 * (3 * s + j)], t2);
        St[0] = St[0] + t2[0]; St[1] = St[1] + t2[1]; St[2] = St[2] + t2[2]; St[3] = St[3] + t2[3];
        /* backward: [U_i(x-j) U_j(x-j+i)]^+ U_j(x-j) */
        qmul(&U[4 * (3 * xmj + i)], &U[4 * (3 * xpimj + j)], t1);
        qmul_ad(t1, &U[4 * (3 * xmj + j)], t2);
        St[0] = St[0] + t2[0]; St[1] = St[1] + t2[1]; St[2] = St[2] + t2[2]; St[3] = St[3] + t2[3];
    }
}

/* M = beta_G * staples + beta_H * Phi(x+i) E Phi(x)^+ ;  local weight exp(1/2 Tr U M) */
static inline void link_M(int s, int i, const int *up, const int *dn, const double *U, const double *CS,
                          const double *P, double bG, double bH, int u1, double *M)
{
    double St[4], E[4], t[4], H[4];
    staple_sum(s, i, up, dn, U, St);
    const int xpi = up[3 * s + i];
    if (u1) {
        E[0] = CS[2 * (3 * s + i)]; E[1] = 0.0; E[2] = 0.0; E[3] = -CS[2 * (3 * s + i) + 1];
        qmul(&P[4 * xpi], E, t);
        qmul_bd(t, &P[4 * s], H);
    } else {
        qmul_bd(&P[4 * xpi], &P[4 * s], H);
    }
    for (int k = 0; k < 4; k++) M[k] = bG * St[k] + bH * H[k];
}

static inline void qnormalize(double *q)
{
    double n = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    q[0] = q[0] / n; q[1] = q[1] / n; q[2] = q[2] / n; q[3] = q[3] / n;
}

/* Kennedy-Pendleton heatbath for one SU(2) link; returns number of KP trials */
static long su2_hb_link(int s, int i, const int *up, const int *dn, double *U, const double *CS,
                        const double *P, double bG, double bH, int u1, uint64_t *rng)
{
    double M[4], V0[4], W[4], Un[4];
    link_M(s, i, up, dn, U, CS, P, bG, bH, u1, M);
    double k = sqrt(M[0] * M[0] + M[1] * M[1] + M[2] * M[2] + M[3] * M[3]);
    V0[0] = M[0] / k; V0[1] = M[1] / k; V0[2] = M[2] / k; V0[3] = M[3] / k;
    long trials = 0;
    double lam2;
    for (;;) {
        trials++;
        double r1 = 1.0 - u01(rng);
        double r2 = u01(rng);
        double r3 = 1.0 - u01(rng);
        double r4 = u01(rng);
        double c = cos(TWO_PI * r2);
        lam2 = -(log(r1) + c * c * log(r3)) / (2.0 * k);
        if (r4 * r4 <= 1.0 - lam2) break;
    }
    double w0 = 1.0 - 2.0 * lam2;
    double ct = 2.0 * u01(rng) - 1.0;
    double ph = TWO_PI * u01(rng);
    double st = sqrt(1.0 - ct * ct);
    double wr = sqrt(1.0 - w0 * w0);
    W[0] = w0; W[1] = wr * st * cos(ph); W[2] = wr * st * sin(ph); W[3] = wr * ct;
    qmul_bd(W, V0, Un);
    qnormalize(Un);
    double *u = &U[4 * (3 * s + i)];
    u[0] = Un[0]; u[1] = Un[1]; u[2] = Un[2]; u[3] = Un[3];
    return trials;
}

static void su2_or_link(int s, int i, const int *up, const int *dn, double *U, const double *CS,
                        const double *P, double bG, double bH, int u1)
{
    double M[4], V0[4], W[4], q[4];
    link_M(s, i, up, dn, U, CS, P, bG, bH, u1, M);
    double k = sqrt(M[0] * M[0] + M[1] * M[1] + M[2] * M[2] + M[3] * M[3]);
    V0[0] = M[0] / k; V0[1] = M[1] / k; V0[2] = M[2] / k; V0[3] = M[3] / k;
    double *u = &U[4 * (3 * s + i)];
    qmul(u, V0, W);
    qmul(V0, W, q);          /* U' = (V0 W)^+ = W^+ V0^+ = V0^+ U^+ V0^+ */
    q[1] = -q[1]; q[2] = -q[2]; q[3] = -q[3];
    qnormalize(q);
    u[0] = q[0]; u[1] = q[1]; u[2] = q[2]; u[3] = q[3];
}

/* U(1): Gaussian mean/width from the 4 non-compact plaquettes, and the hopping coefficients */
static inline void u1_local(int s, int i, const int *up, const int *dn, const double *U, const double *A,
                            const double *P, double bY, double *mu, double *sig, double *q0, double *q3)
{
    const int xpi = up[3 * s + i];
    double B = 0.0;
    for (int j = 0; j < 3; j++) {
        if (j == i) continue;
        const int xpj = up[3 * s + j];
        const int xmj = dn[3 * s + j];
        const int xpimj = dn[3 * xpi + j];
        double c1 = A[3 * xpi + j] - A[3 * xpj + i] - A[3 * s + j];
        double c2 = A[3 * xmj + i] + A[3 * xpimj + j] - A[3 * xmj + j];
        B = B + (c1 - c2);
    }
    *mu = -0.25 * B;
    *sig = 0.5 / sqrt(bY);
    double t[4], Q[4];
    qmul_ad(&P[4 * s], &U[4 * (3 * s + i)], t);
    qmul(t, &P[4 * xpi], Q);
    *q0 = Q[0];
    *q3 = Q[3];
}

static long u1_hb_link(int s, int i, const int *up, const int *dn, const double *U, double *A, double *CS,
                       const double *P, double bY, double bH, uint64_t *rng)
{
    double mu, sig, q0, q3;
    u1_local(s, i, up, dn, U, A, P, bY, &mu, &sig, &q0, &q3);
    double C = sqrt(q0 * q0 + q3 * q3);
    long trials = 0;
    double an, ca, sa;
    for (;;) {
        trials++;
        double g1, g2;
        gauss2(rng, &g1, &g2);
        an = mu + sig * g1;
        ca = cos(an);
        sa = sin(an);
        double u = u01(rng);
        if (u < exp(bH * (q0 * ca + q3 * sa - C))) break;
    }
    A[3 * s + i] = an;
    CS[2 * (3 * s + i)] = ca;
    CS[2 * (3 * s + i) + 1] = sa;
    return trials;
}

static long u1_or_link(int s, int i, const int *up, const int *dn, const double *U, double *A, double *CS,
                       const double *P, double bY, double bH, uint64_t *rng)
{
    double mu, sig, q0, q3;
    u1_local(s, i, up, dn, U, A, P, bY, &mu, &sig, &q0, &q3);
    double ao = A[3 * s + i];
    double an = 2.0 * mu - ao;
    double ca = cos(an), sa = sin(an);
    double dS = -bH * ((q0 * ca + q3 * sa) - (q0 * CS[2 * (3 * s + i)] + q3 * CS[2 * (3 * s + i) + 1]));
    double u = u01(rng);
    if (u < exp(-dS)) {
        A[3 * s + i] = an;
        CS[2 * (3 * s + i)] = ca;
        CS[2 * (3 * s + i) + 1] = sa;
        return 1;
    }
    return 0;
}

/* Higgs: F such that the hopping part of the local action is -beta_H phi.F */
static inline void higgs_F(int s, const int *up, const int *dn, const double *U, const double *CS,
                           const double *P, int u1, double *F)
{
    double t[4], f[4], E[4];
    F[0] = 0.0; F[1] = 0.0; F[2] = 0.0; F[3] = 0.0;
    for (int i = 0; i < 3; i++) {
        const int xp = up[3 * s + i];
        const int xm = dn[3 * s + i];
        /* U_i(x) Phi(x+i) E_i(x) */
        if (u1) {
            E[0] = CS[2 * (3 * s + i)]; E[1] = 0.0; E[2] = 0.0; E[3] = -CS[2 * (3 * s + i) + 1];
            qmul(&U[4 * (3 * s + i)], &P[4 * xp], t);
            qmul(t, E, f);
        } else {
            qmul(&U[4 * (3 * s + i)], &P[4 * xp], f);
        }
        F[0] = F[0] + f[0]; F[1] = F[1] + f[1]; F[2] = F[2] + f[2]; F[3] = F[3] + f[3];
        /* U_i(x-i)^+ Phi(x-i) E_i(x-i)^+ */
        if (u1) {
            E[0] = CS[2 * (3 * xm + i)]; E[1] = 0.0; E[2] = 0.0; E[3] = -CS[2 * (3 * xm + i) + 1];
            qmul_ad(&U[4 * (3 * xm + i)], &P[4 * xm], t);
            qmul_bd(t, E, f);
        } else {
            qmul_ad(&U[4 * (3 * xm + i)], &P[4 * xm], f);
        }
        F[0] = F[0] + f[0]; F[1] = F[1] + f[1]; F[2] = F[2] + f[2]; F[3] = F[3] + f[3];
    }
}

static long higgs_hb_site(int s, const int *up, const int *dn, const double *U, const double *CS, double *P,
                          double bH, double b2, double b4, int u1, uint64_t *rng)
{
    double F[4], m[4], p[4];
    higgs_F(s, up, dn, U, CS, P, u1, F);
    double c = 0.5 * bH / b2;
    m[0] = c * F[0]; m[1] = c * F[1]; m[2] = c * F[2]; m[3] = c * F[3];
    double sd = sqrt(0.5 / b2);
    long trials = 0;
    for (;;) {
        trials++;
        double g0, g1, g2, g3;
        gauss2(rng, &g0, &g1);
        gauss2(rng, &g2, &g3);
        p[0] = m[0] + sd * g0; p[1] = m[1] + sd * g1; p[2] = m[2] + sd * g2; p[3] = m[3] + sd * g3;
        double r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2] + p[3] * p[3];
        double u = u01(rng);
        if (u < exp(-b4 * r2 * r2)) break;
    }
    double *q = &P[4 * s];
    q[0] = p[0]; q[1] = p[1]; q[2] = p[2]; q[3] = p[3];
    return trials;
}

static long higgs_or_site(int s, const int *up, const int *dn, const double *U, const double *CS, double *P,
                          double bH, double b2, double b4, int u1, uint64_t *rng)
{
    double F[4], m[4], p[4];
    higgs_F(s, up, dn, U, CS, P, u1, F);
    double c = 0.5 * bH / b2;
    m[0] = c * F[0]; m[1] = c * F[1]; m[2] = c * F[2]; m[3] = c * F[3];
    double *q = &P[4 * s];
    p[0] = 2.0 * m[0] - q[0]; p[1] = 2.0 * m[1] - q[1]; p[2] = 2.0 * m[2] - q[2]; p[3] = 2.0 * m[3] - q[3];
    double r2n = p[0] * p[0] + p[1] * p[1] + p[2] * p[2] + p[3] * p[3];
    double r2o = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
    double dS = b4 * (r2n * r2n - r2o * r2o);
    double u = u01(rng);
    if (u < exp(-dS)) { q[0] = p[0]; q[1] = p[1]; q[2] = p[2]; q[3] = p[3]; return 1; }
    return 0;
}

/* --------------------------------------------------------------- sweeps
 * psites: the V sites ordered as [all parity-0 sites | all parity-1 sites], npar0 = V/2.
 * pars  : beta_G, beta_Y, beta_H, beta_2, beta_4.
 * stats (accumulated): [0] KP trials, [1] SU(2) link updates, [2] U(1) HB trials, [3] U(1) HB updates,
 *   [4] U(1) OR accepted, [5] U(1) OR tried, [6] Higgs HB trials, [7] Higgs HB updates,
 *   [8] Higgs OR accepted, [9] Higgs OR tried.
 */
void m15_sweep(int mode, int V, const int *up, const int *dn, const int *psites, int npar0,
               double *U, double *A, double *CS, double *P, uint64_t *rng, const double *pars, int u1,
               int nthreads, long *stats)
{
    const double bG = pars[0], bY = pars[1], bH = pars[2], b2 = pars[3], b4 = pars[4];
    int npar[2] = {npar0, V - npar0};
    int off[2] = {0, npar0};
#ifdef _OPENMP
    if (nthreads > 0) omp_set_num_threads(nthreads);
#endif
    long st[10] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    /* SU(2) links */
    for (int i = 0; i < 3; i++) {
        for (int p = 0; p < 2; p++) {
            long a0 = 0;
            const int n = npar[p];
            const int *ps = psites + off[p];
#pragma omp parallel for schedule(static) reduction(+ : a0)
            for (int k = 0; k < n; k++) {
                int s = ps[k];
                if (mode == 0) a0 += su2_hb_link(s, i, up, dn, U, CS, P, bG, bH, u1, &rng[4 * s]);
                else su2_or_link(s, i, up, dn, U, CS, P, bG, bH, u1);
            }
            st[0] += a0;
            st[1] += n;
        }
    }
    /* U(1) links */
    if (u1) {
        for (int i = 0; i < 3; i++) {
            for (int p = 0; p < 2; p++) {
                long a0 = 0;
                const int n = npar[p];
                const int *ps = psites + off[p];
#pragma omp parallel for schedule(static) reduction(+ : a0)
                for (int k = 0; k < n; k++) {
                    int s = ps[k];
                    if (mode == 0) a0 += u1_hb_link(s, i, up, dn, U, A, CS, P, bY, bH, &rng[4 * s]);
                    else a0 += u1_or_link(s, i, up, dn, U, A, CS, P, bY, bH, &rng[4 * s]);
                }
                if (mode == 0) { st[2] += a0; st[3] += n; }
                else { st[4] += a0; st[5] += n; }
            }
        }
    }
    /* Higgs */
    for (int p = 0; p < 2; p++) {
        long a0 = 0;
        const int n = npar[p];
        const int *ps = psites + off[p];
#pragma omp parallel for schedule(static) reduction(+ : a0)
        for (int k = 0; k < n; k++) {
            int s = ps[k];
            if (mode == 0) a0 += higgs_hb_site(s, up, dn, U, CS, P, bH, b2, b4, u1, &rng[4 * s]);
            else a0 += higgs_or_site(s, up, dn, U, CS, P, bH, b2, b4, u1, &rng[4 * s]);
        }
        if (mode == 0) { st[6] += a0; st[7] += n; }
        else { st[8] += a0; st[9] += n; }
    }
    for (int k = 0; k < 10; k++) stats[k] += st[k];
}

/* ------------------------------------------------------------ measurement
 * out[0] = sum_x R^2, out[1] = sum_x R^4, out[2] = sum_{x,i} hop(x,i),
 * out[3] = sum_{x,i<j} 1/2 Tr P_ij, out[4] = sum_{x,i<j} alpha_ij^2, out[5] = sum_{x,i<j} cos alpha_ij.
 * Partial sums per z-plane (L^2 consecutive sites) are combined in plane order: the result is
 * independent of the number of threads.
 */
void m15_measure(int L, const int *up, const double *U, const double *A, const double *CS, const double *P,
                 int u1, int nthreads, double *out)
{
    const int L2 = L * L;
    double *ps = (double *)malloc(sizeof(double) * NOBS * L);
#ifdef _OPENMP
    if (nthreads > 0) omp_set_num_threads(nthreads);
#endif
#pragma omp parallel for schedule(static)
    for (int z = 0; z < L; z++) {
        double sR2 = 0.0, sR4 = 0.0, sH = 0.0, sP = 0.0, sA2 = 0.0, sC = 0.0;
        double t[4], t2[4], t3[4];
        for (int s = z * L2; s < (z + 1) * L2; s++) {
            const double *q = &P[4 * s];
            double r2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
            sR2 = sR2 + r2;
            sR4 = sR4 + r2 * r2;
            for (int i = 0; i < 3; i++) {
                const int xp = up[3 * s + i];
                qmul_ad(q, &U[4 * (3 * s + i)], t);
                qmul(t, &P[4 * xp], t2);
                double h;
                if (u1) {
                    h = t2[0] * CS[2 * (3 * s + i)] + t2[3] * CS[2 * (3 * s + i) + 1];
                } else {
                    h = t2[0];
                }
                sH = sH + h;
            }
            for (int i = 0; i < 2; i++) {
                for (int j = i + 1; j < 3; j++) {
                    const int xpi = up[3 * s + i], xpj = up[3 * s + j];
                    qmul(&U[4 * (3 * s + i)], &U[4 * (3 * xpi + j)], t);
                    qmul_bd(t, &U[4 * (3 * xpj + i)], t2);
                    qmul_bd(t2, &U[4 * (3 * s + j)], t3);
                    sP = sP + t3[0];
                    if (u1) {
                        double ap = A[3 * s + i] + A[3 * xpi + j] - A[3 * xpj + i] - A[3 * s + j];
                        sA2 = sA2 + ap * ap;
                        sC = sC + cos(ap);
                    }
                }
            }
        }
        ps[NOBS * z + 0] = sR2; ps[NOBS * z + 1] = sR4; ps[NOBS * z + 2] = sH;
        ps[NOBS * z + 3] = sP; ps[NOBS * z + 4] = sA2; ps[NOBS * z + 5] = sC;
    }
    for (int k = 0; k < NOBS; k++) out[k] = 0.0;
    for (int z = 0; z < L; z++)
        for (int k = 0; k < NOBS; k++) out[k] = out[k] + ps[NOBS * z + k];
    free(ps);
}

/* ------------------------------------------------------------ Markov chain driver
 * n_meas compound updates, each = 1 heatbath sweep + n_or overrelaxation sweeps, followed by a
 * measurement (raw sums, see m15_measure) written to series[NOBS*m + k].
 */
void m15_run(int L, const int *up, const int *dn, const int *psites, int npar0,
             double *U, double *A, double *CS, double *P, uint64_t *rng, const double *pars, int u1,
             int n_meas, int n_or, int nthreads, double *series, long *stats)
{
    const int V = L * L * L;
    for (int m = 0; m < n_meas; m++) {
        m15_sweep(0, V, up, dn, psites, npar0, U, A, CS, P, rng, pars, u1, nthreads, stats);
        for (int r = 0; r < n_or; r++)
            m15_sweep(1, V, up, dn, psites, npar0, U, A, CS, P, rng, pars, u1, nthreads, stats);
        m15_measure(L, up, U, A, CS, P, u1, nthreads, &series[NOBS * m]);
    }
}

/* CS[2*l] = cos(A[l]), CS[2*l+1] = sin(A[l]) for all n links (cache used by every update) */
void m15_init_cs(int n, const double *A, double *CS)
{
    for (int l = 0; l < n; l++) { CS[2 * l] = cos(A[l]); CS[2 * l + 1] = sin(A[l]); }
}

int m15_nobs(void) { return NOBS; }
