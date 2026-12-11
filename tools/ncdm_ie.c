/* ===================================================================== */
/* This is CLASSIER v2, integral-equation solvers for CLASS              */
/* Copyright (C) 2026  Nanoom Lee, Marc Kamionkowski                     */
/*                                                                       */
/*  This library is free software; you can redistribute it and/or        */
/*  modify it under the terms of the GNU Lesser General Public           */
/*  License as published by the Free Software Foundation; either         */
/*  version 3 of the License, or (at your option) any later version.     */
/*                                                                       */
/*  This library is distributed in the hope that it will be useful,      */
/*  but WITHOUT ANY WARRANTY; without even the implied warranty of       */
/*  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU    */
/*  Lesser General Public License for more details.                      */
/*                                                                       */
/*  You should have received a copy of the GNU Lesser General Public     */
/*  License along with this library;                                     */
/*  if not, see <https://www.gnu.org/licenses/>.                         */
/* ===================================================================== */

/** @file ncdm_ie.c
 *
 * Integral-equation solver for massive neutrinos (see ncdm_ie.h for the equations and the discretisation).
 */
#include "quadrature.h"  /* first: its struct member I would clash with the macro I of complex.h (via photon_ie.h) */
#include "ncdm_ie.h"
#include <pthread.h>
#include "trigonometric_integrals.h"
#include <stdlib.h>

#define NIE_XTAY 6.0        /* cap on ncdm_ie_xT: the Taylor polynomials of the kernels used for the recent past have the fixed degree NIE_NF = 20, whose error grows quickly with x (in j_l, j_l': 4e-7 at x = 5, 2e-5 at 6, 4e-4 at 7) */
#define NIE_NGM 24          /* Gauss-Legendre points for the moments (exact for polynomials of degree <= 47) */

static double jtay[3][4][NIE_NT + 4]; /* Taylor coefficients of j_l^(d), l <= 2, d <= 3 */
static int jtay_done = 0;
static pthread_once_t jtay_once = PTHREAD_ONCE_INIT;
static void ncdm_ie_snapshot(struct ncdm_ie * ie);

static double gm_x[NIE_NGM], gm_w[NIE_NGM];

/** Taylor coefficients: j_l(x) = sum_n (-1)^n x^(2n+l) / (2^n n! (2n+2l+1)!!); derivatives termwise */
static void jtay_init(void) {
  int l, d, m, n;
  double t[NIE_NT + 8], dfac, c;
  ErrorMsg em;
  if (jtay_done) return;
  for (l = 0; l <= 2; l++) {
    for (m = 0; m < NIE_NT + 8; m++) t[m] = 0.;
    for (n = 0; 2 * n + l < NIE_NT + 8; n++) {
      dfac = 1.;
      for (m = 2 * n + 2 * l + 1; m > 1; m -= 2) dfac *= m;
      c = 1.;
      for (m = 1; m <= n; m++) c *= 2. * m;   /* 2^n n! */
      t[2 * n + l] = ((n % 2) ? -1. : 1.) / (c * dfac);
    }
    for (d = 0; d <= 3; d++)
      for (m = 0; m < NIE_NT + 4; m++) {
        c = t[m + d];
        for (n = 1; n <= d; n++) c *= (m + n);
        jtay[l][d][m] = c;
      }
  }
  /* Gauss-Legendre nodes and weights on [-1, 1] (CLASS, tools/quadrature.c). The return value is not used: this
     pthread_once callback cannot pass an error on, and the Newton iteration converges for any number of points */
  quadrature_gauss_legendre(gm_x, gm_w, NIE_NGM, 1.e-15, em);
  jtay_done = 1;
}

#define NIE_XSER 1.5        /* kernels: Taylor series (degree NIE_DSER) below, closed forms above */
#define NIE_DSER 30

/** J[l][d] = d^d j_l / dx^d at x, l = 0..2, d = 0..dmax (dmax <= 3) */
static void kernels_d(double x, int dmax, double J[3][4]) {
  int l, d, m;
  double s, c, ix, j0, j1, j2, L, r;
  if (x < NIE_XSER) {
    for (l = 0; l <= 2; l++)
      for (d = 0; d <= dmax; d++) {
        r = 0.;
        for (m = NIE_DSER; m >= 0; m--) r = r * x + jtay[l][d][m];
        J[l][d] = r;
      }
    return;
  }
  s = sin(x); c = cos(x); ix = 1. / x;
  j0 = s * ix;
  j1 = (s * ix - c) * ix;
  j2 = ((3. * ix * ix - 1.) * s - 3. * c * ix) * ix;
  J[0][0] = j0; J[1][0] = j1; J[2][0] = j2;
  J[0][1] = -j1;
  J[1][1] = j0 - 2. * j1 * ix;
  J[2][1] = j1 - 3. * j2 * ix;
  if (dmax < 2) return;
  for (l = 0; l <= 2; l++) {
    L = l * (l + 1.);
    J[l][2] = -2. * ix * J[l][1] - (1. - L * ix * ix) * J[l][0];
    if (dmax > 2)
      J[l][3] = 2. * ix * ix * J[l][1] - 2. * ix * J[l][2] - 2. * L * ix * ix * ix * J[l][0] - (1. - L * ix * ix) * J[l][1];
  }
}

/** public wrapper of kernels_d: J[l][d] = d^d j_l/dx^d at x, l <= 2, d <= 3 (not called by CLASS, kept for testing) */
void ncdm_ie_kernels(double x, double J[3][4]) {
  kernels_d(x, 3, J);
}

/** I_n(z, h) = Int_0^h s^n e^{z s} ds for n = 0..3 (I4[n]): the integrals of one interval of the distant past, where the
   cubic source (powers s^0..s^3) multiplies one term e^{z s} of the sum of exponentials, z = (i - a_p) k. Summed with the
   cubic's coefficients they give the interval's term of the accumulators, i.e. the weights E^(p)_{j,b} of paper Eq. 35
   (s = chi_{j+1} - chi'; not the I^lg_m of Eq. B6).
   Series for |zh| < 2 (one pass for all n), else upward recurrence I_0 = (e^{zh} - 1)/z, I_n = (h^n e^{zh} - n I_{n-1})/z
   (amplification of errors prod n/|zh| <= 0.75); zinv = 1/z */
static void In4(double complex z, double complex zinv, double h, double complex * I4) {
  double complex zh = z * h, t, e, prev;
  double hp, r2 = creal(zh) * creal(zh) + cimag(zh) * cimag(zh);
  int n, j;
  if (r2 < 4.) {
    /* I_n = h^{n+1} sum_j (zh)^j / (j! (j+n+1)); terms < (2^j/j!) */
    /* (reciprocals from a table: the divisions dominated the cost) */
    static const double rc[36] = {1., 1./2, 1./3, 1./4, 1./5, 1./6, 1./7, 1./8, 1./9, 1./10, 1./11, 1./12, 1./13,
      1./14, 1./15, 1./16, 1./17, 1./18, 1./19, 1./20, 1./21, 1./22, 1./23, 1./24, 1./25, 1./26, 1./27, 1./28,
      1./29, 1./30, 1./31, 1./32, 1./33, 1./34, 1./35, 1./36};
    double complex a0 = 0., a1 = 0., a2 = 0., a3 = 0.;
    int jmax = (r2 < 1.e-4) ? 7 : ((r2 < 0.04) ? 12 : ((r2 < 1.) ? 22 : 30));
    t = 1.;
    for (j = 0; j < jmax; j++) {
      a0 += t * rc[j]; a1 += t * rc[j + 1]; a2 += t * rc[j + 2]; a3 += t * rc[j + 3];
      t *= zh * rc[j];
    }
    hp = h;
    I4[0] = a0 * hp; hp *= h;
    I4[1] = a1 * hp; hp *= h;
    I4[2] = a2 * hp; hp *= h;
    I4[3] = a3 * hp;
  }
  else {
    e = cexp(zh);
    prev = (e - 1.) * zinv;
    I4[0] = prev;
    hp = 1.;
    for (n = 1; n <= 3; n++) {
      hp *= h;
      prev = (hp * e - n * prev) * zinv;
      I4[n] = prev;
    }
  }
}

/** I_n(z_p, h) for all p (I4[4p+n]); e^{z_p h} from one phase and real exponentials */
static void In4_all(struct ncdm_ie * ie, double h, double complex * I4) {
  int p, n;
  double k = ie->k, kh = k * h;
  double complex ph = cos(kh) + I * sin(kh);
  for (p = 0; p < ie->P; p++) {
    double complex z = (I - ie->ax[p]) * k, zh = z * h, *o = &(I4[4 * p]);
    double r2 = creal(zh) * creal(zh) + cimag(zh) * cimag(zh);
    if (r2 < 4.) In4(z, ie->zinv[p], h, o);
    else {
      double complex e = ph * exp(-ie->ax[p] * kh), prev, zinv = ie->zinv[p];
      double hp = 1.;
      prev = (e - 1.) * zinv;
      o[0] = prev;
      for (n = 1; n <= 3; n++) {
        hp *= h;
        prev = (hp * e - n * prev) * zinv;
        o[n] = prev;
      }
    }
  }
}

/** ef[p] = e^{(i - a_p) x} for all p (one phase and real exponentials) */
static void ephase_all(struct ncdm_ie * ie, double x, double complex * ef) {
  int p;
  double complex ph = cos(x) + I * sin(x);
  for (p = 0; p < ie->P; p++) ef[p] = ph * exp(-ie->ax[p] * x);
}

/** sine integral Si(x), x > 0 (series for x <= 2, continued fraction beyond; Numerical Recipes cisi) */
static double nie_si(double x) {
  int i;
  if (x <= 2.) {
    double sum = 0., t = x, x2 = x * x;
    for (i = 0; i < 40; i++) {
      double term = t / (2 * i + 1.);
      sum += term;
      if (fabs(term) < 1.e-17 * fabs(sum)) break;
      t *= -x2 / ((2 * i + 2.) * (2 * i + 3.));
    }
    return sum;
  }
  else {
    double complex b = 1. + I * x, c = 1.e300, d = 1. / b, h = d, del;
    double a;
    for (i = 2; i < 200; i++) {
      a = -(i - 1.) * (i - 1.);
      b += 2.;
      d = 1. / (a * d + b);
      c = b + a / c;
      del = c * d;
      h *= del;
      if (cabs(del - 1.) < 1.e-16) break;
    }
    h *= cos(x) - I * sin(x);
    return 0.5 * _PI_ + cimag(h);
  }
}

/** Q[l][g][n] = antiderivative of x^n K_l^g(x) at x (x >= 1), n = 0..3, K^0 = j_l, K^1 = j_l' (newt) or j_l'' (sync) */
static void antider(double x, int newt, double Q[3][2][4]) {
  double s = sin(x), c = cos(x), Si = nie_si(x), ix = 1. / x;
  double j0 = s * ix, j1 = (s * ix - c) * ix, j2 = ((3. * ix * ix - 1.) * s - 3. * c * ix) * ix;
  double jl[3], jp[3], xp[4], P[3][5];   /* P[l][m+1] = Int x^m j_l, m = -1..3 */
  int l, n;
  xp[0] = 1.; xp[1] = x; xp[2] = x * x; xp[3] = x * x * x;
  jl[0] = j0; jl[1] = j1; jl[2] = j2;
  jp[0] = -j1; jp[1] = j0 - 2. * j1 * ix; jp[2] = j1 - 3. * j2 * ix;
  P[0][0] = 0.; /* (unused) */
  P[0][1] = Si;
  P[0][2] = -c;
  P[0][3] = s - x * c;
  P[0][4] = 2. * x * s - (x * x - 2.) * c;
  P[1][0] = -0.5 * s * ix * ix + 0.5 * c * ix + 0.5 * Si;
  for (n = 0; n <= 3; n++) P[1][n + 1] = -xp[n] * j0 + ((n > 0) ? n * P[0][n] : 0.);
  for (n = 0; n <= 3; n++) P[2][n + 1] = (1. + n) * P[1][n] - xp[n] * j1;
  for (l = 0; l <= 2; l++)
    for (n = 0; n <= 3; n++) {
      Q[l][0][n] = P[l][n + 1];
      if (newt == _TRUE_)
        Q[l][1][n] = xp[n] * jl[l] - ((n > 0) ? n * P[l][n] : 0.);
      else
        Q[l][1][n] = xp[n] * jp[l] - ((n > 0) ? n * xp[n - 1] * jl[l] : 0.) + ((n > 1) ? n * (n - 1.) * P[l][n - 1] : 0.);
    }
}

/** polynomial through (s[m], val[m]), m < npt <= 4: coefficients c[0..3] of sum c_a s^a */
static void fit_poly(int npt, const double * s, const double * val, double * c) {
  double dd[4], p[4], np[4];
  int i, j, a;
  for (i = 0; i < npt; i++) dd[i] = val[i];
  for (j = 1; j < npt; j++)
    for (i = npt - 1; i >= j; i--)
      dd[i] = (dd[i] - dd[i - 1]) / (s[i] - s[i - j]);
  /* Newton form -> monomials */
  for (a = 0; a < 4; a++) { c[a] = 0.; p[a] = 0.; }
  p[0] = 1.;
  for (i = 0; i < npt; i++) {
    for (a = 0; a < 4; a++) c[a] += dd[i] * p[a];
    if (i + 1 < npt) {
      for (a = 0; a < 4; a++) np[a] = -s[i] * p[a] + ((a > 0) ? p[a - 1] : 0.);
      for (a = 0; a < 4; a++) p[a] = np[a];
    }
  }
}

/** M_n += sign Int_{s0}^{s1} (sum_a c_a s^a) (d + k s)^n ds, n = 0..nt */
static void add_moments(double * M, int nt, double sign, const double * c, double s0, double s1, double d, double k) {
  int g, n;
  double s, x, G, w, xn;
  for (g = 0; g < NIE_NGM; g++) {
    s = 0.5 * (s1 - s0) * (gm_x[g] + 1.) + s0;
    w = 0.5 * (s1 - s0) * gm_w[g] * sign;
    G = ((c[3] * s + c[2]) * s + c[1]) * s + c[0];
    x = d + k * s;
    xn = G * w;
    for (n = 0; n <= nt; n++) {
      M[n] += xn;
      xn *= x;
    }
  }
}

/** M_n += Int_0^h G(s) (k s)^n ds exactly (G = sum_a c_a s^a; the new interval, at the reference point) */
static void add_moments0(double * M, int nt, const double * c, double h, double k) {
  int n;
  double xp = h, kh = k * h;   /* xp = (k h)^n h */
  for (n = 0; n <= nt; n++) {
    M[n] += xp * (c[0] / (n + 1.) + h * (c[1] / (n + 2.) + h * (c[2] / (n + 3.) + h * c[3] / (n + 4.))));
    xp *= kh;
  }
}

/** kernels K_l^g(x), l <= 2, g = 0, 1: j_l and j_l' (newt) or j_l'' (sync) */
static void nie_kerval(struct ncdm_ie * ie, double x, double Kv[3][2]) {
  int l;
  double J[3][4];
  kernels_d(x, 2, J);
  for (l = 0; l <= 2; l++) { Kv[l][0] = J[l][0]; Kv[l][1] = (ie->newt == _TRUE_) ? J[l][1] : J[l][2]; }
}

/** initial-value term Psi_l,ini (free streaming of the initial multipoles, the first part of Psi_l,hist; paper Eq. 9):
    Psi[l] = sum_{l'<=3} U_ll'(y) Psi0[l'], with Psi0 = Psi_l'(tau_ini) and y = k chi */
static void nie_initial(double y, const double * Psi0, double * Psi) {
  int l;
  double J[3][4];
  kernels_d(y, 3, J);
  for (l = 0; l <= 2; l++)
    Psi[l] = J[l][0] * Psi0[0] + 3. * J[l][1] * Psi0[1] + 5. * 0.5 * (3. * J[l][2] + J[l][0]) * Psi0[2]
      + 7. * 0.5 * (5. * J[l][3] + 3. * J[l][1]) * Psi0[3];
}

/** trapezoid error of the SOE for x^-m with step ds (analytic in |Im s| < pi/2): min_d 2 cos(d)^-m exp(-2 pi d / ds) */
static double nie_soe_trap_err(double ds, int m) {
  double d, e, best = 1.;
  for (d = 0.01; d < 1.5707; d += 0.01) {
    e = 2. * pow(cos(d), -m) * exp(-2. * _PI_ * d / ds);
    if (e < best) best = e;
  }
  return best;
}

/** per-k set-up for all momentum bins: chi and q/eps at the nodes, the sum of exponentials and the coefficients W = c^lg_p of
    the kernels (paper App. A, B 2), the Taylor tables of the recent past, and three self-tests that stop the run on
    failure (kernel moments over [0, x0], separated kernel at 2 x0, antiderivatives) */
int ncdm_ie_init(struct ncdm_ie * ie, double k, int N, double * tau, ncdm_ie_afun afun, void * aparam,
                 int nb, double * q, double * M, double * dlnf0, int newt,
                 double x0, double xT, double ds, double eps, ErrorMsg error_message) {
  int n, ib, l, g, p, m, P, gg;
  double chimax = 0., h, t, at, sum;
  double complex qh[PIE_MMAX + 1], d1[PIE_MMAX + 1], d2[PIE_MMAX + 1], *qK;  /* q_m of j_l, j_l', j_l'' and of the kernel K^g */

  pthread_once(&jtay_once, jtay_init); /* thread safe (pthread pool of CLASS v3) */
  class_test(N < 2, error_message, "ncdm_ie: too few nodes (%d)", N);
  class_test((xT <= x0) || (xT > NIE_XTAY), error_message, "ncdm_ie: need x0 < x_T <= %g (x0=%g, x_T=%g)", NIE_XTAY, x0, xT);
  ie->k = k;
  ie->N = N;
  ie->nb = nb;
  ie->newt = newt;
  ie->x0 = x0;
  ie->xT = xT;
  ie->nt = NIE_NF;
  class_test((ie->nt < 1) || (ie->nt > NIE_NT), error_message, "ncdm_ie: need 1 <= NIE_NF <= NIE_NT");
  ie->n_known = 0;
  ie->tau_prep = -1.;
  ie->n_prep = 0;
  ie->n_direct = 0;
  ie->s_known = -1;
  ie->s_taken = _FALSE_;
  ie->prep_known = -1;
  ie->a_prep = -1.;
  ie->n_cached = 0;
  ie->n_soe_all = 0; ie->n_ssa_ev = 0;
  ie->n_restore = 0;
  class_call(quadrature_gauss_legendre(ie->xg, ie->wg, NIE_NGL, 1.e-15, error_message), error_message, error_message);
  for (n = 0; n <= NIE_NT; n++) {
    ie->binom[n][0] = 1.;
    for (m = 1; m <= n; m++) ie->binom[n][m] = ie->binom[n][m - 1] * (n - m + 1.) / m;
  }

  class_alloc(ie->tau, N * sizeof(double), error_message);
  class_alloc(ie->a, N * sizeof(double), error_message);
  for (n = 0; n < N; n++) {
    ie->tau[n] = tau[n];
    ie->a[n] = afun(aparam, tau[n]);
  }

  /* chi at the nodes: Gauss-Legendre (NIE_NGL points) per interval */
  class_alloc(ie->b, nb * sizeof(struct ncdm_ie_bin), error_message);
  for (ib = 0; ib < nb; ib++) {
    struct ncdm_ie_bin * b = &(ie->b[ib]);
    b->q = q[ib]; b->M = M[ib]; b->dlnf0 = dlnf0[ib];
    class_alloc(b->chi, N * sizeof(double), error_message);
    class_alloc(b->v, N * sizeof(double), error_message);
    class_alloc(b->G, 2 * N * sizeof(double), error_message);
    class_calloc(b->coef, 8 * N, sizeof(double), error_message);
    b->chi[0] = 0.;
    for (n = 0; n < N; n++)
      b->v[n] = b->q / sqrt(b->q * b->q + ie->a[n] * ie->a[n] * b->M * b->M);
    for (m = 0; m < 4; m++) b->Psi_ini[m] = 0.;
  }
  for (n = 0; n + 1 < N; n++) {
    h = tau[n + 1] - tau[n];
    for (ib = 0; ib < nb; ib++) ie->b[ib].chi[n + 1] = 0.;
    for (gg = 0; gg < NIE_NGL; gg++) {
      t = tau[n] + 0.5 * h * (ie->xg[gg] + 1.);
      at = afun(aparam, t);
      for (ib = 0; ib < nb; ib++) {
        struct ncdm_ie_bin * b = &(ie->b[ib]);
        b->chi[n + 1] += 0.5 * h * ie->wg[gg] * b->q / sqrt(b->q * b->q + at * at * b->M * b->M);
      }
    }
    for (ib = 0; ib < nb; ib++) ie->b[ib].chi[n + 1] += ie->b[ib].chi[n];
  }
  for (ib = 0; ib < nb; ib++) chimax = MAX(chimax, ie->b[ib].chi[N - 1]);

  /* SOE (as photon_ie) */
  class_call(photon_ie_soe_init(x0, 1.01 * k * chimax + 2. * x0, ds, eps, &(ie->soe), error_message),
             error_message, error_message);
  P = ie->P = ie->soe.P;
  class_alloc(ie->ax, P * sizeof(double), error_message);
  for (p = 0; p < P; p++) ie->ax[p] = ie->soe.a[p];
  class_alloc(ie->W, 6 * P * sizeof(double complex), error_message);
  class_alloc(ie->z_re, P * sizeof(double), error_message);
  class_alloc(ie->ework, P * sizeof(double complex), error_message);
  class_alloc(ie->Iwork, 8 * P * sizeof(double complex), error_message);
  for (p = 0; p < P; p++) ie->z_re[p] = -ie->ax[p] * k;
  class_alloc(ie->zinv, P * sizeof(double complex), error_message);
  for (p = 0; p < P; p++) ie->zinv[p] = 1. / ((I - ie->ax[p]) * k);
  for (l = 0; l <= 2; l++) {
    photon_ie_hankel_coeffs(l, qh);
    photon_ie_dop(qh, d1);
    photon_ie_dop(d1, d2);
    for (g = 0; g <= 1; g++) {
      qK = (g == 0) ? qh : ((newt == _TRUE_) ? d1 : d2);
      for (p = 0; p < P; p++) {
        double complex Wp = 0.;
        for (m = 1; m <= PIE_MMAX; m++) Wp += qK[m] * ie->soe.w[m * P + p];
        ie->W[(l * 2 + g) * P + p] = Wp;
      }
      for (m = 0; m <= NIE_NT; m++)
        ie->tc[l][g][m] = jtay[l][(g == 0) ? 0 : ((newt == _TRUE_) ? 1 : 2)][m];
    }
  }
  /* moments of the kernels over [0, u] (newest interval, part in the recent past) */
  for (l = 0; l <= 2; l++)
    for (g = 0; g <= 1; g++)
      for (m = 0; m < 4; m++) {
        double sm = 0., xp = pow(x0, m + 1.), chk = 0.;
        for (n = 0; n <= NIE_NT; n++) {
          ie->cU[l][g][m][n] = ie->tc[l][g][n] / (n + m + 1.);
          sm += ie->cU[l][g][m][n] * xp;
          xp *= x0;
        }
        ie->Ux0[l][g][m] = sm;
        for (n = 0; n < 24; n++) {   /* check against Gauss-Legendre with the kernel itself */
          double Kv[3][2], xx = 0.5 * x0 * (gm_x[n] + 1.);
          nie_kerval(ie, xx, Kv);
          chk += 0.5 * x0 * gm_w[n] * pow(xx, m) * Kv[l][g];
        }
        class_test(fabs(chk - sm) > 1.e-11 * MAX(1., fabs(sm)), error_message,
                   "ncdm_ie: kernel moment check failed (l=%d g=%d m=%d: %e vs %e)", l, g, m, sm, chk);
      }
  /* check: the separated kernel at x = 2 x0 against the kernel itself */
  {
    double Kv[3][2], x = 2. * x0;
    nie_kerval(ie, x, Kv);
    for (l = 0; l <= 2; l++)
      for (g = 0; g <= 1; g++) {
        double complex sK = 0.;
        for (p = 0; p < P; p++) sK += ie->W[(l * 2 + g) * P + p] * cexp((I - ie->ax[p]) * x);
        sum = Kv[l][g];
        class_test(fabs(creal(sK) - sum) > MAX(1.e-6, 100. * MAX(eps, nie_soe_trap_err(ds, 4))), error_message,
                   "ncdm_ie: SOE kernel check failed (l=%d g=%d: %e vs %e)", l, g, creal(sK), sum);
      }
  }

  antider(x0, newt, ie->Qx0);
  /* check: Int_{x0}^{X} x^n K dx by antiderivatives and by the SOE (X = x0 + 20) */
  {
    double QX[3][2][4], X = x0 + 20.;
    double complex I4a[4], I4b[4];
    antider(X, newt, QX);
    for (l = 0; l <= 2; l++)
      for (g = 0; g <= 1; g++) {
        for (m = 0; m < 4; m++) {
          double complex v = 0.;
          for (p = 0; p < P; p++) {
            In4(I - ie->ax[p], 1. / (I - ie->ax[p]), X, I4a);
            In4(I - ie->ax[p], 1. / (I - ie->ax[p]), x0, I4b);
            v += ie->W[(l * 2 + g) * P + p] * (I4a[m] - I4b[m]);
          }
          class_test(fabs(creal(v) - (QX[l][g][m] - ie->Qx0[l][g][m])) > MAX(1.e-6, 100. * MAX(eps, nie_soe_trap_err(ds, 4))) * MAX(1., fabs(creal(v))),
                     error_message, "ncdm_ie: antiderivative check failed (l=%d g=%d n=%d: %e vs %e)",
                     l, g, m, QX[l][g][m] - ie->Qx0[l][g][m], creal(v));
        }
      }
  }
  for (ib = 0; ib < nb; ib++) {
    struct ncdm_ie_bin * b = &(ie->b[ib]);
    class_calloc(b->A, 2 * P, sizeof(double complex), error_message);
    class_calloc(b->B, 2 * P, sizeof(double complex), error_message);
    class_calloc(b->sA, 2 * P, sizeof(double complex), error_message);
    class_calloc(b->Cf, 3 * P, sizeof(double complex), error_message);
    class_calloc(b->At, 2 * P, sizeof(double complex), error_message);
    class_calloc(b->sAt, 2 * P, sizeof(double complex), error_message);
    class_calloc(b->Ct, 3 * P, sizeof(double complex), error_message);
    memset(b->Rn, 0, sizeof(b->Rn));
    class_calloc(b->sB, 2 * P, sizeof(double complex), error_message);
    for (g = 0; g < 2; g++)
      for (m = 0; m <= NIE_NT; m++) b->Mf[g][m] = b->Ms[g][m] = 0.;
    b->jf = b->jm = 0;
    b->xshift = 0.;
    b->ssa = -1;
    b->ssa_tab = NULL;
    b->ssa_nt = 0;
  }
  ie->n_ssa = 0;
  return _SUCCESS_;
}

/** free the arrays of ncdm_ie_init, of the commits and of the SSA tables */
int ncdm_ie_free(struct ncdm_ie * ie) {
  int ib;
  for (ib = 0; ib < ie->nb; ib++) {
    free(ie->b[ib].chi); free(ie->b[ib].v); free(ie->b[ib].G); free(ie->b[ib].coef);
    free(ie->b[ib].A); free(ie->b[ib].B); free(ie->b[ib].sA); free(ie->b[ib].sB); free(ie->b[ib].Cf); free(ie->b[ib].At); free(ie->b[ib].sAt); free(ie->b[ib].Ct);
    if (ie->b[ib].ssa_tab != NULL) free(ie->b[ib].ssa_tab);
  }
  free(ie->b);
  free(ie->tau); free(ie->a);
  free(ie->W); free(ie->z_re); free(ie->ax); free(ie->ework); free(ie->Iwork); free(ie->zinv);
  photon_ie_soe_free(&(ie->soe));
  return _SUCCESS_;
}

/** initial multipoles Psi_0..3 of bin ib at tau_ini (for the initial-value term) */
int ncdm_ie_set_initial(struct ncdm_ie * ie, int ib, double * Psi) {
  int l;
  for (l = 0; l < 4; l++) ie->b[ib].Psi_ini[l] = Psi[l];
  return _SUCCESS_;
}

/** sources per unit chi of bin ib at a time where eps = ie->b[ib].eps (m1, m2) = (eta', h') or (phi', psi) */
void ncdm_ie_sources(struct ncdm_ie * ie, int ib, double m1, double m2, double * G0, double * G1) {
  struct ncdm_ie_bin * b = &(ie->b[ib]);
  double r = b->eps / b->q;
  if (ie->newt == _TRUE_) {
    *G0 = -m1 * r;
    *G1 = -r * ie->k * m2 * r;
  }
  else {
    *G0 = -m1 * r;
    *G1 = -0.5 * (m2 + 6. * m1) * r;
  }
}

/** Psi[3*ib + l] at the time of the last ncdm_ie_prepare, for the metric (m1, m2) at that time */
void ncdm_ie_moments(struct ncdm_ie * ie, double m1, double m2, double * Psi) {
  int ib, l;
  double G0, G1;
  for (ib = 0; ib < ie->nb; ib++) {
    struct ncdm_ie_bin * b = &(ie->b[ib]);
    ncdm_ie_sources(ie, ib, m1, m2, &G0, &G1);
    for (l = 0; l <= 2; l++)
      Psi[3 * ib + l] = b->Psi_hist[l] + b->HG[l][0] * G0 + b->HG[l][1] * G1;
  }
}

/* kernel K_l^g at x from J */
#define KER(J, l, g) ((g) == 0 ? (J)[l][0] : ((ie->newt == _TRUE_) ? (J)[l][1] : (J)[l][2]))

/** quantities derived from the committed history, for fast evaluations (end of each commit, after a restore):
    distant past: Cf[l*P+p] = sum_g c^lg_p (A + B)_gp (c^lg_p: W); recent past: Rn[l][j] = sum_g sum_m tc_lg[m+j] C(m+j, j) M_g[m],
    so that the recent past at delta = k [chi(tau) - chi_i] is sum_j Rn[l][j] delta^j */
static void ncdm_ie_derived(struct ncdm_ie * ie, struct ncdm_ie_bin * b) {
  int l, g, p, j, m, P = ie->P;
  double M[2][NIE_NT + 1];
  for (l = 0; l <= 2; l++)
    for (p = 0; p < P; p++)
      b->Cf[l * P + p] = ie->W[(l * 2) * P + p] * (b->A[p] + b->B[p])
        + ie->W[(l * 2 + 1) * P + p] * (b->A[P + p] + b->B[P + p]);
  for (l = 0; l <= 2; l++)
    for (p = 0; p < P; p++)
      b->Ct[l * P + p] = ie->W[(l * 2) * P + p] * b->At[p] + ie->W[(l * 2 + 1) * P + p] * b->At[P + p];
  for (g = 0; g < 2; g++)
    for (m = 0; m <= ie->nt; m++) M[g][m] = b->Mf[g][m] + b->Ms[g][m];
  for (l = 0; l <= 2; l++)
    for (j = 0; j <= ie->nt; j++) {
      double sm = 0.;
      for (g = 0; g < 2; g++)
        for (m = 0; m + j <= ie->nt; m++) sm += ie->tc[l][g][m + j] * ie->binom[m + j][j] * M[g][m];
      b->Rn[l][j] = sm;
    }
}

/** history Psi_l,hist(tau) (initial-value term, distant and recent past, known nodes of the newest interval) and
    the weights HG of G_g(tau) in the newest interval, for every bin: Psi_l(tau) = Psi_l,hist + HG_l^g G_g(tau) (see ncdm_ie.h; paper App. C) */
int ncdm_ie_prepare(struct ncdm_ie * ie, double tau, double a, ErrorMsg error_message) {
  int i = ie->n_known - 1, ib, l, g, p, j, n, m, npt, bb, gg, use_direct;
  double k = ie->k, x0 = ie->x0, chi, h, t, delta, y, s, w, x, dd, sc, hj;
  double spos[4], val[4], Lc[4][4], res[4][3][2];
  double complex e;

  if (i < 0) {
    /* before node 0 is committed: only at tau_ini, where Psi = Psi_ini */
    class_test(fabs(tau - ie->tau[0]) > 1.e-12 * tau, error_message,
               "ncdm_ie: evaluation at tau=%e before node 0 (%e) is committed", tau, ie->tau[0]);
    ie->tau_prep = tau;
    for (ib = 0; ib < ie->nb; ib++) {
      struct ncdm_ie_bin * b = &(ie->b[ib]);
      b->eps = sqrt(b->q * b->q + a * a * b->M * b->M);
      for (l = 0; l <= 2; l++) { b->Psi_hist[l] = b->Psi_ini[l]; b->HG[l][0] = b->HG[l][1] = 0.; }
    }
    return _SUCCESS_;
  }
  class_test(tau < ie->tau[i] * (1. - 1.e-12), error_message,
             "ncdm_ie: evaluation at tau=%e before the last committed node %e", tau, ie->tau[i]);
  /* same tau and history as the last call (ndf15 Jacobian, repeated evaluations): Psi_hist, HG unchanged */
  if ((tau == ie->tau_prep) && (ie->n_known == ie->prep_known) && (a == ie->a_prep)) {
    ie->n_cached++;
    return _SUCCESS_;
  }
  ie->tau_prep = tau;
  ie->prep_known = ie->n_known;
  ie->a_prep = a;
  ie->n_prep++;

  for (ib = 0; ib < ie->nb; ib++) {
    struct ncdm_ie_bin * b = &(ie->b[ib]);
    /* last node of this bin's history: the switch node tau* in the small-scale approximation */
    int i = (b->ssa >= 0) ? b->ssa : ie->n_known - 1;
    b->eps = sqrt(b->q * b->q + a * a * b->M * b->M);

    /* chi(tau): cubic Hermite (chi and q/eps at the nodes) on [tau_i, tau_{i+1}], or on the node interval that
       contains tau when tau lies beyond the next node */
    h = tau - ie->tau[i];
    if (h <= 0.) chi = b->chi[i];
    else if ((i + 1 < ie->N) && (tau <= ie->tau[i + 1])) {
      double dtau = ie->tau[i + 1] - ie->tau[i], u = h / dtau;
      chi = (2. * u * u * u - 3. * u * u + 1.) * b->chi[i] + (u * u * u - 2. * u * u + u) * dtau * b->v[i]
        + (-2. * u * u * u + 3. * u * u) * b->chi[i + 1] + (u * u * u - u * u) * dtau * b->v[i + 1];
    }
    else {
      /* tau beyond the next node (ndf15 step over several nodes): cubic Hermite in the node interval of tau */
      int jn = i + 1;
      double dtau, u;
      while ((jn + 1 < ie->N - 1) && (tau > ie->tau[jn + 1])) jn++;
      class_test(tau > ie->tau[ie->N - 1] * (1. + 1.e-12), error_message,
                 "ncdm_ie: evaluation at tau=%e beyond the last node %e", tau, ie->tau[ie->N - 1]);
      dtau = ie->tau[jn + 1] - ie->tau[jn]; u = (tau - ie->tau[jn]) / dtau;
      chi = (2. * u * u * u - 3. * u * u + 1.) * b->chi[jn] + (u * u * u - 2. * u * u + u) * dtau * b->v[jn]
        + (-2. * u * u * u + 3. * u * u) * b->chi[jn + 1] + (u * u * u - u * u) * dtau * b->v[jn + 1];
    }
    delta = k * (chi - b->chi[i]);
    b->ssa_X = delta;
    if (b->ssa >= 0) ie->n_ssa_ev++;

    /* initial-value term */
    y = k * chi;
    nie_initial(y, b->Psi_ini, b->Psi_hist);
    for (l = 0; l <= 2; l++) b->HG[l][0] = b->HG[l][1] = 0.;
    if (i == 0 && h <= 0.) continue;

    for (l = 0; l <= 2; l++)
      for (g = 0; g < 2; g++) res[0][l][g] = 0.;   /* res[0]: history (distant + recent past) */

    if (delta >= x0) {
      /* the whole committed history is at x >= delta >= x0: one accumulator sum (no recent past) */
      double complex ph = cos(delta) + I * sin(delta), s3[3] = {0., 0., 0.};
      double complex * Ct = b->Ct;
      int P = ie->P;
      if ((b->ssa >= 0) && (b->ssa_tab != NULL)) {
        /* bin after its SSA switch: cubic Hermite in ln delta of the tabulated accumulator sum */
        double uu = (log(delta) - log(x0)) / NIE_SSA_DU, t1, h00, h10, h01, h11;
        int jt = (int)uu;
        if (jt < 0) jt = 0;
        if (jt > b->ssa_nt - 2) jt = b->ssa_nt - 2;
        t1 = uu - jt;
        h00 = (1. + 2. * t1) * (1. - t1) * (1. - t1); h10 = t1 * (1. - t1) * (1. - t1) * NIE_SSA_DU;
        h01 = t1 * t1 * (3. - 2. * t1); h11 = t1 * t1 * (t1 - 1.) * NIE_SSA_DU;
        for (l = 0; l <= 2; l++) {
          double complex * T0 = &(b->ssa_tab[6 * jt + 2 * l]), * T1 = &(b->ssa_tab[6 * (jt + 1) + 2 * l]);
          s3[l] = h00 * T0[0] + h10 * T0[1] + h01 * T1[0] + h11 * T1[1];
        }
      }
      else {
        for (p = 0; p < P; p++) {
          double r = exp(ie->z_re[p] / k * delta);
          s3[0] += Ct[p] * r; s3[1] += Ct[P + p] * r; s3[2] += Ct[2 * P + p] * r;
        }
      }
      for (l = 0; l <= 2; l++) b->Psi_hist[l] += b->dlnf0 * creal(ph * s3[l]);
      ie->n_soe_all++;
      goto newest;
    }
    /* distant past: Re e^{i delta} sum_p Cf_p e^{-a_p delta} */
    {
      double complex ph = cos(delta) + I * sin(delta), s3[3] = {0., 0., 0.};
      double complex * Cf = b->Cf;
      int P = ie->P;
      for (p = 0; p < P; p++) {
        double r = exp(ie->z_re[p] / k * delta);
        s3[0] += Cf[p] * r; s3[1] += Cf[P + p] * r; s3[2] += Cf[2 * P + p] * r;
      }
      for (l = 0; l <= 2; l++) res[0][l][0] += creal(ph * s3[l]);
    }

    /* recent past of the committed history: the polynomial in delta, or (delta > x_T - x0) Gauss-Legendre with the kernel itself */
    use_direct = (delta > ie->xT - x0);
    if (use_direct) {
      ie->n_direct++;
      for (j = b->jf; j < i; j++) {
        dd = k * (b->chi[i] - b->chi[j + 1]);
        hj = b->chi[j + 1] - b->chi[j];
        sc = (j < b->jm) ? (x0 - dd) / k : hj;
        for (gg = 0; gg < NIE_NGL; gg++) {
          s = 0.5 * sc * (ie->xg[gg] + 1.);
          w = 0.5 * sc * ie->wg[gg];
          x = dd + delta + k * s;
          {
            double Kv[3][2];
            nie_kerval(ie, x, Kv);
            for (g = 0; g < 2; g++) {
              double *c = &(b->coef[(2 * j + g) * 4]);
              double G = ((c[3] * s + c[2]) * s + c[1]) * s + c[0];
              for (l = 0; l <= 2; l++) res[0][l][g] += w * G * Kv[l][g];
            }
          }
        }
      }
    }
    else {
      for (l = 0; l <= 2; l++) {
        double sm = b->Rn[l][ie->nt];
        for (n = ie->nt - 1; n >= 0; n--) sm = sm * delta + b->Rn[l][n];
        res[0][l][0] += sm;
      }
    }
    for (l = 0; l <= 2; l++)
      b->Psi_hist[l] += b->dlnf0 * (res[0][l][0] + res[0][l][1]);

  newest:
    /* newest interval [chi_i, chi]: cubic through nodes i-2..i and tau (paper App. B 2, Eq. B6; not in the SSA: ncdm_ie_ssa_add) */
    if ((h <= 0.) || (b->ssa >= 0)) continue;
    hj = chi - b->chi[i];
    npt = 0;
    for (n = MAX(0, i - 2); n <= i; n++) spos[npt++] = chi - b->chi[n];
    spos[npt++] = 0.;
    for (bb = 0; bb < npt; bb++) {
      for (m = 0; m < npt; m++) val[m] = (m == bb) ? 1. : 0.;
      fit_poly(npt, spos, val, Lc[bb]);
    }
    for (bb = 0; bb < npt; bb++)
      for (l = 0; l <= 2; l++)
        for (g = 0; g < 2; g++) res[bb][l][g] = 0.;
    sc = MIN(hj, x0 / k);
    {
      /* part in the recent past, s in [0, sc]: Int s^m K(k s) ds = k^{-m-1} I^lg_m(k sc), I^lg_m(u) = Int_0^u x^m K^g_l
         (paper Eq. B6; Taylor series; array U) */
      double U[3][2][4], kq[4], u = k * sc;
      if (hj >= x0 / k) {
        memcpy(U, ie->Ux0, sizeof(U));
      }
      else {
        double pw[NIE_NT + 5], term = 1.;
        int nmax = 0, mm;
        while ((nmax < NIE_NT) && (term > 1.e-18)) { term *= u / (nmax + 1.); nmax++; }
        nmax = MIN(NIE_NT, nmax + 2);
        pw[0] = u;
        for (n = 1; n <= nmax + 4; n++) pw[n] = pw[n - 1] * u;   /* pw[n] = u^{n+1} */
        for (l = 0; l <= 2; l++)
          for (g = 0; g < 2; g++)
            for (mm = 0; mm < 4; mm++) {
              double sm = 0.;
              const double * cu = ie->cU[l][g][mm];
              for (n = 0; n <= nmax; n++) sm += cu[n] * pw[n + mm];
              U[l][g][mm] = sm;
            }
      }
      kq[0] = 1. / k; kq[1] = kq[0] / k; kq[2] = kq[1] / k; kq[3] = kq[2] / k;
      for (bb = 0; bb < npt; bb++) {
        double Lk[4];
        for (m = 0; m < 4; m++) Lk[m] = Lc[bb][m] * kq[m];
        for (l = 0; l <= 2; l++)
          for (g = 0; g < 2; g++)
            res[bb][l][g] += Lk[0] * U[l][g][0] + Lk[1] * U[l][g][1] + Lk[2] * U[l][g][2] + Lk[3] * U[l][g][3];
      }
    }
    if (hj > sc) {
      /* part of the newest interval in the distant past, s in [x0/k, hj]: closed-form antiderivatives of x^n K */
      double Q1[3][2][4], kp[4];
      antider(k * hj, ie->newt, Q1);
      kp[0] = 1. / k; kp[1] = kp[0] / k; kp[2] = kp[1] / k; kp[3] = kp[2] / k;
      for (bb = 0; bb < npt; bb++)
        for (l = 0; l <= 2; l++)
          for (g = 0; g < 2; g++) {
            double v = 0.;
            for (m = 0; m < 4; m++) v += Lc[bb][m] * kp[m] * (Q1[l][g][m] - ie->Qx0[l][g][m]);
            res[bb][l][g] += v;
          }
    }
    for (l = 0; l <= 2; l++)
      for (g = 0; g < 2; g++) {
        for (bb = 0; bb < npt - 1; bb++)
          b->Psi_hist[l] += b->dlnf0 * res[bb][l][g] * b->G[2 * (MAX(0, i - 2) + bb) + g];
        b->HG[l][g] = b->dlnf0 * res[npt - 1][l][g];
      }
  }
  (void)t; (void)e;
  return _SUCCESS_;
}

/** node n reached with the metric (m1, m2) there: record the sources and update the history */
int ncdm_ie_commit(struct ncdm_ie * ie, int n, double m1, double m2, ErrorMsg error_message) {
  int ib, g, p, j, m, npt, last_full, added;
  double k = ie->k, x0 = ie->x0, h, delta, dd, sc, spos[4], val[4], Mold[NIE_NT + 1], dpow[NIE_NT + 1];
  double complex I1[4], I0[4], ef, v;
  int n0;

  class_test(n != ie->n_known, error_message, "ncdm_ie: commit of node %d but %d nodes known", n, ie->n_known);
  class_test(n >= ie->N, error_message, "ncdm_ie: node %d beyond the grid (%d nodes)", n, ie->N);
  if ((n == ie->s_known) && (ie->s_taken == _FALSE_)) ncdm_ie_snapshot(ie);

  for (ib = 0; ib < ie->nb; ib++) {
    struct ncdm_ie_bin * b = &(ie->b[ib]);
    if (b->ssa >= 0) continue;   /* after the SSA switch the history is not advanced */
    b->eps = sqrt(b->q * b->q + ie->a[n] * ie->a[n] * b->M * b->M);
    ncdm_ie_sources(ie, ib, m1, m2, &(b->G[2 * n]), &(b->G[2 * n + 1]));
    if (n == 0) continue;

    /* interval j = n-1: stencil n-3..n */
    j = n - 1;
    npt = 0;
    for (m = MAX(0, n - 3); m <= n; m++) spos[npt++] = b->chi[n] - b->chi[m];
    for (g = 0; g < 2; g++) {
      npt = 0;
      for (m = MAX(0, n - 3); m <= n; m++) val[npt++] = b->G[2 * m + g];
      fit_poly(npt, spos, val, &(b->coef[(2 * j + g) * 4]));
    }
    h = b->chi[n] - b->chi[n - 1];
    delta = k * h;

    /* accumulators (A, and At of the whole history) to the new reference chi_n; the new interval in At */
    ephase_all(ie, delta, ie->ework);
    In4_all(ie, h, ie->Iwork);
    for (p = 0; p < ie->P; p++) {
      ef = ie->ework[p];
      b->A[p] *= ef;
      b->A[ie->P + p] *= ef;
      for (g = 0; g < 2; g++) {
        double *c = &(b->coef[(2 * j + g) * 4]);
        double complex * I4 = &(ie->Iwork[4 * p]);
        b->At[g * ie->P + p] = b->At[g * ie->P + p] * ef + c[0] * I4[0] + c[1] * I4[1] + c[2] * I4[2] + c[3] * I4[3];
      }
    }
    /* moments of the intervals entirely in the recent past, shifted to the new reference */
    dpow[0] = 1.;
    for (m = 1; m <= ie->nt; m++) dpow[m] = dpow[m - 1] * delta;
    for (g = 0; g < 2; g++) {
      int nn, mm;
      for (nn = 0; nn <= ie->nt; nn++) Mold[nn] = b->Mf[g][nn];
      for (nn = 0; nn <= ie->nt; nn++) {
        double sm = 0.;
        for (mm = 0; mm <= nn; mm++) sm += ie->binom[nn][mm] * dpow[nn - mm] * Mold[mm];
        b->Mf[g][nn] = sm;
      }
    }
    /* the new interval */
    added = (delta <= x0);
    if (added)
      for (g = 0; g < 2; g++) add_moments0(b->Mf[g], ie->nt, &(b->coef[(2 * j + g) * 4]), h, k);
    last_full = added ? n - 1 : n - 2;
    while ((b->jm <= last_full) && (k * (b->chi[n] - b->chi[b->jm]) > x0)) {
      dd = k * (b->chi[n] - b->chi[b->jm + 1]);
      for (g = 0; g < 2; g++)
        add_moments(b->Mf[g], ie->nt, -1., &(b->coef[(2 * b->jm + g) * 4]), 0., b->chi[b->jm + 1] - b->chi[b->jm], dd, k);
      b->jm++;
    }
    if (!added) {
      class_test(b->jm != n - 1, error_message, "ncdm_ie: inconsistent near set (jm=%d, n=%d)", b->jm, n);
      b->jm = n;
      for (g = 0; g < 2; g++)
        for (m = 0; m <= NIE_NT; m++) b->Mf[g][m] = 0.;   /* no interval entirely in the recent past: drop round-off */
      b->xshift = 0.;
    }
    else {
      /* the round-off left by removed intervals does not belong to any interval and would be shifted out to
         large x, where the kernel polynomial is not valid: rebuild the moments from scratch whenever the
         accumulated shift exceeds 1 (amortised cost ~ the incremental update) */
      b->xshift += delta;
      if (b->xshift > 1.) {
        int jj;
        for (g = 0; g < 2; g++) {
          for (m = 0; m <= NIE_NT; m++) b->Mf[g][m] = 0.;
          for (jj = b->jm; jj < n; jj++)
            add_moments(b->Mf[g], ie->nt, 1., &(b->coef[(2 * jj + g) * 4]), 0., b->chi[jj + 1] - b->chi[jj], k * (b->chi[n] - b->chi[jj + 1]), k);
        }
        b->xshift = 0.;
      }
    }
    /* straddling intervals that are now entirely in the distant past: into the accumulators A */
    while ((b->jf < b->jm) && (k * (b->chi[n] - b->chi[b->jf + 1]) >= x0)) {
      j = b->jf;
      dd = k * (b->chi[n] - b->chi[j + 1]);
      In4_all(ie, b->chi[j + 1] - b->chi[j], ie->Iwork);
      ephase_all(ie, dd, ie->ework);
      for (p = 0; p < ie->P; p++) {
        double complex * I4 = &(ie->Iwork[4 * p]);
        ef = ie->ework[p];
        for (g = 0; g < 2; g++) {
          double *c = &(b->coef[(2 * j + g) * 4]);
          v = c[0] * I4[0] + c[1] * I4[1] + c[2] * I4[2] + c[3] * I4[3];
          b->A[g * ie->P + p] += v * ef;
        }
      }
      b->jf++;
    }
    /* straddling intervals: moments of their recent-past parts and their distant-past parts, from scratch */
    for (g = 0; g < 2; g++)
      for (m = 0; m <= NIE_NT; m++) b->Ms[g][m] = 0.;
    for (p = 0; p < 2 * ie->P; p++) b->B[p] = 0.;
    for (j = b->jf; j < b->jm; j++) {
      dd = k * (b->chi[n] - b->chi[j + 1]);
      sc = (x0 - dd) / k;
      h = b->chi[j + 1] - b->chi[j];
      for (g = 0; g < 2; g++) add_moments(b->Ms[g], ie->nt, 1., &(b->coef[(2 * j + g) * 4]), 0., sc, dd, k);
      In4_all(ie, h, ie->Iwork);
      In4_all(ie, sc, ie->Iwork + 4 * ie->P);
      ephase_all(ie, dd, ie->ework);
      for (p = 0; p < ie->P; p++) {
        for (n0 = 0; n0 < 4; n0++) { I1[n0] = ie->Iwork[4 * p + n0]; I0[n0] = ie->Iwork[4 * (ie->P + p) + n0]; }
        ef = ie->ework[p];
        for (g = 0; g < 2; g++) {
          double *c = &(b->coef[(2 * j + g) * 4]);
          v = c[0] * (I1[0] - I0[0]) + c[1] * (I1[1] - I0[1]) + c[2] * (I1[2] - I0[2]) + c[3] * (I1[3] - I0[3]);
          b->B[g * ie->P + p] += v * ef;
        }
      }
    }
  }
  for (ib = 0; ib < ie->nb; ib++) if (ie->b[ib].ssa < 0) ncdm_ie_derived(ie, &(ie->b[ib]));
  ie->n_known = n + 1;
  return _SUCCESS_;
}

/** snapshot of the history (before the outputs of an ndf15 step) */
/** copy the state of the bins before their SSA switch (the others do not change until a restore) */
static void ncdm_ie_snapshot(struct ncdm_ie * ie) {
  int ib;
  for (ib = 0; ib < ie->nb; ib++) {
    struct ncdm_ie_bin * b = &(ie->b[ib]);
    if (b->ssa >= 0) continue;
    memcpy(b->sA, b->A, 2 * ie->P * sizeof(double complex));
    memcpy(b->sB, b->B, 2 * ie->P * sizeof(double complex));
    memcpy(b->sAt, b->At, 2 * ie->P * sizeof(double complex));
    memcpy(b->sMf, b->Mf, sizeof(b->Mf));
    memcpy(b->sMs, b->Ms, sizeof(b->Ms));
    b->sxshift = b->xshift; b->sjf = b->jf; b->sjm = b->jm;
  }
  ie->s_taken = _TRUE_;
}

/** mark a snapshot point (start of an integrator step); the copy is made by the first commit after it, if any */
int ncdm_ie_save(struct ncdm_ie * ie) {
  ie->s_known = ie->n_known;
  ie->s_taken = _FALSE_;
  return _SUCCESS_;
}

/** back to the snapshot (the step is redone; nodes committed since are forgotten) */
int ncdm_ie_restore(struct ncdm_ie * ie) {
  int ib;
  if ((ie->s_known < 0) || (ie->s_known == ie->n_known)) return _SUCCESS_;
  ie->n_known = ie->s_known;
  ie->n_restore++;
  for (ib = 0; ib < ie->nb; ib++) {
    struct ncdm_ie_bin * b = &(ie->b[ib]);
    if ((b->ssa >= 0) && (b->ssa < ie->s_known)) continue;   /* switched to the SSA before the snapshot: unchanged */
    memcpy(b->A, b->sA, 2 * ie->P * sizeof(double complex));
    memcpy(b->B, b->sB, 2 * ie->P * sizeof(double complex));
    memcpy(b->At, b->sAt, 2 * ie->P * sizeof(double complex));
    memcpy(b->Mf, b->sMf, sizeof(b->Mf));
    memcpy(b->Ms, b->sMs, sizeof(b->Ms));
    b->xshift = b->sxshift; b->jf = b->sjf; b->jm = b->sjm;
    if (b->ssa >= ie->s_known) { b->ssa = -1; ie->n_ssa--; }   /* switched to the SSA inside the step that is redone */
    ncdm_ie_derived(ie, b);
  }
  return _SUCCESS_;
}

/* ------------------------------------------------------------------ */
/* small-scale approximation (SSA)                                     */
/* ------------------------------------------------------------------ */

static double nie_pi2_minus_si(double x) {
  /* pi/2 - Si(x) = Int_x^inf sin(y)/y dy (x >= 0), in the SSA antiderivatives J_0, J_2 (paper Sec. IV A), from CLASS's sine_integral */
  double si;
  ErrorMsg em;
  sine_integral(x, &si, em);
  return 0.5 * _PI_ - si;
}

/** Newtonian sources of bin b at scale factor a (r = eps/q): G0 = -phi' r, G1 = -k psi r^2 and
   dG1/dchi = r dG1/dtau = -k r (psi' r^2 + psi (r^2)') with psi' -> phi' (as the ur SSA), (r^2)' = 2 a^2 aH M^2/q^2 */
static void nie_ssa_src(struct ncdm_ie * ie, struct ncdm_ie_bin * b, double a, double aH, double phip, double psi,
                        double * G0, double * G1, double * G1p) {
  double r2 = 1. + a * a * b->M * b->M / (b->q * b->q), r = sqrt(r2), dr2 = 2. * a * a * aH * b->M * b->M / (b->q * b->q);
  *G0 = -phip * r;
  *G1 = -ie->k * psi * r2;
  *G1p = -ie->k * r * (phip * r2 + psi * dr2);
}

/** bin ib switches to the SSA at node n (its last committed node): store the sources and the gauge shift at tau*
    (metric in Newtonian variables; alpha = (h'+6eta')/(2k^2) in synchronous gauge, 0 in Newtonian gauge) */
int ncdm_ie_ssa_freeze(struct ncdm_ie * ie, int ib, int n, double aH, double phip, double psi, double alpha,
                       ErrorMsg error_message) {
  struct ncdm_ie_bin * b = &(ie->b[ib]);
  double a = ie->a[n], r = sqrt(1. + a * a * b->M * b->M / (b->q * b->q));
  class_test((n != ie->n_known - 1) || (b->ssa >= 0), error_message,
             "ncdm_ie: SSA switch of bin %d at node %d (known %d, ssa %d)", ib, n, ie->n_known, b->ssa);
  nie_ssa_src(ie, b, a, aH, phip, psi, &(b->ssa_G0), &(b->ssa_G1), &(b->ssa_G1p));
  b->ssa_c0 = aH * alpha * b->dlnf0;
  b->ssa_c1 = -r * ie->k * alpha * b->dlnf0 / 3.;
  b->ssa = n;
  ie->n_ssa++;
  /* table of the accumulator sum (the At accumulators no longer change) for delta = x0 ... k (chi_end - chi*) */
  {
    int P = ie->P, nt, j, p, l;
    double dmax = ie->k * (b->chi[ie->N - 1] - b->chi[n]);
    nt = (dmax > ie->x0) ? (int)ceil(log(dmax / ie->x0) / NIE_SSA_DU) + 2 : 2;
    if (nt > b->ssa_nt) {
      if (b->ssa_tab != NULL) free(b->ssa_tab);
      class_alloc(b->ssa_tab, 6 * nt * sizeof(double complex), error_message);
    }
    b->ssa_nt = nt;
    for (j = 0; j < nt; j++) {
      double dl = ie->x0 * exp(j * NIE_SSA_DU);
      double complex v[3] = {0., 0., 0.}, dv[3] = {0., 0., 0.};
      for (p = 0; p < P; p++) {
        double zz = ie->z_re[p] / ie->k * dl, r = exp(zz);
        for (l = 0; l <= 2; l++) { v[l] += b->Ct[l * P + p] * r; dv[l] += b->Ct[l * P + p] * (r * zz); }
      }
      for (l = 0; l <= 2; l++) { b->ssa_tab[6 * j + 2 * l] = v[l]; b->ssa_tab[6 * j + 2 * l + 1] = dv[l]; }
    }
  }
  return _SUCCESS_;
}

/** add Psi_late and the gauge-shift terms to Psi[3*ib+l] of the bins after their SSA switch (Psi holds Psi_early from
    ncdm_ie_prepare / ncdm_ie_moments), with the metric at tau (paper App. E). In the gauge of the run (S):
      Psi_S = Psi_S,early + FS[shift*] + Psi_N,late - shift,  shift = Delta_l = Psi^N_l - Psi^S_l = (aH alpha, -r k alpha/3) dlnf0 (l = 0, 1),
      FS[c0, c1]_l = sum_l' U_ll'(X) Delta*_l' = c0 j_l(X) + 3 c1 j_l'(X) (free streaming of the shift at tau*), X = k (chi - chi*),
      Psi_N,late,l = (d/k) [J_l(X) G0* - J_l(0) G0 + j_l(X) G1* - j_l(0) G1] + (d/k^2) [J_l(X) G1'* - J_l(0) G1']
      (boundary terms at tau* and local terms at tau),
    J_l(x) = -Int_x^inf j_l: J_0 = -(pi/2 - Si), J_1 = -j_0, J_2 = -(3/2) j_1 - (1/2)(pi/2 - Si); J_l(0) = -pi/2, -1, -pi/4
    (integration by parts in chi of the Newtonian-gauge source integral after tau*, as for massless neutrinos).
    Continuous at tau* (X = 0). */
void ncdm_ie_ssa_add(struct ncdm_ie * ie, double a, double aH, double phip, double psi, double alpha, double * Psi) {
  int ib, l;
  double k = ie->k, J[3][4], JX[3], pi2_si, G0, G1, G1p, c0, c1, r;
  const double J0[3] = {-0.5 * _PI_, -1., -0.25 * _PI_};
  const double j00[3] = {1., 0., 0.};
  for (ib = 0; ib < ie->nb; ib++) {
    struct ncdm_ie_bin * b = &(ie->b[ib]);
    double X = b->ssa_X, d = b->dlnf0;
    if (b->ssa < 0) continue;
    kernels_d(X, 1, J);
    pi2_si = nie_pi2_minus_si(X);
    JX[0] = -pi2_si; JX[1] = -J[0][0]; JX[2] = -1.5 * J[1][0] - 0.5 * pi2_si;
    nie_ssa_src(ie, b, a, aH, phip, psi, &G0, &G1, &G1p);
    r = sqrt(1. + a * a * b->M * b->M / (b->q * b->q));
    c0 = aH * alpha * d;
    c1 = -r * k * alpha * d / 3.;
    for (l = 0; l <= 2; l++)
      Psi[3 * ib + l] += d / k * (JX[l] * b->ssa_G0 - J0[l] * G0 + J[l][0] * b->ssa_G1 - j00[l] * G1)
        + d / (k * k) * (JX[l] * b->ssa_G1p - J0[l] * G1p)
        + b->ssa_c0 * J[l][0] + 3. * b->ssa_c1 * J[l][1];
    Psi[3 * ib] -= c0;
    Psi[3 * ib + 1] -= c1;
  }
}
