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

/** @file photon_ie.c
 *
 * Solver for the photon and massless-neutrino integral equations and their small-scale approximations
 * (see include/photon_ie.h).
 */
#include "photon_ie.h"
#include <pthread.h>
#include "trigonometric_integrals.h"

static void jser_init(void);

/* ------------------------------------------------------------------ */
/* kernel polynomials                                                  */
/* ------------------------------------------------------------------ */

/** q_m of j_l = Re h_l (paper Eq. kform, Table III), from the spherical Hankel function h_l = j_l + i y_l = e^{ix} sum_m q_m x^-m:
   q_{s+1} = (-i)^{l+1} i^s (l+s)! / [2^s s! (l-s)!] for s = 0..l, all other q_m = 0 (also used by ncdm_ie.c) */
void photon_ie_hankel_coeffs(int l, double complex * q) {
  int m, s;
  double complex pre = 1.0;
  double complex ipow = 1.0;
  double f;
  for (m = 0; m <= PIE_MMAX; m++) q[m] = 0.;
  for (m = 0; m < l + 1; m++) pre *= -I; /* (-i)^{l+1} */
  for (s = 0; s <= l; s++) {
    /* (l+s)!/(s!(l-s)! 2^s) */
    f = 1.;
    for (m = 0; m < 2 * s; m++) f *= (l - s + 1 + m);
    for (m = 1; m <= s; m++) f /= (2. * m);
    q[s + 1] = pre * ipow * f;
    ipow *= I;
  }
}

/** derivative operator d/dx [e^{ix} Q(u)] = e^{ix} [i Q(u) - u^2 Q'(u)], u = 1/x, Q(u) = sum_m q_m u^m:
   r_m = i q_m - (m-1) q_{m-1} are the q_m of the derivative of the kernel (also used by ncdm_ie.c) */
void photon_ie_dop(const double complex * q, double complex * r) {
  int m;
  r[0] = I * q[0];
  for (m = 1; m <= PIE_MMAX; m++) r[m] = I * q[m] - (m - 1) * q[m - 1];
}

/** sum of exponentials (paper Eq. 19, App. A) for x in [x0, xmax]: decay rates a_p = e^{s_p}, s_p = smin + p ds, and
    weights w_{m,p} = ds e^{m s_p}/(m-1)! of x^-m (range of s set by eps), and the q_m (Eq. kform, Table III) of the
    photon kernels j_2, j_2', R_2, j_2/x^2 and of the polarization kernels G_0, G_1, G_2 */
int photon_ie_soe_init(double x0, double xmax, double ds, double eps,
                       struct photon_ie_soe * soe, ErrorMsg error_message) {
  int p, m;
  double smin, smax, s, gam;
  double complex h0[PIE_MMAX + 1], h1[PIE_MMAX + 1], h2[PIE_MMAX + 1], h3[PIE_MMAX + 1], h4[PIE_MMAX + 1];
  double complex d1[PIE_MMAX + 1], d2[PIE_MMAX + 1];

  class_test(x0 <= 0. || xmax <= x0, error_message, "bad SOE range x0=%g xmax=%g", x0, xmax);
  class_test(ds <= 0. || eps <= 0. || eps >= 1., error_message, "bad SOE parameters ds=%g eps=%g", ds, eps);

  smin = log(eps / xmax) - 1.0;
  smax = log(log(1. / eps) / x0) + 1.0;
  soe->P = (int)ceil((smax - smin) / ds) + 1;
  soe->ds = ds;
  soe->smin = smin;
  soe->x0 = x0;
  class_alloc(soe->a, soe->P * sizeof(double), error_message);
  class_alloc(soe->w, (PIE_MMAX + 1) * soe->P * sizeof(double), error_message);
  for (p = 0; p < soe->P; p++) {
    s = smin + p * ds;
    soe->a[p] = exp(s);
    soe->w[p] = 0.;
    gam = 1.;
    for (m = 1; m <= PIE_MMAX; m++) {
      if (m > 1) gam *= (m - 1);
      soe->w[m * soe->P + p] = ds * exp(m * s) / gam;
    }
  }

  jser_init();
  photon_ie_hankel_coeffs(0, h0);
  photon_ie_hankel_coeffs(1, h1);
  photon_ie_hankel_coeffs(2, h2);
  photon_ie_hankel_coeffs(3, h3);
  photon_ie_hankel_coeffs(4, h4);
  photon_ie_dop(h2, d1);
  photon_ie_dop(d1, d2);
  for (m = 0; m <= PIE_MMAX; m++) {
    soe->qJ2[m] = h2[m];
    soe->qJ2P[m] = d1[m];
    soe->qR2[m] = -0.5 * (h2[m] + 3. * d2[m]);
    soe->qJ2X2[m] = (m >= 2) ? h2[m - 2] : 0.;
    soe->qG0[m] = h0[m] + h2[m];
    soe->qG1[m] = 0.6 * (h1[m] + h3[m]);
    soe->qG2[m] = 0.2 * h0[m] + 5. / 7. * h2[m] + 18. / 35. * h4[m];
  }
  return _SUCCESS_;
}

/** free the arrays of photon_ie_soe_init */
int photon_ie_soe_free(struct photon_ie_soe * soe) {
  free(soe->a);
  free(soe->w);
  return _SUCCESS_;
}

/* ------------------------------------------------------------------ */
/* kernels of the recent past (not separated)                         */
/* ------------------------------------------------------------------ */

#define PIE_XSER 1.0
#define PIE_NSER 9

/** series coefficient of j_l: j_l = sum_r c_r x^{l+2r} */
static double jser(int l, int r) {
  double c = 1.;
  int q;
  for (q = 1; q <= 2 * l + 1; q += 2) c /= q;      /* 1/(2l+1)!! */
  for (q = 1; q <= r; q++) c *= -0.5 / (q * (2. * l + 2. * q + 1.));
  return c;
}

/* table of jser(l, r), l = 0..4 (filled once) */
static double jser_tab[5][PIE_NSER];
static int jser_tab_ready = 0;
static pthread_once_t jser_once = PTHREAD_ONCE_INIT;

/** fill jser_tab (called once, through jser_init) */
static void jser_fill(void) {
  int l, r;
  for (l = 0; l <= 4; l++)
    for (r = 0; r < PIE_NSER; r++)
      jser_tab[l][r] = jser(l, r);
  jser_tab_ready = 1;
}
/** thread safe (CLASS v3 runs the k modes on a pthread pool, not OpenMP) */
static void jser_init(void) {
  pthread_once(&jser_once, jser_fill);
}

/** kernels of the recent past at x: j_2, j_2', R_2 = -(j_2 + 3 j_2'')/2 and j_2/x^2. s = sin x and c = cos x are
    supplied by the caller (from the node phases). Power series for x < PIE_XSER, closed forms above */
static void kernels_sc(double x, double s, double c, double * j2, double * j2p, double * R2, double * j2x2) {
  if (x < PIE_XSER) {
    double x2 = x * x, pw = 1., a, sj = 0., sjp = 0., sjpp = 0.;
    int r;
    for (r = 0; r < PIE_NSER; r++) {
      a = jser_tab[2][r];
      sj += a * pw;                               /* j2/x^2 */
      sjp += a * (2 * r + 2) * pw;                /* j2'/x  */
      sjpp += a * (2 * r + 2) * (2 * r + 1) * pw; /* j2''   */
      pw *= x2;
    }
    *j2x2 = sj;
    *j2 = sj * x2;
    *j2p = sjp * x;
    *R2 = -0.5 * (*j2 + 3. * sjpp);
  }
  else {
    double u = 1. / x, u2 = u * u, j1, jj2, jj2p, jj2pp;
    j1 = s * u2 - c * u;
    jj2 = (3. * u2 * u - u) * s - 3. * u2 * c;
    jj2p = j1 - 3. * u * jj2;
    jj2pp = -2. * u * jj2p - (1. - 6. * u2) * jj2;
    *j2 = jj2;
    *j2p = jj2p;
    *R2 = -0.5 * (jj2 + 3. * jj2pp);
    *j2x2 = jj2 * u2;
  }
}

/** polarization kernels of the recent past at x (only with do_G, i.e. for k_output_values): G_0: j_0 + j_2,
    G_1: (3/5)(j_1 + j_3), G_2: j_0/5 + (5/7) j_2 + (18/35) j_4. s = sin x, c = cos x as in kernels_sc */
static void kernelsG_sc(double x, double s, double c, double * kG0, double * kG1, double * kG2) {
  double j0, j1, j2, j3, j4;
  if (x < PIE_XSER) {
    double x2 = x * x, pw, v[5];
    int l, r;
    for (l = 0; l <= 4; l++) {
      v[l] = 0.;
      pw = pow(x, l);
      for (r = 0; r < PIE_NSER; r++) {
        v[l] += jser_tab[l][r] * pw;
        pw *= x2;
      }
    }
    j0 = v[0]; j1 = v[1]; j2 = v[2]; j3 = v[3]; j4 = v[4];
  }
  else {
    double u = 1. / x, u2 = u * u, u3 = u2 * u, u4 = u2 * u2, u5 = u4 * u;
    j0 = s * u;
    j1 = s * u2 - c * u;
    j2 = (3. * u3 - u) * s - 3. * u2 * c;
    j3 = (15. * u4 - 6. * u2) * s - (15. * u3 - u) * c;
    j4 = (105. * u5 - 45. * u3 + u) * s - (105. * u4 - 10. * u2) * c;
  }
  *kG0 = j0 + j2;
  *kG1 = 0.6 * (j1 + j3);
  *kG2 = 0.2 * j0 + 5. / 7. * j2 + 18. / 35. * j4;
}

/** public wrapper of kernels_sc (not called by CLASS, kept for testing) */
void photon_ie_kernels(double x, double * j2, double * j2p, double * R2, double * j2x2) {
  jser_init();
  kernels_sc(x, sin(x), cos(x), j2, j2p, R2, j2x2);
}

/** public wrapper of kernelsG_sc (not called by CLASS, kept for testing) */
void photon_ie_kernels_G(double x, double * kG0, double * kG1, double * kG2) {
  jser_init();
  kernelsG_sc(x, sin(x), cos(x), kG0, kG1, kG2);
}

/* ------------------------------------------------------------------ */
/* Kamionkowski weights                                                */
/* ------------------------------------------------------------------ */

/** W+ = e^{..}(A0-A1), W = e^{..} A1, A0 = 1-e^{-d}, A1 = [1-(1+d)e^{-d}]/d.
   Metric weights (no kappa' factor; e^{-kappa} exponential-linear, metric linear in tau):
   Mp = (A0-A1) h/d, M1 = A1 h/d  (-> h/2 for d -> 0). */
static void kweights(double d, double h, double * Ap, double * A1, double * Mp, double * M1) {
  if (d < 1.e-2) {
    double d2 = d * d;
    double a1d = 0.5 - d / 3. + d2 / 8. - d2 * d / 30. + d2 * d2 / 144.;
    double apd = 0.5 - d / 6. + d2 / 24. - d2 * d / 120. + d2 * d2 / 720.;
    *A1 = d * a1d;
    *Ap = d * apd;
    *M1 = h * a1d;
    *Mp = h * apd;
  }
  else {
    double em = exp(-d);
    double A0 = -expm1(-d);
    *A1 = (1. - (1. + d) * em) / d;
    *Ap = A0 - *A1;
    *M1 = *A1 * h / d;
    *Mp = *Ap * h / d;
  }
}

/* ------------------------------------------------------------------ */
/* workspace                                                           */
/* ------------------------------------------------------------------ */

int photon_ie_init(struct photon_ie * pie, struct photon_ie_soe * soe, double k,
                   int N, double * tau, double * K, int do_G, double dkappa_max,
                   ErrorMsg error_message) {
  int n;
  double dK;
  class_test(N < 2, error_message, "photon IE needs at least 2 nodes");
  pie->k = k;
  pie->N = N;
  pie->soe = soe;
  pie->P = soe->P;
  pie->do_G = do_G;
  pie->ng = (do_G == _TRUE_) ? PIE_NG : 2;
  pie->dkappa_max = dkappa_max;
  class_alloc(pie->tau, N * sizeof(double), error_message);
  class_alloc(pie->K, N * sizeof(double), error_message);
  class_alloc(pie->Wp_a, N * sizeof(double), error_message);
  class_alloc(pie->W_a, N * sizeof(double), error_message);
  class_alloc(pie->Wmp_a, N * sizeof(double), error_message);
  class_alloc(pie->Wm_a, N * sizeof(double), error_message);
  class_alloc(pie->sn, N * sizeof(double), error_message);
  class_alloc(pie->cs, N * sizeof(double), error_message);
  class_alloc(pie->A, N * sizeof(double), error_message);
  class_alloc(pie->B, N * sizeof(double), error_message);
  class_alloc(pie->M2, N * sizeof(double), error_message);
  class_alloc(pie->Mp, N * sizeof(double), error_message);
  class_alloc(pie->sig, N * sizeof(double), error_message);
  class_alloc(pie->Pi, N * sizeof(double), error_message);
  class_calloc(pie->G0, N, sizeof(double), error_message);
  class_calloc(pie->G1, N, sizeof(double), error_message);
  class_calloc(pie->G2, N, sizeof(double), error_message);
  class_calloc(pie->acc, PIE_NG * pie->P, sizeof(double complex), error_message);
  class_alloc(pie->decay, pie->P * sizeof(double), error_message);
  class_calloc(pie->b_acc, PIE_NG * pie->P, sizeof(double complex), error_message);
  class_calloc(pie->sig_used, N, sizeof(double), error_message);
  class_calloc(pie->ex, N, sizeof(double), error_message);
  class_alloc(pie->eax, pie->P * sizeof(double), error_message);
  pie->ex_i = -1;
  pie->b_ex_i = -1;
  pie->eax_x = -1.;
  for (n = 0; n < N; n++) {
    pie->tau[n] = tau[n];
    pie->K[n] = K[n];
    pie->sn[n] = sin(pie->k * tau[n]);
    pie->cs[n] = cos(pie->k * tau[n]);
    pie->A[n] = pie->B[n] = pie->M2[n] = pie->Mp[n] = 0.;
    pie->sig[n] = pie->Pi[n] = 0.;
  }
  for (n = 0; n < N - 1; n++) {
    class_test(tau[n + 1] <= tau[n], error_message, "photon IE nodes not increasing at %d: %e %e", n, tau[n], tau[n + 1]);
    dK = K[n] - K[n + 1];
    if (dK < 0.) dK = 0.;
    kweights(dK, tau[n + 1] - tau[n], &(pie->Wp_a[n]), &(pie->W_a[n]), &(pie->Wmp_a[n]), &(pie->Wm_a[n]));
  }
  pie->Wp_a[N - 1] = pie->W_a[N - 1] = pie->Wmp_a[N - 1] = pie->Wm_a[N - 1] = 0.;
  pie->n_src = 0;
  pie->n_known = 1;
  pie->far_next = 0;
  pie->h_cache = -1.;
  pie->last_m = 0;
  pie->n_far_entries = 0;
  pie->n_near_pairs = 0;
  pie->allow_extrap = _FALSE_;
  pie->n_avail = 0;
  pie->pc_lo = pie->pc_hi = 0;
  pie->sig_scale = 0.;
  pie->pc_steps = pie->pc_redo = pie->pc_forced = 0;
  pie->b_n_known = 0;
  pie->collisionless = _FALSE_;
  pie->init = NULL;
  pie->endpoint_corr = _FALSE_;
  pie->order3 = _FALSE_;
  pie->w3c_k = pie->w3c_m = pie->w3l_k = pie->w3l_m = pie->d3_k = pie->d3_m = NULL;
  pie->ssa_on = _FALSE_;
  pie->ssa_Dfar = pie->ssa_Dall = NULL;
  pie->ssa_near = NULL;
  pie->F_ini[0] = pie->F_ini[1] = pie->F_ini[2] = pie->F_ini[3] = 0.;
  photon_ie_commit(pie);
  return _SUCCESS_;
}

/** free the per-k arrays of photon_ie_init, photon_ie_set_order3 and the SSA */
int photon_ie_free(struct photon_ie * pie) {
  free(pie->tau); free(pie->K); free(pie->Wp_a); free(pie->W_a); free(pie->Wmp_a); free(pie->Wm_a);
  free(pie->sn); free(pie->cs); free(pie->A); free(pie->B); free(pie->M2); free(pie->Mp);
  free(pie->sig); free(pie->Pi); free(pie->G0); free(pie->G1); free(pie->G2);
  free(pie->acc); free(pie->decay); free(pie->b_acc); free(pie->sig_used); free(pie->ex); free(pie->eax);
  if (pie->init != NULL) free(pie->init);
  if (pie->w3c_k != NULL) { free(pie->w3c_k); free(pie->w3c_m); free(pie->w3l_k); free(pie->w3l_m); free(pie->d3_k); free(pie->d3_m); }
  if (pie->ssa_Dfar != NULL) { free(pie->ssa_Dfar); free(pie->ssa_Dall); }
  if (pie->ssa_near != NULL) free(pie->ssa_near);
  return _SUCCESS_;
}

/** photon sigma and Pi at node 0 (from the TCA), with G_0 = Pi/2, G_1 = 0, G_2 = Pi/10 there */
int photon_ie_set_initial(struct photon_ie * pie, double sig0, double Pi0) {
  pie->sig[0] = sig0;
  pie->Pi[0] = Pi0;
  pie->G0[0] = 0.5 * Pi0;
  pie->G1[0] = 0.;
  pie->G2[0] = 0.1 * Pi0;
  pie->n_known = 1;
  return _SUCCESS_;
}

/** spherical Bessel functions j_0..j_5 (series for small y, upward recurrence otherwise) */
static void sph_j05(double y, double * j) {
  int l, r;
  if (y < 2.) {
    double y2 = y * y, pw, c, t;
    for (l = 0; l <= 5; l++) {
      c = 1.;
      for (r = 1; r <= 2 * l + 1; r += 2) c /= r;
      pw = 1.;
      for (r = 0; r < l; r++) pw *= y;
      t = 0.;
      for (r = 0; r < 14; r++) {
        t += c * pw;
        c *= -0.5 / ((r + 1.) * (2. * l + 2. * r + 3.));
        pw *= y2;
      }
      j[l] = t;
    }
  }
  else {
    j[0] = sin(y) / y;
    j[1] = sin(y) / (y * y) - cos(y) / y;
    for (l = 1; l < 5; l++) j[l + 1] = (2. * l + 1.) / y * j[l] - j[l - 1];
  }
}

/** collisionless (ur) instance: no scattering (K must be 0 at all nodes), only
   the sigma accumulator group, initial-value term (free streaming of the initial multipoles
   F_l(tau_ini) (F0 = delta, F1 = 4 theta/(3k), F2 = 2 shear, F3; Newtonian
   gauge for F0, F1)) added at every node:
   init = (1/2) sum_l' U_2l'(y) F_l', with the free-streaming kernel U_ll' of paper Eq. 4 and y = k (tau - tau_ini),
   U20 = j2, U21 = (6/5) j1 - (9/5) j3, U22 = j0 - (10/7) j2 + (18/7) j4,
   U23 = -(9/5) j1 + (28/15) j3 - (10/3) j5 (paper Eq. 8). */
int photon_ie_set_collisionless(struct photon_ie * pie, double F0, double F1, double F2, double F3,
                                ErrorMsg error_message) {
  int n;
  double j[6], y;
  for (n = 0; n < pie->N; n++)
    class_test(pie->K[n] != 0., error_message, "collisionless IE needs K = 0 (node %d)", n);
  pie->collisionless = _TRUE_;
  pie->F_ini[0] = F0; pie->F_ini[1] = F1; pie->F_ini[2] = F2; pie->F_ini[3] = F3;
  pie->ng = 1;
  pie->do_G = _FALSE_;
  if (pie->init == NULL)
    class_alloc(pie->init, pie->N * sizeof(double), error_message);
  for (n = 0; n < pie->N; n++) {
    y = pie->k * (pie->tau[n] - pie->tau[0]);
    sph_j05(y, j);
    pie->init[n] = 0.5 * (F0 * j[2]
                          + F1 * (1.2 * j[1] - 1.8 * j[3])
                          + F2 * (j[0] - 10. / 7. * j[2] + 18. / 7. * j[4])
                          + F3 * (-1.8 * j[1] + 28. / 15. * j[3] - 10. / 3. * j[5]));
  }
  pie->sig[0] = pie->init[0];
  pie->Pi[0] = 0.;
  pie->n_known = 1;
  photon_ie_commit(pie);
  return _SUCCESS_;
}

/** kw3 weights of interval j for up to two np-point stencils st[0], st[1] (nst = 1 or 2), sharing the
   quadrature points:
   wk[a] = Int_{t_j}^{t_{j+1}} l_a(t') kappa'(t') e^{-(K(t')-K_{j+1})} dt',  wm[a] = same without kappa'.
   8-point Gauss-Legendre on sub-intervals with Delta K <= dK_sub (sub-intervals with
   K - K_{j+1} > 60 skipped) */
static void kw3_interval(struct photon_ie * pie, photon_ie_Kfun Kfun, void * param, double dK_sub,
                         int j, int nst, const int * st, int np, double ** wk, double ** wm) {
  static const double gx[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                                0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
  static const double gw[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                                0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
  double ta = pie->tau[j], tb = pie->tau[j + 1], Kb = pie->K[j + 1], dK = pie->K[j] - pie->K[j + 1];
  double ts[2][4], L, s0, s1, t, Kt, kd, w;
  int nsub, s, g, a, b, q;
  for (q = 0; q < nst; q++)
    for (a = 0; a < np; a++) { ts[q][a] = pie->tau[st[q] + a]; wk[q][a] = 0.; wm[q][a] = 0.; }
  nsub = (dK > dK_sub) ? (int)ceil(dK / dK_sub) : 1;
  for (s = nsub - 1; s >= 0; s--) {   /* from the upper end down */
    s0 = ta + (tb - ta) * s / nsub;
    s1 = ta + (tb - ta) * (s + 1) / nsub;
    if ((s < nsub - 1) && (Kfun(param, s1, &kd) - Kb > 60.)) break;
    for (g = 0; g < 8; g++) {
      t = 0.5 * (s0 + s1) + 0.5 * (s1 - s0) * gx[g];
      Kt = Kfun(param, t, &kd);
      w = 0.5 * (s1 - s0) * gw[g] * exp(-(Kt - Kb));
      for (q = 0; q < nst; q++)
        for (a = 0; a < np; a++) {
          L = w;
          for (b = 0; b < np; b++)
            if (b != a) L *= (t - ts[q][b]) / (ts[q][a] - ts[q][b]);
          wk[q][a] += kd * L;
          wm[q][a] += L;
        }
    }
  }
}

/** switch this instance to the kw3 quadrature (needs N >= 4; K and kappa' between the nodes from Kfun) */
int photon_ie_set_order3(struct photon_ie * pie, photon_ie_Kfun Kfun, void * param, double dK_sub,
                         ErrorMsg error_message) {
  int N = pie->N, j, n, st;
  double e;
  if (N < 5) return _SUCCESS_;
  class_alloc(pie->w3c_k, 4 * N * sizeof(double), error_message);
  class_alloc(pie->w3c_m, 4 * N * sizeof(double), error_message);
  class_alloc(pie->w3l_k, 4 * N * sizeof(double), error_message);
  class_alloc(pie->w3l_m, 4 * N * sizeof(double), error_message);
  for (j = 0; j <= N - 2; j++) {
    /* centered stencil (j <= N-3) and newest-interval stencil (j >= 2) of interval j */
    int stj[2], nst = 0;
    double * wk[2], * wm[2];
    if (j <= N - 3) { stj[nst] = MAX(0, j - 1); wk[nst] = pie->w3c_k + 4 * j; wm[nst] = pie->w3c_m + 4 * j; nst++; }
    if (j >= 2) { stj[nst] = j - 2; wk[nst] = pie->w3l_k + 4 * j; wm[nst] = pie->w3l_m + 4 * j; nst++; }
    kw3_interval(pie, Kfun, param, dK_sub, j, nst, stj, 4, wk, wm);
  }
  {
    int st0 = 0;
    double * wk[1], * wm[1];
    wk[0] = pie->w3s_k[0]; wm[0] = pie->w3s_m[0];
    kw3_interval(pie, Kfun, param, dK_sub, 0, 1, &st0, 2, wk, wm);
    wk[0] = pie->w3s_k[1]; wm[0] = pie->w3s_m[1];
    kw3_interval(pie, Kfun, param, dK_sub, 0, 1, &st0, 3, wk, wm);
    wk[0] = pie->w3s_k[2]; wm[0] = pie->w3s_m[2];
    kw3_interval(pie, Kfun, param, dK_sub, 1, 1, &st0, 3, wk, wm);
  }
  /* final node coefficients (paper Eq. B4): the intervals j whose centred stencil max(0, j-1)..+3 contains n
     (j = n-2..n+1, and j = 0 for n <= 3), relative to e^{K_i-K_n} */
  class_calloc(pie->d3_k, N, sizeof(double), error_message);
  class_calloc(pie->d3_m, N, sizeof(double), error_message);
  for (n = 0; n <= N - 5; n++) {
    for (j = MAX(0, n - 3); j <= n + 2; j++) {
      st = MAX(0, j - 1);
      if ((n < st) || (n > st + 3)) continue;
      e = exp(MIN(pie->K[n] - pie->K[j + 1], 700.));
      pie->d3_k[n] += e * pie->w3c_k[4 * j + n - st];
      pie->d3_m[n] += e * pie->w3c_m[4 * j + n - st];
    }
  }
  pie->order3 = _TRUE_;
  pie->endpoint_corr = _FALSE_;
  return _SUCCESS_;
}

/** record the Newtonian-gauge sources of node n: A = delta_g/4, B = theta_b/k, M2 = phi', Mp = k psi (S_r/2 of paper Table II) */
int photon_ie_set_source(struct photon_ie * pie, int n, double delta_g, double theta_b,
                         double phi_prime, double psi) {
  pie->A[n] = 0.25 * delta_g;
  pie->B[n] = theta_b / pie->k;
  pie->M2[n] = phi_prime;
  pie->Mp[n] = pie->k * psi;
  if (n + 1 > pie->n_src) pie->n_src = n + 1;
  return _SUCCESS_;
}

/** weight of node n for output i: kappa'-weighted (c) and metric (cm) (ex[n] = exp(K[i]-K[n]) must be up to date for n..i) */
static void node_coeffs3(struct photon_ie * pie, int n, int i, double * c, double * cm) {
  int j, st, np;
  double * wk, * wm, e;
  *c = 0.; *cm = 0.;
  for (j = MAX(0, n - 3); j <= MIN(i - 1, n + 2); j++) {
    if (i <= 2) {
      st = 0; np = i + 1;
      wk = pie->w3s_k[i - 1 + j]; wm = pie->w3s_m[i - 1 + j];
    }
    else if (j == i - 1) {
      st = j - 2; np = 4;
      wk = pie->w3l_k + 4 * j; wm = pie->w3l_m + 4 * j;
    }
    else {
      st = MAX(0, j - 1); np = 4;
      wk = pie->w3c_k + 4 * j; wm = pie->w3c_m + 4 * j;
    }
    if ((n < st) || (n >= st + np)) continue;
    e = pie->ex[j + 1];
    *c += e * wk[n - st];
    *cm += e * wm[n - st];
  }
}

/** weight of node n in output i (the C of paper Eq. 27): kappa'-weighted part c and metric part cm. Cubic weights:
    d3 times ex[n] once the weight is final (n <= i-4), else node_coeffs3. Linear weights (kweights): the two
    intervals that end and start at node n */
static void node_coeffs(struct photon_ie * pie, int n, int i, double * c, double * cm) {
  double e0 = 0., e1 = 0.;
  if (pie->order3 == _TRUE_) {
    if (n <= i - 4) { *c = pie->ex[n] * pie->d3_k[n]; *cm = pie->ex[n] * pie->d3_m[n]; }
    else node_coeffs3(pie, n, i, c, cm);
    return;
  }
  *c = 0.; *cm = 0.;
  if (n >= 1) {
    e0 = pie->ex[n];
    *c += e0 * pie->Wp_a[n - 1];
    *cm += e0 * pie->Wmp_a[n - 1];
  }
  if (n <= i - 1) {
    e1 = pie->ex[n + 1];
    *c += e1 * pie->W_a[n];
    *cm += e1 * pie->Wm_a[n];
  }
}

/** solve node i from the sources at nodes < i (paper Eqs. 27-30, 37, App. C). The steps are numbered in the body:
    0 optical-depth factors, 1 advance the accumulators, 2 nodes into the distant past, 3 recent past, 4 add the
    distant past, 5' massless neutrinos (explicit), 5 photons (newest node) */
int photon_ie_step(struct photon_ie * pie, int i, ErrorMsg error_message) {
  struct photon_ie_soe * soe = pie->soe;
  int P = pie->P, ng = pie->ng, p, g, m, n, n_ex, far_lag;
  double k = pie->k, h, dK, cr, sr, x, c, cm, s_, c_;
  double nsig = 0., nPi = 0., nG0 = 0., nG1 = 0., nG2 = 0.;
  double j2, j2p, R2, j2x2, kG0, kG1, kG2, wl;
  double sig0, Pi0, G00, G10, G20;
  double complex rot, Z[PIE_NG][PIE_MMAX + 1], Y, ph;

  class_test(i < 1 || i >= pie->N, error_message, "photon IE step %d out of range", i);
  class_test(pie->n_src < i, error_message, "photon IE step %d: sources only up to %d", i, pie->n_src);
  class_test(pie->n_known < i, error_message, "photon IE step %d: solution only up to %d", i, pie->n_known);

  /* 0. optical-depth factors ex[n] = exp(K[i]-K[n]) for n = far_next..i (i: output node) */
  /* (kw3: the stencils of node n reach back to interval n-3, i.e. ex[n-2]) */
  n_ex = (pie->order3 == _TRUE_) ? MAX(0, pie->far_next - 3) : pie->far_next;
  if (pie->ex_i == i - 1) {
    double f = exp(pie->K[i] - pie->K[i - 1]);
    for (n = n_ex; n <= i - 1; n++) {
      pie->ex[n] *= f;
      if (pie->ex[n] < 1.e-250) pie->ex[n] = 0.;
    }
  }
  else {
    for (n = n_ex; n <= i - 1; n++) {
      double d = pie->K[n] - pie->K[i];
      pie->ex[n] = (d < 575.) ? exp(-d) : 0.;
    }
  }
  pie->ex[i] = 1.;
  pie->ex_i = i;

  /* 1. accumulators (distant past): multiply by alpha_p(tau_f)/alpha_p(tau_{f-1}) = e^{-(K_{f-1}-K_f)} e^{(I - a_p) k h},
     h = tau_f - tau_{f-1}, I the imaginary unit, f = i the output node (paper Sec. III C, after Eq. 23) */
  if (pie->far_next > 0 && i >= 2) {
    h = pie->tau[i] - pie->tau[i - 1];
    dK = pie->K[i - 1] - pie->K[i];
    if (fabs(h - pie->h_cache) > 1.e-13 * h) {
      for (p = 0; p < P; p++) pie->decay[p] = exp(-soe->a[p] * pie->k * h);
      pie->h_cache = h;
    }
    cr = cos(pie->k * h); sr = sin(pie->k * h);
    rot = exp(-dK) * (cr + I * sr);
    for (g = 0; g < ng; g++) {
      double complex * acc = pie->acc + g * P;
      for (p = 0; p < P; p++) {
        acc[p] *= rot * pie->decay[p];
        if (fabs(creal(acc[p])) + fabs(cimag(acc[p])) < 1.e-250) acc[p] = 0.;
      }
    }
  }

  /* 2. drop negligible nodes / add the nodes with x >= x0, which have just entered the distant past, to the accumulators (their terms of paper Eq. 29) */
  /* (kw3: a node's coefficient is final, i.e. scales as e^{K_i}, once n <= i-4) */
  far_lag = (pie->order3 == _TRUE_) ? 4 : 2;
  while (pie->far_next <= i - far_lag) {
    n = pie->far_next;
    if (pie->K[n] - pie->K[i] > pie->dkappa_max) {
      pie->far_next++;
      continue;
    }
    x = pie->k * (pie->tau[i] - pie->tau[n]);
    if (x < soe->x0) break;
    node_coeffs(pie, n, i, &c, &cm);
    for (m = 0; m <= PIE_MMAX; m++) {
      Z[PIE_GSIG][m] = c * (pie->A[n] * soe->qJ2[m] + pie->B[n] * soe->qJ2P[m] - pie->Pi[n] / 8. * soe->qR2[m])
        + cm * (pie->M2[n] * soe->qJ2[m] + pie->Mp[n] * soe->qJ2P[m]);
      Z[PIE_GPI][m] = 9. * c * pie->Pi[n] * soe->qJ2X2[m];
      if (ng > 2) {
        Z[PIE_GG0][m] = 0.5 * c * pie->Pi[n] * soe->qG0[m];
        Z[PIE_GG1][m] = 0.5 * c * pie->Pi[n] * soe->qG1[m];
        Z[PIE_GG2][m] = 0.5 * c * pie->Pi[n] * soe->qG2[m];
      }
    }
    s_ = pie->sn[i] * pie->cs[n] - pie->cs[i] * pie->sn[n];
    c_ = pie->cs[i] * pie->cs[n] + pie->sn[i] * pie->sn[n];
    if (fabs(x - pie->eax_x) > 1.e-13 * x) {
      for (p = 0; p < P; p++) pie->eax[p] = exp(-soe->a[p] * x);
      pie->eax_x = x;
    }
    for (p = 0; p < P; p++) {
      ph = pie->eax[p] * (c_ + I * s_);
      for (g = 0; g < ng; g++) {
        Y = 0.;
        for (m = 1; m <= PIE_MMAX; m++) Y += soe->w[m * P + p] * Z[g][m];
        pie->acc[g * P + p] += Y * ph;
      }
    }
    pie->n_far_entries++;
    pie->far_next++;
  }

  /* 3. recent past: sum over the nodes far_next .. i-1 without separating the kernels */
  for (n = pie->far_next; n <= i - 1; n++) {
    node_coeffs(pie, n, i, &c, &cm);
    s_ = pie->sn[i] * pie->cs[n] - pie->cs[i] * pie->sn[n];
    c_ = pie->cs[i] * pie->cs[n] + pie->sn[i] * pie->sn[n];
    x = k * (pie->tau[i] - pie->tau[n]);
    kernels_sc(x, s_, c_, &j2, &j2p, &R2, &j2x2);
    nsig += c * (pie->A[n] * j2 + pie->B[n] * j2p - pie->Pi[n] / 8. * R2) + cm * (pie->M2[n] * j2 + pie->Mp[n] * j2p);
    nPi += 9. * c * pie->Pi[n] * j2x2;
    if (ng > 2) {
      kernelsG_sc(x, s_, c_, &kG0, &kG1, &kG2);
      nG0 += 0.5 * c * pie->Pi[n] * kG0;
      nG1 += 0.5 * c * pie->Pi[n] * kG1;
      nG2 += 0.5 * c * pie->Pi[n] * kG2;
    }
    pie->n_near_pairs++;
  }

  /* 4. add the distant past (paper Eq. 30) */
  sig0 = nsig; Pi0 = nPi; G00 = nG0; G10 = nG1; G20 = nG2;
  if (pie->n_far_entries > 0) {
    for (p = 0; p < P; p++) {
      sig0 += creal(pie->acc[PIE_GSIG * P + p]);
      Pi0 += creal(pie->acc[PIE_GPI * P + p]);
      if (ng > 2) {
        G00 += creal(pie->acc[PIE_GG0 * P + p]);
        G10 += creal(pie->acc[PIE_GG1 * P + p]);
        G20 += creal(pie->acc[PIE_GG2 * P + p]);
      }
    }
  }
  sig0 *= 2.;

  /* Euler-Maclaurin correction of the trapezoid rule at the upper end of the metric term:
     d/dtau' [e^{-kappa} Mp j2'(x)] -> -(2/15) k Mp at x -> 0; 2 * h^2/12 * (2/15) k Mp, with the Mp of
     node i-1 (no unknown at node i) and its e^{-Delta kappa}. Pi gets it only through 2 sigma in the solve below.
     NOT corrected: the kappa'-weighted terms (kappa' B j2', and the Pi integral, whose slope at x = 0 is
     ~ kappa' Pi'/15); their end errors carry a factor kappa' (tiny after decoupling; during recombination
     the weights are not trapezoid-like). Never active with kw3 (photon_ie_set_order3 sets endpoint_corr
     = _FALSE_: the local cubics remove the O(h^2) end error of every term). (The collisionless instance
     adds it below.) */
  if ((pie->endpoint_corr == _TRUE_) && (pie->collisionless == _FALSE_)) {
    h = pie->tau[i] - pie->tau[i - 1];
    sig0 += h * h * k * pie->Mp[i - 1] * pie->ex[i - 1] / 45.;
  }

  /* 5'. collisionless (massless neutrinos): explicit, since both kernels vanish at zero separation;
     initial-value term, and with the linear weights only the Euler-Maclaurin correction of the trapezoid
     rule at the upper end (x -> 0, where d/dtau' [Mp j2'(x)] = -(2/15) k Mp): + h^2/12 * (2/15) k Mp * 2 */
  if (pie->collisionless == _TRUE_) {
    h = pie->tau[i] - pie->tau[i - 1];
    pie->sig[i] = (sig0 + pie->init[i] + ((pie->order3 == _TRUE_) ? 0. : h * h * k * pie->Mp[i - 1] / 45.));
    pie->Pi[i] = 0.;
    if (i + 1 > pie->n_known) pie->n_known = i + 1;
    return _SUCCESS_;
  }

  /* 5. newest node i (paper Eq. 37, App. C): only Pi_i enters (R2(0) = -1/5, j2/x^2(0) = 1/15) */
  if (pie->order3 == _TRUE_)
    node_coeffs3(pie, i, i, &wl, &c);
  else
    wl = pie->Wp_a[i - 1];
  pie->Pi[i] = (2. * sig0 + Pi0) / (1. - 0.7 * wl);
  pie->sig[i] = sig0 + wl * pie->Pi[i] / 20.;
  if (ng > 2) {
    pie->G0[i] = G00 + 0.5 * wl * pie->Pi[i];
    pie->G1[i] = G10;
    pie->G2[i] = G20 + 0.1 * wl * pie->Pi[i];
  }
  if (i + 1 > pie->n_known) pie->n_known = i + 1;
  return _SUCCESS_;
}

/** cubic Lagrange interpolation on known nodes */
int photon_ie_interpolate(struct photon_ie * pie, double tau, double * sig, double * Pi,
                          double * G0, double * G1, double * G2, ErrorMsg error_message) {
  int nk = MAX(pie->n_known, pie->n_avail), m, st, np, a, b, idx[4];
  double L[4], t[4];
  double * tt = pie->tau;
  /* (slightly below the first node is allowed: perturbations_ie_alpha_dot evaluates the
     Einstein equations at tau_ini - 1e-6 tau_ini, where sigma is not used for alpha) */
  class_test(tau < tt[0] * (1. - 1.e-5) ||
             ((pie->allow_extrap == _FALSE_) && (tau > tt[nk - 1] * (1. + 1.e-12))), error_message,
             "photon IE: tau=%.10e outside known range [%.10e, %.10e] (k=%e)", tau, tt[0], tt[nk - 1], pie->k);
  m = pie->last_m;
  if (m > nk - 2) m = nk - 2;
  if (m < 0) m = 0;
  while (m > 0 && tt[m] > tau) m--;
  while (m < nk - 2 && tt[m + 1] < tau) m++;
  pie->last_m = m;
  np = (nk >= 4) ? 4 : nk;
  st = m - 1;
  if (st > nk - np) st = nk - np;
  if (st < 0) st = 0;
  for (a = 0; a < np; a++) idx[a] = st + a;
  for (a = 0; a < np; a++) t[a] = tt[idx[a]];
  for (a = 0; a < np; a++) {
    L[a] = 1.;
    for (b = 0; b < np; b++)
      if (b != a) L[a] *= (tau - t[b]) / (t[a] - t[b]);
  }
  *sig = 0.; *Pi = 0.;
  for (a = 0; a < np; a++) {
    *sig += L[a] * pie->sig[idx[a]];
    *Pi += L[a] * pie->Pi[idx[a]];
  }
  if (G0 != NULL) {
    *G0 = *G1 = *G2 = 0.;
    for (a = 0; a < np; a++) {
      *G0 += L[a] * pie->G0[idx[a]];
      *G1 += L[a] * pie->G1[idx[a]];
      *G2 += L[a] * pie->G2[idx[a]];
    }
  }
  return _SUCCESS_;
}

/* ------------------------------------------------------------------ */
/* coupling to ndf15, which steps past the nodes (paper App. D)        */
/* ------------------------------------------------------------------ */

/** accept the current state as the beginning of the next evolver step */
int photon_ie_commit(struct photon_ie * pie) {
  int n;
  for (n = pie->b_n_known; n < pie->n_known; n++)
    if (fabs(pie->sig[n]) > pie->sig_scale) pie->sig_scale = fabs(pie->sig[n]);
  pie->b_n_known = pie->n_known;
  pie->b_n_src = pie->n_src;
  pie->b_far_next = pie->far_next;
  pie->b_h_cache = pie->h_cache;
  pie->b_n_far_entries = pie->n_far_entries;
  pie->b_n_near_pairs = pie->n_near_pairs;
  memcpy(pie->b_acc, pie->acc, PIE_NG * pie->P * sizeof(double complex));
  pie->n_avail = pie->n_known;  /* values from a previous attempt beyond are discarded */
  pie->pc_lo = pie->pc_hi = pie->n_known;
  return _SUCCESS_;
}

/** before the output calls of an accepted step ending at tnew: record the sigma
   the evolver has used (from a previous attempt of the step, or extrapolated) at the nodes that this
   step will solve, i.e. nodes >= n_known with tau <= tnew */
int photon_ie_pc_begin(struct photon_ie * pie, double tnew, ErrorMsg error_message) {
  int n;
  double Pi;
  pie->pc_lo = pie->n_known;
  n = pie->n_known;
  while ((n < pie->N) && (pie->tau[n] <= tnew)) {
    class_call(photon_ie_interpolate(pie, pie->tau[n], &(pie->sig_used[n]), &Pi, NULL, NULL, NULL, error_message),
               error_message, error_message);
    n++;
  }
  pie->pc_hi = n;
  return _SUCCESS_;
}

/** after the output calls: max |sigma_new - sigma_used| over the checked nodes,
   relative to the running max |sigma| */
int photon_ie_pc_end(struct photon_ie * pie, double * err) {
  int n, hi = MIN(pie->pc_hi, pie->n_known);
  double d = 0., sc = pie->sig_scale;
  for (n = pie->pc_lo; n < hi; n++) {
    d = MAX(d, fabs(pie->sig[n] - pie->sig_used[n]));
    sc = MAX(sc, fabs(pie->sig[n]));
  }
  *err = (sc > 0.) ? d / sc : 0.;
  return _SUCCESS_;
}

/** discard the advance made during the current step; the solution obtained
   at the nodes is kept as the prediction for the next attempt */
int photon_ie_rollback(struct photon_ie * pie) {
  pie->n_avail = MAX(pie->n_known, pie->n_avail);
  pie->n_known = pie->b_n_known;
  pie->n_src = pie->b_n_src;
  pie->far_next = pie->b_far_next;
  pie->h_cache = pie->b_h_cache;
  pie->n_far_entries = pie->b_n_far_entries;
  pie->n_near_pairs = pie->b_n_near_pairs;
  memcpy(pie->acc, pie->b_acc, PIE_NG * pie->P * sizeof(double complex));
  /* the decay cache must be recomputed if h_cache was restored */
  pie->h_cache = -1.;
  pie->ex_i = -1;   /* ex refers to a node beyond the restored state: recompute */
  return _SUCCESS_;
}

/* ------------------------------------------------------------------ */
/* small-scale approximation (SSA, paper Sec. IV A, App. E): massless nu */
/* ------------------------------------------------------------------ */

static double ssa_pi2_minus_si(double x) {
  /* pi/2 - Si(x) = Int_x^inf sin(y)/y dy (x >= 0), in the SSA antiderivatives J_0, J_2 (paper Sec. IV A), from CLASS's sine_integral */
  double si;
  ErrorMsg em;
  sine_integral(x, &si, em);
  return 0.5 * _PI_ - si;
}

/** j_l and j_l' (l = 0, 1, 2) at x >= 0, with s = sin x, c = cos x */
static void ssa_jl(double x, double s, double c, double * j, double * jp) {
  int l, r;
  if (x < PIE_XSER) {
    double x2 = x * x, pw, xl[3] = {1., x, x2};
    for (l = 0; l <= 2; l++) {
      j[l] = 0.; jp[l] = 0.;
      double pm = 0.;                       /* x^{2r-2} */
      pw = 1.;                              /* x^{2r} */
      for (r = 0; r < PIE_NSER; r++) {
        j[l] += jser_tab[l][r] * pw * xl[l];
        /* d/dx x^{l+2r} = (l+2r) x^{l+2r-1} */
        if (l > 0) jp[l] += jser_tab[l][r] * (l + 2 * r) * pw * xl[l - 1];
        else if (r > 0) jp[l] += jser_tab[l][r] * (2 * r) * pm * x;
        pm = pw;
        pw *= x2;
      }
    }
  }
  else {
    double u = 1. / x, u2 = u * u;
    j[0] = s * u;
    j[1] = s * u2 - c * u;
    j[2] = (3. * u2 * u - u) * s - 3. * u2 * c;
    jp[0] = -j[1];
    jp[1] = j[0] - 2. * u * j[1];
    jp[2] = j[1] - 3. * u * j[2];
  }
}

/** J_l(0) = {-pi/2, -1, -pi/4}, which enter the local terms of Y_late (the terms at the current time) */
void photon_ie_ssa_local(double * J0) {
  J0[0] = -0.5 * _PI_;
  J0[1] = -1.;
  J0[2] = -0.25 * _PI_;
}

/** switch to the SSA at the last node ns = N-1 (tau*; sources must be recorded there): store the sums over the
   nodes that give Y_early, the contribution of the sources before tau* (the IE is not advanced any more) */
int photon_ie_ssa_freeze_ur(struct photon_ie * pie, ErrorMsg error_message) {
  struct photon_ie_soe * soe = pie->soe;
  int P = pie->P, ns = pie->N - 1, n, p, l, m;
  double x0 = soe->x0, W, xs, ap, e;
  double complex q[3][PIE_MMAX + 1], qd[3][PIE_MMAX + 1], Q[3], Qd[3], ph;
  double complex * Af, * Bf, * Aa, * Ba;

  class_test(pie->collisionless != _TRUE_ || pie->order3 != _TRUE_, error_message,
             "ur SSA needs the collisionless instance with kw3 weights");
  class_test(ns < 6, error_message, "ur SSA: history too short (%d nodes)", ns + 1);
  class_test(pie->n_src < ns + 1, error_message, "ur SSA: sources recorded only up to node %d < %d", pie->n_src - 1, ns);

  pie->ssa_ns = ns;
  pie->ssa_tau = pie->tau[ns];
  pie->ssa_phip = pie->M2[ns];
  pie->ssa_psi = pie->Mp[ns] / pie->k;

  /* kernel coefficients of j_l, j_l' (j_l = Re h_l) */
  for (l = 0; l <= 2; l++) {
    photon_ie_hankel_coeffs(l, q[l]);
    photon_ie_dop(q[l], qd[l]);
  }

  /* first node of the recent past at tau* */
  pie->ssa_nf = ns + 1;
  for (n = 0; n <= ns; n++)
    if (pie->k * (pie->tau[ns] - pie->tau[n]) < x0) { pie->ssa_nf = n; break; }

  class_calloc(Af, 4 * P, sizeof(double complex), error_message);
  Bf = Af + P; Aa = Af + 2 * P; Ba = Af + 3 * P;
  if (pie->ssa_near != NULL) free(pie->ssa_near);
  class_alloc(pie->ssa_near, 4 * (ns + 1 - pie->ssa_nf + 1) * sizeof(double), error_message);

  for (n = 0; n <= ns; n++) pie->ex[n] = 1.;   /* K = 0 */
  for (n = 0; n <= ns; n++) {
    double cm;
    if (n <= ns - 4) W = pie->d3_m[n];
    else { node_coeffs3(pie, n, ns, &e, &cm); W = cm; }
    xs = pie->k * (pie->tau[ns] - pie->tau[n]);
    if (n >= pie->ssa_nf) {
      double * v = pie->ssa_near + 4 * (n - pie->ssa_nf);
      v[0] = W * pie->M2[n]; v[1] = W * pie->Mp[n]; v[2] = sin(xs); v[3] = cos(xs);
    }
    for (p = 0; p < P; p++) {
      ap = soe->a[p] * xs;
      if (ap > 700.) continue;
      ph = exp(-ap) * (cos(xs) + I * sin(xs)) * W;
      Aa[p] += pie->M2[n] * ph;
      Ba[p] += pie->Mp[n] * ph;
      if (n < pie->ssa_nf) { Af[p] += pie->M2[n] * ph; Bf[p] += pie->Mp[n] * ph; }
    }
  }

  if (pie->ssa_Dfar == NULL) {
    class_alloc(pie->ssa_Dfar, 3 * P * sizeof(double complex), error_message);
    class_alloc(pie->ssa_Dall, 3 * P * sizeof(double complex), error_message);
  }
  for (p = 0; p < P; p++) {
    for (l = 0; l <= 2; l++) {
      Q[l] = 0.; Qd[l] = 0.;
      for (m = 1; m <= PIE_MMAX; m++) { Q[l] += soe->w[m * P + p] * q[l][m]; Qd[l] += soe->w[m * P + p] * qd[l][m]; }
      pie->ssa_Dfar[l * P + p] = 4. * (Af[p] * Q[l] + Bf[p] * Qd[l]);
      pie->ssa_Dall[l * P + p] = 4. * (Aa[p] * Q[l] + Ba[p] * Qd[l]);
    }
  }
  free(Af);
  pie->ssa_on = _TRUE_;
  return _SUCCESS_;
}

/** accumulator sum of Y_early after the switch, S_ch = sum_p e^{-a_p xr} D[ch*P+p] */
static void ssa_soe_sum(struct photon_ie * pie, const double complex * D, int nch, double xr, double complex * S) {
  int P = pie->P, p, ch;
  double complex Ex;
  for (ch = 0; ch < nch; ch++) S[ch] = 0.;
  for (p = 0; p < P; p++) {
    double ax = pie->soe->a[p] * xr;
    if (ax > 40.) break;             /* a_p increasing */
    Ex = exp(-ax);
    for (ch = 0; ch < nch; ch++) S[ch] += Ex * D[ch * P + p];
  }
}

/** F_l(tau), l = 0, 1, 2 (Newtonian-gauge F_0 = delta, F_1 = 4 theta/(3k), F_2 = 2 shear) WITHOUT the local terms
   - (8/k) J_l(0) phi'(tau) - 4 delta_l0 psi(tau) (J_l: the antiderivatives of paper Sec. IV A, photon_ie_ssa_local), added by the caller */
int photon_ie_ssa_eval_ur(struct photon_ie * pie, double tau, double * F) {
  struct photon_ie_soe * soe = pie->soe;
  int n, l;
  double k = pie->k, X = pie->k * (tau - pie->ssa_tau);
  double y, jy[6], sX, cX, j[3], jp[3], pi2_si, JX[3];
  double complex S[3], E;

  if (X < 0.) X = 0.;
  sX = sin(X); cX = cos(X);

  /* initial-value term: sum_l' U_ll'(y) F_l'(tau_ini), y = k (tau - tau_ini) (paper Eq. 4) */
  y = k * (tau - pie->tau[0]);
  sph_j05(y, jy);
  F[0] = pie->F_ini[0] * jy[0] - 3. * pie->F_ini[1] * jy[1] + 5. * pie->F_ini[2] * jy[2] - 7. * pie->F_ini[3] * jy[3];
  F[1] = pie->F_ini[0] * jy[1] + pie->F_ini[1] * (jy[0] - 2. * jy[2]) + pie->F_ini[2] * (-2. * jy[1] + 3. * jy[3])
    + pie->F_ini[3] * (3. * jy[2] - 4. * jy[4]);
  F[2] = pie->F_ini[0] * jy[2] + pie->F_ini[1] * (1.2 * jy[1] - 1.8 * jy[3])
    + pie->F_ini[2] * (jy[0] - 10. / 7. * jy[2] + 18. / 7. * jy[4])
    + pie->F_ini[3] * (-1.8 * jy[1] + 28. / 15. * jy[3] - 10. / 3. * jy[5]);

  /* Y_early: accumulator part (all nodes once X >= x0) */
  ssa_soe_sum(pie, (X >= soe->x0) ? pie->ssa_Dall : pie->ssa_Dfar, 3, X, S);
  E = cX + I * sX;
  for (l = 0; l <= 2; l++) F[l] += creal(E * S[l]);

  /* Y_early: nodes of the recent past at tau*, summed without separating the kernels while X < x0 */
  if (X < soe->x0) {
    for (n = pie->ssa_nf; n <= pie->ssa_ns; n++) {
      const double * v = pie->ssa_near + 4 * (n - pie->ssa_nf);
      double xs = k * (pie->ssa_tau - pie->tau[n]);
      ssa_jl(X + xs, sX * v[3] + cX * v[2], cX * v[3] - sX * v[2], j, jp);
      for (l = 0; l <= 2; l++) F[l] += 4. * (v[0] * j[l] + v[1] * jp[l]);
    }
  }

  /* Y_late: boundary terms at tau*, (8/k) J_l(X) phi'* + 4 j_l(X) psi* (the local terms are added by the caller) */
  ssa_jl(X, sX, cX, j, jp);
  pi2_si = ssa_pi2_minus_si(X);
  JX[0] = -pi2_si;
  JX[1] = -j[0];
  JX[2] = -1.5 * j[1] - 0.5 * pi2_si;
  for (l = 0; l <= 2; l++) F[l] += 8. / k * JX[l] * pie->ssa_phip + 4. * j[l] * pie->ssa_psi;
  return _SUCCESS_;
}

/* ------------------------------------------------------------------ */
/* photon SSA (kw3)                                                   */
/* ------------------------------------------------------------------ */

/** j_0..j_4, j_0..2', R_0..2, j_2/x^2, kG0..2 at x >= 0 (no 1/x singularities) */
static void ssag_kernels(double x, double * j, double * jp, double * R, double * j2x2, double * kG) {
  double jy[6];
  sph_j05(x, jy);
  j[0] = jy[0]; j[1] = jy[1]; j[2] = jy[2]; j[3] = jy[3]; j[4] = jy[4];
  jp[0] = -jy[1];
  jp[1] = (jy[0] - 2. * jy[2]) / 3.;
  jp[2] = (2. * jy[1] - 3. * jy[3]) / 5.;
  R[0] = -jy[2];
  R[1] = (2. * jy[1] - 3. * jy[3]) / 5.;
  R[2] = -0.2 * jy[0] + 2. / 7. * jy[2] - 18. / 35. * jy[4];
  *j2x2 = jy[0] / 15. + 2. / 21. * jy[2] + jy[4] / 35.;
  kG[0] = jy[0] + jy[2];
  kG[1] = 0.6 * (jy[1] + jy[3]);
  kG[2] = 0.2 * jy[0] + 5. / 7. * jy[2] + 18. / 35. * jy[4];
}

/** photon SSA switch at the last node ns = N-1 (tau*; sources recorded and sigma, Pi solved there): store the sums
   over the nodes that give the early parts (sources before tau*). Channels ch = 0..6: F_0, F_1, F_2 (= delta_g, 4 theta_g/(3k), 2 shear_g, Newtonian), the Pi-integral
   9 Int kappa' e^{-kappa} (j2/x^2) Pi, G_0, G_1, G_2, each relative to E = e^{-kappa(tau*, tau)}:
     F_l = 4 Int e^{-kappa}{[kappa' A + phi'] j_l + [kappa' B + k psi] j_l' - kappa' (Pi/8) R_l},
     R_0 = -j_2, R_1 = (2 j_1 - 3 j_3)/5, R_2 = -j_0/5 + 2 j_2/7 - 18 j_4/35 (= -(j_l + 3 j_l'')/2),
   with the kw3 node coefficients (kappa' and metric weights) of output node ns. */
int photon_ie_ssa_freeze_g(struct photon_ie * pie, ErrorMsg error_message) {
  struct photon_ie_soe * soe = pie->soe;
  int P = pie->P, ns = pie->N - 1, n, p, l, m, ch, nn;
  double x0 = soe->x0, xs, ap, c, cm, Sm, Sd, SP;
  double complex q[5][PIE_MMAX + 1], qd[3][PIE_MMAX + 1], poly[7][3][PIE_MMAX + 1], Q, ph;
  double complex * T;   /* T[(f*3 + type)*P + p], f = 0 distant past at tau*, 1 all nodes; type = m, d, Pi */
  double tw[3];

  class_test(pie->collisionless == _TRUE_ || pie->order3 != _TRUE_, error_message,
             "photon SSA needs the photon instance with kw3 weights");
  class_test(ns < 6, error_message, "photon SSA: history too short (%d nodes)", ns + 1);
  class_test(pie->n_src < ns + 1, error_message, "photon SSA: sources recorded only up to node %d < %d", pie->n_src - 1, ns);
  class_test(pie->n_known < ns + 1, error_message, "photon SSA: Pi known only up to node %d < %d", pie->n_known - 1, ns);

  pie->ssa_ns = ns;
  pie->ssa_tau = pie->tau[ns];

  /* kernel coefficients (kernel = Re[e^{ix} sum_m poly[m] x^{-m}]) per channel and source type */
  for (ch = 0; ch < 7; ch++) for (n = 0; n < 3; n++) for (m = 0; m <= PIE_MMAX; m++) poly[ch][n][m] = 0.;
  for (l = 0; l <= 4; l++) photon_ie_hankel_coeffs(l, q[l]);
  for (l = 0; l <= 2; l++) photon_ie_dop(q[l], qd[l]);
  for (m = 0; m <= PIE_MMAX; m++) {
    double complex R[3];
    R[0] = -q[2][m];
    R[1] = (2. * q[1][m] - 3. * q[3][m]) / 5.;
    R[2] = -0.2 * q[0][m] + 2. / 7. * q[2][m] - 18. / 35. * q[4][m];
    for (l = 0; l <= 2; l++) {
      poly[l][0][m] = 4. * q[l][m];
      poly[l][1][m] = 4. * qd[l][m];
      poly[l][2][m] = -0.5 * R[l];
    }
    poly[3][2][m] = 9. * (q[0][m] / 15. + 2. / 21. * q[2][m] + q[4][m] / 35.);
    poly[4][2][m] = 0.5 * (q[0][m] + q[2][m]);
    poly[5][2][m] = 0.5 * 0.6 * (q[1][m] + q[3][m]);
    poly[6][2][m] = 0.5 * (0.2 * q[0][m] + 5. / 7. * q[2][m] + 18. / 35. * q[4][m]);
  }

  /* first node of the recent past at tau* */
  pie->ssa_nf = ns + 1;
  for (n = 0; n <= ns; n++)
    if (pie->k * (pie->tau[ns] - pie->tau[n]) < x0) { pie->ssa_nf = n; break; }

  class_calloc(T, 6 * P, sizeof(double complex), error_message);
  if (pie->ssa_near != NULL) free(pie->ssa_near);
  class_calloc(pie->ssa_near, 5 * (ns + 1 - pie->ssa_nf + 1), sizeof(double), error_message);

  /* attenuation relative to tau*: ex[n] = e^{-(K_n - K_ns)} (node_coeffs3 uses ex[j+1]) */
  for (n = 0; n <= ns; n++) pie->ex[n] = exp(-MIN(pie->K[n] - pie->K[ns], 700.));
  pie->ex_i = -1;
  for (n = 0; n <= ns; n++) {
    if (pie->K[n] - pie->K[ns] > 60.) continue;
    if (n <= ns - 4) { c = pie->ex[n] * pie->d3_k[n]; cm = pie->ex[n] * pie->d3_m[n]; }
    else node_coeffs3(pie, n, ns, &c, &cm);
    Sm = c * pie->A[n] + cm * pie->M2[n];
    Sd = c * pie->B[n] + cm * pie->Mp[n];
    SP = c * pie->Pi[n];
    xs = pie->k * (pie->tau[ns] - pie->tau[n]);
    if (n >= pie->ssa_nf) {
      double * v = pie->ssa_near + 5 * (n - pie->ssa_nf);
      v[0] = Sm; v[1] = Sd; v[2] = SP; v[3] = sin(xs); v[4] = cos(xs);
    }
    tw[0] = Sm; tw[1] = Sd; tw[2] = SP;
    for (p = 0; p < P; p++) {
      ap = soe->a[p] * xs;
      if (ap > 700.) continue;
      ph = exp(-ap) * (cos(xs) + I * sin(xs));
      for (nn = 0; nn < 3; nn++) {
        T[(3 + nn) * P + p] += tw[nn] * ph;
        if (n < pie->ssa_nf) T[nn * P + p] += tw[nn] * ph;
      }
    }
  }

  if (pie->ssa_Dfar != NULL) { free(pie->ssa_Dfar); free(pie->ssa_Dall); }
  class_calloc(pie->ssa_Dfar, 7 * P, sizeof(double complex), error_message);
  class_calloc(pie->ssa_Dall, 7 * P, sizeof(double complex), error_message);
  for (p = 0; p < P; p++) {
    for (ch = 0; ch < 7; ch++) {
      for (nn = 0; nn < 3; nn++) {
        Q = 0.;
        for (m = 1; m <= PIE_MMAX; m++) Q += soe->w[m * P + p] * poly[ch][nn][m];
        pie->ssa_Dfar[ch * P + p] += T[nn * P + p] * Q;
        pie->ssa_Dall[ch * P + p] += T[(3 + nn) * P + p] * Q;
      }
    }
  }
  free(T);
  pie->ssa_s[0] = pie->ssa_s[1] = pie->ssa_s[2] = 0.;
  pie->ssa_on = _TRUE_;
  return _SUCCESS_;
}

/** photon SSA at tau >= tau*: F[0..6] = F_0, F_1, F_2 (F_l,early + boundary terms at tau*), Pi_early,
   G_0, G_1, G_2 (early parts), all including E = e^{-kappa(tau*, tau)}. The boundary terms are
   E [(4/k) J_l(X) s0* + (4/k) j_l(X) s1* + (4/k^2) J_l(X) s1d*] with pie->ssa_s[] = s0*, s1*, s1d*
   (J_l: the antiderivatives of paper Sec. IV A; s0, s1, s1d = S_0 with delta_g -> delta_Q, S_1, S_1' + kappa' S_1 of
   paper App. E, the last being the derivative with the visibility function). The local
   terms (the terms of Y_late at tau) are added by the caller. */
int photon_ie_ssa_eval_g(struct photon_ie * pie, double tau, double E, double * F) {
  struct photon_ie_soe * soe = pie->soe;
  int n, l, ch;
  double k = pie->k, X = pie->k * (tau - pie->ssa_tau);
  double sX, cX, j[5], jp[3], R[3], j2x2, kG[3], pi2_si, JX[3];
  double complex S[7], Ex;

  if (X < 0.) X = 0.;
  sX = sin(X); cX = cos(X);

  ssa_soe_sum(pie, (X >= soe->x0) ? pie->ssa_Dall : pie->ssa_Dfar, 7, X, S);
  Ex = cX + I * sX;
  for (ch = 0; ch < 7; ch++) F[ch] = creal(Ex * S[ch]);

  if (X < soe->x0) {
    for (n = pie->ssa_nf; n <= pie->ssa_ns; n++) {
      const double * v = pie->ssa_near + 5 * (n - pie->ssa_nf);
      ssag_kernels(X + k * (pie->ssa_tau - pie->tau[n]), j, jp, R, &j2x2, kG);
      for (l = 0; l <= 2; l++) F[l] += 4. * (v[0] * j[l] + v[1] * jp[l]) - 0.5 * v[2] * R[l];
      F[3] += 9. * v[2] * j2x2;
      for (l = 0; l <= 2; l++) F[4 + l] += 0.5 * v[2] * kG[l];
    }
  }

  /* Y_late: boundary terms at tau* */
  ssag_kernels(X, j, jp, R, &j2x2, kG);
  pi2_si = ssa_pi2_minus_si(X);
  JX[0] = -pi2_si;
  JX[1] = -j[0];
  JX[2] = -1.5 * j[1] - 0.5 * pi2_si;
  for (l = 0; l <= 2; l++)
    F[l] += 4. / k * JX[l] * pie->ssa_s[0] + 4. / k * j[l] * pie->ssa_s[1] + 4. / (k * k) * JX[l] * pie->ssa_s[2];

  for (ch = 0; ch < 7; ch++) F[ch] *= E;
  return _SUCCESS_;
}
