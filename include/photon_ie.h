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

/** @file photon_ie.h
 *
 * Integral-equation (IE) solver for the scalar photon quadrupoles
 * (Kamionkowski 2021, PRD 104, 063512), paper Eqs. 6 and 7:
 *
 *   sigma_g(tau) = 2 Int dtau' e^{-kappa(tau',tau)} { [kappa' delta_g/4 + phi'] j2(x)
 *                                                    + [kappa' theta_b/k + k psi] j2'(x)
 *                                                    - (kappa' Pi/8) R2(x) }
 *   Pi(tau)      = 2 sigma_g(tau) + 9 Int dtau' kappa' e^{-kappa(tau',tau)} [j2(x)/x^2] Pi(tau')
 *
 * x = k(tau-tau'), kappa(tau',tau) = Int_tau'^tau kappa' (paper Sec. II), R2 = -(j2 + 3 j2'')/2,
 * Pi = F2 + G0 + G2 = 2 sigma_g + G0 + G2; all sources in Newtonian gauge (sigma_g and Pi are gauge invariant).
 *
 * Conventions of the comments in photon_ie and ncdm_ie: a prime on kappa, phi, psi, eta, h, theta_b, alpha is
 * d/dtau (the paper's overdot; kappa' is the opacity, the paper's kappa-dot), a prime on j_l and on the kernels is
 * d/dx. Node indices in photon_ie: i is the output node (the paper's f) and n a history node (the paper's i);
 * t[n] = tau_n, and node 0 is the first node of the IE (the paper's tau_ini; tau_0 is today).
 * Optional polarization moments (for output):
 *   G0 = Int g (Pi/2)(j0+j2),  G1 = Int g (Pi/2)(3/5)(j1+j3),
 *   G2 = Int g (Pi/2)[(1/5)j0 + (5/7)j2 + (18/35)j4],   g = kappa' e^{-kappa}.
 *
 * Discretisation on nodes t[0] < ... < t[N-1] (paper Sec. III D 1, App. B), two quadratures (photon_ie_quad_order):
 *   1 (kw):  the linear weights of Kamionkowski (2021), App. B (integrand linear in kappa on each
 *            interval); metric terms with the same weights times dtau/dkappa; + endpoint correction.
 *   3 (kw3, default): the cubic weights. Source*kernel is replaced by the cubic Lagrange polynomial
 *            through 4 nodes (centred stencil j-1..j+2; the newest interval [t_{i-1},t_i] uses i-3..i),
 *            which is integrated against the visibility function kappa' e^{-kappa} (and e^{-kappa} for
 *            the metric terms); weights per mode by Gauss-Legendre (w3c_*, w3l_*, w3s_*).
 * Newest node (Sec. III E, App. C): the node t_i enters sigma_i only through Pi_i (j2(0)=j2'(0)=0,
 * R2(0)=-1/5, j2/x^2(0)=1/15), so for either quadrature Pi_i = (2 sigma_hist + Pi_hist)/(1 - 0.7 w),
 * with w the coefficient of the scattering sources at node t_i for output node i (kw: last-interval
 * weight; kw3: sum over the two stencils containing t_i, node_coeffs3). The solution therefore
 * advances without iteration: photon_ie_step(i) needs sources at nodes < i only.
 *
 * Distant and recent past (Sec. III C): the recent past (x < x0) is summed over the nodes without
 * separating the kernels; in the distant past (x >= x0) the kernels are separated with a sum of
 * exponentials (App. A),
 *   kernel(x) = Re[ e^{ix} sum_m q_m u^m ],  u = 1/x,
 *   u^m ~= sum_p w_{m,p} e^{-a_p x},
 * so that the whole distant past is carried by P complex accumulators, updated recursively from
 * node to node.
 */
#ifndef __PHOTON_IE__
#define __PHOTON_IE__

#include "common.h"
/* complex struct members: C99 double complex in the C files (photon_ie.c, ncdm_ie.c), std::complex<double>
   (same layout) where the header is read by C++ (CLASS v3 compiles perturbations.c as C++) */
#ifdef __cplusplus
#include <complex>
typedef std::complex<double> pie_cplx;
#else
#include <complex.h>
typedef double complex pie_cplx;
#endif

#define PIE_MMAX 5          /**< highest power of 1/x in the kernels */
#define PIE_NG 5            /**< number of accumulator groups: sigma, Pi, G0, G1, G2 */
#define PIE_GSIG 0
#define PIE_GPI 1
#define PIE_GG0 2
#define PIE_GG1 3
#define PIE_GG2 4

/** k-independent data: SOE exponents/weights and kernel polynomials */
struct photon_ie_soe {
  int P;                          /**< number of exponentials */
  double ds;                      /**< step Delta s in s = ln a_p (decay rates a_p = e^{s_p}, paper Eqs. 18, 19) */
  double smin;                    /**< first s */
  double * a;                     /**< exponents a_p (units of x) */
  double * w;                     /**< w[m*P+p], m=1..PIE_MMAX */
  double x0;                      /**< split between recent past (x < x0) and distant past (x >= x0) */
  /* kernel polynomials q[m], m=0..PIE_MMAX (complex) */
  pie_cplx qJ2[PIE_MMAX+1], qJ2P[PIE_MMAX+1], qR2[PIE_MMAX+1], qJ2X2[PIE_MMAX+1];
  pie_cplx qG0[PIE_MMAX+1], qG1[PIE_MMAX+1], qG2[PIE_MMAX+1];
};

/** per-k workspace */
struct photon_ie {
  double k;
  int N;                    /**< number of nodes */
  double * tau;             /**< node times */
  double * K;               /**< optical depth K_n = kappa(tau_n) from node to today (paper Sec. II; kappa(tau',tau) = K(tau') - K(tau)) */
  double * Wp_a;            /**< (A0-A1)(Delta kappa_j), interval j=[t_j,t_{j+1}] */
  double * W_a;             /**< A1(Delta kappa_j) */
  double * Wmp_a;           /**< metric weight (right node), (A0-A1) Delta tau/Delta kappa */
  double * Wm_a;            /**< metric weight (left node), A1 Delta tau/Delta kappa */
  double * sn, * cs;        /**< sin(k t_n), cos(k t_n) */
  double * A, * B, * M2, * Mp; /**< node sources: delta_g/4, theta_b/k, phi', k psi (Newtonian), i.e. S_r/2 of paper Table II (the factor 2 multiplies the sum) */
  double * sig, * Pi;       /**< solution on nodes */
  double * G0, * G1, * G2;  /**< optional polarization moments */
  int do_G;
  int n_src;                /**< sources recorded for nodes < n_src */
  int n_known;              /**< sigma, Pi known for nodes < n_known */
  int far_next;             /**< nodes < far_next are in the distant past (in the accumulators) or dropped */
  int near_first;           /**< (not used) */
  double dkappa_max;        /**< nodes more than this optical depth before the output node are dropped */
  int endpoint_corr;        /**< _TRUE_: Euler-Maclaurin correction of the metric (k psi j2') term at x -> 0 */
  int P;
  int ng;                   /**< number of active groups (2, or 5 with G) */
  pie_cplx * acc;     /**< accumulators acc[g*P+p] (distant past) */
  double * decay;           /**< cache e^{-a_p k h} */
  double h_cache;
  struct photon_ie_soe * soe;
  int last_m;               /**< closeby index for interpolation */
  long n_far_entries, n_near_pairs; /**< statistics */

  /* cached optical-depth factors and the exponentials of the last node that entered the distant past */
  double * ex;              /**< ex[n] = exp(K[i_last] - K[n]) for the nodes of the recent past (and the stencils reaching into it) */
  int ex_i;                 /**< output node i_last that ex refers to (-1: none) */
  double * eax;             /**< cache exp(-a_p x) for the last node that entered the distant past */
  double eax_x;             /**< x of the cached entry (-1: none) */
  int b_ex_i;               /**< committed ex_i */

  /* coupling to an evolver that steps past the nodes (ndf15, paper App. D): the IE variables beyond the solved
     nodes are predicted, and the step is redone if the solution at its nodes differs from the prediction */
  int allow_extrap;         /**< _TRUE_: tau beyond the known nodes is extrapolated (cubic) */
  int n_avail;              /**< nodes < n_avail hold a solution (beyond n_known: from a previous attempt of the step) */
  int b_n_known, b_n_src, b_far_next; /**< committed state (beginning of the evolver step) */
  double b_h_cache;
  long b_n_far_entries, b_n_near_pairs;
  pie_cplx * b_acc;
  double * sig_used;        /**< sigma used by the evolver at the nodes of the current step */
  int pc_lo, pc_hi;         /**< nodes pc_lo..pc_hi-1 checked at the end of the current step */
  double sig_scale;         /**< running max |sigma| on committed nodes */
  long pc_steps, pc_redo, pc_forced; /**< statistics */

  /* collisionless mode (massless neutrinos, ur_ie): K == 0, sigma group only, explicit (no unknown at the newest node),
     sigma_i = init_i + 2 Int [phi' j2 + k psi j2'] (+ h_{i-1}^2 k Mp_{i-1}/45 with the linear weights only) */
  int collisionless;        /**< _TRUE_: collisionless (ur) instance */
  double * init;            /**< initial-value term: free streaming of the initial multipoles F_0..F_3 at tau_ini, per node */
  double F_ini[4];          /**< the initial multipoles F_0..F_3 (Newtonian gauge for F_0, F_1) */

  /* small-scale approximation (SSA, paper Sec. IV A, App. E; ur: photon_ie_ssa_freeze_ur/eval_ur, photons: *_g; kw3 only).
     After the switch time tau* = tau[ssa_ns] the IE is no longer advanced, and Y = Y_early + Y_late. For ur,
     F_l(tau) = F_l,early(tau) + (8/k) J_l(X) phi'* + 4 j_l(X) psi* - (8/k) J_l(0) phi'(tau) - 4 j_l(0) psi(tau),
     X = k (tau - tau*), F_l,early = initial-value term + 4 Int_{tau_ini}^{tau*} [phi' j_l(x) + k psi j_l'(x)] (l = 0, 1, 2)
     (the sources before tau*, evaluated from the stored nodes), J_l(x) = -Int_x^inf j_l. The other terms are F_l,late:
     the boundary terms at tau* and the local terms at tau. photon_ie_ssa_eval_ur returns everything but the local terms.
     8/k = 4/k from the source phi' (Sec. IV A) + 4/k from the second-order term of the source k psi with psi' -> phi' (App. E). */
  int ssa_on;               /**< _TRUE_ once photon_ie_ssa_freeze_ur or _g was called */
  int ssa_ns;               /**< last node of the IE (tau* = tau[ssa_ns]) */
  int ssa_nf;               /**< nodes >= ssa_nf have x* = k (tau* - tau_n) < x0: recent past at tau*, summed over the nodes while X < x0 */
  double ssa_tau, ssa_phip, ssa_psi;  /**< tau*, phi'(tau*), psi(tau*) */
  double ssa_s[3];          /**< photon SSA: s0*, s1*, s1d* = S_0 (delta_g -> delta_Q), S_1, S_1' + kappa' S_1 of paper App. E, at tau* (set by the caller) */
  pie_cplx * ssa_Dfar, * ssa_Dall;  /**< [l*P+p]: accumulator sums of the nodes n < ssa_nf / of all nodes, at tau* */
  double * ssa_near;        /**< nodes of the recent past at tau*: [4*(n-nf)+0..3] = C M2, C Mp, sin x*, cos x*, with C the metric coefficient C_fi (paper Eq. 27) of node n for the output node ssa_ns (tau*) */

  /* cubic weights (kw3, photon_ie_quad_order = 3, paper App. B 1): source*kernel replaced by local cubic Lagrange
     polynomials in tau (stencil j-1..j+2 for interval j = [t_j, t_{j+1}]; j-2..j+1 for the newest interval), integrated
     against kappa' e^{-(K(t')-K_{j+1})} (w3*_k) and e^{-(K-K_{j+1})} (w3*_m) */
  int order3;               /**< _TRUE_: kw3 weights (no endpoint correction) */
  double * w3c_k, * w3c_m;  /**< centered stencil weights [4j+a], intervals j <= N-3 */
  double * w3l_k, * w3l_m;  /**< newest-interval stencil weights [4j+a], 2 <= j <= N-2 */
  double * d3_k, * d3_m;    /**< final coefficient of node n (output i >= n+4) relative to ex[n] = e^{K_i-K_n}: paper Eq. 28, D_n in the code's indices */
  double w3s_k[3][4], w3s_m[3][4]; /**< outputs i = 1 (interval 0, 2 points), i = 2 (intervals 0, 1, 3 points) */
};

/** optical depth K(tau) = kappa(tau) to today and kappa'(tau) = -dK/dtau, for the kw3 weights */
typedef double (*photon_ie_Kfun)(void * param, double tau, double * dkappa);

#ifdef __cplusplus
extern "C" {
#endif

  void photon_ie_hankel_coeffs(int l, pie_cplx * q);
  void photon_ie_dop(const pie_cplx * q, pie_cplx * r);

  int photon_ie_soe_init(double x0, double xmax, double ds, double eps,
                         struct photon_ie_soe * soe, ErrorMsg error_message);
  int photon_ie_soe_free(struct photon_ie_soe * soe);

  int photon_ie_init(struct photon_ie * pie, struct photon_ie_soe * soe, double k,
                     int N, double * tau, double * K, int do_G, double dkappa_max,
                     ErrorMsg error_message);
  int photon_ie_free(struct photon_ie * pie);

  int photon_ie_set_initial(struct photon_ie * pie, double sig0, double Pi0);
  int photon_ie_set_collisionless(struct photon_ie * pie, double F0, double F1, double F2, double F3,
                                  ErrorMsg error_message);
  int photon_ie_set_order3(struct photon_ie * pie, photon_ie_Kfun Kfun, void * param, double dK_sub,
                           ErrorMsg error_message);
  int photon_ie_set_source(struct photon_ie * pie, int n, double delta_g, double theta_b,
                           double phi_prime, double psi);
  int photon_ie_step(struct photon_ie * pie, int i, ErrorMsg error_message);
  int photon_ie_interpolate(struct photon_ie * pie, double tau, double * sig, double * Pi,
                            double * G0, double * G1, double * G2, ErrorMsg error_message);
  int photon_ie_commit(struct photon_ie * pie);
  int photon_ie_pc_begin(struct photon_ie * pie, double tnew, ErrorMsg error_message);
  int photon_ie_pc_end(struct photon_ie * pie, double * err);
  int photon_ie_rollback(struct photon_ie * pie);
  int photon_ie_ssa_freeze_ur(struct photon_ie * pie, ErrorMsg error_message);
  int photon_ie_ssa_eval_ur(struct photon_ie * pie, double tau, double * F);
  int photon_ie_ssa_freeze_g(struct photon_ie * pie, ErrorMsg error_message);
  int photon_ie_ssa_eval_g(struct photon_ie * pie, double tau, double E, double * F);
  void photon_ie_ssa_local(double * J0);
  void photon_ie_kernels(double x, double * j2, double * j2p, double * R2, double * j2x2);
  void photon_ie_kernels_G(double x, double * kG0, double * kG1, double * kG2);

#ifdef __cplusplus
}
#endif

#endif
