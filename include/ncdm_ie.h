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

/** @file ncdm_ie.h
 *
 * Integral-equation (IE) solver for massive neutrinos (ncdm), scalar modes, flat space, solved together with the ODEs
 * (no Boltzmann hierarchy for k > ncdm_ie_k_hier). For each momentum bin q:
 *
 *   Psi_l(tau) = sum_{l'<=3} U_ll'(k chi(tau_ini,tau)) Psi_l'(tau_ini)
 *              + dlnf0/dlnq Int dchi' [ G_0(chi') K_l^0(x) + G_1(chi') K_l^1(x) ],   x = k [chi(tau) - chi'],
 *
 * (paper Eqs. 9, 31), chi = Int q/eps dtau, l = 0, 1, 2, and the sources per unit chi
 * G_g = (eps/q) S_g / (dlnf0/dlnq) (paper Sec. III D 2, with the S_g of Table II):
 *   synchronous gauge: G_0 = -(eps/q) eta',  G_1 = -(eps/q) (h' + 6 eta')/2,  K^0 = j_l, K^1 = j_l''
 *   Newtonian gauge:   G_0 = -(eps/q) phi',  G_1 = -(eps/q)^2 k psi,          K^0 = j_l, K^1 = j_l'
 * U_ll' is the free-streaming kernel of paper Eq. 4: U_l0 = j_l, U_l1 = 3 j_l', U_l2 = (5/2)(3 j_l'' + j_l),
 * U_l3 = (7/2)(5 j_l''' + 3 j_l'). Primes as in photon_ie.h (d/dtau on eta, h, phi, psi; d/dx on j_l and the
 * kernels; G1' = dG_1/dchi as in paper App. E). Node indices as in the paper: i is the last committed node, j an
 * interval [chi_j, chi_{j+1}]. delta = k [chi(tau) - chi_i] = k Delta chi (paper App. B 2) is the distance of tau from
 * the last committed node in units of x (after an SSA switch at the last node tau*, the paper's X).
 *
 * Discretisation (paper Sec. III D 2, App. B 2): only the source G is interpolated, by a cubic in chi on each
 * interval between nodes (stencil: nodes j-2..j+1 for the interval [chi_j, chi_{j+1}]), and the kernel is integrated
 * against it analytically. So the node spacing follows the sources, not the kernel: h = c_t tau, independent of k
 * and the same for all momentum bins. The integral over the past has three pieces:
 *  - distant past (x >= x0): the separated kernel K = Re sum_p c_p e^{(i - a_p) x} (sum of exponentials, paper
 *    Eqs. 21, 33, as in photon_ie; code array W), interval integrals in closed form, P complex accumulators per source group;
 *  - recent past (x < x0): the kernel is replaced by its Taylor polynomial of degree NIE_NF in x (valid to
 *    x_T > x0). The recent past is then carried by the moments M_n = Int G x^n dchi' (integrals of the source
 *    weighted by powers of the distance from the last node), shifted binomially from node to node, so the cost of
 *    an evaluation does not depend on the number of nodes in the recent past. The moments are contracted with the
 *    kernel polynomials at each commit into a polynomial in delta (Rn), the accumulators into
 *    Cf = sum_g c^lg_p (A + B)_gp, so an evaluation costs P exponentials + a Horner sum. An evaluation x0 or more beyond the
 *    last node uses a single accumulator sum over the whole history (At: all of it is then in the distant past).
 *    Between x_T - x0 and x0 the recent past is summed by Gauss-Legendre with the kernel itself (no Taylor
 *    polynomial);
 *  - newest interval [chi_i, chi(tau)]: cubic through G at nodes i-2, i-1, i and at tau (unknown, depends on the
 *    metric at tau); ncdm_ie_prepare returns Psi_l = Psi_l,hist + HG_l^g G_g(tau), and the caller closes it with the
 *    Einstein equations by local iterations (Sec. III E, App. C). tau may lie several nodes beyond the last
 *    committed one (ndf15 steps); ncdm_ie_save/restore undo commits of a step that the evolver redoes (App. D).
 */
#ifndef __NCDM_IE__
#define __NCDM_IE__

#include "common.h"
#include "photon_ie.h"

#define NIE_NT 40           /**< degree of the Taylor coefficients tc (x <= x_T <= 6) */
#ifndef NIE_NF
#define NIE_NF 20           /**< degree of the moments of the recent past, i.e. of the Taylor polynomial of the kernels used
                                 there (its truncation error at x_T = 5 is well below the error of the sum of exponentials) */
#endif
#define NIE_SSA_DU 0.05     /**< ln-delta step of the table of the accumulator sum of a bin after its SSA switch */
#define NIE_NGL 10          /**< Gauss-Legendre points per node interval for chi at the nodes (ncdm_ie_init) and for the direct
                                 sums over the recent past (ncdm_ie_prepare) */

/** one momentum bin of one species */
struct ncdm_ie_bin {
  double q, M, dlnf0;       /**< momentum, mass (CLASS units: eps = sqrt(q^2 + a^2 M^2)), dlnf0/dlnq */
  double * chi;             /**< chi(tau_n) - chi(tau_ini) at the nodes */
  double * v;               /**< q/eps at the nodes */
  double * G;               /**< G[2n+g] at the nodes */
  double * coef;            /**< coef[(2j+g)*4+a]: G = sum_a coef s^a on interval j, s = chi_{j+1} - chi' */
  pie_cplx * A;       /**< accumulators [g*P+p] of the intervals j < jf (entirely in the distant past), referred to chi_ref = chi_i, the last committed node */
  pie_cplx * B;       /**< distant-past parts of the straddling intervals (those that cross x = x0), referred to chi_ref */
  double Mf[2][NIE_NT + 1]; /**< moments of the intervals j >= jm, entirely in the recent past (x = k(chi_ref - chi')) */
  double Ms[2][NIE_NT + 1]; /**< moments of the recent-past parts of the straddling intervals jf <= j < jm */
  int jf, jm;
  pie_cplx * Cf;      /**< Cf[l*P+p] = sum_g c^lg_p (A + B)_gp (c^lg_p: code W): the distant past of Psi_l is Re sum_p Cf e^{(i - a_p) delta} */
  pie_cplx * At;      /**< accumulators of the whole history [g*P+p] (used for delta >= x0) */
  pie_cplx * Ct;      /**< Ct[l*P+p] = sum_g c^lg_p At_gp */
  pie_cplx * sAt;
  double Rn[3][NIE_NT + 1]; /**< recent past of Psi_l as a polynomial in delta (moments shifted and contracted) */
  double xshift;            /**< shift of the moments since they were last rebuilt */
  /* snapshot (ncdm_ie_save / ncdm_ie_restore: ndf15 step redone) */
  pie_cplx * sA, * sB;
  double sMf[2][NIE_NT + 1], sMs[2][NIE_NT + 1], sxshift;
  int sjf, sjm;
  double Psi_ini[4];        /**< Psi_l(tau_ini), l = 0..3 */
  /* result of ncdm_ie_prepare: Psi_l(tau) = Psi_hist[l] + HG[l][0] G_0(tau) + HG[l][1] G_1(tau), with the sources G_g of
     paper Sec. III D 2 and HG[l][g] = (dln f0/dln q) W^lg_{i,tau} (paper Eq. B6). Paper App. C writes this term as
     H_lg S_g with H_lg = (eps/q) W^lg_{i,tau}: H_lg S_g = HG[l][g] G_g, but H_lg differs from HG[l][g] */
  double Psi_hist[3], HG[3][2];
  double eps;               /**< eps(tau) of the last ncdm_ie_prepare */
  /* small-scale approximation (paper Sec. IV A, App. E; switch in ncdm_ie_ssa_freeze): after the switch node ssa the
     history is no longer advanced. Psi_l = Psi_l,early + Psi_l,late: Psi_l,early, the sources before tau*, is the exact
     free streaming of the state at tau*; Psi_l,late, the sources after tau*, is integrated by parts in chi into
     boundary terms at tau* and local terms at tau (ncdm_ie_ssa_add) */
  int ssa;                  /**< node tau* of the switch (-1: full IE) */
  double ssa_G0, ssa_G1, ssa_G1p; /**< Newtonian sources at tau*: G0 = -phi' r, G1 = -k psi r^2, dG1/dchi (r = eps/q) */
  double ssa_c0, ssa_c1;    /**< gauge shift Delta_l* = Psi^N_l - Psi^S_l at tau* (paper App. E; l = 0, 1; zero in Newtonian gauge) */
  double ssa_X;             /**< k (chi(tau) - chi(tau*)) of the last ncdm_ie_prepare */
  pie_cplx * ssa_tab; /**< accumulator sum after the switch, s_l(delta) = sum_p Ct_lp e^{-a_p delta} (delta = X of paper App. E), and d s_l/d ln delta, tabulated on
                                 ln delta = ln x0 + j NIE_SSA_DU, [6*j + 2*l + (0: value, 1: derivative)] (NULL: no table) */
  int ssa_nt;               /**< table points */
};

/** per-k workspace */
struct ncdm_ie {
  double k;                 /**< wavenumber; kernel argument x = k Delta chi */
  double * ax;              /**< SOE exponents in units of x (soe.a) */
  int N;                    /**< nodes */
  double * tau, * a;        /**< node times, scale factor at the nodes */
  int nb;                   /**< bins (all species) */
  struct ncdm_ie_bin * b;
  int newt;                 /**< _TRUE_: Newtonian form (sources phi', psi), _FALSE_: synchronous (eta', h') */
  double x0, xT;
  struct photon_ie_soe soe;
  int P;
  pie_cplx * W;       /**< W[((l*2)+g)*P+p]: SOE coefficients c^lg_p = sum_m q_m w_{m,p} of K_l^g (paper Eqs. 21, 33) */
  double * z_re;            /**< -a_p k (real part of z_p = (i - a_p) k) */
  double tc[3][2][NIE_NT + 1]; /**< Taylor coefficients of K_l^g in x */
  int nt;                   /**< degree of the moments of the recent past and of the kernel polynomials contracted with them (NIE_NF) */
  double cU[3][2][4][NIE_NT + 1]; /**< tc[n] / (n + m + 1): I^lg_m(u) = Int_0^u x^m K dx = sum_n cU[m][n] u^{n+m+1} (paper Eq. B6) */
  double Ux0[3][2][4];      /**< I^lg_m(x0) = Int_0^x0 x^m K_l^g dx */
  double binom[NIE_NT + 1][NIE_NT + 1];
  double xg[NIE_NGL], wg[NIE_NGL];
  int n_known;              /**< nodes < n_known are committed */
  double tau_prep;          /**< tau of the last ncdm_ie_prepare */
  pie_cplx * ework;   /**< workspace [P] */
  pie_cplx * Iwork;   /**< workspace [8*P] */
  pie_cplx * zinv;    /**< 1/z_p */
  double Qx0[3][2][4];      /**< antiderivatives of x^n K_l^g at x0 */
  long n_prep, n_direct;    /**< statistics */
  int s_known;              /**< n_known of the snapshot (-1: none) */
  int s_taken;              /**< the snapshot of s_known has been copied (lazily, at the first commit after ncdm_ie_save) */
  long n_restore, n_cached, n_soe_all, n_ssa_ev;
  int prep_known;           /**< n_known at the last ncdm_ie_prepare */
  int n_ssa;                /**< bins in the small-scale approximation */
  double a_prep;
};

typedef double (*ncdm_ie_afun)(void * param, double tau);

#ifdef __cplusplus
extern "C" {
#endif

  int ncdm_ie_init(struct ncdm_ie * ie, double k, int N, double * tau, ncdm_ie_afun afun, void * aparam,
                   int nb, double * q, double * M, double * dlnf0, int newt,
                   double x0, double xT, double ds, double eps, ErrorMsg error_message);
  int ncdm_ie_free(struct ncdm_ie * ie);
  int ncdm_ie_set_initial(struct ncdm_ie * ie, int ib, double * Psi);
  int ncdm_ie_prepare(struct ncdm_ie * ie, double tau, double a, ErrorMsg error_message);
  void ncdm_ie_sources(struct ncdm_ie * ie, int ib, double m1, double m2, double * G0, double * G1);
  void ncdm_ie_moments(struct ncdm_ie * ie, double m1, double m2, double * Psi);
  int ncdm_ie_commit(struct ncdm_ie * ie, int n, double m1, double m2, ErrorMsg error_message);
  void ncdm_ie_kernels(double x, double J[3][4]);
  int ncdm_ie_save(struct ncdm_ie * ie);
  int ncdm_ie_restore(struct ncdm_ie * ie);
  int ncdm_ie_ssa_freeze(struct ncdm_ie * ie, int ib, int n, double aH, double phip, double psi, double alpha,
                         ErrorMsg error_message);
  void ncdm_ie_ssa_add(struct ncdm_ie * ie, double a, double aH, double phip, double psi, double alpha, double * Psi);

#ifdef __cplusplus
}
#endif

#endif
