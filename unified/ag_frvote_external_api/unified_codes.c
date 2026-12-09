/*
 * noize.c -- one-point AG-code FR-VOTE for supported plane curves over
 * GF(2^m)
 *
 *   * one-point codes at a rational place at infinity: the basis of L(MP) is
 * built from the NEWTON POLYGON (monomials x^i y^j = lattice points; no local
 * expansions, no linear algebra), certified by Riemann-Roch at run time; if
 * that does not apply (edge of lattice length > 1, ...) it falls back to exact
 * Laurent-series fallback disabled; automatic choice of the
 * best place
 *   * multi-point codes  D = sum m_Q Q  (Galois orbits of places, no field
 * extension needed)
 *   * decoders on the same syndromes:  FR (basic, adaptive locator extraction),
 * BMS (Sakata), VOTE (BMS + Feng-Rao majority voting, t <= (M-2g+1)/2)
 * [one-point], BASIC (kernel of S(h_a f_b), t <= (deg G - 3g + 1)/2)
 * [multi-point]
 *
 * Build: cc -O2 -fopenmp -std=gnu11 -o bbgs_decode bbgs_decode.c    (-fopenmp
 * optional) Run:   ./bbgs_decode --help
 */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <errno.h>
#include <ctype.h>

typedef uint16_t fe;

/* EXTENSION_POINT: algorithmic/memory capacities. Raising m alone is not
 * sufficient; audit these limits against genus, point count and M first. */
#define MAXB 400000      /* max number of basis functions (M+1)          */
#define MAXT 3000        /* max number of errors                         */
#define MAXGEN 100       /* max generators of the ideal E                */
#define MAXGENUS 1310006 /* max genus handled by the voting part         */
#define SGMAX (MAXB + MAXGENUS + 64)
#define MAXTERM 64 /* EXTENSION_POINT: sparse curve term capacity   */
#define MAXEDGE 32 /* EXTENSION_POINT: Newton polygon edge capacity */
#define MAXORB 128 /* EXTENSION_POINT: place/orbit capacity          */

static double now(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* ================= GF(2^m), supported m <= 12 =================
 * EXTENSION_POINT: increase this bound only after auditing field tables,
 * point enumeration, integer widths, and memory limits. */
static int FM, FS, FO;
static unsigned FPOLY;
static fe *gexp, *glog;

static int gf_init(int m, unsigned poly) {
  FM = m;
  FS = 1 << m;
  FO = FS - 1;
  FPOLY = poly;
  free(gexp);
  free(glog);
  gexp = malloc(sizeof(fe) * (2 * FO + 4));
  glog = malloc(sizeof(fe) * FS);
  unsigned x = 1;
  for (int i = 0; i < FO; ++i) {
    if (i > 0 && x == 1)
      return -1;
    gexp[i] = (fe)x;
    glog[x] = (fe)i;
    x <<= 1;
    if (x & (unsigned)FS)
      x ^= poly;
  }
  if (x != 1)
    return -1;
  for (int i = FO; i < 2 * FO + 4; ++i)
    gexp[i] = gexp[i - FO];
  glog[0] = 0;
  return 0;
}
static inline fe mul(fe a, fe b) {
  return (a && b) ? gexp[glog[a] + glog[b]] : 0;
}
#define COMMON_FN_inv
#include "../common/common_a.h"
static fe gpow(fe a, long long n) {
  if (n == 0)
    return 1;
  if (!a)
    return 0;
  long long e = n % FO;
  if (e < 0)
    e += FO;
  return gexp[(int)(((long long)glog[a] * e) % FO)];
}

/* ================= curve ================= */
static int T, TX[MAXTERM], TY[MAXTERM];
static fe TC[MAXTERM];
static int dx_deg;
/* Nonzero only for the built-in Hermitian family. */
static int hermitian_q = 0;
#define COMMON_FN_coef_at
#include "../common/common_a.h"
#define COMMON_FN_gcdi
#include "../common/common_a.h"
#define COMMON_FN_egcd
#include "../common/common_a.h"
static long long cross(int ax, int ay, int bx, int by, int cx, int cy) {
  return (long long)(bx - ax) * (cy - ay) - (long long)(by - ay) * (cx - ax);
}
#define COMMON_FN_hull
#include "../common/common_a.h"

/* trial mode: used by the curve normaliser to probe a model without exiting */
static int g_trial = 0, g_trial_fail = 0;

typedef struct {
  int vx, vy, ex, ey, len, wx, wy, a, b, w0, inf;
} Edge;
static Edge ed[MAXEDGE];
static int ne;

static int
build_edges(void) /* returns interior lattice points = genus (nondegenerate) */
{
  int hx[2 * MAXTERM], hy[2 * MAXTERM];
  int h = hull(hx, hy);
  if (h < 3) {
    if (g_trial) {
      g_trial_fail = 1;
      return 0;
    }
    fprintf(stderr, "Newton polygon is degenerate\n");
    exit(1);
  }
  ne = h;
  long long A2 = 0;
  int B = 0;
  for (int k = 0; k < h; k++) {
    int k2 = (k + 1) % h;
    int dx = hx[k2] - hx[k], dy = hy[k2] - hy[k];
    int g = gcdi(dx, dy);
    Edge *e = &ed[k];
    e->vx = hx[k];
    e->vy = hy[k];
    e->len = g;
    e->ex = dx / g;
    e->ey = dy / g;
    e->wx = -e->ey;
    e->wy = e->ex;
    e->inf = (e->wx < 0 || e->wy < 0);
    int x, y;
    egcd(e->wx, e->wy, &x, &y);
    e->a = x;
    e->b = y;
    if (e->wx * e->a + e->wy * e->b != 1) {
      e->a = -e->a;
      e->b = -e->b;
    }
    e->w0 = e->wx * e->vx + e->wy * e->vy;
    A2 += (long long)hx[k] * hy[k2] - (long long)hx[k2] * hy[k];
    B += g;
  }
  if (A2 < 0)
    A2 = -A2;
  return (int)((A2 - B + 2) / 2);
}

/* ================= polynomials over GF(2^m) (small degree) =================
 */
#define PMAXD 320 /* maximum supported Newton-edge polynomial degree */
typedef struct {
  int deg;
  fe c[PMAXD + 1];
} Poly;
static void ptrim(Poly *p) {
  while (p->deg > 0 && p->c[p->deg] == 0)
    p->deg--;
}
static fe peval(const Poly *p, fe x) {
  fe acc = 0;
  for (int i = p->deg; i >= 0; --i)
    acc = (fe)(mul(acc, x) ^ p->c[i]);
  return acc;
}
#define COMMON_FN_pmod
#include "../common/common_a.h"
#define COMMON_FN_pdiv_exact
#include "../common/common_a.h"
#define COMMON_FN_pdivides
#include "../common/common_a.h"
#define COMMON_FN_pmonic
#include "../common/common_a.h"

/* ================= places = Galois orbits of places at infinity
 * ================= */
typedef struct {
  int edge, wx, wy, a, b, w0;
  int d;   /* degree of the orbit (size of the Galois orbit) */
  fe p[8]; /* monic irreducible factor, p[0..d-1] (p[d] = 1) */
  int mult;
  int sigval; /* index of root among the orbit list (for printing) */
} Place;
static Place pl[MAXORB];
static int np;

/* split the edge polynomial of edge k into irreducible factors over GF(2^m) */
static int split_edge(int k, Poly *facs) {
  Edge *e = &ed[k];
  if (e->len > PMAXD) {
    if (g_trial) {
      g_trial_fail = 1;
      return 0;
    }
    fprintf(stderr, "edge %d: lattice length %d exceeds PMAXD = %d\n", k,
            e->len, PMAXD);
    exit(1);
  }
  Poly Q;
  memset(&Q, 0, sizeof Q);
  Q.deg = e->len;
  for (int t = 0; t <= e->len; ++t)
    Q.c[e->len - t] = coef_at(e->vx + t * e->ex, e->vy + t * e->ey);
  ptrim(&Q);
  if (Q.deg != e->len || Q.c[0] == 0) {
    if (g_trial) {
      g_trial_fail = 1;
      return 0;
    }
    fprintf(stderr, "edge polynomial has a zero end coefficient\n");
    exit(1);
  }
  Q = pmonic(Q);
  /* squarefree check: Q' = sum_{j odd} c_j x^{j-1};  gcd(Q,Q') = 1 */
  {
    Poly D;
    memset(&D, 0, sizeof D);
    for (int j = 1; j <= Q.deg; j += 2)
      D.c[j - 1] = Q.c[j];
    D.deg = Q.deg - 1;
    ptrim(&D);
    int allzero = 1;
    for (int i = 0; i <= D.deg; ++i)
      if (D.c[i])
        allzero = 0;
    if (allzero) {
      if (g_trial) {
        g_trial_fail = 1;
        return 0;
      }
      fprintf(stderr, "edge %d: polynomial is a p-th power (degenerate)\n", k);
      exit(1);
    }
    Poly A = Q, B2 = D;
    while (!(B2.deg == 0 && B2.c[0] == 0)) {
      Poly Rr = A;
      pmod(&Rr, &B2);
      A = B2;
      B2 = Rr;
      int z = 1;
      for (int i = 0; i <= B2.deg; ++i)
        if (B2.c[i])
          z = 0;
      if (z)
        break;
    }
    if (A.deg > 0) {
      if (g_trial) {
        g_trial_fail = 1;
        return 0;
      }
      fprintf(stderr, "edge %d: repeated factor (curve is degenerate)\n", k);
      exit(1);
    }
  }
  int nf = 0;
  /* linear factors */
  for (int x = 0; x < FS; ++x)
    if (peval(&Q, (fe)x) == 0) {
      Poly L;
      memset(&L, 0, sizeof L);
      L.deg = 1;
      L.c[1] = 1;
      L.c[0] = (fe)x;
      facs[nf++] = L;
      Poly q = pdiv_exact(&Q, &L);
      Q = q;
    }
  /* quadratic factors */
  if (Q.deg >= 4) {
    for (int a = 0; a < FS && Q.deg >= 4; ++a)
      for (int b = 1; b < FS && Q.deg >= 4; ++b) {
        Poly Qd;
        memset(&Qd, 0, sizeof Qd);
        Qd.deg = 2;
        Qd.c[2] = 1;
        Qd.c[1] = (fe)a;
        Qd.c[0] = (fe)b;
        if (pdivides(&Qd, &Q)) {
          facs[nf++] = Qd;
          Poly q = pdiv_exact(&Q, &Qd);
          Q = q;
        }
      }
  }
  /* EXTENSION_POINT: higher-degree edge factorization is not implemented. */
  if (Q.deg > 5) {
    if (g_trial) {
      g_trial_fail = 1;
      return 0;
    }
    fprintf(stderr, "edge %d: irreducible factor of degree > 5 not supported\n",
            k);
    exit(1);
  }
  if (Q.deg >= 1)
    facs[nf++] = Q;
  return nf;
}

static int ne_inf_orbits(void) {
  np = 0;
  for (int k = 0; k < ne; ++k) {
    if (!ed[k].inf)
      continue;
    Poly *facs = malloc(sizeof(*facs) * (PMAXD + 1));
    if (!facs) {
      fprintf(stderr, "out of memory while factoring edge polynomial\n");
      exit(1);
    }
    int nf = split_edge(k, facs);
    for (int f = 0; f < nf; ++f) {
      if (np >= MAXORB) {
        fprintf(stderr, "too many places\n");
        exit(1);
      }
      Place *P = &pl[np++];
      P->edge = k;
      P->wx = ed[k].wx;
      P->wy = ed[k].wy;
      P->a = ed[k].a;
      P->b = ed[k].b;
      P->w0 = ed[k].w0;
      P->d = facs[f].deg;
      P->mult = 0;
      for (int i = 0; i < 8; ++i)
        P->p[i] = (i <= facs[f].deg) ? facs[f].c[i] : 0;
    }
    free(facs);
  }
  return np;
}

/* ================= ring K_d = GF(2^m)[theta]/(p) and Laurent series over it
 * ================= */
static int KD;
static fe KP[8];
static uint64_t KQD; /* q^d */

#define COMMON_FN_k_setup
#include "../common/common_a.h"
#define COMMON_FN_k_mul_acc
#include "../common/common_a.h"
#define COMMON_FN_k_mul
#include "../common/common_a.h"
#define COMMON_FN_k_zero
#include "../common/common_a.h"
#define COMMON_FN_k_pow_u64
#include "../common/common_a.h"
#define COMMON_FN_k_inv
#include "../common/common_a.h"

#define SC(arr, t) ((arr) + (size_t)(t) * KD)

#define COMMON_FN_s_mul
#include "../common/common_a.h"
#define COMMON_FN_s_inv
#include "../common/common_a.h"
#define COMMON_FN_s_pow
#include "../common/common_a.h"

#define COMMON_FN_compute_sigma
#include "../common/common_a.h"

typedef struct {
  int vmin, N, rmin, rmax;
  fe *pw;
} PSer;

#define COMMON_FN_place_series
#include "../common/common_a.h"

/* ================= L(D): D supported on places at infinity =================
 */
typedef struct {
  int dim, K, J;
  fe *B;
} LSp;

static int genus_g;

/* 旧 solve_L() の名前を変更 */
#define COMMON_FN_solve_L_laurent
#include "../common/common_a.h"

/* ================= points ================= */
static int npts;
static fe *PXv, *PYv;

static void enumerate_points(void) {
  int cap = 1024;
  npts = 0;
  PXv = malloc(sizeof(fe) * cap);
  PYv = malloc(sizeof(fe) * cap);
  fe *ypw = malloc(sizeof(fe) * (size_t)T * FS);
  for (int t = 0; t < T; ++t)
    for (int y = 0; y < FS; ++y)
      ypw[(size_t)t * FS + y] = gpow((fe)y, TY[t]);
  for (int x = 0; x < FS; ++x) {
    fe xp[MAXTERM];
    for (int t = 0; t < T; ++t)
      xp[t] = mul(TC[t], gpow((fe)x, TX[t]));
    for (int y = 0; y < FS; ++y) {
      fe acc = 0;
      for (int t = 0; t < T; ++t)
        acc ^= mul(xp[t], ypw[(size_t)t * FS + y]);
      if (!acc) {
        if (npts == cap) {
          cap *= 2;
          PXv = realloc(PXv, sizeof(fe) * cap);
          PYv = realloc(PYv, sizeof(fe) * cap);
        }
        PXv[npts] = (fe)x;
        PYv[npts] = (fe)y;
        npts++;
      }
    }
  }
  free(ypw);
}

/* evaluation matrix: out[d*npts + p] = (d-th basis vector of L)(P_p) */
static fe *eval_space(const LSp *L) {
  int dim = L->dim, K = L->K, J = L->J;
  fe *out = malloc(sizeof(fe) * (size_t)(dim ? dim : 1) * npts);
  if (!out)
    return NULL;

  /* The Laurent/Newton basis vectors are very sparse.  Store only their
     nonzero monomial coefficients instead of scanning dim*K entries at
     every evaluation point. */
  size_t nnz = 0;
  for (size_t z = 0; z < (size_t)dim * K; ++z)
    nnz += (L->B[z] != 0);
  int *rowptr = malloc(sizeof(int) * (size_t)(dim + 1));
  int *sidx = malloc(sizeof(int) * (nnz ? nnz : 1));
  uint16_t *slog = malloc(sizeof(uint16_t) * (nnz ? nnz : 1));
  if (!rowptr || !sidx || !slog) {
    free(out);
    free(rowptr);
    free(sidx);
    free(slog);
    return NULL;
  }
  size_t nz = 0;
  rowptr[0] = 0;
  for (int d = 0; d < dim; ++d) {
    const fe *b = L->B + (size_t)d * K;
    for (int c = 0; c < K; ++c) {
      if (b[c]) {
        sidx[nz] = c;
        slog[nz] = glog[b[c]];
        ++nz;
      }
    }
    rowptr[d + 1] = (int)nz;
  }

#pragma omp parallel
  {
    fe *xp = malloc(sizeof(fe) * (size_t)dx_deg);
    fe *yp = malloc(sizeof(fe) * (size_t)(J + 1));
    int *ml = malloc(sizeof(int) * (size_t)K);
#pragma omp for schedule(static)
    for (int p = 0; p < npts; ++p) {
      xp[0] = 1;
      for (int i = 1; i < dx_deg; ++i)
        xp[i] = mul(xp[i - 1], PXv[p]);
      yp[0] = 1;
      for (int j = 1; j <= J; ++j)
        yp[j] = mul(yp[j - 1], PYv[p]);
      for (int c = 0; c < K; ++c) {
        fe v = mul(xp[c % dx_deg], yp[c / dx_deg]);
        ml[c] = v ? (int)glog[v] : -1;
      }
      for (int d = 0; d < dim; ++d) {
        fe acc = 0;
        for (int z = rowptr[d]; z < rowptr[d + 1]; ++z) {
          int lm = ml[sidx[z]];
          if (lm >= 0)
            acc ^= gexp[(int)slog[z] + lm];
        }
        out[(size_t)d * npts + p] = acc;
      }
    }
    free(xp);
    free(yp);
    free(ml);
  }
  free(rowptr);
  free(sidx);
  free(slog);
  return out;
}

#define COMMON_FN_dotv
#include "../common/common_a.h"

#define COMMON_FN_nullspace_gf
#include "../common/common_a.h"

/* right inverse: R (n x r) with U R = I_r, U is r x n of full row rank */
#define COMMON_FN_right_inverse
#include "../common/common_a.h"

/* ================= one-point echelon basis at a rational place
 * ================= */
/* Turns the nullspace basis of L(mP) into functions f_s with pole order exactly
 * s and Laurent coefficient 1 at u^-s ("monic").  polev[d] = pole order of
 * basis vector d (0 for the constant).  Returns the number of constants (should
 * be 1).              */
#define COMMON_FN_semigroup_echelon
#include "../common/common_a.h"

/* ================================================================== */
/*  One-point basis from the NEWTON POLYGON  (replaces solve_L +        */
/*  semigroup_echelon whenever it applies)                              */
/* ================================================================== */
/* Let P be the place of an edge e of Newton(F) of lattice length 1, with
 * primitive inward normal w_e.  A Laurent monomial x^i y^j has valuation
 * w_k . (i,j) at the places of edge k, so
 *      x^i y^j in L(M P)   <=>   w_k.(i,j) >= 0 (all k != e),  -w_e.(i,j) <= M,
 * its pole order at P being -w_e.(i,j).  Monomials of equal weight differ only
 * by lower pole orders (modulo F), so one representative per weight suffices.
 * If the weights found are exactly the M+1-g many pole orders that
 * Riemann-Roch demands (M >= 2g-1), they form a complete basis of L(M P):
 * the result is certified at run time, otherwise the caller falls back to
 * the Laurent-expansion method.                                              */
typedef struct {
  int n, laurent;
  int *rho, *ei, *ej; /* sorted by pole order rho */
} NBas;
static int use_newton = 1;
#define NCAND_MAX (MAXORB + MAXEDGE)

#define COMMON_FN_nb_fdiv
#include "../common/common_a.h"

#define COMMON_FN_newton_basis
#include "../common/common_a.h"

/*
 * Newton-first L(D) solver.
 *
 * Supported:
 *   D = m P, where P is a rational place on a primitive Newton edge.
 *   The Newton basis must be non-Laurent and fit the existing
 *   rectangular monomial representation used by LSp/eval_space.
 *
 * Unsupported divisors are delegated to solve_L_laurent().
 */
static int solve_L(const int *mult, int Jfix, int Jstep, int Jmax, int verbose,
                   LSp *out) {
  if (!mult || !out)
    return -1;

  memset(out, 0, sizeof(*out));

  int qsel = -1;
  int degD = 0;

  for (int q = 0; q < np; ++q) {
    if (mult[q] < 0)
      return -1;

    degD += mult[q] * pl[q].d;

    if (mult[q] != 0) {
      if (qsel >= 0) {
        qsel = -2; /* multiple places */
        break;
      }
      qsel = q;
    }
  }

  /*
   * D = 0: L(0) = <1>.
   */
  if (qsel == -1) {
    out->dim = 1;
    out->J = 0;
    out->K = dx_deg;
    out->B = calloc((size_t)dx_deg, sizeof(fe));

    if (!out->B)
      return -1;

    out->B[0] = 1;
    return 0;
  }

  /*
   * Newton one-point basis does not directly handle
   * multiple places or non-rational places.
   */
  if (qsel < 0 || pl[qsel].d != 1 || pl[qsel].edge < 0 || pl[qsel].edge >= ne ||
      ed[pl[qsel].edge].len != 1) {
    return solve_L_laurent(mult, Jfix, Jstep, Jmax, verbose, out);
  }

  /*
   * Riemann-Roch certification is required here.
   */
  if (degD < 2 * genus_g - 1) {
    return solve_L_laurent(mult, Jfix, Jstep, Jmax, verbose, out);
  }

  NBas NB = {0};

  if (newton_basis(pl[qsel].edge, mult[qsel], &NB) != 0) {
    free(NB.rho);
    free(NB.ei);
    free(NB.ej);

    return solve_L_laurent(mult, Jfix, Jstep, Jmax, verbose, out);
  }

  int expected = degD - genus_g + 1;

  /*
   * Require the Riemann-Roch dimension and a basis that
   * can be represented by the existing LSp coefficient array.
   */
  int supported = (NB.n == expected && !NB.laurent);
  int maxj = 0;

  for (int k = 0; k < NB.n && supported; ++k) {
    if (NB.ei[k] < 0 || NB.ei[k] >= dx_deg || NB.ej[k] < 0) {
      supported = 0;
      break;
    }

    if (NB.ej[k] > maxj)
      maxj = NB.ej[k];
  }

  if (!supported) {
    free(NB.rho);
    free(NB.ei);
    free(NB.ej);

    return solve_L_laurent(mult, Jfix, Jstep, Jmax, verbose, out);
  }

  int J = maxj;
  int K = dx_deg * (J + 1);

  if (K <= 0 || (size_t)NB.n > SIZE_MAX / (size_t)K / sizeof(fe)) {
    free(NB.rho);
    free(NB.ei);
    free(NB.ej);
    return -1;
  }

  fe *B = calloc((size_t)NB.n * K, sizeof(fe));

  if (!B) {
    free(NB.rho);
    free(NB.ei);
    free(NB.ej);
    return -1;
  }

  /*
   * Convert each Newton monomial x^i y^j into
   * the existing LSp coefficient layout:
   *
   *   column = j * dx_deg + i
   */
  for (int k = 0; k < NB.n; ++k) {
    int col = NB.ej[k] * dx_deg + NB.ei[k];
    B[(size_t)k * K + col] = 1;
  }

  out->dim = NB.n;
  out->K = K;
  out->J = J;
  out->B = B;

  if (verbose) {
    printf("# Newton L(D): dim = %d "
           "(Riemann-Roch: %d), J = %d\n",
           NB.n, expected, J);
  }

  free(NB.rho);
  free(NB.ei);
  free(NB.ej);

  return 0;
}

/* value of x^i y^j at a point (i, j may be negative; then x, y != 0) */
#define COMMON_FN_mono_eval
#include "../common/common_a.h"

/* Fast row evaluation: out[k] = x_k^i y_k^j for k < n, using precomputed
 * log arrays (lx[k], ly[k] = -1 for a zero coordinate).  Same result as
 * mono_eval, but without per-element 64-bit division (Barrett reduction). */
#define COMMON_FN_mono_eval_row
#include "../common/common_a.h"

/* d_FR(M) = min { nu(s) : s > M, s in H },  nu(s) = #{(a,b) in H^2, a+b = s} */
#define COMMON_FN_dfr_of
#include "../common/common_a.h"

/* ================================================================== */
/*  One-point decoders (generalised from the Suzuki version)           */
/* ================================================================== */
static int GENUS, M_SYND, M_EXT, TAU, TAU_V, L_DEG, ROW_MAX, ASHIFT, NUM_ERRORS;
static int show_locator_equations = 0;

typedef struct {
  int rho;
  fe *val;
} Basis;
static Basis basis[MAXB];
static int nbasis;
static int in_H[SGMAX], idx_of_ord[SGMAX];
static int genH[MAXB], ngenH;

#define COMMON_FN_count_basis_upto
#include "../common/common_a.h"

static void init_semigroup(void) {
  for (int x = 0; x < SGMAX; ++x) {
    in_H[x] = (x > M_EXT);
    idx_of_ord[x] = -1;
  }
  for (int i = 0; i < nbasis; ++i) {
    in_H[basis[i].rho] = 1;
    idx_of_ord[basis[i].rho] = i;
  }
  ngenH = 0;
  for (int s = 1; s <= M_EXT; ++s) {
    if (!in_H[s])
      continue;
    int gen = 1;
    for (int a = 1; a <= s / 2 && gen; ++a)
      if (in_H[a] && in_H[s - a])
        gen = 0;
    if (gen)
      genH[ngenH++] = s;
  }
}

/* ---- syndromes ---- */
static int use_poly;
static int compact_fr_mode;
static fe basis_value_at(int basis_index, int point_index);
static fe basis_syndrome(int basis_index);
static const fe *recv;
static int *nz_idx;
static int nz_cnt;

static fe synd(int ia, int ib, const fe *wt) {
  fe acc = 0;
  for (int n = 0; n < nz_cnt; ++n) {
    int k = nz_idx[n];
    fe term = mul(recv[k], mul(basis[ia].val[k], basis[ib].val[k]));
    if (wt)
      term = mul(term, wt[k]);
    acc ^= term;
  }
  return acc;
}
static fe synd1(int ia) {
  if (use_poly)
    return basis_syndrome(ia);
  fe acc = 0;
  for (int n = 0; n < nz_cnt; ++n)
    acc ^= mul(recv[nz_idx[n]], basis[ia].val[nz_idx[n]]);
  return acc;
}

typedef struct {
  int T, nfound, resolved, overflow, failed;
  int pos[MAXT + 1];
  fe val[MAXT + 1];
  uint8_t rowset[SGMAX], colset[SGMAX];
  int vote_steps, vote_wrong, vote_tie, vote_min_margin;
  double t_main, t_extract, t_resolve;
} Result;
static Result res_fr, res_bms, res_vote, res_frvote;

/* Public API bridge: caller-owned received word and output buffers. */
static const fe *api_received = NULL;
static size_t api_received_len = 0;
static size_t *api_error_positions = NULL;
static fe *api_error_values = NULL;
static size_t api_output_capacity = 0;
static size_t *api_error_count = NULL;
static int api_mode = 0;
static int api_completed = 0;
static fe *api_owned_received = NULL;
static size_t *api_position_map = NULL;

static fe *aug =
    NULL; /* resolve_by_values: allocated to the active row window */
static fe err_val[MAXT + 1];

/* Error values: solve  sum_k e_k h_a(P_k) = S_a  (a = 0 .. m-1).
 * Only ~n rows are needed to determine the n unknowns, so forward elimination
 * is done on the first R = n + slack rows only (O(n^3/3) instead of
 * O(m n^2/2)); the remaining rows are merely verified afterwards, O(m n).
 * The inner loop is branch-free: the pivot row is kept in log form and the
 * zero element is mapped to a sentinel log whose exp-table entry is 0. */
static int resolve_by_values(int *found, int *nfound) {
  int n = *nfound, m = count_basis_upto(M_SYND);
  if (n > MAXT)
    return 0;
  const int SENT = 2 * FO;
  fe *E = malloc(sizeof(fe) * (size_t)(3 * FO + 8));
  uint16_t *lg = malloc(sizeof(uint16_t) * (size_t)(n + 2));
  fe *x = malloc(sizeof(fe) * (size_t)(n + 1));
  int ok = 0;
  if (!E || !lg || !x)
    goto done;
  for (int i = 0; i < 3 * FO + 8; ++i)
    E[i] = i < 2 * FO ? gexp[i % FO] : 0;
  int R = n + 32 < m ? n + 32 : m;
  int aug_cap = R;
  aug = calloc((size_t)aug_cap * (size_t)(n + 1), sizeof(fe));
  if (!aug)
    goto done;
  for (;;) {
    for (int a = 0; a < R; ++a) {
      for (int k = 0; k < n; ++k)
        aug[(size_t)a * (size_t)(n + 1) + (size_t)k] =
            basis_value_at(a, found[k]);
      aug[(size_t)a * (size_t)(n + 1) + (size_t)n] = synd1(a);
    }
    int retry = 0;
    for (int c = 0; c < n; ++c) {
      int p = -1;
      for (int a = c; a < R; ++a)
        if (aug[(size_t)a * (size_t)(n + 1) + (size_t)c]) {
          p = a;
          break;
        }
      if (p < 0) {
        if (R < m) {
          retry = 1; /* rare: enlarge the row window and start over */
          break;
        }
        goto done;
      }
      if (p != c)
        for (int k = c; k <= n; ++k) {
          fe t = aug[(size_t)p * (size_t)(n + 1) + (size_t)k];
          aug[(size_t)p * (size_t)(n + 1) + (size_t)k] =
              aug[(size_t)c * (size_t)(n + 1) + (size_t)k];
          aug[(size_t)c * (size_t)(n + 1) + (size_t)k] = t;
        }
      fe iv = inv(aug[(size_t)c * (size_t)(n + 1) + (size_t)c]);
      aug[(size_t)c * (size_t)(n + 1) + (size_t)c] = 1;
      lg[c] = 0;
      for (int k = c + 1; k <= n; ++k) {
        aug[(size_t)c * (size_t)(n + 1) + (size_t)k] =
            mul(aug[(size_t)c * (size_t)(n + 1) + (size_t)k], iv);
        lg[k] = aug[(size_t)c * (size_t)(n + 1) + (size_t)k]
                    ? glog[aug[(size_t)c * (size_t)(n + 1) + (size_t)k]]
                    : (uint16_t)SENT;
      }
      for (int a = c + 1; a < R; ++a) {
        fe f = aug[(size_t)a * (size_t)(n + 1) + (size_t)c];
        if (!f)
          continue;
        const int lf = glog[f];
        fe *row = aug + (size_t)a * (size_t)(n + 1);
        for (int k = c + 1; k <= n; ++k)
          row[k] ^= E[lf + lg[k]];
        row[c] = 0;
      }
    }
    if (retry) {
      R = m;
      if (R > aug_cap) {
        fe *tmp = realloc(aug, (size_t)R * (size_t)(n + 1) * sizeof(fe));
        if (!tmp)
          goto done;
        aug = tmp;
        aug_cap = R;
      }
      continue;
    }
    break;
  }
  for (int a = n; a < R; ++a)
    if (aug[(size_t)a * (size_t)(n + 1) + (size_t)n])
      goto done; /* inconsistent */
  /* back substitution */
  for (int c = n - 1; c >= 0; --c) {
    fe acc = aug[(size_t)c * (size_t)(n + 1) + (size_t)n];
    for (int k = c + 1; k < n; ++k)
      acc ^= mul(aug[(size_t)c * (size_t)(n + 1) + (size_t)k], x[k]);
    x[c] = acc;
  }
  /* verify the rows that were not used for elimination */
  for (int a = R; a < m; ++a) {
    fe acc = synd1(a);
    for (int k = 0; k < n; ++k)
      acc ^= mul(x[k], basis_value_at(a, found[k]));
    if (acc)
      goto done;
  }
  {
    int keep = 0;
    for (int k = 0; k < n; ++k)
      if (x[k]) {
        found[keep] = found[k];
        err_val[keep] = x[k];
        ++keep;
      }
    *nfound = keep;
  }
  ok = 1;
done:
  free(E);
  free(lg);
  free(x);
  free(aug);
  aug = NULL;
  return ok;
}

#define COMMON_FN_resolve_and_store
#include "../common/common_a.h"

/* Experimental multivariate Forney-function evaluation.
 *
 * Construct functions f_i in the available check-function space such that
 *       f_i(P_j) = delta_ij.
 * Since S(f) = sum_j e_j f(P_j), this gives e_i = S(f_i).
 *
 * This is the interpolation/Forney-function identity, not the optimized
 * Kötter-update algorithm.  It is kept separate from resolve_by_values so
 * the two implementations can be compared on identical FR locations.
 */
#define COMMON_FN_resolve_by_forney_functions
#include "../common/common_a.h"

static int use_forney_values = 0;
static int use_kotter_values = 0;
static int kotter_ready = 0;
static int resolve_by_kotter(int *found, int *nfound);
#define COMMON_FN_resolve_and_store_fr_forney
#include "../common/common_a.h"

/* ================= FR: basic algorithm + characteristic polynomial
 * ================= */
static int slot_of_row[MAXB];
static fe *E0f;
static fe *pp_S;
static inline int pp_at(int i, int j);
static int *bas_ei, *bas_ej;
static int piv_of_row[MAXB], row_of_col[MAXB];
static fe pivinv[MAXB];
static fe **coefm; /* triangular locator coefficient rows, allocated to nl */
static int coefm_rows;
static fe *fr_coef_blk;
static size_t fr_coef_stride;
static fe *red_blk;
static size_t fr_stride;
static uint8_t **plr, **plc;
#define COMMON_FN_free_pivot_rows
#include "../common/common_a.h"

#define COMMON_FN_synd_fast
#include "../common/common_a.h"

#define COMMON_FN_synd_fast2
#include "../common/common_a.h"

#define FR_BLK 64
/* Log values are in [0, 2*FO].  FM+1 bits are sufficient, so store
 * pivot rows packed instead of spending 16 bits per log value. */
/* plain uint16 log rows (the bit-packed variant was ~1.7x slower in the hot
 * loop and saved only ~38% of a small table) */
#define COMMON_FN_packed_log_bytes
#include "../common/common_a.h"
#define COMMON_FN_packed_log_set
#include "../common/common_a.h"
#define COMMON_FN_packed_log_get
#include "../common/common_a.h"
static int fr_pos[MAXB], fr_ncol[MAXB];

/* ---- SIMD row update:  dst[0..n) ^= c * src[0..n)   (GF(2^m), m <= 12) ----
 * The hot loop of the Feng-Rao reduction is "reduce a row by a pivot row".
 * The scalar form (exp[lf + log[x]]) is a gather and cannot be vectorised.
 * Instead multiplication by the constant c is split into three 4-bit
 * nibbles; each nibble gives a 16-entry table (low byte / high byte of
 * c*nibble) that PSHUFB evaluates for 16 (AVX2) or 32 (AVX-512BW) field
 * elements at once.  Pivot rows are then stored as plain field values.
 * Runtime dispatch; falls back to the scalar log-table code.  Set the
 * environment variable AG_NOSIMD=1 to force the scalar path, AG_SIMD=2 to
 * force AVX2 even if AVX-512 is available. */
static int fr_simd = 0; /* 0 scalar (logs), 1 AVX2, 2 AVX-512BW, 3 SSSE3 */
/* fr_tab[c] = 6 nibble tables (3 low-byte, 3 high-byte) of the map x -> c*x */
static uint8_t (*fr_tab)[96];
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define FR_X86_SIMD 1
#define COMMON_FN_fr_nib_tables
#include "../common/common_a.h"
__attribute__((target("avx2"))) static void fr_axpy_avx2(fe *dst, const fe *src,
                                                         fe c, size_t n) {
  const uint8_t (*tl)[16] = (const uint8_t (*)[16])fr_tab[c];
  const uint8_t (*th)[16] = tl + 3;
#define LD128(p)                                                               \
  _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i *)(p)))
  const __m256i L0 = LD128(tl[0]), L1 = LD128(tl[1]), L2 = LD128(tl[2]);
  const __m256i H0 = LD128(th[0]), H1 = LD128(th[1]), H2 = LD128(th[2]);
#undef LD128
  const __m256i m4 = _mm256_set1_epi16(0x000F);
  size_t i = 0;
  for (; i + 16 <= n; i += 16) {
    __m256i x = _mm256_loadu_si256((const __m256i *)(src + i));
    __m256i n0 = _mm256_and_si256(x, m4);
    __m256i n1 = _mm256_and_si256(_mm256_srli_epi16(x, 4), m4);
    __m256i n2 = _mm256_srli_epi16(x, 8); /* values < 2^12 */
    __m256i lo = _mm256_xor_si256(_mm256_xor_si256(_mm256_shuffle_epi8(L0, n0),
                                                   _mm256_shuffle_epi8(L1, n1)),
                                  _mm256_shuffle_epi8(L2, n2));
    __m256i hi = _mm256_xor_si256(_mm256_xor_si256(_mm256_shuffle_epi8(H0, n0),
                                                   _mm256_shuffle_epi8(H1, n1)),
                                  _mm256_shuffle_epi8(H2, n2));
    __m256i p = _mm256_xor_si256(lo, _mm256_slli_epi16(hi, 8));
    __m256i d = _mm256_loadu_si256((const __m256i *)(dst + i));
    _mm256_storeu_si256((__m256i *)(dst + i), _mm256_xor_si256(d, p));
  }
  for (; i < n; ++i)
    dst[i] ^= mul(c, src[i]);
}
__attribute__((target("avx512f,avx512bw"))) static void
fr_axpy_avx512(fe *dst, const fe *src, fe c, size_t n) {
  const uint8_t (*tl)[16] = (const uint8_t (*)[16])fr_tab[c];
  const uint8_t (*th)[16] = tl + 3;
#define LD512(p) _mm512_broadcast_i32x4(_mm_loadu_si128((const __m128i *)(p)))
  const __m512i L0 = LD512(tl[0]), L1 = LD512(tl[1]), L2 = LD512(tl[2]);
  const __m512i H0 = LD512(th[0]), H1 = LD512(th[1]), H2 = LD512(th[2]);
#undef LD512
  const __m512i m4 = _mm512_set1_epi16(0x000F);
  size_t i = 0;
  for (; i + 32 <= n; i += 32) {
    __m512i x = _mm512_loadu_si512((const void *)(src + i));
    __m512i n0 = _mm512_and_si512(x, m4);
    __m512i n1 = _mm512_and_si512(_mm512_srli_epi16(x, 4), m4);
    __m512i n2 = _mm512_srli_epi16(x, 8);
    __m512i lo = _mm512_xor_si512(_mm512_xor_si512(_mm512_shuffle_epi8(L0, n0),
                                                   _mm512_shuffle_epi8(L1, n1)),
                                  _mm512_shuffle_epi8(L2, n2));
    __m512i hi = _mm512_xor_si512(_mm512_xor_si512(_mm512_shuffle_epi8(H0, n0),
                                                   _mm512_shuffle_epi8(H1, n1)),
                                  _mm512_shuffle_epi8(H2, n2));
    __m512i p = _mm512_xor_si512(lo, _mm512_slli_epi16(hi, 8));
    __m512i d = _mm512_loadu_si512((const void *)(dst + i));
    _mm512_storeu_si512((void *)(dst + i), _mm512_xor_si512(d, p));
  }
  for (; i < n; ++i)
    dst[i] ^= mul(c, src[i]);
}
/* Planar variant: a row is stored as a low-byte plane followed (at byte
 * offset `hoff`) by a high-byte plane.  One PSHUFB then handles 32 (AVX2) /
 * 64 (AVX-512BW) elements -- twice the elements per shuffle of the packed
 * kernels above, and the shuffle port is the bottleneck. */
__attribute__((target("avx2"))) static void
fr_axpyp_avx2(uint8_t *dl, uint8_t *dh, const uint8_t *sl, const uint8_t *sh,
              fe c, size_t n) {
  const uint8_t (*tl)[16] = (const uint8_t (*)[16])fr_tab[c];
  const uint8_t (*th)[16] = tl + 3;
#define LD128(p)                                                               \
  _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i *)(p)))
  const __m256i L0 = LD128(tl[0]), L1 = LD128(tl[1]), L2 = LD128(tl[2]);
  const __m256i H0 = LD128(th[0]), H1 = LD128(th[1]), H2 = LD128(th[2]);
#undef LD128
  const __m256i m4 = _mm256_set1_epi8(0x0F);
  size_t i = 0;
  /* n is rounded up: rows carry >= 64 bytes of zero/garbage padding */
  for (; i < n; i += 32) {
    __m256i xl = _mm256_loadu_si256((const __m256i *)(sl + i));
    __m256i xh = _mm256_loadu_si256((const __m256i *)(sh + i)); /* <= 0x0F */
    __m256i n0 = _mm256_and_si256(xl, m4);
    __m256i n1 = _mm256_and_si256(_mm256_srli_epi16(xl, 4), m4);
    __m256i lo = _mm256_xor_si256(_mm256_xor_si256(_mm256_shuffle_epi8(L0, n0),
                                                   _mm256_shuffle_epi8(L1, n1)),
                                  _mm256_shuffle_epi8(L2, xh));
    __m256i hi = _mm256_xor_si256(_mm256_xor_si256(_mm256_shuffle_epi8(H0, n0),
                                                   _mm256_shuffle_epi8(H1, n1)),
                                  _mm256_shuffle_epi8(H2, xh));
    _mm256_storeu_si256(
        (__m256i *)(dl + i),
        _mm256_xor_si256(_mm256_loadu_si256((const __m256i *)(dl + i)), lo));
    _mm256_storeu_si256(
        (__m256i *)(dh + i),
        _mm256_xor_si256(_mm256_loadu_si256((const __m256i *)(dh + i)), hi));
  }
}
__attribute__((target("avx512f,avx512bw"))) static void
fr_axpyp_avx512(uint8_t *dl, uint8_t *dh, const uint8_t *sl, const uint8_t *sh,
                fe c, size_t n) {
  const uint8_t (*tl)[16] = (const uint8_t (*)[16])fr_tab[c];
  const uint8_t (*th)[16] = tl + 3;
#define LD512(p) _mm512_broadcast_i32x4(_mm_loadu_si128((const __m128i *)(p)))
  const __m512i L0 = LD512(tl[0]), L1 = LD512(tl[1]), L2 = LD512(tl[2]);
  const __m512i H0 = LD512(th[0]), H1 = LD512(th[1]), H2 = LD512(th[2]);
#undef LD512
  const __m512i m4 = _mm512_set1_epi8(0x0F);
  size_t i = 0;
  for (; i < n; i += 64) {
    __m512i xl = _mm512_loadu_si512((const void *)(sl + i));
    __m512i xh = _mm512_loadu_si512((const void *)(sh + i));
    __m512i n0 = _mm512_and_si512(xl, m4);
    __m512i n1 = _mm512_and_si512(_mm512_srli_epi16(xl, 4), m4);
    __m512i lo = _mm512_xor_si512(_mm512_xor_si512(_mm512_shuffle_epi8(L0, n0),
                                                   _mm512_shuffle_epi8(L1, n1)),
                                  _mm512_shuffle_epi8(L2, xh));
    __m512i hi = _mm512_xor_si512(_mm512_xor_si512(_mm512_shuffle_epi8(H0, n0),
                                                   _mm512_shuffle_epi8(H1, n1)),
                                  _mm512_shuffle_epi8(H2, xh));
    _mm512_storeu_si512(
        (void *)(dl + i),
        _mm512_xor_si512(_mm512_loadu_si512((const void *)(dl + i)), lo));
    _mm512_storeu_si512(
        (void *)(dh + i),
        _mm512_xor_si512(_mm512_loadu_si512((const void *)(dh + i)), hi));
  }
}
/* SSSE3 (128-bit PSHUFB): for CPUs without AVX2 (e.g. Athlon X4 / Steamroller)
 */
__attribute__((target("ssse3"))) static void
fr_axpyp_ssse3(uint8_t *dl, uint8_t *dh, const uint8_t *sl, const uint8_t *sh,
               fe c, size_t n) {
  const uint8_t (*tl)[16] = (const uint8_t (*)[16])fr_tab[c];
  const uint8_t (*th)[16] = tl + 3;
  const __m128i L0 = _mm_loadu_si128((const __m128i *)tl[0]),
                L1 = _mm_loadu_si128((const __m128i *)tl[1]),
                L2 = _mm_loadu_si128((const __m128i *)tl[2]);
  const __m128i H0 = _mm_loadu_si128((const __m128i *)th[0]),
                H1 = _mm_loadu_si128((const __m128i *)th[1]),
                H2 = _mm_loadu_si128((const __m128i *)th[2]);
  const __m128i m4 = _mm_set1_epi8(0x0F);
  for (size_t i = 0; i < n; i += 16) {
    __m128i xl = _mm_loadu_si128((const __m128i *)(sl + i));
    __m128i xh = _mm_loadu_si128((const __m128i *)(sh + i));
    __m128i n0 = _mm_and_si128(xl, m4);
    __m128i n1 = _mm_and_si128(_mm_srli_epi16(xl, 4), m4);
    __m128i lo = _mm_xor_si128(
        _mm_xor_si128(_mm_shuffle_epi8(L0, n0), _mm_shuffle_epi8(L1, n1)),
        _mm_shuffle_epi8(L2, xh));
    __m128i hi = _mm_xor_si128(
        _mm_xor_si128(_mm_shuffle_epi8(H0, n0), _mm_shuffle_epi8(H1, n1)),
        _mm_shuffle_epi8(H2, xh));
    _mm_storeu_si128(
        (__m128i *)(dl + i),
        _mm_xor_si128(_mm_loadu_si128((const __m128i *)(dl + i)), lo));
    _mm_storeu_si128(
        (__m128i *)(dh + i),
        _mm_xor_si128(_mm_loadu_si128((const __m128i *)(dh + i)), hi));
  }
}
__attribute__((target("ssse3"))) static void
fr_axpy_ssse3(fe *dst, const fe *src, fe c, size_t n) {
  const uint8_t (*tl)[16] = (const uint8_t (*)[16])fr_tab[c];
  const uint8_t (*th)[16] = tl + 3;
  const __m128i L0 = _mm_loadu_si128((const __m128i *)tl[0]),
                L1 = _mm_loadu_si128((const __m128i *)tl[1]),
                L2 = _mm_loadu_si128((const __m128i *)tl[2]);
  const __m128i H0 = _mm_loadu_si128((const __m128i *)th[0]),
                H1 = _mm_loadu_si128((const __m128i *)th[1]),
                H2 = _mm_loadu_si128((const __m128i *)th[2]);
  const __m128i m4 = _mm_set1_epi16(0x000F);
  size_t i = 0;
  for (; i + 8 <= n; i += 8) {
    __m128i x = _mm_loadu_si128((const __m128i *)(src + i));
    __m128i n0 = _mm_and_si128(x, m4);
    __m128i n1 = _mm_and_si128(_mm_srli_epi16(x, 4), m4);
    __m128i n2 = _mm_srli_epi16(x, 8);
    __m128i lo = _mm_xor_si128(
        _mm_xor_si128(_mm_shuffle_epi8(L0, n0), _mm_shuffle_epi8(L1, n1)),
        _mm_shuffle_epi8(L2, n2));
    __m128i hi = _mm_xor_si128(
        _mm_xor_si128(_mm_shuffle_epi8(H0, n0), _mm_shuffle_epi8(H1, n1)),
        _mm_shuffle_epi8(H2, n2));
    __m128i p = _mm_xor_si128(lo, _mm_slli_epi16(hi, 8));
    _mm_storeu_si128(
        (__m128i *)(dst + i),
        _mm_xor_si128(_mm_loadu_si128((const __m128i *)(dst + i)), p));
  }
  for (; i < n; ++i)
    dst[i] ^= mul(c, src[i]);
}
static int fr_detect_simd(void) {
  if (getenv("AG_NOSIMD") || sizeof(fe) != 2 || FM > 12)
    return 0;
  __builtin_cpu_init();
  const char *f = getenv("AG_SIMD");
  int want512 = !(f && f[0] == '2');
  int forcessse = (f && f[0] == '3');
  if (!forcessse && want512 && __builtin_cpu_supports("avx512f") &&
      __builtin_cpu_supports("avx512bw"))
    return 2;
  if (!forcessse && __builtin_cpu_supports("avx2"))
    return 1;
  if (__builtin_cpu_supports("ssse3"))
    return 3;
  return 0;
}
static inline void fr_axpyp(uint8_t *dl, uint8_t *dh, const uint8_t *sl,
                            const uint8_t *sh, fe c, size_t n) {
  if (fr_simd == 2)
    fr_axpyp_avx512(dl, dh, sl, sh, c, n);
  else if (fr_simd == 1)
    fr_axpyp_avx2(dl, dh, sl, sh, c, n);
  else
    fr_axpyp_ssse3(dl, dh, sl, sh, c, n);
}
static inline void fr_axpy(fe *dst, const fe *src, fe c, size_t n) {
  if (fr_simd == 2)
    fr_axpy_avx512(dst, src, c, n);
  else if (fr_simd == 1)
    fr_axpy_avx2(dst, src, c, n);
  else
    fr_axpy_ssse3(dst, src, c, n);
}
#else
static int fr_detect_simd(void) { return 0; }
static inline void fr_axpyp(uint8_t *dl, uint8_t *dh, const uint8_t *sl,
                            const uint8_t *sh, fe c, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    fe p = mul(c, (fe)(sl[i] | (sh[i] << 8)));
    dl[i] ^= (uint8_t)(p & 0xFF);
    dh[i] ^= (uint8_t)(p >> 8);
  }
}
static inline void fr_axpy(fe *dst, const fe *src, fe c, size_t n) {
  for (size_t i = 0; i < n; ++i)
    dst[i] ^= mul(c, src[i]);
}
#endif

/* reduction rows are planar when fr_simd (low-byte plane, then the high-byte
 * plane at byte offset fr_stride); plain uint16 otherwise */
#define COMMON_FN_fr_get
#include "../common/common_a.h"
#define COMMON_FN_fr_set
#include "../common/common_a.h"
/* 行 i を列 j0
 * から簡約する。ピボット列を持たない非零の列で止まり、その列を返す。
 * 最後まで消えたら ncol を返す。row_of_col / plr / plc は読むだけ。
 * fr_simd のときピボット行 plr は「値」(uint16)、そうでなければ「log」。 */
/* apply pivot p (column j) to one row; cc = Ri[j] / pivot */
#define COMMON_FN_fr_apply
#include "../common/common_a.h"
static int fr_run(fe *Ri, fe *Ci, int ncol, int needc, int j0) {
  for (int j = j0; j < ncol; ++j) {
    fe v = fr_get(Ri, j);
    if (!v)
      continue;
    int p = row_of_col[j];
    if (p < 0)
      return j;
    fr_apply(Ri, Ci, j, ncol, needc, p, mul(v, pivinv[p]));
  }
  return ncol;
}

#define FR_GMAX 32
static int fr_group = 8; /* rows reduced together (cache blocking) */
/* Reduce rows ia..ib-1 against the finished pivots, TOGETHER and in pivot
 * column order: pivot row p is then read from memory once and reused for
 * every row of the group while it sits in L1, instead of being streamed
 * once per row.  Per row the sequence of operations is identical to fr_run
 * (rows are independent), so results are bit-identical.  fr_pos[i] receives
 * the column where row i stops (a non-zero entry without a pivot, or ncol). */
#define COMMON_FN_fr_run_group
#include "../common/common_a.h"

#define COMMON_FN_alloc_coefm
#include "../common/common_a.h"

#define COMMON_FN_free_coefm
#include "../common/common_a.h"

#define COMMON_FN_fr_locator_is_minimal
#include "../common/common_a.h"

static int feng_rao_reduce(int row_limit) {
  int nrows = count_basis_upto(ROW_MAX);
  if (row_limit > 0 && row_limit < nrows)
    nrows = row_limit;
  int nl = count_basis_upto(L_DEG);
  int nslot = 0;
  free_coefm();
  if (compact_fr_mode) {
    coefm = calloc((size_t)nl, sizeof(*coefm));
    if (!coefm)
      return -1;
    coefm_rows = nl;
    fr_coef_stride = (size_t)(nl > 0 ? nl : 1);
    free(fr_coef_blk);
    fr_coef_blk = calloc((size_t)FR_BLK * fr_coef_stride, sizeof(fe));
    if (!fr_coef_blk)
      return -1;
  } else if (alloc_coefm(nl) != 0)
    return -1;
  int maxcol = count_basis_upto(M_SYND - basis[0].rho);
  if (maxcol < 1)
    maxcol = 1;
  fr_stride = ((size_t)maxcol + 63) / 64 * 64 + 64; /* padded: SIMD tails */
  free(red_blk);
  red_blk = calloc((size_t)FR_BLK * fr_stride, sizeof(fe));
  if (!red_blk)
    return -1;
  if (!E0f) {
    E0f = calloc((size_t)4 * FO + 8, sizeof(fe));
    for (int k = 0; k < 2 * FO; ++k)
      E0f[k] = gexp[k];
    if (!E0f)
      return -1;
  }
  fr_simd = fr_detect_simd();
  if (fr_simd && !fr_tab) {
    fr_tab = malloc((size_t)FS * sizeof(*fr_tab));
    if (!fr_tab)
      fr_simd = 0;
    else
      for (int c = 0; c < FS; ++c) {
        uint8_t tl[3][16], th[3][16];
        fr_nib_tables((fe)c, tl, th);
        memcpy(fr_tab[c], tl, 48);
        memcpy(fr_tab[c] + 48, th, 48);
      }
  }
  if (getenv("AG_FRG"))
    fr_group = atoi(getenv("AG_FRG"));
  {
    static int said = 0;
    if (!said) {
      said = 1;
      printf("# SIMD for FR reduction: %s\n", fr_simd == 2   ? "AVX-512BW"
                                              : fr_simd == 1 ? "AVX2"
                                              : fr_simd == 3
                                                  ? "SSSE3"
                                                  : "none (scalar tables)");
    }
  }
  free_pivot_rows();
  plr = calloc((size_t)MAXT, sizeof(*plr));
  plc = calloc((size_t)MAXT, sizeof(*plc));
  if (!plr || !plc) {
    free_pivot_rows();
    return -1;
  }
  for (int j = 0; j < MAXB; ++j)
    row_of_col[j] = -1;

  for (int b0 = 0; b0 < nrows; b0 += FR_BLK) {
    int b1 = b0 + FR_BLK < nrows ? b0 + FR_BLK : nrows;

    /* フェーズA: 成分作り + 確定済みピボットでの簡約(並列) */
    {
      int G = fr_group < 1 ? 1 : (fr_group > FR_GMAX ? FR_GMAX : fr_group);
      int ngrp = (b1 - b0 + G - 1) / G;
#pragma omp parallel for schedule(dynamic, 1)
      for (int g = 0; g < ngrp; ++g) {
        int ia = b0 + g * G, ib = ia + G < b1 ? ia + G : b1;
        for (int i = ia; i < ib; ++i) {
          int ncol = count_basis_upto(M_SYND - basis[i].rho);
          int needc = (i < nl);
          fr_ncol[i] = ncol;
          piv_of_row[i] = -1;
          fe *Ri = red_blk + (size_t)(i - b0) * fr_stride;
          fe *Ci = compact_fr_mode
                       ? fr_coef_blk + (size_t)(i - b0) * fr_coef_stride
                       : (needc ? coefm[i] : NULL);
          for (int j = 0; j < ncol; ++j)
            fr_set(Ri, j, use_poly ? synd_fast(i, j, 0, 0) : synd(i, j, NULL));
          if (needc) {
            memset(Ci, 0, (size_t)(i + 1) * sizeof(fe));
            Ci[i] = 1;
          }
        }
        fr_run_group(b0, ia, ib, nl);
      }
    }

    /* フェーズB: ブロック内の新ピボットを使って続行(逐次) */
    for (int i = b0; i < b1; ++i) {
      int ncol = fr_ncol[i];
      int needc = (i < nl);
      fe *Ri = red_blk + (size_t)(i - b0) * fr_stride;
      fe *Ci = compact_fr_mode ? fr_coef_blk + (size_t)(i - b0) * fr_coef_stride
                               : (needc ? coefm[i] : NULL);
      int j = fr_run(Ri, Ci, ncol, needc, fr_pos[i]);
      if (j >= ncol) {
        /* Dependent row: FR-VOTE only retains coefficient vectors for the
         * minimal non-pivot generators that will actually become locators. */
        if (compact_fr_mode && needc && fr_locator_is_minimal(i)) {
          coefm[i] = malloc((size_t)(i + 1) * sizeof(fe));
          if (!coefm[i])
            return -1;
          memcpy(coefm[i], Ci, (size_t)(i + 1) * sizeof(fe));
        }
        continue;
      }
      if (nslot >= MAXT - 1)
        return -1; /* ピボット過多 */
      int s = nslot++;
      slot_of_row[i] = s;
      size_t po = ((size_t)ncol + 63) & ~(size_t)63;
      plr[s] = calloc(1, fr_simd ? 2 * po + 64
                                 : packed_log_bytes((size_t)(ncol ? ncol : 1)));
      if (!plr[s])
        return -1;
      if (fr_simd) {
        memcpy(plr[s], (const uint8_t *)Ri, (size_t)ncol);
        memcpy((uint8_t *)plr[s] + po, (const uint8_t *)Ri + fr_stride,
               (size_t)ncol);
      } else
        for (int jj = 0; jj < ncol; ++jj)
          packed_log_set(plr[s], (size_t)jj,
                         Ri[jj] ? glog[Ri[jj]] : (uint16_t)(2 * FO));
      if (needc) {
        plc[s] = calloc(1, packed_log_bytes((size_t)(i + 1)) + 64);
        if (!plc[s])
          return -1;
        if (fr_simd)
          memcpy(plc[s], Ci, (size_t)(i + 1) * sizeof(fe));
        else
          for (int k = 0; k <= i; ++k)
            packed_log_set(plc[s], (size_t)k,
                           Ci[k] ? glog[Ci[k]] : (uint16_t)(2 * FO));
      }
      piv_of_row[i] = j;
      row_of_col[j] = i;
      pivinv[i] = inv(fr_get(Ri, j));
    }
  }
  if (compact_fr_mode) {
    free(fr_coef_blk);
    fr_coef_blk = NULL;
    fr_coef_stride = 0;
  }
  return nrows;
}

static int feng_rao_reduce2(void) {
  int nrows = count_basis_upto(ROW_MAX);
  int maxcol = count_basis_upto(M_SYND - basis[0].rho);
  if (maxcol < 1)
    maxcol = 1;
  fe *red2 = calloc((size_t)nrows * (size_t)maxcol, sizeof(fe));
  if (!red2)
    return -1;
  int nl = count_basis_upto(L_DEG);
  int nslot = 0;
  if (alloc_coefm(nl) != 0) {
    free(red2);
    return -1;
  }
  if (!E0f) {
    E0f = calloc((size_t)4 * FO + 8, sizeof(fe));
    for (int k = 0; k < 2 * FO; ++k)
      E0f[k] = gexp[k];
    if (!E0f) {
      free(red2);
      return -1;
    }
  }
  free_pivot_rows();
  plr = calloc((size_t)MAXT, sizeof(*plr));
  plc = calloc((size_t)MAXT, sizeof(*plc));
  if (!plr || !plc) {
    free(red2);
    free_pivot_rows();
    return -1;
  }
  for (int j = 0; j < MAXB; ++j)
    row_of_col[j] = -1;

  for (int i = 0; i < nrows; ++i) {
    int ncol = count_basis_upto(M_SYND - basis[i].rho);
    int needc = (i < nl);
    for (int j = 0; j < ncol; ++j)
      red2[(size_t)i * (size_t)maxcol + (size_t)j] =
          use_poly ? synd_fast(i, j, 0, 0) : synd(i, j, NULL);
    if (needc) {
      memset(coefm[i], 0, (size_t)(i + 1) * sizeof(fe));
      coefm[i][i] = 1;
    }
    piv_of_row[i] = -1;

    for (int j = 0; j < ncol; ++j) {
      fe v = red2[(size_t)i * (size_t)maxcol + (size_t)j];
      if (!v)
        continue;
      int p = row_of_col[j];
      if (p >= 0) {
        int s = slot_of_row[p];
        int lf = glog[mul(v, pivinv[p])];
        const uint8_t *lr = plr[s];
        fe *Ri = red2 + (size_t)i * (size_t)maxcol;
        for (int jj = j; jj < ncol; ++jj)
          Ri[jj] ^= E0f[lf + packed_log_get(lr, (size_t)jj)];
        if (needc) {
          const uint8_t *lc = plc[s];
          fe *Ci = coefm[i];
          for (int k = 0; k <= p; ++k)
            Ci[k] ^= E0f[lf + packed_log_get(lc, (size_t)k)];
        }
      } else {
        if (nslot >= MAXT - 1)
          return -1; /* ピボット過多 */
        int s = nslot++;
        slot_of_row[i] = s;
        plr[s] = calloc(1, packed_log_bytes((size_t)(ncol ? ncol : 1)));
        if (!plr[s]) {
          free(red2);
          return -1;
        }
        for (int jj = 0; jj < ncol; ++jj)
          packed_log_set(
              plr[s], (size_t)jj,
              red2[(size_t)i * (size_t)maxcol + (size_t)jj]
                  ? glog[red2[(size_t)i * (size_t)maxcol + (size_t)jj]]
                  : (uint16_t)(2 * FO));
        if (needc) {
          plc[s] = calloc(1, packed_log_bytes((size_t)(i + 1)));
          if (!plc[s]) {
            free(red2);
            return -1;
          }
          for (int k = 0; k <= i; ++k)
            packed_log_set(plc[s], (size_t)k,
                           coefm[i][k] ? glog[coefm[i][k]]
                                       : (uint16_t)(2 * FO));
        }
        piv_of_row[i] = j;
        row_of_col[j] = i;
        pivinv[i] = inv(v);
        break;
      }
    }
  }
  free(red2);
  return nrows;
}

/* ================= FR: direct locator evaluation (no charpoly) ======= */
static int true_pos[MAXT];
static void report_fr_locator_zero_counts(int nl, const Result *R) {
  int locno = 0;
  puts("# FR locator zero counts on the evaluation-point set:");
  for (int i = 0; i < nl; ++i) {
    if (piv_of_row[i] >= 0)
      continue;
    int zeros = 0, true_hits = 0;
    for (int p = 0; p < npts; ++p) {
      fe acc = 0;
      for (int k = 0; k <= i; ++k)
        if (coefm[i][k])
          acc ^= mul(coefm[i][k], basis[k].val[p]);
      if (!acc) {
        ++zeros;
        for (int e = 0; e < NUM_ERRORS; ++e)
          if (true_pos[e] == p) {
            ++true_hits;
            break;
          }
      }
    }
    printf("#   L_%d: zeros=%d, injected-error points among them=%d\n", locno++,
           zeros, true_hits);
  }
  int common_true = 0;
  for (int e = 0; e < NUM_ERRORS; ++e)
    for (int k = 0; k < R->nfound; ++k)
      if (true_pos[e] == R->pos[k]) {
        ++common_true;
        break;
      }
  printf("# FR common zero set: %d points; injected-error points in it=%d/%d\n",
         R->nfound, common_true, NUM_ERRORS);
}

#define COMMON_FN_print_fr_locator_equations
#include "../common/common_a.h"

/* Zero set of the FR error locators, vectorised.
 * Instead of evaluating every locator at every point with scalar multiplies
 * and strided reads of basis[k].val[idx], (1) the first locator is evaluated
 * at all points by accumulating  acc += c_k * val_k  (contiguous SIMD axpy),
 * which leaves only the true error positions plus a few false zeros; (2) the
 * remaining locators are evaluated on those survivors only, again as axpy over
 * a compact [k][survivor] matrix.  Returns 0 on success, -1 if not applicable
 * (caller falls back to the scalar loop). */
#define COMMON_FN_fr_extract_simd
#include "../common/common_a.h"

static int decode_fr(Result *R, int quiet) {
  int nl, nloc = 0;
  double t0 = now();
  memset(R, 0, sizeof *R);
  int nrows = feng_rao_reduce(0);
  if (nrows < 0) {
    R->failed = 1;
    return -1;
  }
  nl = count_basis_upto(L_DEG);
  for (int i = 0; i < nl; ++i)
    if (piv_of_row[i] < 0)
      ++nloc;
  for (int i = 0; i < nrows; ++i)
    if (piv_of_row[i] >= 0) {
      R->rowset[basis[i].rho] = 1;
      R->colset[basis[piv_of_row[i]].rho] = 1;
      ++R->T;
    }
  R->t_main = now() - t0;
  if (!quiet) {
    printf("# FR : %d error locators with rho <= %d\n", nloc, L_DEG);
    printf("# FR : staircase of %d elements -> estimated t = %d\n", R->T, R->T);
  }
  if (R->T == 0)
    return 0;
  if (nloc > 0)
    print_fr_locator_equations(nl, quiet);
  if (nloc == 0) {
    if (!quiet)
      puts("# FR : no error locator below the degree bound -> failed");
    R->failed = 1;
    return -1;
  }
  t0 = now();
  int nfound = 0, overflow = 0;
  if (fr_extract_simd(nl, R->pos, MAXT, &nfound, &overflow) != 0) {
    nfound = 0;
    overflow = 0;
    for (int idx = 0; idx < npts; ++idx) {
      int vanish = 1;
      for (int i = 0; i < nl && vanish; ++i) {
        if (piv_of_row[i] >= 0)
          continue;
        fe acc = 0;
        for (int k = 0; k <= i; ++k)
          if (coefm[i][k])
            acc ^= mul(coefm[i][k], basis[k].val[idx]);
        if (acc)
          vanish = 0;
      }
      if (vanish) {
        if (nfound < MAXT)
          R->pos[nfound++] = idx;
        else
          overflow = 1;
      }
    }
  }
  R->nfound = nfound;
  R->overflow = overflow;
  R->t_extract = now() - t0;
  if (quiet) {
    printf("# FR : %d positions found by direct locator evaluation "
           "(characteristic polynomial disabled)\n",
           nfound);
    report_fr_locator_zero_counts(nl, R);
  }
  resolve_and_store_fr_forney(R);
  return 0;
}

/* ================= BMS (Sakata) with value vectors and majority voting
 * ================= */
typedef struct {
  int b, d;
  fe *f;
} Gen;
static Gen gens[MAXGEN];
static int ngen;
/* FR-VOTE-only sparse locator supports.  The dense coefficient vectors remain
 * available for the common algebra, but the voting hot path visits only their
 * nonzero terms instead of scanning every lattice point. */
static int *frv_support_idx[MAXGEN];
static fe *frv_support_val[MAXGEN];
static int frv_support_n[MAXGEN];
static int frv_ancestor[SGMAX];
static int frv_support_ready;
static uint32_t *frv_vote_counts; /* ngen x (M_EXT-M_SYND), exact pair counts */
static int frv_vote_count_len;
static int frv_vote_conv_ready;
static fe *pivvec[SGMAX];
static fe pivd[SGMAX];
static uint8_t colused[SGMAX], is_piv[SGMAX];

static fe *vec_new(void) {
  fe *v = malloc(sizeof(fe) * npts);
  if (!v) {
    fprintf(stderr, "out of memory\n");
    exit(1);
  }
  return v;
}
static fe disc(const fe *f, int m) {
  const fe *ph = basis[idx_of_ord[m]].val;
  fe acc = 0;
  for (int n = 0; n < nz_cnt; ++n) {
    int k = nz_idx[n];
    acc ^= mul(recv[k], mul(f[k], ph[k]));
  }
  return acc;
}
static void vec_mul(fe *out, const fe *h, const fe *f) {
  for (int k = 0; k < npts; ++k)
    out[k] = mul(h[k], f[k]);
}
static void vec_axpy(fe *f, fe c, const fe *p) {
  for (int k = 0; k < npts; ++k)
    f[k] ^= mul(c, p[k]);
}

/* ---- majority voting machinery ---- */
static fe xhat[SGMAX];
static fe **Bw;
static int selp[MAXB];
static int nsel_dual;
static fe *Aug;
static int lgrow[MAXB + MAXGENUS];

static int build_dual(void) {
  int *perm = malloc(sizeof(int) * npts);
  const int NB = nbasis;
  if (Bw) {
    for (int v = 0; v < GENUS; ++v)
      free(Bw[v]);
    free(Bw);
    Bw = NULL;
  }
  Bw = calloc((size_t)GENUS, sizeof(*Bw));
  /* Keep the GENUS right-hand sides in Bw instead of appending them to Aug.
   * This changes Aug from NB x (NB+GENUS) to NB x NB and avoids a second
   * copy of the transformed right-hand sides. */
  Aug = calloc((size_t)NB * (size_t)NB, sizeof(fe));
  if (!Bw || !Aug) {
    free(perm);
    free(Aug);
    Aug = NULL;
    if (Bw) {
      free(Bw);
      Bw = NULL;
    }
    return -1;
  }
  for (int v = 0; v < GENUS; ++v) {
    Bw[v] = calloc((size_t)NB, sizeof(fe));
    if (!Bw[v]) {
      for (int z = 0; z < v; ++z)
        free(Bw[z]);
      free(Bw);
      Bw = NULL;
      free(perm);
      free(Aug);
      Aug = NULL;
      return -1;
    }
  }
  unsigned seed = 12345u;
  if (NB != M_SYND + 1 || basis[NB - GENUS].rho != M_SYND + 1) {
    fprintf(stderr,
            "dual basis: unexpected basis layout (need M >= conductor)\n");
    free(perm);
    free(Aug);
    Aug = NULL;
    for (int v = 0; v < GENUS; ++v)
      free(Bw[v]);
    free(Bw);
    Bw = NULL;
    return -1;
  }
  if (NB > npts) {
    fprintf(stderr, "dual basis: fewer points than basis functions\n");
    free(perm);
    free(Aug);
    Aug = NULL;
    for (int v = 0; v < GENUS; ++v)
      free(Bw[v]);
    free(Bw);
    Bw = NULL;
    return -1;
  }
  for (int attempt = 0; attempt < 8; ++attempt) {
    int singular = 0;
    for (int i = 0; i < npts; ++i)
      perm[i] = i;
    for (int i = 0; i < NB; ++i) {
      seed = seed * 1664525u + 1013904223u;
      int j = i + (int)((seed >> 8) % (unsigned)(npts - i));
      int t = perm[i];
      perm[i] = perm[j];
      perm[j] = t;
      selp[i] = perm[i];
    }
    nsel_dual = NB;
    for (int j = 0; j < NB; ++j) {
      for (int p = 0; p < NB; ++p)
        Aug[(size_t)j * (size_t)NB + (size_t)p] = basis[j].val[selp[p]];
      for (int v = 0; v < GENUS; ++v)
        Bw[v][j] = (j == NB - GENUS + v) ? 1 : 0;
    }
    for (int c = 0; c < NB && !singular; ++c) {
      int p = -1;
      for (int r = c; r < NB; ++r)
        if (Aug[(size_t)r * (size_t)NB + (size_t)c]) {
          p = r;
          break;
        }
      if (p < 0) {
        singular = 1;
        break;
      }
      if (p != c) {
        for (int k = 0; k < NB; ++k) {
          fe t = Aug[(size_t)p * (size_t)NB + (size_t)k];
          Aug[(size_t)p * (size_t)NB + (size_t)k] =
              Aug[(size_t)c * (size_t)NB + (size_t)k];
          Aug[(size_t)c * (size_t)NB + (size_t)k] = t;
        }
        for (int v = 0; v < GENUS; ++v) {
          fe t = Bw[v][p];
          Bw[v][p] = Bw[v][c];
          Bw[v][c] = t;
        }
      }
      fe iv = inv(Aug[(size_t)c * (size_t)NB + (size_t)c]);
      for (int k = c; k < NB; ++k)
        Aug[(size_t)c * (size_t)NB + (size_t)k] =
            mul(Aug[(size_t)c * (size_t)NB + (size_t)k], iv);
      for (int v = 0; v < GENUS; ++v)
        Bw[v][c] = mul(Bw[v][c], iv);
      for (int k = c + 1; k < NB; ++k)
        lgrow[k] = Aug[(size_t)c * (size_t)NB + (size_t)k]
                       ? (int)glog[Aug[(size_t)c * (size_t)NB + (size_t)k]]
                       : -1;
#pragma omp parallel for schedule(static)
      for (int r = c + 1; r < NB; ++r) {
        fe f = Aug[(size_t)r * (size_t)NB + (size_t)c];
        if (!f)
          continue;
        int lf = glog[f];
        fe *row = Aug + (size_t)r * (size_t)NB;
        for (int k = c + 1; k < NB; ++k)
          if (lgrow[k] >= 0)
            row[k] ^= gexp[lf + lgrow[k]];
        row[c] = 0;
        /* Each worker owns row r, so updating all RHS rows here is race-free
         * only if v is included in the same row operation. */
        for (int v = 0; v < GENUS; ++v)
          Bw[v][r] ^= mul(f, Bw[v][c]);
      }
    }
    if (singular)
      continue;
    for (int v = 0; v < GENUS; ++v) {
      /* Back substitution in place: Bw[v] already contains the transformed
       * right-hand side, and solved entries are overwritten from bottom up. */
      for (int i = NB - 1; i >= 0; --i) {
        fe acc = Bw[v][i];
        for (int k = i + 1; k < NB; ++k)
          if (Aug[(size_t)i * (size_t)NB + (size_t)k] && Bw[v][k])
            acc ^= mul(Aug[(size_t)i * (size_t)NB + (size_t)k], Bw[v][k]);
        Bw[v][i] = acc;
      }
    }
    free(perm);
    free(Aug);
    Aug = NULL;
    return 0;
  }
  fprintf(stderr, "dual basis: evaluation matrix singular\n");
  free(perm);
  free(Aug);
  Aug = NULL;
  return -1;
}

static int dual_selftest(void) {
  fe *coefv = malloc(sizeof(fe) * nbasis), *hs = malloc(sizeof(fe) * nbasis);
  for (int j = 0; j < nbasis; ++j)
    coefv[j] = (fe)(1 + rand() % FO);
  for (int p = 0; p < nsel_dual; ++p) {
    fe acc = 0;
    for (int j = 0; j < nbasis; ++j)
      acc ^= mul(coefv[j], basis[j].val[selp[p]]);
    hs[p] = acc;
  }
  int bad = 0;
  for (int v = 0; v < GENUS; ++v) {
    fe acc = 0;
    for (int p = 0; p < nsel_dual; ++p)
      acc ^= mul(Bw[v][p], hs[p]);
    if (acc != coefv[nbasis - GENUS + v])
      bad = 1;
  }
  free(coefv);
  free(hs);
  return bad ? -1 : 0;
}

/* branch-free GF multiply-accumulate in the log domain: zero is the log code
 * 2*FO, and the table E0 is 0 beyond 2*FO, so  E0[la + lb] = a*b  (0 if either
 * is zero).  LBw holds the logs of the dual rows Bw. */
static fe *E0;
static uint16_t **LBw;
static void init_dual_logs(void) {
  E0 = calloc((size_t)4 * FO + 8, sizeof(fe));
  for (int k = 0; k < 2 * FO; ++k)
    E0[k] = gexp[k];
  LBw = calloc((size_t)GENUS, sizeof *LBw);
  if (!LBw)
    return;
  for (int v = 0; v < GENUS; ++v) {
    LBw[v] = calloc((size_t)nsel_dual, sizeof(**LBw));
    if (!LBw[v])
      return;
    for (int p = 0; p < nsel_dual; ++p)
      LBw[v][p] = Bw[v][p] ? glog[Bw[v][p]] : (uint16_t)(2 * FO);
  }
}

/* ext_known results are cached per BMS step n (same function vector, same m):
 * the voting step and the discrepancy step ask for the same value. */
typedef struct {
  const fe *f;
  int m, n;
  fe known, an;
} ExtCache;
static ExtCache ecache[MAXGEN + 8];
static int necache, ecache_n = -1;

static fe ext_known(const fe *f, int m, int n, fe *an_out) {
  static fe hsel[MAXB];
  static uint16_t hl[MAXB];
  fe a[MAXGENUS + 1];
  const fe *ph = basis[idx_of_ord[m]].val;
  const fe *top[MAXGENUS + 1];
  const int nv = n - M_SYND;
  fe s = 0;
  if (ecache_n != n) {
    ecache_n = n;
    necache = 0;
  }
  for (int c = 0; c < necache; ++c)
    if (ecache[c].f == f && ecache[c].m == m) {
      *an_out = ecache[c].an;
      return ecache[c].known;
    }
  for (int p = 0; p < nsel_dual; ++p) {
    int k = selp[p];
    hsel[p] = mul(f[k], ph[k]);
    hl[p] = hsel[p] ? glog[hsel[p]] : (uint16_t)(2 * FO);
  }
  for (int v = 1; v <= nv; ++v) {
    const uint16_t *lb = LBw[v - 1];
    fe acc = 0;
    for (int p = 0; p < nsel_dual; ++p)
      acc ^= E0[hl[p] + lb[p]];
    a[v] = acc;
    top[v] = basis[idx_of_ord[M_SYND + v]].val;
  }
  for (int i = 0; i < nz_cnt; ++i) {
    int k = nz_idx[i];
    fe hv = mul(f[k], ph[k]);
    for (int v = 1; v <= nv; ++v)
      if (a[v])
        hv ^= mul(a[v], top[v][k]);
    s ^= mul(recv[k], hv);
  }
  for (int v = 1; v < nv; ++v)
    if (a[v])
      s ^= mul(a[v], xhat[M_SYND + v]);
  *an_out = a[nv];
  if (necache < MAXGEN + 8) {
    ecache[necache].f = f;
    ecache[necache].m = m;
    ecache[necache].n = n;
    ecache[necache].known = s;
    ecache[necache].an = a[nv];
    ++necache;
  }
  return s;
}
static fe xdisc(const fe *f, int m, int n) {
  fe an, known;
  if (n <= M_SYND)
    return disc(f, m);
  known = ext_known(f, m, n, &an);
  return (fe)(known ^ mul(an, xhat[n]));
}
static fe true_syndrome(int n) { return basis_syndrome(idx_of_ord[n]); }

/* ================================================================== */
/*  MONOMIAL SYNDROME TABLES (Newton polygon, NO dual basis)            */
/* ================================================================== */
/* All lattice points p=(i,j) of the cone {w_k.p>=0 (k!=e), pole order <= M+g}
 * are kept as monomials x^i y^j (there are only a few more than dim L((M+g)P)).
 * S(p) = sum_k e_k x_k^i y_k^j.  Pole orders <= M: S(p) is a parity check,
 * computed directly.  Above M: only the independent points ("reps", one per
 * pole order) are unknown (voted); a dependent point p = h + vA reduces via
 *      x^h * F = 0  :  S(h+vA) = S(h+vB) + sum_{other terms t} S(h+vt)
 * where vA, vB are the two terms of F on the pole edge (same pole order; the
 * other terms have strictly lower pole order).  So f is kept as a coefficient
 * vector over the lattice points: no evaluation, no dual basis, no elimination.
 */
static int use_poly = 0, use_poly_opt = 1;
static int NPT;
static int *pp_i, *pp_j, *pp_w, *pp_q, *pp_low, *pp_dep;
static int pp_nlow;
static int *pp_rep, *pp_ws, *pp_we, *pp_upto; /* by pole order 0..Mx */
static int pp_Mx;
static int pp_bi0, pp_bj0, pp_bw, pp_bh, *pp_box;
static fe *pp_S, *pp_lam, *pp_K;
static int *pivb;

#define COMMON_FN_pp_at
#include "../common/common_a.h"

/* The Newton path can evaluate a basis monomial directly at one point.  This
 * avoids retaining the full basis-by-position evaluation matrix when only
 * FR-VOTE is selected. */
#define COMMON_FN_basis_value_at
#include "../common/common_a.h"

#define COMMON_FN_basis_syndrome
#include "../common/common_a.h"

/* Experimental decoder for a known common error value.
 * It solves the syndrome equations over GF(2), with one binary unknown per
 * evaluation position.  This is deliberately separate from FR/FR-VOTE.
 * The small-instance limits are intentional: minimum-weight binary syndrome
 * decoding is combinatorial, and this prototype enumerates the affine
 * solution space only when its dimension is at most 20. */
static int decode_common_value_positions(int common_value, int expected_weight,
                                         int verbose) {
  if (common_value <= 0 || common_value >= FS) {
    fprintf(stderr, "# COMMON-BINARY: requires a known nonzero common value\n");
    return -1;
  }
  const int n = npts;
  const int nb = count_basis_upto(M_SYND);
  const int nr = nb * FM;
  if (n > 4096 || nr > 8192) {
    printf("# COMMON-BINARY: prototype limit exceeded (n=%d, binary rows=%d; "
           "limits 4096/8192)\n",
           n, nr);
    return -1;
  }
  const int words = (n + 1 + 63) / 64;
  uint64_t *mat = calloc((size_t)nr * words, sizeof(uint64_t));
  int *pivot_col = malloc((size_t)(nr < n ? nr : n) * sizeof(int));
  if (!mat || !pivot_col) {
    free(mat);
    free(pivot_col);
    fprintf(stderr, "# COMMON-BINARY: allocation failed\n");
    return -1;
  }
  const fe ic = inv((fe)common_value);
  int row = 0;
  for (int bi = 0; bi < nb; ++bi) {
    if (basis[bi].rho > M_SYND)
      continue;
    fe rhs = mul(basis_syndrome(bi), ic);
    for (int bit = 0; bit < FM; ++bit, ++row) {
      uint64_t *r = mat + (size_t)row * words;
      for (int p = 0; p < n; ++p)
        if ((basis_value_at(bi, p) >> bit) & 1u)
          r[p >> 6] |= UINT64_C(1) << (p & 63);
      if ((rhs >> bit) & 1u)
        r[n >> 6] |= UINT64_C(1) << (n & 63);
    }
  }
  /* Reduced row-echelon form over GF(2). */
  int rank = 0;
  for (int col = 0; col < n && rank < row; ++col) {
    int sel = rank;
    while (sel < row &&
           !((mat[(size_t)sel * words + (col >> 6)] >> (col & 63)) & 1u))
      ++sel;
    if (sel == row)
      continue;
    if (sel != rank)
      for (int w = 0; w < words; ++w) {
        uint64_t t = mat[(size_t)rank * words + w];
        mat[(size_t)rank * words + w] = mat[(size_t)sel * words + w];
        mat[(size_t)sel * words + w] = t;
      }
    for (int rr = 0; rr < row; ++rr)
      if (rr != rank &&
          ((mat[(size_t)rr * words + (col >> 6)] >> (col & 63)) & 1u))
        for (int w = 0; w < words; ++w)
          mat[(size_t)rr * words + w] ^= mat[(size_t)rank * words + w];
    pivot_col[rank++] = col;
  }
  for (int rr = rank; rr < row; ++rr) {
    int any = 0;
    for (int w = 0; w < (n + 63) / 64; ++w)
      any |= mat[(size_t)rr * words + w] != 0;
    if (!any && ((mat[(size_t)rr * words + (n >> 6)] >> (n & 63)) & 1u)) {
      printf("# COMMON-BINARY: inconsistent equations for common value %d\n",
             common_value);
      free(mat);
      free(pivot_col);
      return 0;
    }
  }
  uint8_t *is_pivot = calloc((size_t)n, 1);
  int *free_col = malloc((size_t)(n - rank + 1) * sizeof(int));
  if (!is_pivot || !free_col) {
    free(mat);
    free(pivot_col);
    free(is_pivot);
    free(free_col);
    return -1;
  }
  for (int i = 0; i < rank; ++i)
    is_pivot[pivot_col[i]] = 1;
  int nf = 0;
  for (int c = 0; c < n; ++c)
    if (!is_pivot[c])
      free_col[nf++] = c;
  printf("# COMMON-BINARY: GF(2) system %d x %d, rank=%d, nullity=%d\n", row, n,
         rank, nf);
  if (nf > 20) {
    printf("# COMMON-BINARY: nullity %d exceeds exact-search cap 20; no "
           "position claim\n",
           nf);
    free(mat);
    free(pivot_col);
    free(is_pivot);
    free(free_col);
    return 0;
  }
  /* Diagnostic: exact minimum distance of the binary kernel. */
  int kernel_dmin = n + 1;
  uint8_t *kx = calloc((size_t)n, 1);
  if (!kx) {
    free(mat);
    free(pivot_col);
    free(is_pivot);
    free(free_col);
    return -1;
  }
  for (uint64_t km = 1; km < (UINT64_C(1) << nf); ++km) {
    memset(kx, 0, (size_t)n);
    for (int j = 0; j < nf; ++j)
      kx[free_col[j]] = (uint8_t)((km >> j) & 1u);
    for (int i = 0; i < rank; ++i) {
      const uint64_t *r = mat + (size_t)i * words;
      int v = 0;
      for (int j = 0; j < nf; ++j)
        if (kx[free_col[j]] &&
            ((r[free_col[j] >> 6] >> (free_col[j] & 63)) & 1u))
          v ^= 1;
      kx[pivot_col[i]] = (uint8_t)v;
    }
    int kw = 0;
    for (int p = 0; p < n; ++p)
      kw += kx[p];
    if (kw < kernel_dmin)
      kernel_dmin = kw;
  }
  printf("# COMMON-BINARY kernel minimum distance: %d; guaranteed unique "
         "radius: %d\n",
         kernel_dmin, (kernel_dmin - 1) / 2);
  free(kx);
  uint8_t *x = calloc((size_t)n, 1);
  uint8_t *bestx = calloc((size_t)n, 1);
  int bestwt = n + 1, best_count = 0;
  uint64_t total = UINT64_C(1) << nf;
  for (uint64_t mask = 0; mask < total; ++mask) {
    memset(x, 0, (size_t)n);
    for (int j = 0; j < nf; ++j)
      x[free_col[j]] = (uint8_t)((mask >> j) & 1u);
    for (int i = 0; i < rank; ++i) {
      const uint64_t *r = mat + (size_t)i * words;
      int v = (int)((r[n >> 6] >> (n & 63)) & 1u);
      for (int j = 0; j < nf; ++j)
        if (x[free_col[j]] &&
            ((r[free_col[j] >> 6] >> (free_col[j] & 63)) & 1u))
          v ^= 1;
      x[pivot_col[i]] = (uint8_t)v;
    }
    int wt = 0;
    for (int p = 0; p < n; ++p)
      wt += x[p];
    /* Certify the reconstructed support against every used field syndrome.
     * This remains valid when recv also contains an unknown codeword. */
    int ok = 1;
    for (int bi = 0; bi < nb && ok; ++bi)
      if (basis[bi].rho <= M_SYND) {
        fe acc = 0;
        for (int p = 0; p < n; ++p)
          if (x[p])
            acc ^= basis_value_at(bi, p);
        if (acc != mul(basis_syndrome(bi), ic))
          ok = 0;
      }
    if (ok) {
      if (wt < bestwt) {
        bestwt = wt;
        best_count = 1;
        memcpy(bestx, x, (size_t)n);
      } else if (wt == bestwt) {
        ++best_count;
      }
    }
  }
  if (best_count == 1) {
    if (verbose) {
      printf("# COMMON-BINARY positions (zero-based):");
      for (int p = 0; p < n; ++p)
        if (bestx[p])
          printf(" %d", p);
      putchar('\n');
    }
    int same = 0;
    for (int e = 0; e < expected_weight; ++e)
      if (bestx[true_pos[e]])
        ++same;
    printf("# COMMON-BINARY minimum-weight support: %d; injected-position "
           "comparison: %d/%d\n",
           bestwt, same, expected_weight);
  }
  printf("# COMMON-BINARY: %s (searched %llu affine solutions)\n",
         best_count == 1  ? "unique minimum-weight position set certified"
         : best_count > 1 ? "ambiguous minimum-weight position sets"
                          : "no certified solution found",
         (unsigned long long)total);
  free(mat);
  free(pivot_col);
  free(is_pivot);
  free(free_col);
  free(x);
  free(bestx);
  return best_count == 1 ? 1 : 0;
}
typedef struct {
  int i, j, w, depth;
} PPt;
#define COMMON_FN_pp_cmp
#include "../common/common_a.h"

static int poly_force_regular = 0;
static int poly_setup_impl(int e, int Mx, NBas *B);
/* weights of the single place at infinity (both x and y have poles there) */
#define COMMON_FN_single_inf_weights
#include "../common/common_a.h"
static int poly_setup(int e, int Mx, NBas *B) {
  int rc = poly_setup_impl(e, Mx, B);
  int wx, wy;
  if (rc != 0 && hermitian_q == 0 && single_inf_weights(e, &wx, &wy)) {
    poly_force_regular = 1;
    rc = poly_setup_impl(e, Mx, B);
    poly_force_regular = 0;
  }
  return rc;
}
#define COMMON_FN_poly_setup_impl
#include "../common/common_a.h"

/* -------------------------------------------------------------------------
 * Kötter / O'Sullivan one-point error-value update (generic rational edge).
 * Functions are represented in the Apéry module basis x^a z_b.  The
 * multiplication table is derived from the same Newton-cone reductions used
 * by the syndrome engine; no interpolation matrix or per-error solve occurs.
 * ------------------------------------------------------------------------- */
typedef struct {
  int a, b;
  fe v;
} KTerm;
typedef struct {
  KTerm *t;
  int n;
} KPoly;
static int kotter_xmul_ready = 0;
static int kotter_kappa = 0, kotter_amax = 0, kotter_maxw = 0;
static int kotter_axis = 0; /* 0:Y^-1, 1:X, 2:X^-1, 3:Y */
static int kotter_lam[128], kotter_zi[128], kotter_zj[128];
static KPoly kotter_E[12000];
static KPoly kotter_C[128][128];
static fe *kotter_f = NULL, *kotter_g = NULL;
static int kotter_stride_a, kotter_stride_b;

#define COMMON_FN_kidx
#include "../common/common_a.h"
#define COMMON_FN_kpoly_from_dense
#include "../common/common_a.h"
#define COMMON_FN_kotter_nf
#include "../common/common_a.h"
#define COMMON_FN_kotter_toggle_poly
#include "../common/common_a.h"
#define COMMON_FN_kotter_prepare_module
#include "../common/common_a.h"
#define COMMON_FN_kotter_rho
#include "../common/common_a.h"
#define COMMON_FN_kotter_syndrome
#include "../common/common_a.h"
#define COMMON_FN_kotter_mu
#include "../common/common_a.h"
#define COMMON_FN_kotter_partial_curve
#include "../common/common_a.h"

/* Differentiate a function on F(X,Y)=0 with respect to the selected
 * pole coordinate x (one of X, X^-1, Y, Y^-1). */
#define COMMON_FN_kotter_eval_derivative
#include "../common/common_a.h"

#define COMMON_FN_resolve_by_kotter
#include "../common/common_a.h"

/* syndromes of the received word: direct for pole order <= M, 0 above */
#define COMMON_FN_poly_syndromes
#include "../common/common_a.h"
/* Explicit BMS doubled-syndrome matrix diagnostic.
 * For basis functions f_i with rho(f_i) <= floor(M/2), form
 *     S2[i,j] = S(f_i f_j) = sum_k e_k f_i(P_k) f_j(P_k).
 * This is the finite square submatrix of the product-syndrome array
 * (the 2Sigma construction).  The normal BMS path accesses the same entries
 * implicitly through pp_shift()/poly_xdisc(); this routine materializes them
 * only for a small diagnostic run and checks them against pp_S.
 */
static int bms2_check_enabled = 0;
static int bms2_syndrome_check(void) {
  int ids[MAXB], r = 0, mismatch = 0, entries = 0;
  if (!use_poly || !pp_S || !bas_ei || !bas_ej) {
    puts("# BMS2: unavailable (Newton monomial syndrome table is not active)");
    return -1;
  }
  for (int bi = 0; bi < nbasis; ++bi)
    if (basis[bi].rho <= M_SYND / 2)
      ids[r++] = bi;
  if (r <= 0) {
    puts("# BMS2: empty product-syndrome matrix");
    return -1;
  }
  /* This explicit O(r^3) diagnostic is intentionally limited to small
   * instances; the production BMS path does not materialize this matrix. */
  if (r > 256) {
    printf("# BMS2: extraction skipped (matrix dimension %d exceeds diagnostic "
           "cap 256)\n",
           r);
    return -1;
  }
  fe *mat = calloc((size_t)r * (size_t)r, sizeof(fe));
  if (!mat) {
    puts("# BMS2: allocation failed");
    return -1;
  }
  for (int i = 0; i < r; ++i) {
    int bi = ids[i];
    for (int j = 0; j < r; ++j) {
      int bj = ids[j];
      fe v = 0;
      for (int z = 0; z < nz_cnt; ++z) {
        int k = nz_idx[z];
        fe vi = basis_value_at(bi, k);
        fe vj = basis_value_at(bj, k);
        v ^= mul(recv[k], mul(vi, vj));
      }
      mat[(size_t)i * r + j] = v;
      int t = pp_at(bas_ei[bi] + bas_ei[bj], bas_ej[bi] + bas_ej[bj]);
      if (t < 0 || pp_w[t] > M_SYND || pp_S[t] != v)
        ++mismatch;
      else
        ++entries;
    }
  }
  /* Reduced row-echelon form over GF(2^m).  We retain pivot columns so
   * that the full nullspace, not just the rank, is available below. */
  int *pivot_col = malloc((size_t)r * sizeof(*pivot_col));
  if (!pivot_col) {
    free(mat);
    puts("# BMS2: pivot allocation failed");
    return -1;
  }
  int rank = 0;
  for (int col = 0; col < r; ++col) {
    int piv = rank;
    while (piv < r && mat[(size_t)piv * r + col] == 0)
      ++piv;
    if (piv == r)
      continue;
    if (piv != rank)
      for (int j = 0; j < r; ++j) {
        fe tmp = mat[(size_t)rank * r + j];
        mat[(size_t)rank * r + j] = mat[(size_t)piv * r + j];
        mat[(size_t)piv * r + j] = tmp;
      }
    fe ip = inv(mat[(size_t)rank * r + col]);
    for (int j = 0; j < r; ++j)
      mat[(size_t)rank * r + j] = mul(mat[(size_t)rank * r + j], ip);
    for (int i = 0; i < r; ++i) {
      if (i == rank)
        continue;
      fe c = mat[(size_t)i * r + col];
      if (!c)
        continue;
      for (int j = 0; j < r; ++j)
        mat[(size_t)i * r + j] ^= mul(c, mat[(size_t)rank * r + j]);
    }
    pivot_col[rank++] = col;
  }
  int nullity = r - rank;
  printf("# BMS2: explicit product-syndrome matrix %d x %d, ", r, r);
  printf("rank=%d, nullity=%d, injected errors=%d\n", rank, nullity, nz_cnt);
  printf("# BMS2: checked entries=%d, mismatches=%d; entries are ", entries,
         mismatch);
  puts("S_ij = sum_e e_k f_i(P_k) f_j(P_k) = S(f_i f_j)");
  if (mismatch || nullity <= 0) {
    if (!nullity)
      puts("# BMS2: nullspace is trivial; cannot extract common zeros");
    free(pivot_col);
    free(mat);
    return mismatch ? -1 : rank;
  }
  if (nullity > 512 || r > 2048) {
    printf("# BMS2: extraction skipped (r=%d, nullity=%d; diagnostic cap "
           "r<=2048, nullity<=512)\n",
           r, nullity);
    free(pivot_col);
    free(mat);
    return rank;
  }
  uint8_t *is_pivot = calloc((size_t)r, 1);
  fe *ker = calloc((size_t)nullity * (size_t)r, sizeof(fe));
  if (!is_pivot || !ker) {
    free(is_pivot);
    free(ker);
    free(pivot_col);
    free(mat);
    puts("# BMS2: nullspace allocation failed");
    return -1;
  }
  for (int i = 0; i < rank; ++i)
    is_pivot[pivot_col[i]] = 1;
  int q = 0;
  for (int free_col = 0; free_col < r; ++free_col)
    if (!is_pivot[free_col]) {
      fe *v = ker + (size_t)q * r;
      v[free_col] = 1;
      for (int i = 0; i < rank; ++i)
        v[pivot_col[i]] = mat[(size_t)i * r + free_col];
      ++q;
    }
  /* A point is a common zero precisely when every nullspace function
   * evaluates to zero there.  For a full-row-rank error evaluation matrix,
   * these common zeros are the error support. */
  int found[MAXT + 1], nfound = 0, too_many = 0;
  for (int p = 0; p < npts; ++p) {
    int common_zero = 1;
    for (int h = 0; h < nullity && common_zero; ++h) {
      const fe *v = ker + (size_t)h * r;
      fe value = 0;
      for (int j = 0; j < r; ++j)
        if (v[j])
          value ^= mul(v[j], basis_value_at(ids[j], p));
      if (value)
        common_zero = 0;
    }
    if (common_zero) {
      if (nfound < MAXT)
        found[nfound++] = p;
      else
        too_many = 1;
    }
  }
  printf("# BMS2: nullspace common-zero candidates=%s%d\n",
         too_many ? ">=" : "", nfound);
  if (!too_many && nfound > 0 && resolve_by_values(found, &nfound)) {
    int same = 0;
    for (int i = 0; i < nfound; ++i)
      for (int j = 0; j < NUM_ERRORS; ++j)
        if (found[i] == true_pos[j] && err_val[i] == recv[true_pos[j]]) {
          ++same;
          break;
        }
    printf("# BMS2: value solve recovered=%d, exact position/value "
           "matches=%d/%d -> %s\n",
           nfound, same, NUM_ERRORS,
           (nfound == NUM_ERRORS && same == NUM_ERRORS) ? "SUCCESS"
                                                        : "MISMATCH");
  } else {
    puts("# BMS2: value solve failed (candidate set is not the exact error "
         "support)");
  }
  free(is_pivot);
  free(ker);
  free(pivot_col);
  free(mat);
  return mismatch ? -1 : rank;
}

/* relation check on the known range (dependent points <= M) */
#define COMMON_FN_poly_selfcheck
#include "../common/common_a.h"
/* weight-n points: S(p) = lam*X_n + K, X_n the (unknown) syndrome of the rep */
#define COMMON_FN_poly_prepare
#include "../common/common_a.h"
#define COMMON_FN_poly_finalize
#include "../common/common_a.h"
#define COMMON_FN_vnew
#include "../common/common_a.h"
#define COMMON_FN_pp_shift
#include "../common/common_a.h"
/* out = x^(rep c) * f ,  f of pole order bsrc */
#define COMMON_FN_vmul_b
#include "../common/common_a.h"
#define COMMON_FN_vaxpy_b
#include "../common/common_a.h"
#define COMMON_FN_poly_xdisc
#include "../common/common_a.h"
#define COMMON_FN_poly_ext_known
#include "../common/common_a.h"
#define COMMON_FN_ext_known_b
#include "../common/common_a.h"
#define COMMON_FN_xdisc_b
#include "../common/common_a.h"
/* does the polynomial f (pole order b) not vanish at position k */
#define COMMON_FN_poly_nonzero
#include "../common/common_a.h"
/* Exact NTT convolution for the majority-vote candidate counts.
 * MOD is larger than M_EXT, so every coefficient is an exact integer count,
 * not merely a residue. */
#define FRV_NTT_MOD 998244353u
#define FRV_NTT_ROOT 3u
#define COMMON_FN_frv_mod_pow
#include "../common/common_a.h"
#define COMMON_FN_frv_ntt
#include "../common/common_a.h"
#define COMMON_FN_frv_build_vote_convolutions
#include "../common/common_a.h"

/* Build sparse supports once after the FR kernel has produced its locators.
 * The ancestor of a pole order i depends only on i and the locator ideal, not
 * on the syndrome order n; precomputing it removes the inner generator scan
 * from every majority-vote step. */
#define COMMON_FN_frv_build_sparse
#include "../common/common_a.h"
#define COMMON_FN_poly_ext_known_sparse
#include "../common/common_a.h"
#define COMMON_FN_poly_nonzero_sparse
#include "../common/common_a.h"

static int vote_position(int n, Result *R, int verbose) {
  fe pred[MAXGEN], dv[MAXGEN];
  int validg[MAXGEN], dc[MAXGEN], nd = 0, ncand = 0;
  if (use_poly)
    poly_prepare(n);
  for (int g = 0; g < ngen; ++g) {
    int m = n - gens[g].b;
    validg[g] = (m >= 0 && in_H[m]);
    if (validg[g]) {
      fe an, known = (use_poly && frv_support_ready)
                         ? poly_ext_known_sparse(g, m, n, &an)
                         : ext_known_b(gens[g].f, gens[g].b, m, n, &an);
      if (!an) {
        fprintf(stderr, "vote: zero leading coefficient (n=%d)\n", n);
        return -1;
      }
      pred[g] = mul(known, inv(an));
    }
  }
  if (frv_vote_conv_ready && frv_support_ready) {
    /* Count all (i,j) pairs with i+j=n by locator ancestor using exact
     * integer convolutions.  Group equal predicted field values afterwards. */
    for (int g = 0; g < ngen; ++g) {
      uint32_t cnt = frv_vote_counts[(size_t)g * frv_vote_count_len +
                                     (size_t)(n - M_SYND - 1)];
      if (!validg[g] || !cnt)
        continue;
      ncand += (int)cnt;
      int s = 0;
      while (s < nd && dv[s] != pred[g])
        ++s;
      if (s == nd) {
        dv[nd] = pred[g];
        dc[nd] = 0;
        ++nd;
      }
      dc[s] += (int)cnt;
    }
  } else {
    /* Exact reference path, retained as a fallback. */
    for (int i = 0; i <= n; ++i) {
      int j = n - i, anc = -1, s;
      if (!in_H[i] || is_piv[i] || !in_H[j] || colused[j])
        continue;
      anc = frv_support_ready ? frv_ancestor[i] : -1;
      if (!frv_support_ready) {
        for (int g = 0; g < ngen; ++g)
          if (gens[g].b <= i && in_H[i - gens[g].b]) {
            anc = g;
            break;
          }
      }
      if (anc < 0 || !validg[anc])
        continue;
      ++ncand;
      for (s = 0; s < nd; ++s)
        if (dv[s] == pred[anc])
          break;
      if (s == nd) {
        dv[nd] = pred[anc];
        dc[nd] = 0;
        ++nd;
      }
      ++dc[s];
    }
  }
  if (nd == 0) {
    fprintf(stderr, "vote: no candidates at n=%d\n", n);
    return -1;
  }
  int best = 0, second = 0;
  for (int s = 1; s < nd; ++s)
    if (dc[s] > dc[best])
      best = s;
  for (int s = 0; s < nd; ++s)
    if (s != best && dc[s] > second)
      second = dc[s];
  xhat[n] = dv[best];
  if (use_poly)
    poly_finalize(n, xhat[n]);
  int margin = dc[best] - second;
  if (frv_vote_conv_ready && frv_support_ready && margin <= 0) {
    /* The convolution gives exact vote counts, but not the order in which
     * equal-count predictions first appeared.  Re-run only tied steps with
     * the original i-ascending scan to preserve the previous tie-break. */
    nd = ncand = 0;
    for (int i = 0; i <= n; ++i) {
      int j = n - i, anc = frv_ancestor[i], ss;
      if (anc < 0 || !in_H[j] || colused[j] || !validg[anc])
        continue;
      ++ncand;
      for (ss = 0; ss < nd; ++ss)
        if (dv[ss] == pred[anc])
          break;
      if (ss == nd) {
        dv[nd] = pred[anc];
        dc[nd] = 0;
        ++nd;
      }
      ++dc[ss];
    }
    best = 0;
    second = 0;
    for (int ss = 1; ss < nd; ++ss)
      if (dc[ss] > dc[best])
        best = ss;
    for (int ss = 0; ss < nd; ++ss)
      if (ss != best && dc[ss] > second)
        second = dc[ss];
    margin = dc[best] - second;
  }
  ++R->vote_steps;
  if (margin < R->vote_min_margin)
    R->vote_min_margin = margin;
  if (margin <= 0)
    ++R->vote_tie;
  int right = true_syndrome(n) == xhat[n];
  if (!right)
    ++R->vote_wrong;
  if (verbose)
    printf("#   vote n=%d: %d candidates, %d predictions, winner %d votes, "
           "runner-up %d%s\n",
           n, ncand, nd, dc[best], second,
           right ? "  (= true syndrome)" : "  (WRONG)");
  return 0;
}

static void bms_cleanup(void);

/* ================= 純粋なFeng-Rao多数決復号 ==========================
 * 誤り位置消去イデアルは、Sakata/BMSの逐次更新ではなく、
 * Feng-Raoシンドローム行列の核（feng_rao_reduce）から構成する。
 * その最小半群生成元を使ってFeng-Rao多数決を行う。
 * Newton多項式シンドローム表現を必須とし、従来VOTEの補間双対基底は使わない。
 */
static int decode_fr_vote_pass(Result *R, int verbose, int quiet,
                               int row_limit) {
  double t0 = now();
  int nrows, nl, nsel = 0, nfound = 0, overflow = 0;
  int sel[MAXGEN];

  memset(R, 0, sizeof *R);
  R->vote_min_margin = 1 << 30;
  if (!use_poly) {
    fprintf(stderr, "FR-VOTE requires the Newton monomial syndrome path; "
                    "enable it with the default Newton setup (do not use "
                    "-nopoly/-nonewton).\n");
    R->failed = 1;
    return -1;
  }

  memset(xhat, 0, sizeof xhat);
  memset(is_piv, 0, sizeof is_piv);
  memset(colused, 0, sizeof colused);
  bms_cleanup();

  nrows = feng_rao_reduce(row_limit);
  if (nrows < 0) {
    fprintf(stderr, "FR-VOTE: Feng-Rao reduction failed.\n");
    R->failed = 1;
    return -1;
  }
  nl = count_basis_upto(L_DEG);

  /* Feng-Rao簡約のピボット階段を半群次数の集合へ移す。 */
  for (int i = 0; i < nrows; ++i) {
    if (piv_of_row[i] >= 0) {
      int b = basis[i].rho;
      int c = basis[piv_of_row[i]].rho;
      if (b < SGMAX) {
        is_piv[b] = 1;
        R->rowset[b] = 1;
      }
      if (c < SGMAX) {
        colused[c] = 1;
        R->colset[c] = 1;
      }
      ++R->T;
    }
  }
  if (R->T == 0) {
    R->resolved = 1;
    R->t_main = now() - t0;
    return 0;
  }

  /* 非ピボット行は誤り位置消去関数になる。
   * Weierstrass半群で割り切れない最小生成元だけを残す。 */
  for (int b = 0; b <= L_DEG; ++b) {
    int i, minimal = 1;
    if (!in_H[b] || is_piv[b])
      continue;
    i = idx_of_ord[b];
    if (i < 0 || i >= nl || i >= nrows || piv_of_row[i] >= 0)
      continue;
    for (int q = 0; q < ngenH; ++q) {
      int a = b - genH[q];
      if (a >= 0 && in_H[a] && !is_piv[a]) {
        minimal = 0;
        break;
      }
    }
    if (!minimal)
      continue;
    if (ngen >= MAXGEN) {
      fprintf(stderr, "FR-VOTE: too many locator generators.\n");
      R->failed = 1;
      bms_cleanup();
      return -1;
    }
    gens[ngen].b = b;
    gens[ngen].d = 0;
    gens[ngen].f = vnew();
    for (int k = 0; k <= i; ++k) {
      fe c = coefm[i][k];
      if (!c)
        continue;
      int z = pp_at(bas_ei[k], bas_ej[k]);
      if (z < 0 || z >= pp_upto[b]) {
        fprintf(stderr,
                "FR-VOTE: locator coefficient is outside Newton table "
                "(b=%d, basis=%d, index=%d).\n",
                b, k, z);
        R->failed = 1;
        bms_cleanup();
        return -1;
      }
      gens[ngen].f[z] ^= c;
    }
    ++ngen;
  }

  if (ngen == 0) {
    fprintf(
        stderr,
        "FR-VOTE: no locator generators were obtained from the FR kernel.\n");
    R->failed = 1;
    return -1;
  }
  if (frv_build_sparse() != 0) {
    fprintf(stderr, "FR-VOTE: cannot allocate sparse locator supports.\n");
    R->failed = 1;
    bms_cleanup();
    return -1;
  }

  /* 未知のg層のシンドロームをFeng-Rao多数決で順に復元する。 */
  for (int n = M_SYND + 1; n <= M_EXT; ++n) {
    if (vote_position(n, R, verbose) != 0) {
      R->failed = 1;
      bms_cleanup();
      return -1;
    }
  }
  R->t_main = now() - t0;

  /* Feng-Rao限界に従って必要な消去関数を選び、その共通零点を誤り位置とする。 */
  {
    int bmax = M_EXT - 2 * GENUS + 1 - R->T;
    for (int g = 0; g < ngen; ++g)
      if (gens[g].b <= bmax)
        sel[nsel++] = g;
  }
  if (!quiet) {
    printf("# FR-VOTE: %d FR-kernel locator generators, %d used (rho <= %d)\n",
           ngen, nsel, M_EXT - 2 * GENUS + 1 - R->T);
    printf("# FR-VOTE: staircase of %d elements; %d voted syndromes, "
           "smallest margin %d, %d wrong, %d ties\n",
           R->T, R->vote_steps, R->vote_min_margin, R->vote_wrong, R->vote_tie);
  }

  t0 = now();
  if (nsel == 0) {
    fprintf(stderr,
            "FR-VOTE: no locator generators satisfy the Feng-Rao bound.\n");
    R->failed = 1;
    bms_cleanup();
    return -1;
  }
  for (int k = 0; k < npts; ++k) {
    int vanish = 1;
    for (int q = 0; q < nsel && vanish; ++q)
      if (frv_support_ready ? poly_nonzero_sparse(sel[q], k)
                            : poly_nonzero(gens[sel[q]].f, gens[sel[q]].b, k))
        vanish = 0;
    if (vanish) {
      if (nfound < MAXT)
        R->pos[nfound++] = k;
      else
        overflow = 1;
    }
  }
  R->nfound = nfound;
  R->overflow = overflow;
  R->t_extract = now() - t0;
  if (!quiet) {
    puts("# FR-VOTE locator zero counts on the evaluation-point set:");
    for (int q = 0; q < nsel; ++q) {
      int zeros = 0, true_hits = 0;
      for (int p = 0; p < npts; ++p) {
        int iszero = frv_support_ready
                         ? !poly_nonzero_sparse(sel[q], p)
                         : !poly_nonzero(gens[sel[q]].f, gens[sel[q]].b, p);
        if (iszero) {
          ++zeros;
          for (int e = 0; e < NUM_ERRORS; ++e)
            if (true_pos[e] == p) {
              ++true_hits;
              break;
            }
        }
      }
      printf(
          "#   G_%d (rho=%d): zeros=%d, injected-error points among them=%d\n",
          q, gens[sel[q]].b, zeros, true_hits);
    }
    int common_true = 0;
    for (int e = 0; e < NUM_ERRORS; ++e)
      for (int k = 0; k < R->nfound; ++k)
        if (true_pos[e] == R->pos[k]) {
          ++common_true;
          break;
        }
    printf("# FR-VOTE common zero set: %d points; injected-error points in "
           "it=%d/%d\n",
           R->nfound, common_true, NUM_ERRORS);
  }
  bms_cleanup();
  resolve_and_store(R);
  return 0;
}

static void bms_cleanup(void) {
  for (int g = 0; g < MAXGEN; ++g) {
    free(frv_support_idx[g]);
    free(frv_support_val[g]);
    frv_support_idx[g] = NULL;
    frv_support_val[g] = NULL;
    frv_support_n[g] = 0;
  }
  frv_support_ready = 0;
  free(frv_vote_counts);
  frv_vote_counts = NULL;
  frv_vote_count_len = 0;
  frv_vote_conv_ready = 0;
  for (int g = 0; g < ngen; ++g)
    free(gens[g].f);
  ngen = 0;
  for (int m = 0; m < SGMAX; ++m) {
    free(pivvec[m]);
    pivvec[m] = NULL;
  }
}

/* Fast FR-VOTE first reduces only the rows that can produce locator
 * coefficient vectors.  This is a candidate solution, not an unchecked
 * truncation: the existing error-value solver verifies the recovered values
 * against the complete available syndrome sequence.  If it cannot certify
 * the result, retry with the original full row range. */
#define COMMON_FN_frv_known_syndromes_nonzero
#include "../common/common_a.h"
static int decode_fr_vote(Result *R, int verbose, int quiet) {
  /* Small prefixes are tried first.  A result is accepted only when the
   * existing full-syndrome error-value check certifies it; otherwise enlarge
   * the prefix and ultimately fall back to the original full reduction. */
  int limits[] = {4096, 8192, 16384, count_basis_upto(L_DEG), 0};
  const int nlimits = (int)(sizeof(limits) / sizeof(limits[0]));
  int rc = -1, previous_limit = -1;
  for (int pass = 0; pass < nlimits; ++pass) {
    int lim = limits[pass];
    if (lim > 0 && lim <= previous_limit)
      continue;
    previous_limit = lim;
    rc = decode_fr_vote_pass(R, verbose, quiet, lim);
    if (rc == 0 && R->resolved && (R->T != 0 || !frv_known_syndromes_nonzero()))
      return 0;
    if (pass + 1 < nlimits) {
      fprintf(stderr,
              "# FR-VOTE: prefix %d was not certified; expanding reduction.\n",
              lim ? lim : count_basis_upto(ROW_MAX));
      bms_cleanup();
      poly_syndromes(); /* discard tentative unknown syndromes */
    }
  }
  if (rc == 0 && R->T == 0 && frv_known_syndromes_nonzero()) {
    R->resolved = 0;
    R->failed = 1;
    return -1;
  }
  return rc;
}

static int bms_run(Result *R, int nmax, int verbose) {
  int T_ = 0;
  memset(colused, 0, sizeof colused);
  memset(is_piv, 0, sizeof is_piv);
  memset(pivvec, 0, sizeof pivvec);
  ngen = 1;
  gens[0].b = 0;
  gens[0].d = 0;
  gens[0].f = vnew();
  if (use_poly)
    gens[0].f[pp_at(0, 0)] = 1;
  else
    for (int k = 0; k < npts; ++k)
      gens[0].f[k] = 1;

  for (int n = 0; n <= nmax; ++n) {
    int anyfail = 0;
    if (n > M_SYND && vote_position(n, R, verbose) != 0)
      return -1;
    for (int g = 0; g < ngen; ++g) {
      int m = n - gens[g].b;
      gens[g].d = (m >= 0 && in_H[m]) ? xdisc_b(gens[g].f, gens[g].b, m, n) : 0;
      if (gens[g].d)
        anyfail = 1;
    }
    if (!anyfail)
      continue;
    for (int a = 0; a <= n; ++a) {
      int m = n - a, src = -1;
      if (!in_H[a] || is_piv[a] || !in_H[m] || colused[m])
        continue;
      for (int g = 0; g < ngen; ++g)
        if (gens[g].d && gens[g].b <= a && in_H[a - gens[g].b]) {
          src = g;
          break;
        }
      if (src < 0)
        continue;
      fe *f = vnew();
      vmul_b(f, a - gens[src].b, gens[src].f, gens[src].b);
      fe d = xdisc_b(f, a, m, n);
      if (!d) {
        fprintf(stderr, "BMS: internal error (zero pivot at n=%d)\n", n);
        free(f);
        return -1;
      }
      pivvec[m] = f;
      if (use_poly)
        pivb[m] = a;
      pivd[m] = d;
      colused[m] = 1;
      is_piv[a] = 1;
      R->rowset[a] = 1;
      R->colset[m] = 1;
      ++T_;
    }
    Gen ng[MAXGEN];
    uint8_t reused[MAXGEN];
    int nn = 0;
    memset(reused, 0, sizeof reused);
    for (int b = 0; b <= nmax; ++b) {
      int minimal = 1, og = -1;
      if (!in_H[b] || is_piv[b])
        continue;
      for (int s = 0; s < ngenH; ++s)
        if (b - genH[s] >= 0 && in_H[b - genH[s]] && !is_piv[b - genH[s]]) {
          minimal = 0;
          break;
        }
      if (!minimal)
        continue;
      if (nn >= MAXGEN) {
        fprintf(stderr, "BMS: too many generators\n");
        return -1;
      }
      for (int g = 0; g < ngen; ++g)
        if (gens[g].b == b)
          og = g;
      if (og >= 0) {
        ng[nn] = gens[og];
        reused[og] = 1;
      } else {
        int src = -1, m = n - b;
        for (int g = 0; g < ngen; ++g)
          if (gens[g].b <= b && in_H[b - gens[g].b]) {
            src = g;
            break;
          }
        if (src < 0) {
          fprintf(stderr, "BMS: no source for generator %d\n", b);
          return -1;
        }
        ng[nn].b = b;
        ng[nn].f = vnew();
        vmul_b(ng[nn].f, b - gens[src].b, gens[src].f, gens[src].b);
        ng[nn].d = (m >= 0 && in_H[m]) ? xdisc_b(ng[nn].f, b, m, n) : 0;
      }
      {
        int m = n - ng[nn].b;
        if (m >= 0 && in_H[m] && ng[nn].d) {
          if (!colused[m] || !pivvec[m]) {
            fprintf(stderr, "BMS: inconsistent state (n=%d, b=%d)\n", n, b);
            return -1;
          }
          vaxpy_b(ng[nn].f, mul(ng[nn].d, inv(pivd[m])), pivvec[m],
                  use_poly ? pivb[m] : 0);
          ng[nn].d = 0;
        }
      }
      ++nn;
    }
    for (int g = 0; g < ngen; ++g)
      if (!reused[g])
        free(gens[g].f);
    for (int g = 0; g < nn; ++g)
      gens[g] = ng[g];
    ngen = nn;
  }
  R->T = T_;
  return 0;
}

static int decode_bms(Result *R, int use_vote, int verbose, int quiet) {
  const char *name = use_vote ? "VOTE" : "BMS";
  const int Mtop = use_vote ? M_EXT : M_SYND;
  double t0 = now();
  memset(R, 0, sizeof *R);
  R->vote_min_margin = 1 << 30;
  memset(xhat, 0, sizeof xhat);
  if (bms_run(R, Mtop, verbose) != 0) {
    R->failed = 1;
    bms_cleanup();
    return -1;
  }
  R->t_main = now() - t0;
  int bmax = use_vote ? Mtop - 2 * GENUS + 1 - R->T : L_DEG;
  int nsel = 0, sel[MAXGEN];
  for (int g = 0; g < ngen; ++g)
    if (gens[g].b <= bmax)
      sel[nsel++] = g;
  if (!quiet) {
    printf("# %-4s: %d generators of E, %d with rho <= %d\n", name, ngen, nsel,
           bmax);
    printf("# %-4s: staircase of %d elements -> estimated t = %d\n", name, R->T,
           R->T);
    if (use_vote)
      printf("# %-4s: %d voted syndromes, smallest margin %d, %d wrong (vs. "
             "simulated truth), %d ties\n",
             name, R->vote_steps, R->vote_min_margin, R->vote_wrong,
             R->vote_tie);
  }
  if (R->T == 0) {
    bms_cleanup();
    return 0;
  }
  t0 = now();
  int nfound = 0, overflow = 0;
  for (int k = 0; k < npts; ++k) {
    int vanish = nsel > 0;
    for (int s = 0; s < nsel && vanish; ++s)
      if (use_poly ? poly_nonzero(gens[sel[s]].f, gens[sel[s]].b, k)
                   : gens[sel[s]].f[k])
        vanish = 0;
    if (vanish) {
      if (nfound < MAXT)
        R->pos[nfound++] = k;
      else
        overflow = 1;
    }
  }
  R->nfound = nfound;
  R->overflow = overflow;
  R->t_extract = now() - t0;
  bms_cleanup();
  resolve_and_store(R);
  return 0;
}

/* ---- error simulation / verification ---- */
static fe true_val[MAXT];

/* Print the injected values next to the values recovered by one decoder. */
#define COMMON_FN_show_error_values
#include "../common/common_a.h"

static int verify(const char *name, const Result *R, int quiet) {
  int same = 0;
  if (R->failed) {
    if (!quiet)
      printf("# %-5s FAILED\n", name);
    return 0;
  }
  for (int m = 0; m < R->nfound; ++m)
    for (int e = 0; e < NUM_ERRORS; ++e)
      if (true_pos[e] == R->pos[m] && true_val[e] == R->val[m])
        ++same;
  int ok = !R->overflow && R->resolved && R->nfound == NUM_ERRORS &&
           same == NUM_ERRORS;
  if (!quiet)
    printf("# %-5s %d of %d errors recovered with the correct value, %d "
           "reported -> %s\n",
           name, same, NUM_ERRORS, R->nfound, ok ? "OK" : "MISMATCH");
  return ok;
}
#define COMMON_FN_total_time
#include "../common/common_a.h"

static int fixed_error_value = 0; /* 0=random nonzero; otherwise force every
                                     injected error to this field element */
static uint64_t rng_s = 88172645463325252ULL;
static uint64_t rnd(void) {
  rng_s ^= rng_s << 13;
  rng_s ^= rng_s >> 7;
  rng_s ^= rng_s << 17;
  return rng_s;
}

/* draw NUM_ERRORS random errors; fills r (length npts), true_pos/true_val */
static void make_errors(fe *r) {
  memset(r, 0, sizeof(fe) * npts);
  for (int e = 0; e < NUM_ERRORS; ++e) {
    int p, dup;
    do {
      p = (int)(rnd() % (uint64_t)npts);
      dup = 0;
      for (int k = 0; k < e; ++k)
        if (true_pos[k] == p)
          dup = 1;
    } while (dup);
    true_pos[e] = p;
    if (fixed_error_value > 0) {
      r[p] = (fe)fixed_error_value;
    } else {
      do {
        r[p] = (fe)(rnd() % (uint64_t)FS);
      } while (!r[p]);
    }
    true_val[e] = r[p];
  }
}
static void set_received(fe *r) {
  recv = r;
  nz_cnt = 0;
  for (int k = 0; k < npts; ++k)
    if (r[k])
      nz_idx[nz_cnt++] = k;
  if (use_poly) {
    static int checked = 0;
    poly_syndromes();
    if (!checked) {
      checked = 1;
      int bad = poly_selfcheck();
      if (bad)
        fprintf(stderr,
                "# WARNING: monomial relation self-check failed at %d "
                "points\n",
                bad);
    }
  }
}

/* ================================================================== */
/*  multi-point codes: basic algorithm  S(h_a f_b) = sum_k e_k h_a f_b */
/* ================================================================== */
static int solve_values(const fe *VG, int rG, const fe *sigma, const int *Z,
                        int nz, fe *val) {
  int W = nz + 1;
  fe *A = malloc(sizeof(fe) * (size_t)rG * W);
  for (int s = 0; s < rG; ++s) {
    for (int c = 0; c < nz; ++c)
      A[(size_t)s * W + c] = VG[(size_t)s * npts + Z[c]];
    A[(size_t)s * W + nz] = sigma[s];
  }
  for (int c = 0; c < nz; ++c) {
    int p = -1;
    for (int a = c; a < rG; ++a)
      if (A[(size_t)a * W + c]) {
        p = a;
        break;
      }
    if (p < 0) {
      free(A);
      return 0;
    }
    if (p != c)
      for (int k = 0; k < W; ++k) {
        fe t = A[(size_t)p * W + k];
        A[(size_t)p * W + k] = A[(size_t)c * W + k];
        A[(size_t)c * W + k] = t;
      }
    fe iv = inv(A[(size_t)c * W + c]);
    for (int k = c; k < W; ++k)
      A[(size_t)c * W + k] = mul(A[(size_t)c * W + k], iv);
#pragma omp parallel for schedule(static)
    for (int a = 0; a < rG; ++a) {
      fe f = A[(size_t)a * W + c];
      if (a == c || !f)
        continue;
      for (int k = c; k < W; ++k)
        A[(size_t)a * W + k] ^= mul(f, A[(size_t)c * W + k]);
    }
  }
  for (int a = nz; a < rG; ++a)
    if (A[(size_t)a * W + nz]) {
      free(A);
      return 0;
    }
  for (int c = 0; c < nz; ++c)
    val[c] = A[(size_t)c * W + nz];
  free(A);
  return 1;
}

/* ---- what parameters does this build / this curve handle? ---- */
static int limit_Mmax(int g, int n) {
  int mm = n - g -
           2; /* M+g <= n-2: injective evaluation, one point may be dropped */
  if (mm > MAXB - 2)
    mm = MAXB - 2; /* basis array holds M+1 functions */
  return mm;
}
static void print_limits(int g, int n, int t) {
  int Mmax = limit_Mmax(g, n), cap = MAXT - 2;
  puts("# ---- parameter limits (this build, this curve) ----");
  printf("#   field GF(2^m): m <= 12;  here g = %d, n = %d positions, build "
         "caps: MAXB = %d, MAXT = %d\n",
         g, n, MAXB, MAXT);
  if (Mmax < 2 * g) {
    printf("#   NOT decodable here: needs M >= 2g = %d but M <= %d  (n must be "
           "> 3g+1 = %d and MAXB >= 3g+3)\n",
           2 * g, Mmax, 3 * g + 1);
    return;
  }
  int tb = (Mmax - 3 * g + 1) / 2, tv = (Mmax - 2 * g + 1) / 2;
  if (tb > cap)
    tb = cap;
  if (tv > cap)
    tv = cap;
  printf("#   syndrome bound M: %d .. %d\n", 2 * g, Mmax);
  printf("#   max errors at M = %d:  basic FR/BMS %d,  majority voting %d  "
         "(designed bounds)\n",
         Mmax, tb < 0 ? 0 : tb, tv);
  int Mb = 2 * t + 3 * g - 1, Mv = 2 * t + 2 * g;
  printf("#   for t = %d errors: needs M >= %d (FR/BMS) %s, M >= %d (voting) "
         "%s%s\n",
         t, Mb, Mb <= Mmax ? "[OK]" : "[too large]", Mv,
         Mv <= Mmax ? "[OK]" : "[too large]",
         t > cap ? "  [t exceeds MAXT-2]" : "");
}

static void usage(void) {
  puts(
      "noize [options] [seed]\n"
      "  --m m            base field GF(2^m), m <= 12             (default 6)\n"
      "  --poly 0x43      primitive polynomial of GF(2^m)       (default: "
      "standard)\n"
      "  --curve bbgs|hermitian|suzuki  select a built-in curve family "
      "(default "
      "bbgs)\n"
      "  --q auto|power-of-2   BBGS parameter q (power of 2); Suzuki: "
      "q=2^(2n+1), default 8 (own engine; uses --M --errors -n)\n"
      "  --a A --b B      BBGS coprime positive parameters (default 1,2); "
      "c=a+b\n"
      "  BBGS field is GF(q^c), c=a+b; curve has c+1 terms\n"
      "  --terms \"16,0;0,1;15,4;12,16\"   custom plane curve instead (X^i "
      "Y^j, optionally \"i,j,coef\"); non-monic / unsupported models are "
      "normalised automatically (swap, Y->Y+cX^k, ...)\n"
      "  --errors t       number of injected errors              (default "
      "256)\n"
      "  --fixed-error-value v  use the same nonzero field value at every "
      "error\n"
      "  -common-binary    experimental GF(2) position-only decoder (small "
      "cases)\n"
      "  -bms2-check       build S(f_i f_j), compute its GF(2^m) nullspace,\n"
      "                    scan common zeros and solve error values (small "
      "cases)\n"
      "  --M M            syndrome bound / pole order (default 2t+2g)\n"
      "  --len L | -half  puncture: use only the first L points (or half of "
      "them) as positions\n"
      "  --place k        pole place (index from the list); default: automatic "
      "choice\n"
      "  --pole \"E2:140,E1:85\" or \"#3:100\"   multi-point divisor (E<k>: "
      "edge, #k: orbit)\n"
      "  -fr -bms -vote   one-point decoders to run (default: all)\n"
      "  -frvote          pure Feng-Rao majority voting (Newton path; no BMS, "
      "no dual basis)\n"
      "  -forney          use multivariate AG Forney-function evaluation for "
      "FR\n"
      "  -kotter          use Kötter one-point update + generalized Forney "
      "formula\n"
      "  -show-values     print injected and decoded error values\n"
      "  -strict          skip FR/BMS when t exceeds the basic bound tau "
      "(default: run them anyway)\n"
      "  -limits          print the parameter limits of this build/curve and "
      "exit\n"
      "  -basic           (multi-point) Niederreiter syndrome decoding test\n"
      "                    (default: error vector -> syndrome -> decode)\n"
      "  -encode          additionally generate a random AG codeword, add errors,\n"
      "                    decode, and verify exact recovery (with -basic)\n"
      "  -nonewton        disabled: this build requires Newton-polygon bases\n"
      "  --place k        also avoids probing every candidate place (saves "
      "setup time)\n"
      "  -n N             N random trials (summary only)       -v  votes     "
      "-list  only list places");
}

/* ================= Suzuki curve: dedicated one-point engine =================
 *   y^q + y = x^q0 (x^q + x),   q = 2^(2n+1),  q0 = 2^n,   genus g = q0 (q-1)
 * The Weierstrass semigroup at the single place at infinity is
 * <q, q+q0, q+2q0, q+2q0+1>; the plane monomials x^i y^j do not realise it, so
 * L(M P_inf) is spanned by the monomials x^a y^b z^c w^d with
 *   z = x^(2q0+1) + y^(2q0),   w = x y^(2q0) + z^(2q0)
 * of pole orders q, q+q0, q+2q0, q+2q0+1 (one monomial per semigroup element).
 * Decoding is the Feng-Rao basic algorithm on the semigroup syndrome matrix
 * S[i][j] = s(phi_i phi_j) (only function values at the points are needed),
 * followed by the univariate polynomial g(theta) = det(theta I + S0^-1 SX)
 * whose roots are the x-coordinates of the errors, and a linear solve for the
 * values. Guaranteed: t <= (M - 3g + 1) / 2.  Independent of the plane-curve
 * machinery of the rest of this file (own working arrays; uses only the field
 * above). */
static int sz_q, sz_q0, sz_g, sz_M, sz_tau, sz_ldeg, sz_rowmax;
static int sz_np;
static fe *sz_px, *sz_py;
static int *sz_first, *sz_count;
static int sz_nb;
static int *sz_rho, *sz_cnt;
static fe **sz_val;

#define COMMON_FN_sz_free_all
#include "../common/common_a.h"
#define COMMON_FN_sz_count_upto
#include "../common/common_a.h"
#define COMMON_FN_sz_enumerate
#include "../common/common_a.h"
#define COMMON_FN_sz_build_basis
#include "../common/common_a.h"
/* flat n x n matrices, stride n */
#define COMMON_FN_sz_mat_inverse
#include "../common/common_a.h"
/* characteristic polynomial det(theta I + H); H (n x n) is destroyed */
#define COMMON_FN_sz_charpoly
#include "../common/common_a.h"
/* decode one received word r (length sz_np); returns 1 when every injected
 * error was recovered with its value (true_pos / r are the simulated truth) */
#define COMMON_FN_sz_decode
#include "../common/common_a.h"
#define COMMON_FN_suzuki_run
#include "../common/common_a.h"

/* =========================================================================
 * Automatic normalisation of a user-supplied plane model (--terms).
 *
 * The decoder needs a model F(X,Y)=0 that (a) is monic in X and (b) has a
 * rational place whose Weierstrass semigroup the Newton-polygon engine can
 * certify (a primitive edge, lattice length 1).  Both are properties of the
 * COORDINATES, not of the curve.  Affine-plane automorphisms keep the
 * affine rational points (= code positions, up to relabelling) and the ring
 * of regular functions, so we search for one that makes the model supported:
 *    swap X<->Y;   Y -> Y + c X^k;   X -> X + c Y^k   (k >= 0, c in GF(2^m))
 * The shear Y -> Y + aX makes any curve monic in X (top form non-zero at a);
 * the substitutions with c a root of an edge polynomial split a place off a
 * long edge (this is a Tschirnhaus step: the place lands on a shorter edge).
 * Supported models are never touched.  Not covered: Newton-degenerate models
 * (tangent line at infinity, repeated edge roots), edge roots of degree > 1
 * with |ex|,|ey| >= 2, and curves with no rational point at all.
 * ========================================================================= */
typedef struct {
  int T;
  int X[MAXTERM], Y[MAXTERM];
  fe C[MAXTERM];
} Curve;
#define COMMON_FN_cv_load
#include "../common/common_a.h"
#define COMMON_FN_cv_store
#include "../common/common_a.h"
#define COMMON_FN_cv_swap
#include "../common/common_a.h"
#define COMMON_FN_cv_xmonic
#include "../common/common_a.h"
/* onY=1:  Y -> Y + cc X^k      onY=0:  X -> X + cc Y^k     (binomials mod 2) */
#define COMMON_FN_cv_subst
#include "../common/common_a.h"
/* can the existing Newton engine certify a one-point code on this model? */
#define COMMON_FN_cv_trial
#include "../common/common_a.h"
static struct {
  int kind; /* 0 swap, 1 Y->Y+cX^k, 2 X->X+cY^k */
  fe c;
  int k;
} cvs[10];
static int cvn, cv_budget;
#define COMMON_FN_cv_search
#include "../common/common_a.h"
/* returns 1 if the model was replaced by an equivalent supported one */
#define COMMON_FN_cv_normalize
#include "../common/common_a.h"

#define COMMON_FN_any_newton_place
#include "../common/common_a.h"
int noize_run(int argc, char **argv) {
  const char *terms = "16,0;0,1;15,4;12,16", *polespec = NULL;
  const char *curve_name = "bbgs";
  int len_req = -1, half = 0, q_req = -1, terms_set = 0, m_bits = 6, Mreq = -1,
      bbgs_a = 1, bbgs_b = 2, place_req = -1, trials = 1, verbose = 0,
      show_values = 0, only_list = 0, Jstep = 16, Jmax = 700;
  unsigned poly = 0, seed = 1;
  int run_fr = 1, run_bms = 1, run_vote = 1, run_frvote = 0, only = 0,
      nerr = 256, force = 1, fixed_value_req = 0, run_common_binary = 0,
      encode_requested = 0;
  for (int i = 1; i < argc; ++i) {
    { /* accept --force / --fr / --bms / --vote / --basic / --list as well as
         -force ... */
      static const char *flags[] = {"half",   "force",    "fr",     "bms",
                                    "vote",   "frvote",   "basic",  "list",
                                    "v",      "nonewton", "strict", "limits",
                                    "nopoly", "forney",   "kotter", "encode", NULL};
      if (argv[i][0] == '-' && argv[i][1] == '-')
        for (int f = 0; flags[f]; ++f)
          if (!strcmp(argv[i] + 2, flags[f])) {
            argv[i]++;
            break;
          }
    }
    if (!strcmp(argv[i], "--curve") && i + 1 < argc)
      curve_name = argv[++i];
    else if (!strcmp(argv[i], "--m") && i + 1 < argc)
      m_bits = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--poly") && i + 1 < argc)
      poly = (unsigned)strtoul(argv[++i], NULL, 0);
    else if (!strcmp(argv[i], "--terms") && i + 1 < argc) {
      terms = argv[++i];
      terms_set = 1;
    } else if (!strcmp(argv[i], "--len") && i + 1 < argc)
      len_req = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--q") && i + 1 < argc) {
      ++i;
      q_req = strcmp(argv[i], "auto") ? atoi(argv[i]) : -1;
    } else if (!strcmp(argv[i], "--a") && i + 1 < argc)
      bbgs_a = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--b") && i + 1 < argc)
      bbgs_b = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--errors") && i + 1 < argc)
      nerr = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--fixed-error-value") && i + 1 < argc)
      fixed_value_req = (int)strtol(argv[++i], NULL, 0);
    else if (!strcmp(argv[i], "-common-binary"))
      run_common_binary = 1;
    else if (!strcmp(argv[i], "-bms2-check"))
      bms2_check_enabled = 1;
    else if (!strcmp(argv[i], "--M") && i + 1 < argc)
      Mreq = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--place") && i + 1 < argc)
      place_req = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--pole") && i + 1 < argc)
      polespec = argv[++i];
    else if (!strcmp(argv[i], "--Jstep") && i + 1 < argc)
      Jstep = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--Jmax") && i + 1 < argc)
      Jmax = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-n") && i + 1 < argc)
      trials = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-v"))
      verbose = 1;
    else if (!strcmp(argv[i], "-show-values")) {
      show_values = 1;
      show_locator_equations = 1;
    } else if (!strcmp(argv[i], "-list"))
      only_list = 1;
    else if (!strcmp(argv[i], "-force"))
      force = 1;
    else if (!strcmp(argv[i], "-strict"))
      force = 0;
    else if (!strcmp(argv[i], "-nopoly"))
      use_poly_opt = 0;
    else if (!strcmp(argv[i], "-forney"))
      use_forney_values = 1;
    else if (!strcmp(argv[i], "-kotter"))
      use_kotter_values = 1;
    else if (!strcmp(argv[i], "-encode"))
      encode_requested = 1;
    else if (!strcmp(argv[i], "-limits"))
      only_list = 1;
    else if (!strcmp(argv[i], "-nonewton")) {
      fprintf(stderr, "-nonewton is disabled: this build uses Newton-polygon "
                      "bases only.\n");
      return 2;
    } else if (!strcmp(argv[i], "-half"))
      half = 1;
    else if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
      usage();
      return 0;
    } else if (!strcmp(argv[i], "-fr") || !strcmp(argv[i], "-bms") ||
               !strcmp(argv[i], "-vote") || !strcmp(argv[i], "-frvote") ||
               !strcmp(argv[i], "-basic")) {
      if (!only)
        run_fr = run_bms = run_vote = run_frvote = 0;
      only = 1;
      if (!strcmp(argv[i], "-fr"))
        run_fr = 1;
      else if (!strcmp(argv[i], "-bms"))
        run_bms = 1;
      else if (!strcmp(argv[i], "-vote"))
        run_vote = 1;
      else if (!strcmp(argv[i], "-frvote"))
        run_frvote = 1;
    } else if (argv[i][0] == '-') {
      fprintf(stderr, "unknown option: %s  (see --help)\n", argv[i]);
      return 1;
    } else
      seed = (unsigned)strtoul(argv[i], NULL, 10);
  }
  if (run_frvote && run_fr) {
    fprintf(stderr, "-frvote cannot be combined with -fr: FR-VOTE keeps no "
                    "basis-value table and only the minimal locator rows.\n");
    return 1;
  }
  compact_fr_mode = run_frvote;
  if (api_mode &&
      (polespec != NULL || !run_frvote || run_fr || run_bms || run_vote)) {
    fprintf(stderr, "API mode supports only one-point Newton FR-VOTE; use "
                    "-frvote alone and do not set --pole.\n");
    return 1;
  }
  if (m_bits < 1 || m_bits > 12) {
    fprintf(stderr, "--m must be in 1..12 in this build\n");
    return 1;
  }
  if (!poly) {
    static const unsigned dp[13] = {0,     3,     7,     0xB,   0x13,
                                    0x25,  0x43,  0x89,  0x11D, 0x211,
                                    0x409, 0x805, 0x1053};
    poly = dp[m_bits];
  }
  if (gf_init(m_bits, poly) != 0) {
    fprintf(stderr, "polynomial 0x%X is not primitive of degree %d\n", poly,
            m_bits);
    return 1;
  }
  rng_s ^= (uint64_t)seed * 0x9E3779B97F4A7C15ULL;
  for (int i = 0; i < 8; ++i)
    rnd();
  srand(seed);
  if (!terms_set && !strcmp(curve_name, "suzuki")) {
    if (api_mode) {
      fprintf(stderr, "--curve suzuki is not available in API mode\n");
      return 1;
    }
    return suzuki_run(q_req, nerr, Mreq, trials, verbose, fixed_value_req,
                      show_values, only_list);
  }

  /* ---- curve family ----
   * F(X,Y)=0 is stored as a sparse polynomial.  Both built-in families are
   * handled by the same point enumerator, Newton-polygon code and FR-VOTE.
   */
  static char tbuf[4096];
  int qfam = 0;
  if (!terms_set) {
    int q = q_req;
    if (!strcmp(curve_name, "bbgs")) {
      int a = bbgs_a, b = bbgs_b, c = a + b;
      if (a < 1 || b < 1 || gcdi(a, b) != 1 || c > 10) {
        /* EXTENSION_POINT: c<=10 is a structural guard; revisit together
         * with qpow[] sizing and curve/point-count complexity. */
        fprintf(stderr,
                "BBGS requires positive coprime --a and --b, with a+b <= 10\n");
        return 1;
      }
      if (q < 0) {
        if (m_bits % c != 0) {
          fprintf(stderr, "For --a %d --b %d, --m must be divisible by c=%d\n",
                  a, b, c);
          return 1;
        }
        int r = m_bits / c;
        if (r < 1 || r > 10)
          return 1;
        q = 1 << r;
      }
      if (q < 2 || (q & (q - 1))) {
        fprintf(stderr, "--q must be a power of 2 (>= 2)\n");
        return 1;
      }
      /* EXTENSION_POINT: fixed exponent table; current m<=12 makes every
       * accepted q^c <= 512, but retain a checked bound for future growth. */
      int qpow[16];
      qpow[0] = 1;
      for (int k = 1; k <= c; ++k) {
        if (qpow[k - 1] > 8192 / q) { /* EXTENSION_POINT: exponent ceiling */
          fprintf(stderr, "BBGS exponents exceed this build's limits\n");
          return 1;
        }
        qpow[k] = qpow[k - 1] * q;
      }
      if (qpow[c] != FS) {
        int r = 0, qq = q;
        while (qq > 1) {
          ++r;
          qq >>= 1;
        }
        fprintf(stderr,
                "BBGS field mismatch: need --m %d for GF(q^c)=GF(2^%d), got "
                "--m %d\n",
                r * c, r * c, m_bits);
        return 1;
      }
      int used = snprintf(tbuf, sizeof tbuf, "%d,0", qpow[c - 1]);
      for (int k = 0; k < b; ++k)
        used += snprintf(tbuf + used, sizeof tbuf - (size_t)used, ";%d,%d",
                         qpow[c - 1] - qpow[k], qpow[a + k]);
      for (int k = 0; k < a; ++k)
        used += snprintf(tbuf + used, sizeof tbuf - (size_t)used, ";%d,%d",
                         qpow[c - 1] - qpow[b + k], qpow[k]);
      if (used < 0 || (size_t)used >= sizeof tbuf) {
        fprintf(stderr, "BBGS term list exceeds buffer\n");
        return 1;
      }
      terms = tbuf;
      if (a == 1 && b == 2)
        qfam = q;
      printf("# BBGS curve (a=%d,b=%d,c=%d,q=%d), %d terms:\n#   X^%d", a, b, c,
             q, c + 1, qpow[c - 1]);
      for (int k = 0; k < b; ++k)
        printf(" + X^%d Y^%d", qpow[c - 1] - qpow[k], qpow[a + k]);
      for (int k = 0; k < a; ++k)
        printf(" + X^%d Y^%d", qpow[c - 1] - qpow[b + k], qpow[k]);
      puts(" = 0");
    } else if (!strcmp(curve_name, "hermitian")) {
      if (q < 0)
        q = (m_bits % 3 == 0) ? (1 << (m_bits / 3)) : 4;
      if (q < 2 || (q & (q - 1))) {
        fprintf(stderr, "--q must be a power of 2 (>= 2)\n");
        return 1;
      }
      snprintf(tbuf, sizeof tbuf, "0,%d;%d,0;0,1", q, q + 1);
      terms = tbuf;
      hermitian_q = q;
      printf("# Hermitian curve: Y^%d + Y + X^%d = 0 (q=%d)\n", q, q + 1, q);
    } else {
      fprintf(stderr,
              "--curve must be bbgs, hermitian or suzuki (or use --terms)\n");
      return 1;
    }
  }
  {
    char *s = strdup(terms);
    if (!s) {
      fprintf(stderr, "out of memory while parsing --terms\n");
      return 1;
    }
    char *tok = strtok(s, ";");
    while (tok) {
      int a, b, c = 1;
      int k = sscanf(tok, "%d,%d,%d", &a, &b, &c);
      if (k < 2) {
        fprintf(stderr, "--terms: \"i,j[,coef];...\"\n");
        free(s);
        return 1;
      }
      if (c <= 0 || c >= FS) {
        fprintf(stderr, "coefficient out of range\n");
        free(s);
        return 1;
      }
      if (T >= MAXTERM) {
        fprintf(stderr, "too many curve terms (maximum %d)\n", MAXTERM);
        free(s);
        return 1;
      }
      TX[T] = a;
      TY[T] = b;
      TC[T] = (fe)c;
      T++;
      tok = strtok(NULL, ";");
    }
    free(s);
  }
  if (terms_set && !hermitian_q)
    cv_normalize(polespec == NULL && place_req < 0 && use_newton);
  dx_deg = 0;
  for (int t = 0; t < T; ++t)
    if (TX[t] > dx_deg)
      dx_deg = TX[t];
  /* --terms that spell the Hermitian curve X^(q+1) + Y^q + Y (all coefficients
   * 1) get the same dedicated polynomial-semigroup path as --curve hermitian */
  if (hermitian_q == 0 && T == 3) {
    int q = 0, hx = 0, hy = 0, h1 = 0, ok = 1;
    for (int t = 0; t < T; ++t)
      if (TC[t] != 1)
        ok = 0;
    for (int t = 0; t < T && ok; ++t) {
      if (TY[t] == 0 && TX[t] > 1) {
        hx++;
        q = TX[t] - 1;
      } else if (TX[t] == 0 && TY[t] == 1)
        h1++;
      else if (TX[t] == 0 && TY[t] > 1)
        hy++;
    }
    if (ok && hx == 1 && h1 == 1 && hy == 1 && q >= 2 && !(q & (q - 1))) {
      int ycnt = 0;
      for (int t = 0; t < T; ++t)
        if (TX[t] == 0 && TY[t] == q)
          ycnt++;
      if (ycnt == 1) {
        hermitian_q = q;
        printf("# --terms recognised as the Hermitian curve (q=%d)\n", q);
      }
    }
  }
  {
    int top = 0, pure = 0;
    for (int t = 0; t < T; ++t)
      if (TX[t] == dx_deg) {
        top++;
        if (TY[t] == 0)
          pure = 1;
      }
    if (top != 1 || !pure) {
      fprintf(stderr, "only curves that are monic in X are supported (swap X "
                      "and Y in --terms)\n");
      return 1;
    }
  }
  genus_g = build_edges();
  int ng_orb = ne_inf_orbits();
  GENUS = genus_g;
  double ts = now();
  enumerate_points();
  int nfull = npts;
  if (half)
    len_req = npts / 2;
  else if (len_req < 0 && npts > 8192) {
    len_req = 8192; /* default code length cap (override with --len) */
    printf("# code length capped at 8192 (use --len L to change)\n");
  }
  if (len_req > 0 && len_req < npts)
    npts = len_req; /* puncturing: keep the first points only */
  printf("# curve over GF(2^%d) [poly 0x%X]: X-degree %d, genus g = %d, n = %d "
         "affine rational points\n",
         FM, FM ? poly : 0, dx_deg, genus_g, nfull);
  if (npts != nfull)
    printf("# punctured: only the first %d of %d points are used as code "
           "positions\n",
           npts, nfull);
  for (int k = 0; k < ne; ++k)
    printf("#   edge E%d: from (%d,%d) dir (%d,%d) length %d  w=(%d,%d) %s\n",
           k, ed[k].vx, ed[k].vy, ed[k].ex, ed[k].ey, ed[k].len, ed[k].wx,
           ed[k].wy, ed[k].inf ? "[infinity]" : "[affine side]");
  int nrat = 0, ratidx[MAXORB];
  for (int q = 0; q < ng_orb; ++q) {
    printf("#   place #%d: edge E%d, degree %d (%s)\n", q, pl[q].edge, pl[q].d,
           pl[q].d == 1 ? "rational" : "Galois orbit");
    if (pl[q].d == 1)
      ratidx[nrat++] = q;
  }
  if (qfam) {
    long long nopt = 1 + ((long long)qfam * qfam * qfam - 1) * qfam * qfam;
    if ((long long)qfam * qfam * qfam == (long long)FS)
      printf("# GF(2^%d) = GF(q^3): maximal-structure point count 1 + (q^3-1) "
             "q^2 = %lld, found n = %d%s\n",
             FM, nopt, nfull, nopt == nfull ? "  (matches)" : "  (differs)");
    else
      printf("# note: 2^%d != q^3, so the q = %d curve has no special point "
             "structure here\n",
             FM, qfam);
  }
  print_limits(GENUS, npts, nerr);
  if (only_list)
    return 0;
  /*
  if (GENUS > MAXGENUS - 1 || 2 * GENUS + 2 > MAXB - GENUS) {
      fprintf(stderr, "# genus g = %d: decoding needs M >= 2g = %d syndromes (>
  this build's limit: g <= %d).\n"
                      "# The dense linear algebra of this program is not
  feasible at this size; -list works, decoding does not.\n", GENUS, 2 * GENUS,
  MAXGENUS - 1); return 1;
  }
  */

  NUM_ERRORS = nerr;
  if (fixed_value_req < 0 || fixed_value_req >= FS) {
    fprintf(stderr, "--fixed-error-value must be in 1..%d (or omit it)\n",
            FS - 1);
    return 1;
  }
  fixed_error_value = fixed_value_req;
  if (run_common_binary) {
    run_fr = run_bms = run_vote = run_frvote = 0;
  }
  if (nerr < 1 || nerr > MAXT - 2) {
    fprintf(stderr, "--errors out of range (1..%d)\n", MAXT - 2);
    return 1;
  }
  int mult[MAXORB];
  memset(mult, 0, sizeof mult);

  /* ===================== choose the code ===================== */
  int multi = (polespec != NULL);
  int nvirt = 0;
  if (use_newton)
    for (int k = 0; k < ne; ++k)
      if (!ed[k].inf && ed[k].len == 1)
        nvirt++;
  if (!multi && nrat == 0 && nvirt == 0) {
    multi = 1;
    printf("# no rational place at infinity: no one-point code with a pole at "
           "a rational point on this model.\n"
           "# fallback: multi-point divisor supported on the lowest-degree "
           "Galois orbit, decoded by the basic algorithm.\n");
  } else if (!multi && place_req < 0 && use_newton &&
             !any_newton_place(GENUS)) {
    /* rational places exist, but none lies on a primitive edge whose
     * Riemann-Roch space the Newton engine can certify (e.g. all points at
     * infinity share an edge of lattice length > 1, or several places at
     * infinity constrain the monomials).  Do not give up: the multi-point
     * path computes L(G) from Laurent expansions and works on any such
     * model. */
    multi = 1;
    printf("# no one-point place on this model can be certified by the Newton "
           "engine.\n"
           "# fallback: multi-point divisor supported on the lowest-degree "
           "Galois orbit at infinity, decoded by the basic algorithm "
           "(t <= (deg G - 3g + 1)/2).\n");
  }
  if (encode_requested && !multi) {
    fprintf(stderr, "ERROR: -encode is available only for the multi-point -basic path (use --pole).\n");
    return 1;
  }

  if (multi) {
    /* ---------- multi-point: basic Niederreiter syndrome decoding ---------- */
    int degG = 0;
    if (polespec) {
      char *s = strdup(polespec), *tok = strtok(s, ",");
      while (tok) {
        int id, mm;
        if (sscanf(tok, "E%d:%d", &id, &mm) == 2) {
          if (mm <= 0) { fprintf(stderr, "ERROR: pole multiplicities must be positive\n"); free(s); return 1; }
          if (id < 0 || id >= ne || !ed[id].inf) {
            fprintf(stderr, "E%d is not an edge at infinity\n", id);
            free(s);
            return 1;
          }
          for (int q = 0; q < ng_orb; ++q)
            if (pl[q].edge == id)
              mult[q] = mm;
        } else if (sscanf(tok, "#%d:%d", &id, &mm) == 2) {
          if (mm <= 0) { fprintf(stderr, "ERROR: pole multiplicities must be positive\n"); free(s); return 1; }
          if (id < 0 || id >= ng_orb) {
            fprintf(stderr, "no place #%d\n", id);
            free(s);
            return 1;
          }
          mult[id] = mm;
        } else {
          fprintf(stderr, "--pole: \"E1:10,#3:5\"\n");
          return 1;
        }
        tok = strtok(NULL, ",");
      }
      free(s);
    } else {
      int best = 0;
      for (int q = 1; q < ng_orb; ++q)
        if (pl[q].d < pl[best].d)
          best = q;
      int need = 2 * nerr + 3 * GENUS + 4;
      mult[best] = (need + pl[best].d - 1) / pl[best].d;
    }
    for (int q = 0; q < ng_orb; ++q)
      degG += mult[q] * pl[q].d;
    int need = 2 * nerr + 3 * GENUS - 1;
    printf("# multi-point divisor G: deg G = %d, designed distance >= %d; "
           "basic algorithm needs deg G >= %d for t = %d\n",
           degG, degG - 2 * GENUS + 2, need, nerr);
    if (degG < need) {
      fprintf(
          stderr,
          "deg G too small for %d errors with the basic algorithm (tau = %d)\n",
          nerr, (degG - 3 * GENUS + 1) / 2);
      return 1;
    }
    /* split G = F + H with deg F >= t+g and deg H >= t+2g-1 */
    int lo = nerr + GENUS, hi = degG - nerr - 2 * GENUS + 1,
        target = (lo + hi) / 2;
    int fm[MAXORB], hm[MAXORB], degF = 0;
    for (int q = 0; q < ng_orb; ++q) {
      fm[q] = (int)(((long long)mult[q] * target + degG / 2) / degG);
      if (fm[q] > mult[q])
        fm[q] = mult[q];
      degF += fm[q] * pl[q].d;
    }
    for (int tries = 0; tries < 400 && (degF < lo || degF > hi); ++tries) {
      int q = tries % ng_orb;
      if (degF < lo && fm[q] < mult[q]) {
        fm[q]++;
        degF += pl[q].d;
      } else if (degF > hi && fm[q] > 0) {
        fm[q]--;
        degF -= pl[q].d;
      }
    }
    for (int q = 0; q < ng_orb; ++q)
      hm[q] = mult[q] - fm[q];
    if (degF < lo || degF > hi) {
      fprintf(stderr,
              "could not split G into F + H (deg F = %d, need %d..%d)\n", degF,
              lo, hi);
      return 1;
    }
    printf("# splitting G = F + H: deg F = %d (>= t+g = %d), deg H = %d (>= "
           "t+2g-1 = %d)\n",
           degF, lo, degG - degF, nerr + 2 * GENUS - 1);
    LSp LG = {0}, LF = {0}, LH = {0};
    double t0 = now();
    if (solve_L(mult, -1, Jstep, Jmax, 0, &LG) != 0) {
      fprintf(stderr, "ERROR: could not certify a complete basis of L(G); multi-point construction aborted\n");
      free(LG.B);
      return 1;
    }
    if (solve_L(fm, -1, Jstep, Jmax, 0, &LF) != 0) {
      fprintf(stderr, "ERROR: could not certify a complete basis of L(F); multi-point construction aborted\n");
      free(LG.B); free(LF.B);
      return 1;
    }
    if (solve_L(hm, -1, Jstep, Jmax, 0, &LH) != 0) {
      fprintf(stderr, "ERROR: could not certify a complete basis of L(H); multi-point construction aborted\n");
      free(LG.B); free(LF.B); free(LH.B);
      return 1;
    }
    printf("# dim L(G) = %d, dim L(F) = %d, dim L(H) = %d  (%.2f s)\n", LG.dim,
           LF.dim, LH.dim, now() - t0);
    fe *VG = eval_space(&LG), *VF = eval_space(&LF), *VH = eval_space(&LH);
    int rG = LG.dim, dF = LF.dim, dH = LH.dim;
    if (!VG || !VF || !VH) {
      fprintf(stderr, "ERROR: could not allocate one or more evaluation matrices\n");
      free(LG.B); free(LF.B); free(LH.B); free(VG); free(VF); free(VH);
      return 1;
    }
    if (rG <= 0 || rG >= npts || dF <= 0 || dH <= 0) {
      fprintf(stderr, "ERROR: invalid evaluation dimensions (rG=%d, dF=%d, dH=%d, n=%d)\n", rG, dF, dH, npts);
      free(LG.B); free(LF.B); free(LH.B); free(VG); free(VF); free(VH);
      return 1;
    }
    fe *R0 = malloc(sizeof(fe) * (size_t)npts * rG);
    if (!R0 || right_inverse(VG, rG, npts, R0) != 0) {
      fprintf(stderr, "ERROR: evaluation map L(G) -> GF(q)^n is not injective or right-inverse construction failed\n");
      free(LG.B); free(LF.B); free(LH.B); free(VG); free(VF); free(VH); free(R0);
      return 1;
    }
    /* Niederreiter mode needs only the parity-check matrix VG and its
       right inverse.  Construct a generator matrix only when -encode was
       explicitly requested. */
    fe *Gen = NULL;
    int kcode = npts - rG;
    if (encode_requested) {
      fe *VGwork = malloc(sizeof(fe) * (size_t)rG * npts);
      if (!VGwork) {
        fprintf(stderr, "ERROR: out of memory while constructing generator matrix\n");
        free(R0); free(LG.B); free(LF.B); free(LH.B); free(VG); free(VF); free(VH);
        return 1;
      }
      memcpy(VGwork, VG, sizeof(fe) * (size_t)rG * npts);
      kcode = nullspace_gf(VGwork, rG, npts, &Gen);
      free(VGwork);
      if (kcode != npts - rG || !Gen) {
        fprintf(stderr, "ERROR: generator dimension mismatch (got %d, expected %d)\n", kcode, npts-rG);
        free(Gen); free(R0); free(LG.B); free(LF.B); free(LH.B); free(VG); free(VF); free(VH);
        return 1;
      }
      for (int s = 0; s < rG; ++s)
        for (int j = 0; j < kcode; ++j)
          if (dotv(VG + (size_t)s*npts, Gen + (size_t)j*npts, npts)) {
            fprintf(stderr, "ERROR: generated basis fails parity-check row %d, vector %d\n", s, j);
            free(Gen); free(R0); free(LG.B); free(LF.B); free(LH.B); free(VG); free(VF); free(VH);
            return 1;
          }
    }
    printf("# code: n = %d, check rows = %d, k = %d, designed distance >= %d, "
           "setup %.2f s\n",
           npts, rG, npts - rG, degG - 2 * GENUS + 2, now() - ts);
    fe *err = calloc((size_t)npts, sizeof(fe));
    fe *codeword = encode_requested ? calloc((size_t)npts, sizeof(fe)) : NULL;
    fe *r = calloc((size_t)npts, sizeof(fe));
    fe *sigma = malloc(sizeof(fe) * rG), *estar = malloc(sizeof(fe) * npts);
    fe *Mt = malloc(sizeof(fe) * (size_t)dH * dF), *AE = malloc(sizeof(fe) * (size_t)dF * npts);
    if (!err || (encode_requested && !codeword) || !r || !sigma || !estar || !Mt || !AE) {
      fprintf(stderr, "ERROR: out of memory in multi-point Niederreiter decoder\n");
      free(err); free(codeword); free(r); free(sigma); free(estar); free(Mt); free(AE);
      free(Gen); free(R0); free(LG.B); free(LF.B); free(LH.B); free(VG); free(VF); free(VH);
      return 1;
    }
    int okc = 0;
    for (int tr = 0; tr < trials; ++tr) {
      make_errors(err);
      if (encode_requested) {
        memset(codeword, 0, sizeof(fe) * (size_t)npts);
        /* Optional conventional AG-codeword round-trip test. */
        for (int j = 0; j < kcode; ++j) {
          fe msg = (fe)(rnd() % (uint64_t)FS);
          if (!msg) continue;
          for (int k = 0; k < npts; ++k)
            codeword[k] ^= mul(msg, Gen[(size_t)j*npts + k]);
        }
      }
      for (int k = 0; k < npts; ++k)
        r[k] = (encode_requested ? codeword[k] : 0) ^ err[k];
      double t1 = now();
      /* Syndrome of the actual received word c+e, not a pre-filled error
         syndrome.  Hc=0, hence this must equal He. */
#pragma omp parallel
      {
#pragma omp for schedule(static)
        for (int s = 0; s < rG; ++s)
          sigma[s] = dotv(VG + (size_t)s*npts, r, npts);
#pragma omp for schedule(static)
        for (int k = 0; k < npts; ++k) {
          fe acc = 0;
          for (int s = 0; s < rG; ++s)
            if (sigma[s] && R0[(size_t)k * rG + s])
              acc ^= mul(R0[(size_t)k * rG + s], sigma[s]);
          estar[k] = acc;
        }
#pragma omp for schedule(static)
        for (int a = 0; a < dF; ++a)
          for (int k = 0; k < npts; ++k)
            AE[(size_t)a * npts + k] = mul(estar[k], VF[(size_t)a * npts + k]);
#pragma omp for schedule(static)
        for (int z = 0; z < dH * dF; ++z) {
          int b = z / dF, a = z - b * dF;
          Mt[z] = dotv(AE + (size_t)a * npts,
                       VH + (size_t)b * npts, npts);
        }
      }
      fe *ker;
      int kd = nullspace_gf(Mt, dH, dF, &ker);
      int *Z = malloc(sizeof(int) * npts), nz = 0;
      for (int k = 0; k < npts; ++k)
        Z[nz++] = k;
      for (int v = 0; v < kd && nz > 0; ++v) {
        int nn = 0;
        for (int zi = 0; zi < nz; ++zi) {
          int k = Z[zi];
          fe acc = 0;
          for (int a = 0; a < dF; ++a)
            if (ker[(size_t)v * dF + a])
              acc ^= mul(ker[(size_t)v * dF + a], VF[(size_t)a * npts + k]);
          if (!acc)
            Z[nn++] = k;
        }
        nz = nn;
      }
      free(ker);
      fe *val = malloc(sizeof(fe) * (nz + 1));
      int ok = 0, nfound = 0;
      if (nz > 0 && nz <= MAXT && solve_values(VG, rG, sigma, Z, nz, val)) {
        int same = 0;
        for (int c = 0; c < nz; ++c)
          if (val[c]) {
            nfound++;
            for (int e = 0; e < NUM_ERRORS; ++e)
              if (true_pos[e] == Z[c] && true_val[e] == val[c])
                same++;
          }
        ok = (same == NUM_ERRORS && nfound == NUM_ERRORS);
        if (ok) {
          /* Correct the received word.  In default Niederreiter mode the
             transmitted vector is zero; with -encode it is a random codeword. */
          for (int c = 0; c < nz; ++c)
            r[Z[c]] ^= val[c];
          if (encode_requested) {
            if (memcmp(r, codeword, sizeof(fe) * (size_t)npts) != 0)
              ok = 0;
          } else {
            for (int k = 0; k < npts; ++k)
              if (r[k] != 0) { ok = 0; break; }
          }
        }
      }
      okc += ok;
      if (trials == 1 || verbose)
        printf("# BASIC trial %d: %d kernel vectors of dim L(F) = %d, %d "
               "common zeros, %d errors reported -> %s (%.2f s)\n",
               tr + 1, kd, dF, nz, nfound, ok ? "OK" : "FAILED", now() - t1);
      free(Z);
      free(val);
    }
    if (encode_requested)
      printf("# BASIC: %d of %d optional encode -> corrupt -> decode -> exact-recovery trials succeeded (%d errors)\n",
             okc, trials, NUM_ERRORS);
    else
      printf("# BASIC: %d of %d Niederreiter syndrome -> decode -> zero-error-vector recovery trials succeeded (%d errors)\n",
             okc, trials, NUM_ERRORS);
    free(err); free(codeword); free(r); free(sigma); free(estar); free(Mt); free(AE);
    free(Gen); free(R0); free(LG.B); free(LF.B); free(LH.B); free(VG); free(VF); free(VH);
    return okc == trials ? 0 : 1;
  }

  /* ---------- one-point codes ---------- */
  int M = Mreq;
  if (M <= 0) {
    /* default: the smallest M for which FR/BMS (basic bound) AND voting all
     * correct nerr errors; if that does not fit, the voting minimum */
    int Mb = 2 * nerr + 3 * GENUS - 1;
    if (Mb <= limit_Mmax(GENUS, npts))
      M = Mb;
    else {
      M = 2 * nerr + 2 * GENUS;
      printf("# M = %d (voting minimum): the basic bound would need M = %d, "
             "which does not fit; FR/BMS will be run beyond their proven "
             "bound\n",
             M, Mb);
    }
  }
  if (M < 2 * GENUS)
    M = 2 * GENUS;
  M_SYND = M;
  M_EXT = M + GENUS;
  TAU = (M - 3 * GENUS + 1) / 2;
  TAU_V = (M - 2 * GENUS + 1) / 2;
  /* FR-VOTE needs locator functions through the voting radius, not the
   * smaller basic-decoding radius used by FR/BMS. */
  L_DEG = (run_frvote ? TAU_V : TAU) + GENUS;
  if (M + 1 > MAXB - 1) {
    fprintf(stderr, "M too large for this build\n");
    print_limits(GENUS, npts, nerr);
    return 1;
  }
  if (nerr > TAU_V && !run_common_binary) {
    fprintf(stderr,
            "%d errors exceed tau_vote = %d for M = %d (need M >= %d)\n", nerr,
            TAU_V, M, 2 * nerr + 2 * GENUS);
    print_limits(GENUS, npts, nerr);
    return 1;
  }
  printf("# one-point code: M = %d, g = %d, basic algorithm t <= %d, with "
         "majority voting t <= %d\n",
         M, GENUS, TAU, TAU_V);
  if (npts <= M_EXT) {
    fprintf(stderr,
            "# the curve has only n = %d rational points, but M + g = %d >= n: "
            "the evaluation map is not injective.\n"
            "# Use a larger field (--m) or a smaller M/number of errors (need "
            "n > M + g).\n",
            npts, M_EXT);
    print_limits(GENUS, npts, nerr);
    return 1;
  }

  /* Candidate poles are accepted only when the Newton polygon certifies the
   * complete one-point basis.  No Laurent-series fallback is performed. */
  LSp Lc[NCAND_MAX];
  int *pv[NCAND_MAX];
  NBas NB[NCAND_MAX];
  int via_newton[NCAND_MAX];
  memset(via_newton, 0, sizeof via_newton);
  memset(NB, 0, sizeof NB);
  int best = -1, bestdfr = -1, besta = 1 << 30;
  int cand[NCAND_MAX], ncand = 0;
  if (place_req >= 0) {
    if (place_req < ng_orb && pl[place_req].d == 1)
      cand[ncand++] = place_req;
    else
      printf("# requested place #%d is not a rational place at infinity -> "
             "searching for a substitute\n",
             place_req);
  }
  if (ncand == 0) {
    for (int i = 0; i < nrat; ++i)
      cand[ncand++] = ratidx[i];
    if (use_newton)
      for (int k = 0; k < ne; ++k)
        if (!ed[k].inf && ed[k].len == 1)
          cand[ncand++] = MAXORB + k;
  }
  printf("# candidate poles: %d\n", ncand);
  for (int pass = 0; pass < 1; ++pass) {
    for (int ci = 0; ci < ncand; ++ci) {
      int id = cand[ci], virt = id >= MAXORB;
      double t0 = now();
      int dimq = 0, nconst = 1;
      const int *rhos = NULL;
      if (pass == 0) {
        int e = virt ? id - MAXORB : pl[id].edge;
        if (!use_newton || newton_basis(e, M_EXT, &NB[id]) != 0)
          continue;
        via_newton[id] = 1;
        dimq = NB[id].n;
        rhos = NB[id].rho;
      } else {
        /* Laurent-series basis construction is intentionally disabled. */
        continue;
      }
      static int inHt[SGMAX];
      memset(inHt, 0, sizeof inHt);
      for (int x = M_EXT + 1; x < SGMAX; ++x)
        inHt[x] = 1;
      for (int d = 0; d < dimq; ++d)
        inHt[rhos[d]] = 1;
      int ngaps = 0;
      for (int x = 1; x <= M_EXT; ++x)
        if (!inHt[x])
          ngaps++;
      int a1 = 1 << 30;
      for (int x = 1; x <= M_EXT; ++x)
        if (inHt[x]) {
          a1 = x;
          break;
        }
      int span = SGMAX - M - 2;
      if (span > 400)
        span = 400;
      int dfr = dfr_of(inHt, M, span);
      char lab[64];
      if (virt)
        snprintf(lab, sizeof lab, "place of edge E%d (%s)", id - MAXORB,
                 "affine side");
      else
        snprintf(lab, sizeof lab, "place #%d", id);
      printf("#   %s: first non-zero pole order %d, %d gaps (g = %d)%s, "
             "d_FR(M) = %d -> t = %d  [basis via %s]  (%.3f s)\n",
             lab, a1, ngaps, GENUS,
             ngaps == GENUS && nconst == 1 ? "" : "  [semigroup check FAILED]",
             dfr, (dfr - 1) / 2, "Newton polygon", now() - t0);
      if (ngaps == GENUS && nconst == 1 &&
          (dfr > bestdfr || (dfr == bestdfr && a1 < besta))) {
        best = id;
        bestdfr = dfr;
        besta = a1;
      }
    }
  }
  if (best < 0) {
    fprintf(stderr, "no usable rational place for a one-point code\n");
    return 1;
  }
  /* free the Newton bases of the candidates that were not chosen */
  for (int ci = 0; ci < ncand; ++ci) {
    int id = cand[ci];
    if (id != best && via_newton[id]) {
      free(NB[id].rho);
      free(NB[id].ei);
      free(NB[id].ej);
      memset(&NB[id], 0, sizeof NB[id]);
      via_newton[id] = 0;
    }
  }
  if (best >= MAXORB)
    printf("# chosen pole: place of edge E%d  (d_FR = %d, designed t = %d)\n",
           best - MAXORB, bestdfr, (bestdfr - 1) / 2);
  else
    printf("# chosen pole: place #%d  (d_FR = %d, designed t = %d)\n", best,
           bestdfr, (bestdfr - 1) / 2);
  if (via_newton[best] && use_poly_opt) {
    int e = best >= MAXORB ? best - MAXORB : pl[best].edge;
    if (poly_setup(e, M_EXT + (use_kotter_values ? 128 : 0), &NB[best]) == 0) {
      use_poly = 1;
      if (use_kotter_values) {
        kotter_ready = kotter_prepare_module(e, &NB[best]);
        if (!kotter_ready) {
          fprintf(stderr, "Kötter path unsupported for this curve/place or "
                          "module setup failed.\n");
          return 2;
        }
      }
      bas_ei = NB[best].ei; /* poly_setup の後 */
      bas_ej = NB[best].ej;
      if (hermitian_q > 0)
        printf("# Hermitian monomial syndrome tables on %d polynomial "
               "semigroup points (no dual basis)\n",
               NPT);
      else
        printf("# monomial syndrome tables on %d lattice points of the Newton "
               "cone (no dual basis, f kept as monomial coefficients)\n",
               NPT);
    }
  }

  if (via_newton[best]) {
    /* ---- basis straight from the lattice points: monomials x^i y^j ---- */
    NBas *B = &NB[best];
    if (B->laurent) {
      /* Laurent monomials: x = 0 or y = 0 are not allowed as positions.
       * The only axis point of the model is the origin (checked), which is a
       * point where the chosen functions are regular but whose x^-1 / y^-1
       * values are undefined, so it is dropped from the positions. */
      int original_npts = npts;
      int k = 0;
      if (api_mode && api_received_len == (size_t)original_npts) {
        api_owned_received = malloc(sizeof(fe) * (size_t)original_npts);
        api_position_map = malloc(sizeof(size_t) * (size_t)original_npts);
        if (!api_owned_received || !api_position_map) {
          fprintf(stderr,
                  "API allocation failed while puncturing Laurent positions\n");
          return 1;
        }
      }
      for (int p = 0; p < original_npts; ++p)
        if (PXv[p] && PYv[p]) {
          PXv[k] = PXv[p];
          PYv[k] = PYv[p];
          if (api_mode && api_received_len == (size_t)original_npts) {
            api_owned_received[k] = api_received[p];
            api_position_map[k] = (size_t)p;
          }
          k++;
        }
      if (api_mode && api_received_len == (size_t)original_npts) {
        api_received = api_owned_received;
        api_received_len = (size_t)k;
      }
      printf("# Laurent monomials used: %d axis points dropped, n = %d\n",
             npts - k, k);
      npts = k;
      if (npts <= M_EXT) {
        fprintf(stderr, "# only n = %d positions left, but M + g = %d >= n.\n",
                npts, M_EXT);
        return 1;
      }
    }
    nbasis = B->n;
    if (run_frvote) {
      /* FR-VOTE's Newton syndrome path only needs monomial exponents and
       * point coordinates.  Do not allocate nbasis*npts field elements;
       * selected error positions are evaluated on demand. */
      for (int i = 0; i < B->n; ++i) {
        basis[i].rho = B->rho[i];
        basis[i].val = NULL;
      }
    } else {
      int *lxs = malloc(sizeof(int) * (size_t)npts);
      int *lys = malloc(sizeof(int) * (size_t)npts);
      for (int k = 0; k < npts; ++k) {
        lxs[k] = PXv[k] ? (int)glog[PXv[k]] : -1;
        lys[k] = PYv[k] ? (int)glog[PYv[k]] : -1;
      }
      for (int i = 0; i < B->n; ++i) {
        basis[i].rho = B->rho[i];
        basis[i].val = malloc(sizeof(fe) * npts);
        mono_eval_row(basis[i].val, npts, lxs, lys, B->ei[i], B->ej[i]);
      }
      free(lxs);
      free(lys);
    }
  } else {
    LSp *L = &Lc[best];
    fe *V = eval_space(L);
    { /* basis sorted by pole order */
      int dim = L->dim;
      int *ord = malloc(sizeof(int) * dim);
      for (int i = 0; i < dim; ++i)
        ord[i] = i;
      for (int i = 1; i < dim; ++i) {
        int x = ord[i], j = i - 1;
        while (j >= 0 && pv[best][ord[j]] > pv[best][x]) {
          ord[j + 1] = ord[j];
          j--;
        }
        ord[j + 1] = x;
      }
      nbasis = dim;
      for (int i = 0; i < dim; ++i) {
        basis[i].rho = pv[best][ord[i]];
        /* V is already a contiguous dim x npts evaluation matrix.  Point
         * directly into its rows instead of allocating/copying every row.
         * This also fixes the former leak of V and halves this phase's peak
         * evaluation-storage requirement. */
        basis[i].val = V + (size_t)ord[i] * (size_t)npts;
      }
      free(ord);
    }
  }
  init_semigroup();
  ASHIFT = basis[1].rho;
  ROW_MAX = M_SYND - ASHIFT;
  nz_idx = malloc(sizeof(int) * npts);
  printf("# setup (curve, places, basis up to M+g, evaluation): %.2f s;  "
         "semigroup has %d generators, smallest pole %d\n",
         now() - ts, ngenH, ASHIFT);
  if (run_vote && !use_poly) {
    double t0 = now();
    if (build_dual() != 0 || dual_selftest() != 0) {
      fprintf(stderr, "dual basis construction failed\n");
      return 1;
    }
    init_dual_logs();
    printf("# setup (dual basis for the top g coefficients, once per code): "
           "%.2f s\n",
           now() - t0);
  }
  fe *r = malloc(sizeof(fe) * npts);
  int cnt_fr = 0, cnt_bms = 0, cnt_vote = 0, cnt_frvote = 0;
  int quiet = trials > 1;
  for (int tr = 0; tr < trials; ++tr) {
    if (api_mode) {
      if (!run_frvote || run_fr || run_bms || run_vote) {
        fprintf(stderr, "API mode requires -frvote alone (do not enable "
                        "-fr/-bms/-vote).\n");
        return 1;
      }
      if (api_received_len != (size_t)npts) {
        fprintf(stderr, "API received length mismatch: got %zu, expected %d\n",
                api_received_len, npts);
        return 1;
      }
      for (int k = 0; k < npts; ++k) {
        if (api_received[k] >= FS) {
          fprintf(stderr, "API received[%d]=%u is outside GF(2^%d)\n", k,
                  (unsigned)api_received[k], FM);
          return 1;
        }
      }
      memcpy(r, api_received, sizeof(fe) * (size_t)npts);
      set_received(r);
      if (decode_fr_vote(&res_frvote, verbose, 0) != 0 || res_frvote.failed ||
          !res_frvote.resolved) {
        fprintf(stderr,
                "API FR-VOTE decoding failed or error values unresolved.\n");
        return 2;
      }
      if ((size_t)res_frvote.nfound > api_output_capacity) {
        fprintf(stderr, "API output buffer too small: need %d, capacity %zu\n",
                res_frvote.nfound, api_output_capacity);
        return 3;
      }
      for (int k = 0; k < res_frvote.nfound; ++k) {
        api_error_positions[k] = api_position_map
                                     ? api_position_map[res_frvote.pos[k]]
                                     : (size_t)res_frvote.pos[k];
        api_error_values[k] = res_frvote.val[k];
      }
      *api_error_count = (size_t)res_frvote.nfound;
      api_completed = 1;
      break;
    }
    make_errors(r);
    set_received(r);
    if (bms2_check_enabled)
      (void)bms2_syndrome_check();
    if (run_common_binary) {
      if (!fixed_error_value) {
        fprintf(stderr, "# COMMON-BINARY requires --fixed-error-value v (known "
                        "common value)\n");
        return 1;
      }
      decode_common_value_positions(fixed_error_value, NUM_ERRORS, verbose);
    }
    if (!quiet) {
      printf("# %d errors injected (seed %u)%s\n", NUM_ERRORS, seed,
             NUM_ERRORS > TAU ? "  -- beyond the basic bound" : "");
      if (fixed_error_value)
        printf("# injected error values: all fixed to %u\n",
               (unsigned)fixed_error_value);
      else
        puts("# injected error values: random nonzero field elements");
    }
    if (force && NUM_ERRORS > TAU && !quiet && (run_fr || run_bms))
      puts("# FR/BMS: t exceeds the proven basic bound; running anyway "
           "(expected to "
           "fail)");
    int okf = 1, okb = 1, okv = 1, okfv = 1;
    if (run_frvote) {
      decode_fr_vote(&res_frvote, verbose, quiet);
      okfv = verify("FR-VOTE", &res_frvote, quiet);
      cnt_frvote += okfv;
    }
    if (run_fr) {
      if (NUM_ERRORS > TAU && !force) {
        okf = 0;
        if (!quiet)
          puts("# FR   skipped: beyond the basic bound");
      } else {
        decode_fr(&res_fr, quiet);
        okf = verify("FR", &res_fr, quiet);
        cnt_fr += okf;
      }
    }
    if (run_bms) {
      if (NUM_ERRORS > TAU && !force) {
        okb = 0;
        if (!quiet)
          puts("# BMS  skipped: beyond the basic bound");
      } else {
        decode_bms(&res_bms, 0, verbose, quiet);
        okb = verify("BMS", &res_bms, quiet);
        cnt_bms += okb;
      }
    }
    if (run_vote) {
      decode_bms(&res_vote, 1, verbose, quiet);
      okv = verify("VOTE", &res_vote, quiet);
      cnt_vote += okv;
    }
    if (show_values && !quiet) {
      if (run_fr && (NUM_ERRORS <= TAU || force))
        show_error_values(
            use_kotter_values
                ? "FR/Kotter"
                : (use_forney_values ? "FR/Forney" : "FR/solve_L"),
            &res_fr);
      if (run_bms && (NUM_ERRORS <= TAU || force))
        show_error_values("BMS", &res_bms);
      if (run_vote)
        show_error_values("VOTE", &res_vote);
      if (run_frvote)
        show_error_values("FR-VOTE", &res_frvote);
    }
    if (!quiet) {
      if (run_fr && (NUM_ERRORS <= TAU || force))
        printf("# time FR   : reduction %.3f s, position extraction %.3f s, "
               "values "
               "%.3f s\n",
               res_fr.t_main, res_fr.t_extract, res_fr.t_resolve);
      if (run_bms && (NUM_ERRORS <= TAU || force))
        printf("# time BMS  : loop %.3f s, scan %.3f s, values %.3f s\n",
               res_bms.t_main, res_bms.t_extract, res_bms.t_resolve);
      if (run_vote)
        printf("# time VOTE : BMS+voting %.3f s, scan %.3f s, values %.3f s\n",
               res_vote.t_main, res_vote.t_extract, res_vote.t_resolve);
      if (run_frvote)
        printf("# time FR-VOTE: FR-kernel+voting %.3f s, scan %.3f s, values "
               "%.3f s\n",
               res_frvote.t_main, res_frvote.t_extract, res_frvote.t_resolve);
      if (run_fr && run_vote && (NUM_ERRORS <= TAU || force) && !res_fr.failed)
        printf("# FR / VOTE time ratio: %.1f x\n",
               total_time(&res_fr) / total_time(&res_vote));
    } else {
      int bo = NUM_ERRORS <= TAU || force;
      printf("# trial %d: FR %s  BMS %s  VOTE %s\n", tr + 1,
             (run_fr && bo) ? (okf ? "ok" : "FAIL") : "n/a",
             (run_bms && bo) ? (okb ? "ok" : "FAIL") : "n/a",
             run_vote ? (okv ? "ok" : "FAIL") : "n/a");
      if (run_frvote)
        printf("# trial %d: FR-VOTE %s\n", tr + 1, okfv ? "ok" : "FAIL");
    }
  }
  if (trials > 1) {
    char sf[32], sb[32], sv[32];
    int basic_ok = NUM_ERRORS <= TAU || force;
    if (run_fr && basic_ok)
      snprintf(sf, sizeof sf, "%d/%d", cnt_fr, trials);
    else
      snprintf(sf, sizeof sf, "n/a");
    if (run_bms && basic_ok)
      snprintf(sb, sizeof sb, "%d/%d", cnt_bms, trials);
    else
      snprintf(sb, sizeof sb, "n/a");
    if (run_vote)
      snprintf(sv, sizeof sv, "%d/%d", cnt_vote, trials);
    else
      snprintf(sv, sizeof sv, "n/a");
    printf("# summary of %d trials with %d errors: FR %s, BMS %s, VOTE %s\n",
           trials, NUM_ERRORS, sf, sb, sv);
    if (run_frvote)
      printf("# FR-VOTE: %d/%d\n", cnt_frvote, trials);
  }
  if (via_newton[best])
    free(NB[best].rho); /* ei/ej stay referenced by bas_ei/bas_ej */
  return 0;
}
#define COMMON_FN_noize_decode
#include "../common/common_a.h"

#ifndef noize_NO_MAIN
/* Unified dispatcher is defined at the end of this file. */
#endif
/* ================= classical-code module (namespaced from et.c) ============ */
#define CODES_NO_MAIN
#define fe et_fe
#define Poly et_Poly
#define rng_s et_rng_s
#define now et_now
#define peval et_peval
#define ptrim et_ptrim
#define rnd et_rnd
#define usage et_usage
#define gpow et_gpow
/*
 * codes.c -- encoders and decoders for classical algebraic code families
 *            (same conventions as noizy2.c: GF(2^m) with m <= 12, xorshift
 *            RNG with a seed, "# ..." report lines, --errors / -n / -v)
 *
 *   bch      narrow-sense / any-b binary BCH code (primitive, cyclic n | 2^m-1,
 *            or shortened), decoded by Berlekamp-Massey + Chien search
 *   golay    binary Golay [23,12,7] and extended [24,12,8], syndrome table
 *            (perfect code: every error pattern of weight <= 3 is corrected)
 *   goppa    binary classical Goppa code Gamma(L,g), g irreducible, corrects
 *            t = deg g errors: extended Euclid on the key equation modulo g^2
 *            (Patterson-equivalent, no square roots needed)
 *   alt      random binary alternant code (alpha_i, y_i random), t = r/2
 *   rm       binary Reed-Muller code RM(r,m) = [2^m, sum_{i<=r} C(m,i),
 *            2^(m-r)], Reed majority-logic decoding (corrects 2^(m-r-1)-1)
 *   hadamard Hadamard code [2^m, m, 2^(m-1)]; with -fht also RM(1,m): maximum-
 *            likelihood decoding by the fast Walsh-Hadamard transform,
 *            O(n log n), beyond the bounded-distance radius
 *   grs      generalized Reed-Solomon code over GF(2^m); errors AND erasures
 *            (2e + s <= n-k), Berlekamp-Massey + Forney
 *   rank     Gabidulin code (rank metric, linearized polynomials), n <= m,
 *            corrects t = (n-k)/2 rank errors, linearized key equation
 *   product  product code C1 x C2 of two binary codes (bch/golay/goppa/alt
 *            specs), iterative row/column hard-decision decoding
 *   concat   concatenated code: outer GRS over GF(2^m), inner binary code
 *            (any spec with k_in >= m, shortened if k_in > m); inner decoding
 *            failures become erasures for the outer decoder
 *
 * Binary alternant-type codes (bch, alt, goppa) are encoded through the exact
 * binary kernel of the GF(2) parity-check matrix (systematic on the free
 * columns), so k is always the true dimension, not just the lower bound.
 *
 * Build: cc -O2 -std=gnu11 -o codes codes.c
 * Run:   ./codes --help
 */
#define _POSIX_C_SOURCE 200809L
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint16_t fe;

#define MAXM 12   /* GF(2^m), m <= 12 (fe is 16 bit)                      */
#define ET_PMAXD 1100 /* maximum polynomial degree (EXTENSION_POINT)           */

static double now(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}
#define COMMON_FN_die
#include "../common/common_a.h"

/* ================= random numbers (same generator as noizy2.c) ============ */
static uint64_t rng_s = 88172645463325252ULL;
static uint64_t rnd(void) {
  rng_s ^= rng_s << 13;
  rng_s ^= rng_s >> 7;
  rng_s ^= rng_s << 17;
  return rng_s;
}
/* choose cnt distinct positions in [0,n) that are not flagged in excl */
#define COMMON_FN_pick
#include "../common/common_a.h"

/* ================= GF(2^m), supported m <= 12 ================= */
typedef struct {
  int m, size, ord;
  unsigned poly;
  fe *exp, *log;
} GF;

static const unsigned DEFPOLY[13] = {0,    0,     0x7,   0xB,   0x13,
                                     0x25, 0x43,  0x89,  0x11D, 0x211,
                                     0x409, 0x805, 0x1053};

#define COMMON_FN_gf_new
#include "../common/common_a.h"
static inline fe gmul(const GF *F, fe a, fe b) {
  return (a && b) ? F->exp[F->log[a] + F->log[b]] : 0;
}
static inline fe ginv(const GF *F, fe a) { return F->exp[F->ord - F->log[a]]; }
static inline fe gdiv(const GF *F, fe a, fe b) { return gmul(F, a, ginv(F, b)); }
static fe gpow(const GF *F, fe a, long long n) {
  if (n == 0)
    return 1;
  if (!a)
    return 0;
  long long e = n % F->ord;
  if (e < 0)
    e += F->ord;
  return F->exp[(int)(((long long)F->log[a] * e) % F->ord)];
}
#define COMMON_FN_gfrob
#include "../common/common_a.h"
#define COMMON_FN_grand_nz
#include "../common/common_a.h"

/* ================= polynomials over GF(2^m); deg = -1 is the zero poly ===== */
typedef struct {
  int deg;
  fe c[ET_PMAXD + 1];
} Poly;
static void ptrim(Poly *p) {
  while (p->deg >= 0 && p->c[p->deg] == 0)
    p->deg--;
}
static fe peval(const GF *F, const Poly *p, fe x) {
  fe acc = 0;
  for (int i = p->deg; i >= 0; --i)
    acc = (fe)(gmul(F, acc, x) ^ p->c[i]);
  return acc;
}
static void pcopy(Poly *d, const Poly *s) {
  d->deg = s->deg;
  if (s->deg >= 0)
    memcpy(d->c, s->c, sizeof(fe) * (size_t)(s->deg + 1));
}
static void pmul(const GF *F, const Poly *a, const Poly *b, Poly *r) {
  if (a->deg < 0 || b->deg < 0) {
    r->deg = -1;
    return;
  }
  if (a->deg + b->deg > ET_PMAXD)
    die("polynomial degree exceeds ET_PMAXD=%d", ET_PMAXD);
  r->deg = a->deg + b->deg;
  memset(r->c, 0, sizeof(fe) * (size_t)(r->deg + 1));
  for (int i = 0; i <= a->deg; ++i)
    if (a->c[i])
      for (int j = 0; j <= b->deg; ++j)
        r->c[i + j] ^= gmul(F, a->c[i], b->c[j]);
  ptrim(r);
}
static void padd(const Poly *a, const Poly *b, Poly *r) {
  int d = a->deg > b->deg ? a->deg : b->deg;
  fe tmp[ET_PMAXD + 1];
  for (int i = 0; i <= d; ++i)
    tmp[i] = (fe)((i <= a->deg ? a->c[i] : 0) ^ (i <= b->deg ? b->c[i] : 0));
  r->deg = d;
  if (d >= 0)
    memcpy(r->c, tmp, sizeof(fe) * (size_t)(d + 1));
  ptrim(r);
}
/* r = a mod b, q = a div b (q may be NULL); b != 0; r may alias a */
#define COMMON_FN_pdivmod
#include "../common/common_a.h"
#define COMMON_FN_pderiv
#include "../common/common_a.h"
#define COMMON_FN_pgcd
#include "../common/common_a.h"
#define COMMON_FN_psqr_mod
#include "../common/common_a.h"
/* g (monic, deg >= 1) is irreducible over GF(2^m) iff it has no irreducible
 * factor of degree <= deg/2, i.e. gcd(x^(Q^i) - x, g) = 1 for i <= deg/2 */
#define COMMON_FN_pirreducible
#include "../common/common_a.h"

/* ================= linear algebra helpers ================= */
/* solve A x = b over GF(2^m), A is N x N row-major, destroyed; x -> b */
static int gf_solve(const GF *F, fe *A, fe *b, int N) {
  for (int c = 0; c < N; ++c) {
    int p = -1;
    for (int r = c; r < N; ++r)
      if (A[r * N + c]) {
        p = r;
        break;
      }
    if (p < 0)
      return -1;
    if (p != c) {
      for (int j = 0; j < N; ++j) {
        fe t = A[p * N + j];
        A[p * N + j] = A[c * N + j];
        A[c * N + j] = t;
      }
      fe t = b[p];
      b[p] = b[c];
      b[c] = t;
    }
    fe iv = ginv(F, A[c * N + c]);
    for (int j = 0; j < N; ++j)
      A[c * N + j] = gmul(F, A[c * N + j], iv);
    b[c] = gmul(F, b[c], iv);
    for (int r = 0; r < N; ++r)
      if (r != c && A[r * N + c]) {
        fe f = A[r * N + c];
        for (int j = 0; j < N; ++j)
          A[r * N + j] ^= gmul(F, f, A[c * N + j]);
        b[r] ^= gmul(F, f, b[c]);
      }
  }
  return 0;
}
/* GF(2) basis with combination tracking (vectors < 2^16, combos < 2^16) */
typedef struct {
  int has[16];
  unsigned vec[16], comb[16];
} B2;
#define COMMON_FN_hibit
#include "../common/common_a.h"
/* insert v (tagged comb). returns 1 if independent; else 0 and *dep = the
 * combination of tags that adds up to zero */
#define COMMON_FN_b2_insert
#include "../common/common_a.h"
/* reduce v; returns the remainder (0 iff v in span), *mask = tags used */
#define COMMON_FN_b2_reduce
#include "../common/common_a.h"

/* ================= Berlekamp-Massey ================= */
/* shortest LFSR for u[0..N-1]; C[0..N] = connection poly (C[0]=1); returns L */
#define COMMON_FN_bm
#include "../common/common_a.h"

/* ================= generic alternant / GRS decoder =================
 * Parity checks   s_j = sum_i y_i c_i alpha_i^j   (j = 0..r-1, alpha_i != 0
 * distinct).  Corrects e errors + s erasures whenever 2e + s <= r:
 *   erasure locator Gamma, modified syndromes T = Gamma*S mod x^r, BM on
 *   T[s..r-1] -> Lambda, Psi = Gamma*Lambda, Omega = Psi*S mod x^r, Chien
 *   search, Forney  f_i = alpha_i Omega(1/alpha_i) / Psi'(1/alpha_i),
 *   error value e_i = f_i / y_i.
 * rcv[i] must be 0 at erased positions.  Returns the number of (nonzero)
 * error values, positions in epos[], values in eval[] (c_i = rcv_i + e_i);
 * -1 on decoding failure.  The result is re-verified against the syndromes. */
static int alt_decode(const GF *F, int n, const fe *al, const fe *y, int r,
                      const fe *rcv, const uint8_t *era, int *epos, fe *eval) {
  int res = -1;
  fe *S = calloc((size_t)r + 1, sizeof(fe)), *T = calloc((size_t)r + 1, sizeof(fe)),
     *C = calloc((size_t)r + 2, sizeof(fe));
  Poly *Gam = malloc(sizeof(Poly)), *Lam = malloc(sizeof(Poly)),
       *Psi = malloc(sizeof(Poly)), *Om = malloc(sizeof(Poly)),
       *dPsi = malloc(sizeof(Poly));
  if (r > ET_PMAXD / 2)
    die("too many parity checks (r=%d) for ET_PMAXD", r);
  for (int i = 0; i < n; ++i)
    if (rcv[i]) {
      fe t = gmul(F, y[i], rcv[i]);
      for (int j = 0; j < r; ++j) {
        S[j] ^= t;
        t = gmul(F, t, al[i]);
      }
    }
  int nz = 0;
  for (int j = 0; j < r; ++j)
    nz |= S[j];
  if (!nz) {
    res = 0;
    goto done;
  }
  int nu = 0;
  Gam->deg = 0;
  Gam->c[0] = 1;
  if (era)
    for (int i = 0; i < n; ++i)
      if (era[i]) {
        if (++nu > r)
          goto done;
        Gam->c[Gam->deg + 1] = 0;
        for (int j = Gam->deg + 1; j >= 1; --j)
          Gam->c[j] ^= gmul(F, al[i], Gam->c[j - 1]);
        Gam->deg++;
      }
  for (int j = 0; j < r; ++j) {
    fe acc = 0;
    for (int l = 0; l <= Gam->deg && l <= j; ++l)
      acc ^= gmul(F, Gam->c[l], S[j - l]);
    T[j] = acc;
  }
  int N = r - nu;
  int L = bm(F, T + nu, N, C);
  if (2 * L > N)
    goto done;
  Lam->deg = L;
  memcpy(Lam->c, C, sizeof(fe) * (size_t)(L + 1));
  ptrim(Lam);
  pmul(F, Gam, Lam, Psi);
  Om->deg = r - 1;
  for (int j = 0; j < r; ++j) {
    fe acc = 0;
    for (int l = 0; l <= Psi->deg && l <= j; ++l)
      acc ^= gmul(F, Psi->c[l], S[j - l]);
    Om->c[j] = acc;
  }
  ptrim(Om);
  pderiv(Psi, dPsi);
  int cnt = 0, nroots = 0;
  for (int i = 0; i < n; ++i) {
    fe x = ginv(F, al[i]);
    if (peval(F, Psi, x))
      continue;
    ++nroots;
    fe den = peval(F, dPsi, x);
    if (!den)
      goto done;
    fe f = gmul(F, al[i], gdiv(F, peval(F, Om, x), den));
    fe e = gdiv(F, f, y[i]);
    if (e) {
      epos[cnt] = i;
      eval[cnt++] = e;
    }
  }
  if (nroots != Psi->deg)
    goto done;
  for (int q = 0; q < cnt; ++q) { /* verify: corrected word has zero syndrome */
    fe t = gmul(F, y[epos[q]], eval[q]);
    for (int j = 0; j < r; ++j) {
      S[j] ^= t;
      t = gmul(F, t, al[epos[q]]);
    }
  }
  for (int j = 0; j < r; ++j)
    if (S[j])
      goto done;
  res = cnt;
done:
  free(S);
  free(T);
  free(C);
  free(Gam);
  free(Lam);
  free(Psi);
  free(Om);
  free(dPsi);
  return res;
}

/* ================= binary alternant-type code (bch / alt / goppa) =========
 * parity check  H = (y_i alpha_i^j), j < r, expanded over GF(2); the code is
 * the exact binary kernel.  goppa=1: y_i = 1/g(alpha_i), r = deg g, decoded
 * by the Euclidean algorithm modulo g^2. */
typedef struct {
  GF *F;
  int n, r, goppa;
  fe *al, *y, *invG2, *rb, *val;
  int *pos;
  Poly g, G2;
  int k, W, *info;
  uint64_t *gen; /* k rows of W words */
} AltCode;

#define COMMON_FN_altc_alloc
#include "../common/common_a.h"
#define COMMON_FN_altc_build
#include "../common/common_a.h"
#define COMMON_FN_altc_encode
#include "../common/common_a.h"
#define COMMON_FN_altc_decode_bm
#include "../common/common_a.h"
/* S(z) = sum_{w_i=1} (z - alpha_i)^(-1) mod g^2 */
static void goppa_syndrome(const AltCode *A, const uint8_t *w, Poly *S) {
  const GF *F = A->F;
  int d = A->G2.deg;
  fe q[ET_PMAXD + 1];
  S->deg = d - 1;
  memset(S->c, 0, sizeof(fe) * (size_t)d);
  for (int i = 0; i < A->n; ++i)
    if (w[i]) {
      q[d - 1] = A->G2.c[d];
      for (int j = d - 1; j >= 1; --j)
        q[j - 1] = (fe)(A->G2.c[j] ^ gmul(F, A->al[i], q[j]));
      for (int j = 0; j < d; ++j)
        S->c[j] ^= gmul(F, A->invG2[i], q[j]);
    }
  ptrim(S);
}
#define COMMON_FN_altc_decode_goppa
#include "../common/common_a.h"

/* ---- constructors ---- */
#define COMMON_FN_make_bch
#include "../common/common_a.h"
#define COMMON_FN_make_alt
#include "../common/common_a.h"
static AltCode *make_goppa(int m, unsigned poly, int t, int n) {
  GF *F = gf_new(m, poly);
  if (t < 1 || t > ET_PMAXD / 4)
    die("Goppa degree t must be in 1..%d", ET_PMAXD / 4);
  Poly g;
  int tries = 0;
  do { /* random monic irreducible g of degree t */
    g.deg = t;
    for (int i = 0; i < t; ++i)
      g.c[i] = (fe)(rnd() % (uint64_t)F->size);
    g.c[t] = 1;
    if (++tries > 200000)
      die("could not find an irreducible polynomial of degree %d", t);
  } while (!pirreducible(F, &g));
  fe *L = malloc(sizeof(fe) * (size_t)F->size);
  int nl = 0;
  for (int x = 0; x < F->size; ++x)
    if (peval(F, &g, (fe)x))
      L[nl++] = (fe)x;
  if (n <= 0)
    n = nl;
  if (n > nl)
    die("Goppa length n=%d exceeds |L|=%d", n, nl);
  if (n <= 2 * t)
    die("Goppa needs n > 2t");
  AltCode *A = altc_alloc(F, n, t);
  A->goppa = 1;
  pcopy(&A->g, &g);
  pmul(F, &g, &g, &A->G2);
  A->invG2 = malloc(sizeof(fe) * (size_t)n);
  for (int i = 0; i < n; ++i) {
    A->al[i] = L[i];
    fe gv = peval(F, &g, L[i]);
    A->y[i] = ginv(F, gv);
    A->invG2[i] = ginv(F, gmul(F, gv, gv));
  }
  free(L);
  altc_build(A);
  return A;
}

/* ================= Golay codes ================= */
#define GOLAY_G 0xC75u /* x^11+x^10+x^6+x^5+x^4+x^2+1 divides x^23 + 1 */
#define COMMON_FN_gol_rem
#include "../common/common_a.h"
#define COMMON_FN_golay_table
#include "../common/common_a.h"

/* ================= unified binary code object ================= */
static int g_fht = 0; /* -fht: RM(1,m) is decoded by the Walsh-Hadamard transform */
typedef enum { BC_ALT = 0, BC_GOPPA = 1, BC_GOLAY = 2, BC_RM = 3, BC_HAD = 4 } BcKind;
typedef struct {
  char name[128];
  BcKind kind;
  int n, k, t, dmin, ext;
  int *info; /* message bit j sits at codeword position info[j] */
  AltCode *alt;
  uint32_t *gtab;
  int rm_r, rm_m;
  unsigned *mon;   /* RM: monomial x_S (bit mask S), degree <= r */
  uint8_t *gsys;   /* RM: systematic generator, k rows of n bytes */
} BinCode;

#define COMMON_FN_bc_from_alt
#include "../common/common_a.h"
#define COMMON_FN_bc_golay
#include "../common/common_a.h"
/* Reed-Muller RM(r,m): point p in [0,2^m) has coordinates = bits of p,
 * monomial x_S takes the value 1 at p iff (p & S) == S. */
#define COMMON_FN_bc_rm
#include "../common/common_a.h"
/* Reed majority-logic decoding: for d = r..0 every coefficient a_S, |S| = d,
 * is the majority of the 2^(m-d) disjoint check sums  sum_{x_S free} w(x)
 * (the other coordinates fixed); decoded degree-d terms are then removed. */
#define COMMON_FN_rm_decode
#include "../common/common_a.h"
/* in-place fast Walsh-Hadamard transform (n = 2^m), n log n additions */
#define COMMON_FN_fwht
#include "../common/common_a.h"
/* ML decoding of first-order words  c(x) = a0 + a.x  via
 *   F[a] = sum_x (-1)^(r(x)+a.x) = n - 2 d(r, a.x):
 * the largest |F| (RM(1,m)) or largest F (Hadamard code, a0 = 0 forced) gives
 * the nearest codeword; ties = detected failure.  Returns distance or -1. */
#define COMMON_FN_fht_decode
#include "../common/common_a.h"
#define COMMON_FN_bc_had
#include "../common/common_a.h"
#define COMMON_FN_bc_encode
#include "../common/common_a.h"
/* corrected-error count, or -1 (detected failure).  era may be NULL;
 * erasures are supported by BCH/alternant codes only. */
#define COMMON_FN_bc_decode
#include "../common/common_a.h"

/* parse "bch:m:t[:n[:b]]", "golay", "golay24", "goppa:m:t[:n]", "alt:m:n:t" */
#define COMMON_FN_bc_parse
#include "../common/common_a.h"

/* ================= GRS ================= */
typedef struct {
  GF *F;
  int n, k;
  fe *al, *v, *y, *rb, *val;
  int *pos;
  int found; /* number of error values of the last decode */
} GRS;

#define COMMON_FN_grs_new
#include "../common/common_a.h"
#define COMMON_FN_grs_encode
#include "../common/common_a.h"
#define COMMON_FN_grs_decode
#include "../common/common_a.h"
/* Lagrange interpolation on the first k points: cw_i / v_i = f(alpha_i) */
#define COMMON_FN_grs_message
#include "../common/common_a.h"

/* ================= Gabidulin (rank metric) ================= */
typedef struct {
  GF *F;
  int n, k;
  fe *g, *h;
  fe *gp; /* gp[i*n+j] = g_j^[i], i < k      */
  fe *hp; /* hp[i*n+j] = h_j^[i], i < n-k    */
} Gab;

#define COMMON_FN_gab_new
#include "../common/common_a.h"
#define COMMON_FN_gab_encode
#include "../common/common_a.h"
#define COMMON_FN_gab_message
#include "../common/common_a.h"
#define COMMON_FN_rank_weight
#include "../common/common_a.h"
/* returns the rank of the corrected error (>= 0), or -1 on failure */
#define COMMON_FN_gab_decode
#include "../common/common_a.h"
/* random error vector of rank exactly tau */
#define COMMON_FN_rank_error
#include "../common/common_a.h"

/* ================= experiment drivers ================= */
typedef struct {
  int trials, ok, fail, wrong;
  double t_enc, t_dec;
} Stat;
#define COMMON_FN_stat_add
#include "../common/common_a.h"
#define COMMON_FN_cls_name
#include "../common/common_a.h"
#define COMMON_FN_stat_print
#include "../common/common_a.h"
#define COMMON_FN_print_bits
#include "../common/common_a.h"
#define COMMON_FN_print_ilist
#include "../common/common_a.h"
#define COMMON_FN_sort_ints
#include "../common/common_a.h"

/* File-based binary message path. Input bits are packed MSB-first for binary files. */
static uint8_t *read_message_bits(const char *path, const char *fmt, size_t *nbits) {
  FILE *fp = fopen(path, "rb");
  if (!fp) die("cannot open input file '%s': %s", path, strerror(errno));
  size_t cap = 4096, n = 0;
  uint8_t *bits = malloc(cap);
  if (!bits) die("out of memory reading input");
  int c;
  if (!strcmp(fmt, "binary")) {
    while ((c = fgetc(fp)) != EOF) {
      if (n + 8 > cap) { cap *= 2; bits = realloc(bits, cap); if (!bits) die("out of memory"); }
      for (int b = 7; b >= 0; --b) bits[n++] = (uint8_t)((c >> b) & 1);
    }
  } else if (!strcmp(fmt, "text")) {
    while ((c = fgetc(fp)) != EOF) {
      if (c == '0' || c == '1') {
        if (n == cap) { cap *= 2; bits = realloc(bits, cap); if (!bits) die("out of memory"); }
        bits[n++] = (uint8_t)(c - '0');
      } else if (isspace((unsigned char)c)) {
        continue;
      } else {
        fclose(fp); free(bits);
        die("text input must contain only 0/1 and whitespace");
      }
    }
  } else {
    fclose(fp); free(bits); die("--input-format must be binary or text");
  }
  if (ferror(fp)) { fclose(fp); free(bits); die("error reading input file '%s'", path); }
  fclose(fp);
  *nbits = n;
  return bits;
}

static void write_message_bits(const char *path, const char *fmt,
                               const uint8_t *bits, size_t nbits) {
  FILE *fp = path ? fopen(path, "wb") : stdout;
  if (!fp) die("cannot open output file '%s': %s", path, strerror(errno));
  if (!strcmp(fmt, "text")) {
    for (size_t i = 0; i < nbits; ++i) fputc(bits[i] ? '1' : '0', fp);
    if (path) fputc('\n', fp);
  } else if (!strcmp(fmt, "binary")) {
    for (size_t i = 0; i < nbits; i += 8) {
      unsigned v = 0;
      for (int b = 0; b < 8; ++b)
        if (i + (size_t)b < nbits && bits[i + (size_t)b]) v |= 1u << (7 - b);
      fputc((int)v, fp);
    }
  } else {
    if (path) fclose(fp);
    die("--output-format must be binary, text, or screen");
  }
  if (ferror(fp)) { if (path) fclose(fp); die("error writing output"); }
  if (path) fclose(fp);
}

static void run_bincode_file(const BinCode *B, const char *inpath,
                             const char *outpath, const char *informat,
                             const char *outformat, int nerr, int verbose) {
  if (nerr < 0) nerr = 0;
  if (nerr > B->n) die("--errors must not exceed code length n=%d", B->n);
  size_t nbits = 0;
  uint8_t *src = read_message_bits(inpath, informat, &nbits);
  size_t blocks = nbits ? (nbits + (size_t)B->k - 1) / (size_t)B->k : 0;
  uint8_t *decoded = calloc(nbits ? nbits : 1, 1);
  uint8_t *msg = calloc((size_t)B->k, 1), *cw = malloc((size_t)B->n),
          *rv = malloc((size_t)B->n), *out = malloc((size_t)B->n);
  int *ep = malloc(sizeof(int) * (size_t)(nerr + 1));
  if (!decoded || !msg || !cw || !rv || !out || !ep) die("out of memory in file mode");
  int good = 0, detected = 0, wrong = 0;
  double enc_time = 0.0, dec_time = 0.0;
  for (size_t block = 0; block < blocks; ++block) {
    size_t off = block * (size_t)B->k;
    size_t take = nbits - off < (size_t)B->k ? nbits - off : (size_t)B->k;
    memset(msg, 0, (size_t)B->k);
    memcpy(msg, src + off, take);
    double t0 = now();
    bc_encode(B, msg, cw);
    enc_time += now() - t0;
    memcpy(rv, cw, (size_t)B->n);
    pick(B->n, nerr, ep, NULL);
    for (int e = 0; e < nerr; ++e) rv[ep[e]] ^= 1;
    t0 = now();
    int res = bc_decode(B, rv, NULL, out);
    dec_time += now() - t0;
    int cls = res < 0 ? 1 : (memcmp(out, cw, (size_t)B->n) ? 2 : 0);
    if (cls == 0) {
      for (int j = 0; j < B->k; ++j)
        if (out[B->info[j]] != msg[j]) { cls = 2; break; }
    }
    if (cls == 0) ++good; else if (cls == 1) ++detected; else ++wrong;
    for (size_t j = 0; j < take; ++j)
      decoded[off + j] = out[B->info[j]];
    if (verbose)
      fprintf(stderr, "# block %zu/%zu: %d errors -> %s\n", block + 1,
              blocks, nerr, cls_name(cls));
  }
  if (!strcmp(outformat, "screen")) {
    for (size_t i = 0; i < nbits; ++i) putchar(decoded[i] ? '1' : '0');
    putchar('\n');
  } else {
    write_message_bits(outpath, outformat, decoded, nbits);
  }
  fprintf(stderr,
          "# file mode: input=%s format=%s bits=%zu blocks=%zu code=%s [n=%d,k=%d] errors/block=%d\n"
          "# result: correct=%d detected=%d miscorrected=%d\n"
          "# time: encode %.6f s decode %.6f s\n",
          inpath, informat, nbits, blocks, B->name, B->n, B->k, nerr,
          good, detected, wrong, enc_time, dec_time);
  free(src); free(decoded); free(msg); free(cw); free(rv); free(out); free(ep);
}

/* ---- binary codes: bch / alt / goppa / golay ---- */
#define COMMON_FN_run_bincode
#include "../common/common_a.h"

/* ---- GRS ---- */
#define COMMON_FN_run_grs
#include "../common/common_a.h"

/* ---- Gabidulin ---- */
#define COMMON_FN_run_rank
#include "../common/common_a.h"

/* ---- product code C1 x C2 : rows are C1 words (length n1), columns C2 ---- */
/* Iterative bounded-distance product decoder.
 * Layout: n2 rows of length n1; C1 constrains rows and C2 columns.
 * Return the number of sweeps, or -1 if the final array is not in C1 x C2.
 * An intermediate component failure is not fatal: the orthogonal pass may
 * still make progress. */
static int product_decode(const BinCode *C1, const BinCode *C2, uint8_t *R,
                          int iters) {
  const int n1 = C1->n, n2 = C2->n;
  uint8_t *tmp = malloc((size_t)(n1 > n2 ? n1 : n2));
  uint8_t *col = malloc((size_t)n2), *col2 = malloc((size_t)n2);
  if (!tmp || !col || !col2) {
    free(tmp); free(col); free(col2);
    return -1;
  }
  int sweeps = 0;
  for (int it = 0; it < iters; ++it) {
    int changed = 0;
    ++sweeps;
    for (int i = 0; i < n2; ++i) {
      uint8_t *row = R + (size_t)i * n1;
      int rc = bc_decode(C1, row, NULL, tmp);
      if (rc > 0 && memcmp(row, tmp, (size_t)n1)) {
        memcpy(row, tmp, (size_t)n1);
        ++changed;
      }
    }
    for (int j = 0; j < n1; ++j) {
      for (int i = 0; i < n2; ++i)
        col[i] = R[(size_t)i * n1 + j];
      int rc = bc_decode(C2, col, NULL, col2);
      if (rc > 0 && memcmp(col, col2, (size_t)n2)) {
        for (int i = 0; i < n2; ++i)
          R[(size_t)i * n1 + j] = col2[i];
        ++changed;
      }
    }
    if (!changed) break;
  }
  /* Verify every row and column after the last sweep. */
  int valid = 1;
  for (int i = 0; i < n2 && valid; ++i) {
    const uint8_t *row = R + (size_t)i * n1;
    int rc = bc_decode(C1, row, NULL, tmp);
    if (rc < 0 || memcmp(row, tmp, (size_t)n1)) valid = 0;
  }
  for (int j = 0; j < n1 && valid; ++j) {
    for (int i = 0; i < n2; ++i)
      col[i] = R[(size_t)i * n1 + j];
    int rc = bc_decode(C2, col, NULL, col2);
    if (rc < 0 || memcmp(col, col2, (size_t)n2)) valid = 0;
  }
  free(tmp); free(col); free(col2);
  return valid ? sweeps : -1;
}

static void run_product(const BinCode *C1, const BinCode *C2, int trials,
                        int nerr, int iters, int verbose, int showv) {
  int n1 = C1->n, k1 = C1->k, n2 = C2->n, k2 = C2->k, N = n1 * n2;
  if (nerr > N)
    die("too many errors for the %d x %d array", n2, n1);
  uint8_t *msg = malloc((size_t)k1 * k2), *A = malloc((size_t)N),
          *R = malloc((size_t)N), *col = malloc((size_t)n2),
          *cm = malloc((size_t)k2);
  int *ep = malloc(sizeof(int) * (size_t)(nerr + 1));
  Stat st = {0};
  int quiet = trials > 1 && !verbose;
  for (int tr = 0; tr < trials; ++tr) {
    for (int i = 0; i < k1 * k2; ++i)
      msg[i] = (uint8_t)(rnd() & 1);
    double t0 = now();
    memset(A, 0, (size_t)N);
    for (int a = 0; a < k2; ++a) /* encode the info rows with C1 */
      bc_encode(C1, msg + a * k1, A + C2->info[a] * n1);
    for (int j = 0; j < n1; ++j) { /* encode every column with C2 */
      for (int a = 0; a < k2; ++a)
        cm[a] = A[C2->info[a] * n1 + j];
      bc_encode(C2, cm, col);
      for (int i = 0; i < n2; ++i)
        A[i * n1 + j] = col[i];
    }
    st.t_enc += now() - t0;
    memcpy(R, A, (size_t)N);
    pick(N, nerr, ep, NULL);
    for (int e = 0; e < nerr; ++e)
      R[ep[e]] ^= 1;
    t0 = now();
    int sweeps = product_decode(C1, C2, R, iters);
    st.t_dec += now() - t0;
    int cls = sweeps < 0 ? 1 : (memcmp(R, A, (size_t)N) ? 2 : 0);
    if (cls == 0)
      for (int a = 0; a < k2; ++a)
        for (int b = 0; b < k1; ++b)
          if (R[C2->info[a] * n1 + C1->info[b]] != msg[a * k1 + b])
            cls = 2;
    stat_add(&st, cls);
    if (!quiet) {
      printf("# trial %d: %d errors in a %d x %d array -> %s (%d sweep%s)\n",
             tr + 1, nerr, n2, n1, cls_name(cls), sweeps < 0 ? iters : sweeps,
             (sweeps < 0 ? iters : sweeps) == 1 ? "" : "s");
      if (showv && N <= 1024) {
        int diff = 0;
        for (int i = 0; i < N; ++i)
          diff += R[i] != A[i];
        printf("# residual differing bits: %d\n", diff);
      }
    }
  }
  char what[64];
  snprintf(what, sizeof what, "%d random errors", nerr);
  stat_print(&st, what);
  free(msg); free(A); free(R); free(col); free(cm); free(ep);
}

/* ---- concatenated code: outer GRS over GF(2^m), inner binary code ---- */
#define COMMON_FN_run_concat
#include "../common/common_a.h"

/* ================= command line ================= */
static void usage(void) {
  puts(
      "codes [options] [seed]\n"
      "  --code bch|golay|goppa|alt|rm|hadamard|grs|rank|product|concat   (default bch)\n"
      "  --m m           field GF(2^m), m <= 12              (default per code)\n"
      "  --poly 0x43     primitive polynomial of GF(2^m)     (default: "
      "standard)\n"
      "  --len n         code length (bch: also divisors of 2^m-1 => cyclic; "
      "goppa/alt/grs/rank)\n"
      "  --k k           dimension (grs, rank, concat outer code)\n"
      "  --t t           correction capability (bch, goppa = deg g, alt)\n"
      "  --r r           Reed-Muller order: RM(r,m), length 2^m     (default 2)\n"
      "  --b b           first zero beta^b of the BCH code   (default 1)\n"
      "  --ext           golay: extended [24,12,8] code\n"
      "  --errors e      injected errors (bits / symbols / rank / total bits)\n"
      "                  default: the guaranteed capability of the code\n"
      "  --erasures s    injected erasures (bch, alt, grs)\n"
      "  --input FILE    encode/decode data from a file (binary-code families)\n"
      "  --input-format binary|text   input format (default binary)\n"
      "  --output FILE   decoded output file\n"
      "  --output-format binary|text|screen   output format (default screen)\n"
      "  --no-errors     do not inject errors (file mode default)\n"
      "  --c1 spec --c2 spec   product code components (default bch:5:2 and "
      "c1)\n"
      "  --inner spec    concat: inner binary code             (default "
      "golay)\n"
      "        specs:  bch:m:t[:n[:b]]  golay  golay24  goppa:m:t[:n]  "
      "alt:m:n:t  rm:r:m  had:m\n"
      "  --iters N       product: maximal row/column sweeps  (default 8)\n"
      "  -fht            RM(1,m): ML decoding by the fast Walsh-Hadamard "
      "transform\n"
      "  -shuffle        grs: random order of the evaluation points\n"
      "  -random-v       grs: random column multipliers (true GRS, not RS)\n"
      "  -n N            N random trials (summary only)       -v  every trial\n"
      "  -show-values    print vectors / error values\n"
      "  -list           only list the code parameters and exit\n"
      "examples:\n"
      "  codes --code bch --m 6 --t 3 --errors 3\n"
      "  codes --code rm --r 2 --m 6 --errors 7 -n 200\n"
      "  codes --code golay --ext --errors 3 -n 1000\n"
      "  codes --code goppa --m 8 --t 10 --errors 10 -n 20\n"
      "  codes --code grs --m 8 --len 255 --k 223 --errors 10 --erasures 12\n"
      "  codes --code rank --m 8 --len 8 --k 4 --errors 2\n"
      "  codes --code product --c1 bch:5:2 --c2 golay --errors 8\n"
      "  codes --code concat --m 12 --len 100 --k 60 --inner golay --errors "
      "100");
}
#define COMMON_FN_flag
#include "../common/common_a.h"

int codes_run(int argc, char **argv) {
  const char *code = "bch", *c1 = "bch:5:2", *c2 = NULL, *inner = "golay";
  const char *input_path = NULL, *output_path = NULL;
  const char *input_format = "binary", *output_format = "screen";
  int no_errors = 0;
  int m = 0, len = -1, k = -1, t = -1, b = 1, nerr = -1, nera = 0, trials = 1,
      verbose = 0, showv = 0, only_list = 0, iters = 8, ext = 0, shuffle = 0,
      randv = 0, rmr = 2;
  unsigned poly = 0, seed = 1;
  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--code") && i + 1 < argc)
      code = argv[++i];
    else if (!strcmp(argv[i], "--m") && i + 1 < argc)
      m = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--poly") && i + 1 < argc)
      poly = (unsigned)strtoul(argv[++i], NULL, 0);
    else if (!strcmp(argv[i], "--len") && i + 1 < argc)
      len = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--k") && i + 1 < argc)
      k = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--t") && i + 1 < argc)
      t = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--r") && i + 1 < argc)
      rmr = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--b") && i + 1 < argc)
      b = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--errors") && i + 1 < argc)
      nerr = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--input") && i + 1 < argc)
      input_path = argv[++i];
    else if (!strcmp(argv[i], "--output") && i + 1 < argc)
      output_path = argv[++i];
    else if (!strcmp(argv[i], "--input-format") && i + 1 < argc)
      input_format = argv[++i];
    else if (!strcmp(argv[i], "--output-format") && i + 1 < argc)
      output_format = argv[++i];
    else if (!strcmp(argv[i], "--no-errors")) {
      no_errors = 1;
      nerr = 0;
    }
    else if (!strcmp(argv[i], "--erasures") && i + 1 < argc)
      nera = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--c1") && i + 1 < argc)
      c1 = argv[++i];
    else if (!strcmp(argv[i], "--c2") && i + 1 < argc)
      c2 = argv[++i];
    else if (!strcmp(argv[i], "--inner") && i + 1 < argc)
      inner = argv[++i];
    else if (!strcmp(argv[i], "--iters") && i + 1 < argc)
      iters = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-n") && i + 1 < argc)
      trials = atoi(argv[++i]);
    else if (flag(argv[i], "fht"))
      g_fht = 1;
    else if (flag(argv[i], "ext"))
      ext = 1;
    else if (flag(argv[i], "shuffle"))
      shuffle = 1;
    else if (flag(argv[i], "random-v"))
      randv = 1;
    else if (flag(argv[i], "v"))
      verbose = 1;
    else if (flag(argv[i], "show-values"))
      showv = 1;
    else if (flag(argv[i], "list"))
      only_list = 1;
    else if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
      usage();
      return 0;
    } else if (argv[i][0] == '-') {
      fprintf(stderr, "unknown option: %s  (see --help)\n", argv[i]);
      return 1;
    } else
      seed = (unsigned)strtoul(argv[i], NULL, 10);
  }
  if (trials < 1)
    trials = 1;
  rng_s ^= (uint64_t)seed * 0x9E3779B97F4A7C15ULL;
  for (int i = 0; i < 8; ++i)
    (void)rnd();

  if (!strcmp(code, "bch") || !strcmp(code, "alt") || !strcmp(code, "goppa") ||
      !strcmp(code, "golay") ||
      !strcmp(code, "rm") || !strcmp(code, "hadamard")) {
    BinCode *B;
    char spec[64];
    if (!strcmp(code, "golay"))
      B = bc_golay(ext);
    else if (!strcmp(code, "hadamard"))
      B = bc_had(m ? m : 6);
    else if (!strcmp(code, "rm"))
      B = bc_rm(rmr, m ? m : 5);
    else {
      int mm = m ? m : (!strcmp(code, "goppa") ? 8 : 6);
      int tt = t > 0 ? t : (!strcmp(code, "goppa") ? 10 : 3);
      if (!strcmp(code, "bch"))
        snprintf(spec, sizeof spec, "bch:%d:%d:%d:%d", mm, tt, len > 0 ? len : 0, b);
      else if (!strcmp(code, "goppa"))
        snprintf(spec, sizeof spec, "goppa:%d:%d:%d", mm, tt, len > 0 ? len : 0);
      else
        snprintf(spec, sizeof spec, "alt:%d:%d:%d", mm, len > 0 ? len : (1 << mm) - 1, tt);
      B = bc_parse(spec, poly);
    }
    if (nerr < 0 && !input_path)
      nerr = B->t;
    if (input_path)
      fprintf(stderr, "# code: %s, dimension k=%d, corrects t=%d errors%s\n", B->name,
              B->k, B->t, B->kind == BC_ALT ? " (+ erasures: 2e+s <= 2t)" : "");
    else
      printf("# code: %s, dimension k=%d, corrects t=%d errors%s\n", B->name,
             B->k, B->t, B->kind == BC_ALT ? " (+ erasures: 2e+s <= 2t)" : "");
    if (only_list)
      return 0;
    if (input_path) {
      if (nera) die("--erasures is not available in file mode yet");
      if (trials != 1) die("-n cannot be combined with --input");
      if (!strcmp(output_format, "screen") && output_path)
        die("--output cannot be used with --output-format screen");
      if (strcmp(output_format, "screen") && !output_path)
        die("--output FILE is required for binary/text output");
      if (!no_errors && nerr < 0) nerr = 0;
      run_bincode_file(B, input_path, output_path, input_format,
                       output_format, nerr, verbose);
      return 0;
    }
    if (input_path || output_path) die("file mode currently supports binary code families only");
    run_bincode(B, trials, nerr, nera, verbose, showv);
    return 0;
  }
  if (input_path || output_path || strcmp(input_format, "binary") ||
      strcmp(output_format, "screen"))
    die("file mode is currently implemented for bch/golay/goppa/alt/rm/hadamard");
  if (!strcmp(code, "grs")) {
    int mm = m ? m : 8;
    GF *F = gf_new(mm, poly);
    int n = len > 0 ? len : F->ord, kk = k > 0 ? k : n - 32 > 0 ? n - 32 : n / 2;
    GRS *G = grs_new(F, n, kk, shuffle, randv);
    if (nerr < 0)
      nerr = (n - kk) / 2;
    printf("# code: %s [%d,%d,%d] over GF(2^%d), corrects e errors + s "
           "erasures with 2e+s <= %d\n",
           randv ? "GRS" : "RS", n, kk, n - kk + 1, mm, n - kk);
    if (only_list)
      return 0;
    run_grs(G, trials, nerr, nera, verbose, showv);
    return 0;
  }
  if (!strcmp(code, "rank")) {
    int mm = m ? m : 8;
    GF *F = gf_new(mm, poly);
    int n = len > 0 ? len : mm, kk = k > 0 ? k : n / 2;
    Gab *G = gab_new(F, n, kk);
    if (nerr < 0)
      nerr = (n - kk) / 2;
    printf("# code: Gabidulin [%d,%d,%d] rank-metric over GF(2^%d), corrects "
           "t=%d rank errors\n",
           n, kk, n - kk + 1, mm, (n - kk) / 2);
    if (only_list)
      return 0;
    run_rank(G, trials, nerr, verbose, showv);
    return 0;
  }
  if (!strcmp(code, "product")) {
    BinCode *A = bc_parse(c1, poly), *B2c = bc_parse(c2 ? c2 : c1, poly);
    if (nerr < 0)
      nerr = (A->dmin * B2c->dmin - 1) / 2 < 8 ? (A->dmin * B2c->dmin - 1) / 2 : 8;
    printf("# product code: C1 = %s (rows)  x  C2 = %s (columns)\n", A->name,
           B2c->name);
    printf("# length %d x %d = %d, dimension %d x %d = %d, d >= %d, "
           "guaranteed ML radius %d\n",
           B2c->n, A->n, A->n * B2c->n, B2c->k, A->k, A->k * B2c->k,
           A->dmin * B2c->dmin, (A->dmin * B2c->dmin - 1) / 2);
    if (only_list)
      return 0;
    run_product(A, B2c, trials, nerr, iters, verbose, showv);
    return 0;
  }
  if (!strcmp(code, "concat")) {
    int mm = m ? m : 12;
    GF *F = gf_new(mm, poly);
    BinCode *In = bc_parse(inner, poly);
    int no = len > 0 ? len : 100, ko = k > 0 ? k : no * 3 / 5;
    GRS *G = grs_new(F, no, ko, shuffle, randv);
    if (nerr < 0)
      nerr = In->t * ((no - ko) / 2 + 1);
    printf("# concatenated code: outer %s[%d,%d,%d] over GF(2^%d)  o  inner "
           "%s (k_in=%d, %d message bits per symbol)\n",
           randv ? "GRS" : "RS", no, ko, no - ko + 1, mm, In->name, In->k, mm);
    printf("# binary length %d, binary dimension %d, d >= %d\n", no * In->n,
           ko * mm, (no - ko + 1) * In->dmin);
    if (only_list)
      return 0;
    run_concat(G, In, trials, nerr, verbose, showv);
    return 0;
  }
  fprintf(stderr, "unknown code '%s' (see --help)\n", code);
  return 1;
}

#ifndef CODES_NO_MAIN
int main(int argc, char **argv) { return codes_run(argc, argv); }
#endif
#undef gpow
#undef usage
#undef rnd
#undef ptrim
#undef peval
#undef now
#undef rng_s
#undef Poly
#undef fe
#undef CODES_NO_MAIN

/* ================= unified command dispatcher ============================ */
static void unified_usage(void) {
  puts("unified_codes [--family ag|classical] [options] [seed]");
  puts("\nFAMILIES");
  puts("  ag          Algebraic-geometry codes (default; BBGS/Hermitian/Suzuki/custom)");
  puts("  classical   BCH, Golay, Goppa, alternant, Reed-Muller, Hadamard,");
  puts("              GRS, Gabidulin(rank), product, and concatenated codes");
  puts("\nHELP");
  puts("  --help                    Show this overview");
  puts("  --help-all                Show the complete help for both families");
  puts("  --family ag --help        Show AG-code options");
  puts("  --family classical --help Show classical-code options");
  puts("\nCLASSICAL FAMILY SHORTCUTS");
  puts("  --code SPEC ...           Selects the classical family automatically");
  puts("  --code rm --r 1 --m 8 -fht   RM(1,8), fast Walsh-Hadamard decoding");
  puts("  --code rm --r 2 --m 8        RM(2,8), majority decoding");
  puts("\nBUILD");
  puts("  cc -O2 -std=gnu11 -fopenmp -Wall -Wextra unified_codes.c -lm -o unified_codes");
  puts("\nFor the full option list, use --help-all or select a family above.");
}

static int help_read_choice(void) {
  char line[64]; char *end = NULL; long v;
  if (!fgets(line, sizeof(line), stdin)) return 0;
  v = strtol(line, &end, 10);
  if (end == line) return -1;
  while (*end == ' ' || *end == '\t' || *end == '\r' || *end == '\n') ++end;
  if (*end != '\0' || v < 0 || v > 99) return -1;
  return (int)v;
}
static void help_wait(void) {
  char line[8]; fputs("\nPress Enter to return to the menu...", stdout);
  (void)fgets(line, sizeof(line), stdin);
}
static void help_decoder_overview(void) {
  puts("\n================ DECODING METHODS ================");
  puts("CLASSICAL FAMILY");
  puts("  BCH / Alternant : syndrome-based algebraic decoding (BM-related)");
  puts("  Goppa           : finite-field polynomial / Euclidean decoding");
  puts("  Golay           : syndrome-based decoding");
  puts("  Reed-Muller     : majority decoding; RM(1,m) also has FHT mode");
  puts("  Hadamard        : Walsh-Hadamard based decoding");
  puts("  GRS             : evaluation-code algebraic decoding");
  puts("  Gabidulin       : rank-metric linearized-polynomial decoding");
  puts("  Product         : iterative row/column component decoding");
  puts("  Concatenated    : outer/inner component decoding");
  puts("\nALGEBRAIC-GEOMETRY FAMILY");
  puts("  Feng-Rao, BMS, and voting-based paths are selectable in the AG engine.");
  puts("  -forney and -kotter select error-value evaluation/update variants;");
  puts("  they are not independent full decoding algorithms.");
  puts("\nFor exact options and limits, open the corresponding family help.");
}
static void help_examples(void) {
  puts("\n================ EXAMPLE COMMANDS ================");
  puts("AG / BBGS:");
  puts("  ./unified_codes --family ag --curve bbgs --m 6 --errors 5 -fr -n 10");
  puts("  ./unified_codes --family ag --curve suzuki --errors 3 -basic -n 10");
  puts("\nClassical:");
  puts("  ./unified_codes --family classical --code goppa --m 8 --t 10 --errors 10");
  puts("  ./unified_codes --family classical --code rank --m 8 --len 8 --k 4 --errors 2");
  puts("  ./unified_codes --family classical --code product --c1 golay --c2 golay --errors 3");
  puts("\nFile input/output (where supported by the selected binary-code mode):");
  puts("  ./unified_codes --family classical --code golay --input data.bin --no-errors --output decoded.bin");
}
static void unified_help_menu(void) {
  for (;;) {
    int choice;
    puts("\n==============================================================");
    puts("                  UNIFIED CODES - HELP MENU                   ");
    puts("==============================================================");
    puts("  [1] Algebraic-geometry (AG) codes");
    puts("  [2] Classical codes");
    puts("  [3] Decoding methods");
    puts("  [4] Input / output and file mode");
    puts("  [5] Encoding and error simulation");
    puts("  [6] Example commands");
    puts("  [7] Build instructions");
    puts("  [8] Show all help (legacy full listing)");
    puts("  [0] Exit");
    fputs("Select an item: ", stdout); fflush(stdout);
    choice = help_read_choice();
    if (choice == 0) return;
    switch (choice) {
    case 1: puts("\n================ AG CODE OPTIONS ================"); usage(); help_wait(); break;
    case 2: puts("\n============= CLASSICAL CODE OPTIONS ============="); et_usage(); help_wait(); break;
    case 3: help_decoder_overview(); help_wait(); break;
    case 4:
      puts("\n================ INPUT / OUTPUT ==================");
      puts("Classical binary-code file mode: --input FILE, --input-format binary|text,");
      puts("--output FILE, --output-format binary|text|screen.");
      puts("File-mode support is code/mode dependent; it is not available for every");
      puts("AG, rank-metric, product, or concatenated configuration."); help_wait(); break;
    case 5:
      puts("\n============= ENCODING / ERROR OPTIONS ===========");
      puts("AG: -basic tests syndrome decoding; -encode also generates a codeword,");
      puts("injects errors, decodes, and checks exact recovery.");
      puts("Classical: --errors N controls injected errors; --no-errors disables");
      puts("error injection in file mode. See family help for erasure support."); help_wait(); break;
    case 6: help_examples(); help_wait(); break;
    case 7:
      puts("\n================ BUILD ============================");
      puts("  cc -O2 -std=gnu11 -fopenmp -Wall -Wextra unified_codes.c -lm -o unified_codes");
      puts("  make"); puts("Run ./unified_codes --help-all for the complete listing."); help_wait(); break;
    case 8:
      unified_usage(); puts("\n================ AG FAMILY OPTIONS ================"); usage();
      puts("\n============= CLASSICAL FAMILY OPTIONS ============"); et_usage(); help_wait(); break;
    default: puts("Invalid selection. Enter a number from 0 to 8."); help_wait(); break;
    }
  }
}

int main(int argc, char **argv) {
  int fam = 0; /* 0=AG, 1=classical */
  int first = 1;
  if (argc > 1 && !strcmp(argv[1], "--family")) {
    if (argc < 3) { fprintf(stderr, "--family requires ag or classical\n"); return 2; }
    if (!strcmp(argv[2], "ag")) fam = 0;
    else if (!strcmp(argv[2], "classical") || !strcmp(argv[2], "classic")) fam = 1;
    else { fprintf(stderr, "unknown family '%s' (use ag or classical)\n", argv[2]); return 2; }
    first = 3;
  } else if (argc > 1 && !strncmp(argv[1], "--family=", 9)) {
    const char *v = argv[1] + 9;
    if (!strcmp(v, "ag")) fam = 0;
    else if (!strcmp(v, "classical") || !strcmp(v, "classic")) fam = 1;
    else { fprintf(stderr, "unknown family '%s' (use ag or classical)\n", v); return 2; }
    first = 2;
  } else if (argc > 1 && !strcmp(argv[1], "--code")) {
    fam = 1;
  }
  if (argc > 1 && !strcmp(argv[1], "--help-all") && first == 1) {
    unified_usage();
    puts("\n================ AG FAMILY OPTIONS ================");
    usage();
    puts("\n============= CLASSICAL FAMILY OPTIONS ============");
    et_usage();
    return 0;
  }
  if (argc > 1 && !strcmp(argv[1], "--help") && first == 1) {
    unified_help_menu();
    return 0;
  }
  if (fam == 1) {
    /* Pass a compact argv without the family selector to the classical parser. */
    int nargc = argc - (first - 1);
    char **nargv = argv + (first - 1);
    return codes_run(nargc, nargv);
  }
  if (first != 1) {
    int nargc = argc - (first - 1);
    char **nargv = argv + (first - 1);
    return noize_run(nargc, nargv);
  }
  return noize_run(argc, argv);
}
