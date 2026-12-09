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
#define PMAXD 1100 /* maximum polynomial degree (EXTENSION_POINT)           */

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
  fe c[PMAXD + 1];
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
  if (a->deg + b->deg > PMAXD)
    die("polynomial degree exceeds PMAXD=%d", PMAXD);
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
  fe tmp[PMAXD + 1];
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
  if (r > PMAXD / 2)
    die("too many parity checks (r=%d) for PMAXD", r);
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
  fe q[PMAXD + 1];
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
  if (t < 1 || t > PMAXD / 4)
    die("Goppa degree t must be in 1..%d", PMAXD / 4);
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
static void run_product(const BinCode *C1, const BinCode *C2, int trials,
                        int nerr, int iters, int verbose, int showv) {
  int n1 = C1->n, k1 = C1->k, n2 = C2->n, k2 = C2->k, N = n1 * n2;
  if (nerr > N)
    die("too many errors for the %d x %d array", n2, n1);
  uint8_t *msg = malloc((size_t)k1 * k2), *A = malloc((size_t)N),
          *R = malloc((size_t)N), *tmp = malloc((size_t)(n1 > n2 ? n1 : n2)),
          *col = malloc((size_t)n2), *col2 = malloc((size_t)n2),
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
    int it, bad = 0;
    for (it = 1; it <= iters; ++it) {
      int changed = 0;
      bad = 0;
      for (int i = 0; i < n2; ++i) { /* rows */
        int c = bc_decode(C1, R + i * n1, NULL, tmp);
        if (c < 0)
          ++bad;
        else if (c > 0) {
          memcpy(R + i * n1, tmp, (size_t)n1);
          ++changed;
        }
      }
      for (int j = 0; j < n1; ++j) { /* columns */
        for (int i = 0; i < n2; ++i)
          col[i] = R[i * n1 + j];
        int c = bc_decode(C2, col, NULL, col2);
        if (c < 0)
          ++bad;
        else if (c > 0) {
          for (int i = 0; i < n2; ++i)
            R[i * n1 + j] = col2[i];
          ++changed;
        }
      }
      if (!changed)
        break;
    }
    st.t_dec += now() - t0;
    int cls = bad ? 1 : (memcmp(R, A, (size_t)N) ? 2 : 0);
    if (cls == 0)
      for (int a = 0; a < k2; ++a)
        for (int b = 0; b < k1; ++b)
          if (R[C2->info[a] * n1 + C1->info[b]] != msg[a * k1 + b])
            cls = 2;
    if (bad && !memcmp(R, A, (size_t)N))
      cls = 0; /* all words are fine; "bad" came from an earlier sweep */
    stat_add(&st, cls);
    if (!quiet) {
      printf("# trial %d: %d errors in a %d x %d array -> %s (%d sweep%s)\n",
             tr + 1, nerr, n2, n1, cls_name(cls), it > iters ? iters : it,
             (it > iters ? iters : it) == 1 ? "" : "s");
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
    if (nerr < 0)
      nerr = B->t;
    printf("# code: %s, dimension k=%d, corrects t=%d errors%s\n", B->name,
           B->k, B->t, B->kind == BC_ALT ? " (+ erasures: 2e+s <= 2t)" : "");
    if (only_list)
      return 0;
    run_bincode(B, trials, nerr, nera, verbose, showv);
    return 0;
  }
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