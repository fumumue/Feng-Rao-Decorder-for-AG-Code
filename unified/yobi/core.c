#define _POSIX_C_SOURCE 199309L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define FIELD_M 12
#define FIELD_SIZE (1u << FIELD_M)
#define FIELD_ORDER (FIELD_SIZE - 1u)
#define FIELD_POLY 0x1053u

#define SUZUKI_Q 8u
#define SUZUKI_Q0 2u
#define MAX_FIBER 8u
#define MAX_POINTS 5888u
#define GENUS 14                /* q0 (q - 1) */

#ifndef RMAX
#define RMAX 200                /* highest pole order in the basis          */
#endif
#define MAXD 24                 /* points in a divisor                      */
#define MAXRES 12               /* reserved fibres                          */
#define CONMAX 256              /* vanishing conditions                     */

typedef struct {
    uint16_t x;
    uint16_t y;
} Point;

typedef struct {
    int a, b, c, d;             /* monomial x^a y^b z^c w^d */
    int rho;                    /* pole order               */
    uint16_t *val;              /* values at the n points   */
} Basis;

static Point pts[MAX_POINTS];
static uint32_t npts;
static int first_of_x[FIELD_SIZE];
static int count_of_x[FIELD_SIZE];

/* ------------------------------------------------------------------ */
/* GF(2^12)                                                            */
/* ------------------------------------------------------------------ */

static uint16_t gexp[2 * FIELD_ORDER + 2];
static uint16_t glog[FIELD_SIZE];

static int gf_init(void)
{
    uint32_t x = 1;

    for (uint32_t i = 0; i < FIELD_ORDER; ++i) {
        if (i > 0 && x == 1)
            return -1;
        gexp[i] = (uint16_t)x;
        glog[x] = (uint16_t)i;
        x <<= 1;
        if (x & FIELD_SIZE)
            x ^= FIELD_POLY;
    }
    if (x != 1)
        return -1;
    for (uint32_t i = FIELD_ORDER; i < 2 * FIELD_ORDER + 2; ++i)
        gexp[i] = gexp[i - FIELD_ORDER];
    return 0;
}

static inline uint16_t gf_mul(uint16_t a, uint16_t b)
{
    if (a == 0 || b == 0)
        return 0;
    return gexp[glog[a] + glog[b]];
}

static uint16_t gf_pow(uint16_t a, unsigned int n)
{
    if (n == 0)
        return 1;
    if (a == 0)
        return 0;
    return gexp[((uint32_t)glog[a] * (n % FIELD_ORDER)) % FIELD_ORDER];
}

static inline uint16_t gf_inv(uint16_t a)
{
    return gexp[FIELD_ORDER - glog[a]];
}

/* ------------------------------------------------------------------ */
/* Points and basis of L(RMAX P_inf)                                   */
/* ------------------------------------------------------------------ */

static int enumerate_points(void)
{
    static uint16_t fiber[FIELD_SIZE][MAX_FIBER];
    static uint8_t fiber_count[FIELD_SIZE];

    npts = 0;
    for (uint32_t y = 0; y < FIELD_SIZE; ++y) {
        uint16_t value = (uint16_t)(gf_pow((uint16_t)y, SUZUKI_Q) ^ y);
        uint8_t n = fiber_count[value];

        if (n >= MAX_FIBER)
            return -1;
        fiber[value][n] = (uint16_t)y;
        fiber_count[value] = (uint8_t)(n + 1);
    }
    for (uint32_t x = 0; x < FIELD_SIZE; ++x) {
        uint16_t xq = gf_pow((uint16_t)x, SUZUKI_Q);
        uint16_t xq0 = gf_pow((uint16_t)x, SUZUKI_Q0);
        uint16_t rhs = gf_mul(xq0, (uint16_t)(xq ^ x));

        first_of_x[x] = (int)npts;
        count_of_x[x] = fiber_count[rhs];
        for (uint8_t j = 0; j < fiber_count[rhs]; ++j) {
            if (npts >= MAX_POINTS)
                return -1;
            pts[npts].x = (uint16_t)x;
            pts[npts].y = fiber[rhs][j];
            ++npts;
        }
    }
    return npts == MAX_POINTS ? 0 : -1;
}

static Basis basis[RMAX + 1];
static int nbasis;

#define COMMON_FN_monomial_value
#include "../common/common_a.h"

static int build_basis(int maxrho)
{
    nbasis = 0;
    for (int s = 0; s <= maxrho; ++s) {
        int found = 0, fa = 0, fb = 0, fc = 0, fd = 0;

        for (int d = 0; 13 * d <= s && !found; ++d)
            for (int c = 0; 13 * d + 12 * c <= s && !found; ++c)
                for (int b = 0; 13 * d + 12 * c + 10 * b <= s && !found; ++b) {
                    int r = s - 13 * d - 12 * c - 10 * b;
                    if (r % 8 == 0) {
                        found = 1;
                        fa = r / 8; fb = b; fc = c; fd = d;
                    }
                }
        if (!found)
            continue;                       /* s is a gap */
        basis[nbasis].a = fa;
        basis[nbasis].b = fb;
        basis[nbasis].c = fc;
        basis[nbasis].d = fd;
        basis[nbasis].rho = s;
        basis[nbasis].val = malloc(sizeof(uint16_t) * npts);
        if (basis[nbasis].val == NULL)
            return -1;
        ++nbasis;
    }
    for (uint32_t k = 0; k < npts; ++k)
        for (int i = 0; i < nbasis; ++i)
            basis[i].val[k] = monomial_value(&basis[i], pts[k].x, pts[k].y);
    return 0;
}

/* number of basis functions with pole order <= R */
#define COMMON_FN_nb_upto
#include "../common/common_a.h"

/* ------------------------------------------------------------------ */
/* Reserved fibres and the evaluation set D                            */
/*                                                                    */
/* Divisors are  G = a P_inf + sum(pos) - sum(neg)  where pos / neg are */
/* affine rational points taken from the RESERVED fibres x = x_s.  D is */
/* all affine points outside the reserved fibres, so every divisor of   */
/* this kind has supp(G) disjoint from D and all codes have length n.  */
/* ------------------------------------------------------------------ */

typedef struct {
    int a;                      /* coefficient of P_inf                  */
    int npos, pos[MAXD];        /* points with coefficient +1 (pts[] idx) */
    int nneg, neg[MAXD];        /* points with coefficient -1            */
} Div;

static int nres;
static int resx[MAXRES];        /* reserved x-values                     */
static int resq[MAXRES];        /* reserved points Q_i (first of fibre)  */
static uint8_t is_res_x[FIELD_SIZE];
static uint32_t dlist[MAX_POINTS];
static uint32_t nD;

#define COMMON_FN_setup_reserved
#include "../common/common_a.h"

/* ------------------------------------------------------------------ */
/* Riemann-Roch space L(G)                                             */
/*                                                                    */
/* Let x_s be the x-values of the fibres that contain a pole of G and W  */
/* = prod (x - x_s) (simple zeros at all 8 points of each such fibre,   */
/* 8 poles at P_inf).  h is in L(G)  <=>  f = h W is in L((a+8 nf)P_inf) */
/* and vanishes at the fibre points that are not poles of G and at the  */
/* zeros of G.  All conditions are of first order (x - x_s is a local   */
/* parameter at every affine point because F_y = 1).                   */
/* Returns dim L(G), or -1 if G is not supported by this routine        */
/* (zero in a fibre that also contains a pole, or order > 1).           */
/* If rows != NULL, rows[t] receives h_t evaluated on D (length nD).    */
/* ------------------------------------------------------------------ */

static uint16_t Acon[CONMAX][RMAX + 1];
static uint16_t Nul[RMAX + 1][RMAX + 1];

static int nullspace(int ncon, int nc)
{
    static char ispiv[RMAX + 1];
    int pivcol[CONMAX], row = 0, dim = 0;

    memset(ispiv, 0, sizeof ispiv);
    for (int c = 0; c < nc && row < ncon; ++c) {
        int p = -1;
        for (int r = row; r < ncon; ++r)
            if (Acon[r][c] != 0) { p = r; break; }
        if (p < 0)
            continue;
        if (p != row)
            for (int k = 0; k < nc; ++k) {
                uint16_t t = Acon[p][k]; Acon[p][k] = Acon[row][k];
                Acon[row][k] = t;
            }
        uint16_t inv = gf_inv(Acon[row][c]);
        for (int k = c; k < nc; ++k)
            Acon[row][k] = gf_mul(Acon[row][k], inv);
        for (int r = 0; r < ncon; ++r) {
            uint16_t f = Acon[r][c];
            if (r == row || f == 0)
                continue;
            for (int k = c; k < nc; ++k)
                Acon[r][k] ^= gf_mul(f, Acon[row][k]);
        }
        pivcol[row] = c;
        ispiv[c] = 1;
        ++row;
    }
    for (int f = 0; f < nc; ++f)
        if (!ispiv[f]) {
            memset(Nul[dim], 0, sizeof(uint16_t) * (size_t)nc);
            Nul[dim][f] = 1;
            for (int r = 0; r < row; ++r)
                Nul[dim][pivcol[r]] = Acon[r][f];
            ++dim;
        }
    return dim;
}

#define COMMON_FN_has_point
#include "../common/common_a.h"

static int rr_space(const Div *G, uint16_t **rows)
{
    int fibx[MAXD], nf = 0, ncon = 0;

    for (int i = 0; i < G->npos; ++i) {
        int x = pts[G->pos[i]].x, j;
        for (j = 0; j < nf; ++j)
            if (fibx[j] == x)
                break;
        if (j == nf)
            fibx[nf++] = x;
    }
    for (int i = 0; i < G->nneg; ++i)
        for (int j = 0; j < nf; ++j)
            if (pts[G->neg[i]].x == fibx[j])
                return -1;                  /* zero in a pole fibre */
    long R = (long)G->a + 8L * nf;
    if (R < 0)
        return 0;
    if (R > RMAX)
        return -1;
    int nr = nb_upto((int)R);
    if (nr == 0)
        return 0;

    for (int j = 0; j < nf; ++j)
        for (int t = 0; t < count_of_x[fibx[j]]; ++t) {
            int P = first_of_x[fibx[j]] + t;
            if (has_point(G->pos, G->npos, P))
                continue;
            if (ncon >= CONMAX)
                return -1;
            for (int k = 0; k < nr; ++k)
                Acon[ncon][k] = basis[k].val[P];
            ++ncon;
        }
    for (int i = 0; i < G->nneg; ++i) {
        if (ncon >= CONMAX)
            return -1;
        for (int k = 0; k < nr; ++k)
            Acon[ncon][k] = basis[k].val[G->neg[i]];
        ++ncon;
    }
    int dim = nullspace(ncon, nr);
    if (rows != NULL)
        for (int t = 0; t < dim; ++t) {
            rows[t] = malloc(sizeof(uint16_t) * nD);
            for (uint32_t i = 0; i < nD; ++i) {
                uint32_t P = dlist[i];
                uint16_t f = 0, W = 1;
                for (int k = 0; k < nr; ++k)
                    if (Nul[t][k] != 0)
                        f ^= gf_mul(Nul[t][k], basis[k].val[P]);
                for (int j = 0; j < nf; ++j)
                    W = gf_mul(W, (uint16_t)(pts[P].x ^ fibx[j]));
                rows[t][i] = gf_mul(f, gf_inv(W));      /* W != 0 on D */
            }
        }
    return dim;
}

/* E = A - B (cancelling common points); -1 if a coefficient is not in
 * {-1, 0, 1} */
#define COMMON_FN_div_diff
#include "../common/common_a.h"

/* 1 if E is principal (degree 0 assumed), 0 if not, -1 if unsupported */
#define COMMON_FN_is_principal
#include "../common/common_a.h"

/* ------------------------------------------------------------------ */
/* Linear algebra on codes                                             */
/* ------------------------------------------------------------------ */

typedef struct {
    int ncols, rank, cap;
    uint16_t **v;
    int *piv;
} Ech;

#define COMMON_FN_ech_init
#include "../common/common_a.h"

#define COMMON_FN_ech_free
#include "../common/common_a.h"

#define COMMON_FN_ech_copy
#include "../common/common_a.h"

/* reduce w by the basis; returns the first non-zero column or -1 */
#define COMMON_FN_ech_reduce
#include "../common/common_a.h"

#define COMMON_FN_ech_insert
#include "../common/common_a.h"

#define COMMON_FN_ech_contains
#include "../common/common_a.h"

typedef struct {
    int k;
    uint16_t **rows;
    Ech ech;
    int sqdim;                  /* dim of the Schur square C * C (or -1) */
} Code;

/* code C_L(D, G); returns k = dim L(G), or -1 */
static int code_from_div(const Div *G, Code *C)
{
    int k = rr_space(G, NULL);

    if (k < 0)
        return -1;
    C->k = k;
    C->rows = calloc((size_t)(k > 0 ? k : 1), sizeof *C->rows);
    C->sqdim = -1;
    rr_space(G, C->rows);
    ech_init(&C->ech, (int)nD, k > 0 ? k : 1);
    for (int i = 0; i < k; ++i)
        ech_insert(&C->ech, C->rows[i]);
    if (C->ech.rank != k)
        fprintf(stderr, "warning: generator rows dependent (rank %d < k %d)\n",
                C->ech.rank, k);
    return k;
}

static void code_free(Code *C)
{
    for (int i = 0; i < C->k; ++i)
        free(C->rows[i]);
    free(C->rows);
    ech_free(&C->ech);
}

/* dimension of the Schur square C * C (invariant under monomial equivalence) */
#define COMMON_FN_schur_dim
#include "../common/common_a.h"

/* dim (A ∩ B) = kA + kB - dim (A + B) */
#define COMMON_FN_dim_intersection
#include "../common/common_a.h"

#define COMMON_FN_codes_equal
#include "../common/common_a.h"

/* is every codeword of A in B ? */
#define COMMON_FN_code_subset
#include "../common/common_a.h"

#define COMMON_FN_common_setup
#include "../common/common_a.h"

#define COMMON_FN_print_point
#include "../common/common_a.h"