/* common_b.h: 版が複数あった関数を、最も新しい版(更新日が新しいファイルの版)に揃えたもの。
 * 使い方は common_a.h と同じ。ただし #define COMMON_B_<name> を使う。
 * 採用した関数だけを入れてある。見送った関数(動作が変わるもの)は各ファイルに残っている。 */

#ifdef COMMON_B_basis_count
#undef COMMON_B_basis_count
static int basis_count(int degree)
{
    if (g_w2) return mk2_count(degree);
    return g_full ? (degree + 1) * (degree + 2) / 2
                  : mk_count(degree);
}
#endif /* COMMON_B_basis_count */

#ifdef COMMON_B_basis_xmax
#undef COMMON_B_basis_xmax
static int basis_xmax(int degree)
{
    if (g_w2) return degree;
    return g_full ? degree : (MK_XMAX < degree ? MK_XMAX : degree);
}
#endif /* COMMON_B_basis_xmax */

#ifdef COMMON_B_bms2_syndrome_check
#undef COMMON_B_bms2_syndrome_check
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
#endif /* COMMON_B_bms2_syndrome_check */

#ifdef COMMON_B_build_ab_basis
#undef COMMON_B_build_ab_basis
static int build_ab_basis(int degree, EvalBasis *out)
{
    if (g_w2) return build_mk2_basis(degree, 1, out);
    return g_full ? build_monomial_basis(degree, degree, out)
                  : build_mk_basis(degree, out);
}
#endif /* COMMON_B_build_ab_basis */

#ifdef COMMON_B_build_basis_from_list
#undef COMMON_B_build_basis_from_list
static int build_basis_from_list(int (*lst)[2], int n, EvalBasis *out)
{
    memset(out, 0, sizeof(*out));
    if (n <= 0 || n > MAX_MONOMIALS)
        return 0;

    int xm = 0, ym = 0, maxdeg = 0;
    for (int k = 0; k < n; ++k) {
        if (lst[k][0] > xm) xm = lst[k][0];
        if (lst[k][1] > ym) ym = lst[k][1];
        if (lst[k][0] + lst[k][1] > maxdeg)
            maxdeg = lst[k][0] + lst[k][1];
    }

    int dF = curve_degree();
    int known = maxdeg < dF && (long)nD > (long)maxdeg * dF;
    int use_rs = !known;

    RowSpace rs;
    int rs_ok = 0;
    int ok = 1;

    GF *xp = malloc((size_t)(xm + 1) * nD);
    GF *yp = malloc((size_t)(ym + 1) * nD);
    GF *row = malloc((size_t)nD);

    out->v = calloc((size_t)n * nD, 1);
    out->ex = malloc((size_t)n * sizeof(int));
    out->ey = malloc((size_t)n * sizeof(int));

    if (!xp || !yp || !row || !out->v || !out->ex || !out->ey)
        ok = 0;

    if (ok && use_rs) {
        rs_ok = rs_init(&rs, n, nD);
        if (!rs_ok) ok = 0;
    }

    if (ok) {
        for (int p = 0; p < nD; ++p) {
            xp[p] = 1;
            yp[p] = 1;
        }

        for (int i = 1; i <= xm; ++i)
            for (int p = 0; p < nD; ++p)
                xp[(size_t)i * nD + p] =
                    gf_mul(xp[(size_t)(i - 1) * nD + p], D[p].x);

        for (int j = 1; j <= ym; ++j)
            for (int p = 0; p < nD; ++p)
                yp[(size_t)j * nD + p] =
                    gf_mul(yp[(size_t)(j - 1) * nD + p], D[p].y);

        int count = 0;
        for (int k = 0; k < n; ++k) {
            int i = lst[k][0], j = lst[k][1];

            for (int p = 0; p < nD; ++p)
                row[p] = gf_mul(xp[(size_t)i * nD + p],
                                yp[(size_t)j * nD + p]);

            if (use_rs) {
                int added = rs_add(&rs, row);
                if (added < 0) {
                    ok = 0;
                    break;
                }
                if (!added) continue;
            }

            memcpy(out->v + (size_t)count * nD, row, (size_t)nD);
            out->ex[count] = i;
            out->ey[count] = j;
            ++count;
        }
        out->count = count;
    }

    if (rs_ok) rs_free(&rs);
    free(xp);
    free(yp);
    free(row);

    if (!ok) {
        free_basis(out);
        return 0;
    }
    return 1;
}
#endif /* COMMON_B_build_basis_from_list */

#ifdef COMMON_B_build_h_basis
#undef COMMON_B_build_h_basis
static int build_h_basis(int da, int db, int xa, int xb, EvalBasis *out)
{
    if (g_w2) return build_mk2_basis(da + db, 2, out);
    return build_monomial_basis(da + db, xa + xb, out);
}
#endif /* COMMON_B_build_h_basis */

#ifdef COMMON_B_build_monomial_basis
#undef COMMON_B_build_monomial_basis
static int build_monomial_basis(int degree, int xm, EvalBasis *out)
{
    if (xm > degree) xm = degree;

    int cap = 0;
    for (int i = 0; i <= xm; ++i)
        cap += degree - i + 1;

    if (cap > MAX_MONOMIALS) {
        memset(out, 0, sizeof(*out));
        return 0;
    }

    int (*lst)[2] = malloc((size_t)cap * sizeof(*lst));
    if (!lst) {
        memset(out, 0, sizeof(*out));
        return 0;
    }

    int n = 0;
    for (int d = 0; d <= degree; ++d)
        for (int k = 0; k <= d; ++k)
            if (d - k <= xm) {
                lst[n][0] = d - k;
                lst[n][1] = k;
                ++n;
            }

    int r = build_basis_from_list(lst, n, out);
    free(lst);
    return r;
}
#endif /* COMMON_B_build_monomial_basis */

#ifdef COMMON_B_code_from_div
#undef COMMON_B_code_from_div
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
#endif /* COMMON_B_code_from_div */

#ifdef COMMON_B_code_init
#undef COMMON_B_code_init
static int code_init(Code *C, int a, int b, int m0, int r, const int *ms,
                     const int *roots_in, unsigned seed)
{
    int i;
    memset(C, 0, sizeof(*C));
    if (gcd_int(a, b) != 1) { fprintf(stderr, "gcd(a,b)=1 が必要です\n"); return 0; }
    if (a % P == 0) { fprintf(stderr, "標数 p が a を割らないようにしてください\n"); return 0; }
    if (b > Q || b > 256) { fprintf(stderr, "b <= q (かつ 256 以下) が必要です\n"); return 0; }
    if (r > b || r > MAXR) { fprintf(stderr, "ms の個数が多すぎます\n"); return 0; }
    for (i = 0; i < r; i++) if (ms[i] < 0) { fprintf(stderr, "ms は非負\n"); return 0; }
    C->a = a; C->b = b; C->m0 = m0; C->r = r;
    for (i = 0; i < r; i++) C->ms[i] = ms[i];
    rng_state ^= (unsigned long long)seed * 2654435761ULL + 1;
    /* f の根: 指定があればそれを使い、なければ GF(q) から b 個を重複なく選ぶ */
    if (roots_in) {
        for (i = 0; i < b; i++) {
            if (roots_in[i] < 0 || roots_in[i] >= Q) { fprintf(stderr, "根は 0..q-1 の範囲で指定してください\n"); return 0; }
            for (int j = 0; j < i; j++)
                if (roots_in[j] == roots_in[i]) { fprintf(stderr, "根が重複しています\n"); return 0; }
            C->roots[i] = roots_in[i];
        }
    } else {
        int *perm = malloc(sizeof(int) * Q);
        for (i = 0; i < Q; i++) perm[i] = i;
        for (i = Q - 1; i > 0; i--) { int j = rnd() % (i + 1); int t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
        for (i = 0; i < b; i++) C->roots[i] = perm[i];
        free(perm);
    }
    C->g = (a - 1) * (b - 1) / 2;
    C->degG = m0;
    for (i = 0; i < r; i++) C->degG += ms[i];
    C->tmax = (C->degG - 3 * C->g + 1) / 2;
    if (C->degG - 3 * C->g + 1 < 0) C->tmax = 0;
    /* 有理点 */
    C->px = malloc(sizeof(int) * (size_t)Q * a);
    C->py = malloc(sizeof(int) * (size_t)Q * a);
    int *pa = malloc(sizeof(int) * Q);
    for (int y = 0; y < Q; y++) pa[y] = gf_pow(y, a);
    pa[0] = 0;
    for (int x = 0; x < Q; x++) {
        int fx = 1;
        for (i = 0; i < b; i++) fx = gf_mul(fx, gf_sub(x, C->roots[i]));
        for (int y = 0; y < Q; y++) {
            if (pa[y] != fx) continue;
            int excl = 0;
            for (i = 0; i < r; i++) if (ms[i] > 0 && x == C->roots[i] && y == 0) excl = 1;
            if (excl) continue;
            C->px[C->n] = x; C->py[C->n] = y; C->n++;
        }
    }
    free(pa);
    /* 検査行列: L(G) の基底を評価し、既約階段形にして独立な行だけ残す */
    int cnt;
    Mono *B = basis_L(C, m0, ms, &cnt);
    int *E = evaluate(C, B, cnt);
    int *piv = malloc(sizeof(int) * (C->n + 1));
    int rk = cnt ? rref(E, cnt, C->n, piv) : 0;
    C->nH = rk;
    C->H = malloc(sizeof(int) * (size_t)(rk ? rk : 1) * C->n);
    if (rk) memcpy(C->H, E, sizeof(int) * (size_t)rk * C->n);
    C->k = C->n - rk;
    free(B); free(E); free(piv);
    return 1;
}
#endif /* COMMON_B_code_init */

#ifdef COMMON_B_codegen_free
#undef COMMON_B_codegen_free
static void codegen_free(CodeGen *g)
{
    free(g->m);
    free(g->piv);
    free(g->isp);
    memset(g, 0, sizeof(*g));
}
#endif /* COMMON_B_codegen_free */

#ifdef COMMON_B_codegen_init
#undef COMMON_B_codegen_init
static int codegen_init(CodeGen *g, const EvalBasis *H)
{
    memset(g, 0, sizeof(*g));

    RowSpace rs;
    if (!rs_init(&rs, H->count, nD))
        return 0;

    for (int i = 0; i < H->count; ++i) {
        if (rs_add(&rs, H->v + (size_t)i * nD) < 0) {
            rs_free(&rs);
            return 0;
        }
    }

    g->rank = rs.nrows;
    g->m = malloc((size_t)g->rank * nD);
    g->piv = malloc((size_t)(g->rank ? g->rank : 1) * sizeof(int));
    g->isp = calloc((size_t)nD, 1);

    if (!g->m || !g->piv || !g->isp) {
        codegen_free(g);
        rs_free(&rs);
        return 0;
    }

    memcpy(g->m, rs.echelon, (size_t)g->rank * nD);
    memcpy(g->piv, rs.piv, (size_t)g->rank * sizeof(int));

    for (int r = 0; r < g->rank; ++r)
        g->isp[g->piv[r]] = 1;

    rs_free(&rs);
    return 1;
}
#endif /* COMMON_B_codegen_init */

#ifdef COMMON_B_compute_syndrome
#undef COMMON_B_compute_syndrome
static void compute_syndrome(const EvalBasis *A, const EvalBasis *B,
                             const GF *received, GF *S, GF *tmp)
{
    int k1 = A->count, k2 = B->count;

    for (int i = 0; i < k1; ++i) {
        for (int p = 0; p < nD; ++p)
            tmp[p] = gf_mul(received[p], A->v[(size_t)i * nD + p]);

        for (int j = 0; j < k2; ++j) {
            GF s = 0;
            for (int p = 0; p < nD; ++p)
                s ^= gf_mul(tmp[p], B->v[(size_t)j * nD + p]);
            S[(size_t)i * k2 + j] = s;
        }
    }
}
#endif /* COMMON_B_compute_syndrome */

#ifdef COMMON_B_decode_common_value_positions
#undef COMMON_B_decode_common_value_positions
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
#endif /* COMMON_B_decode_common_value_positions */

#ifdef COMMON_B_eval_space
#undef COMMON_B_eval_space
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
#endif /* COMMON_B_eval_space */

#ifdef COMMON_B_fr_axpy
#undef COMMON_B_fr_axpy
static inline void fr_axpy(fe *dst, const fe *src, fe c, size_t n) {
  if (fr_simd == 2)
    fr_axpy_avx512(dst, src, c, n);
  else if (fr_simd == 1)
    fr_axpy_avx2(dst, src, c, n);
  else
    fr_axpy_ssse3(dst, src, c, n);
}
#endif /* COMMON_B_fr_axpy */

#ifdef COMMON_B_fr_axpyp
#undef COMMON_B_fr_axpyp
static inline void fr_axpyp(uint8_t *dl, uint8_t *dh, const uint8_t *sl,
                            const uint8_t *sh, fe c, size_t n) {
  if (fr_simd == 2)
    fr_axpyp_avx512(dl, dh, sl, sh, c, n);
  else if (fr_simd == 1)
    fr_axpyp_avx2(dl, dh, sl, sh, c, n);
  else
    fr_axpyp_ssse3(dl, dh, sl, sh, c, n);
}
#endif /* COMMON_B_fr_axpyp */

#ifdef COMMON_B_gcd_int
#undef COMMON_B_gcd_int
static int gcd_int(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }
#endif /* COMMON_B_gcd_int */

#ifdef COMMON_B_gf_mul_slow
#undef COMMON_B_gf_mul_slow
static GF gf_mul_slow(GF a, GF b)
{
    unsigned x = a, y = b, r = 0;
    while (y) {
        if (y & 1u) r ^= x;
        y >>= 1;
        x <<= 1;
        if (x & (unsigned)Q) x ^= gpoly;
    }
    return (GF)(r & (unsigned)(Q - 1));
}
#endif /* COMMON_B_gf_mul_slow */

#ifdef COMMON_B_limit_Mmax
#undef COMMON_B_limit_Mmax
static int limit_Mmax(int g, int n) {
  int mm = n - g -
           2; /* M+g <= n-2: injective evaluation, one point may be dropped */
  if (mm > MAXB - 2)
    mm = MAXB - 2; /* basis array holds M+1 functions */
  return mm;
}
#endif /* COMMON_B_limit_Mmax */

#ifdef COMMON_B_mem_limit_bytes
#undef COMMON_B_mem_limit_bytes
static double mem_limit_bytes(void){ if(mem_mb_opt>0) return mem_mb_opt*1048576.0; double avail=0; FILE*f=fopen("/proc/meminfo","r");
  if(f){ char l[256]; while(fgets(l,sizeof l,f)){ long long kb; if(sscanf(l,"MemAvailable: %lld kB",&kb)==1){avail=kb*1024.0;break;} } fclose(f); }
  if(avail<=0){ long pg=sysconf(_SC_AVPHYS_PAGES),ps=sysconf(_SC_PAGESIZE); if(pg>0&&ps>0) avail=(double)pg*ps; } if(avail<=0) avail=2e9; return 0.7*avail; }
#endif /* COMMON_B_mem_limit_bytes */

#ifdef COMMON_B_mk_count
#undef COMMON_B_mk_count
static int mk_count(int degree)
{
    static int bb[MK_BBCAP][2];
    int cnt = mkbase(bb), n = 0;

    while (n < cnt && bb[n][0] + bb[n][1] <= degree)
        ++n;

    return n;
}
#endif /* COMMON_B_mk_count */

#ifdef COMMON_B_noize_run
#undef COMMON_B_noize_run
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
  csp_srand(seed);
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
#endif /* COMMON_B_noize_run */

#ifdef COMMON_B_print_locator_basis
#undef COMMON_B_print_locator_basis
static void print_locator_basis(const fe *ker,int kd,int na,const int *ai,const int *aj){
    printf("\nERROR-LOCATION POLYNOMIAL BASIS: %d common-zero equations\n",kd);
    for(int v=0;v<kd;v++){
        printf("  L%d(x,y) =",v);
        int first=1;
        for(int a=0;a<na;a++) if(ker[(size_t)v*na+a]){
            printf("%s0x%03x*x^(%d)*y^(%d)",first?" ":" + ",
                (unsigned)ker[(size_t)v*na+a],ai[a],aj[a]); first=0;
        }
        if(first) printf(" 0");
        printf("\n");
    }
    printf("  Error positions are the common zeros of all listed L_v on the enumerated curve points.\n");
}
#endif /* COMMON_B_print_locator_basis */

#ifdef COMMON_B_ptrim
#undef COMMON_B_ptrim
static void ptrim(Poly *p) {
  while (p->deg > 0 && p->c[p->deg] == 0)
    p->deg--;
}
#endif /* COMMON_B_ptrim */

#ifdef COMMON_B_report_fr_locator_zero_counts
#undef COMMON_B_report_fr_locator_zero_counts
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
#endif /* COMMON_B_report_fr_locator_zero_counts */

#ifdef COMMON_B_rr_space
#undef COMMON_B_rr_space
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
#endif /* COMMON_B_rr_space */

#ifdef COMMON_B_rs_add
#undef COMMON_B_rs_add
static int rs_add(RowSpace *s, const GF *v)
{
    GF *w = s->w;
    memcpy(w, v, (size_t)s->ncols);

    /* 既存ピボットを昇順に消去 */
    for (int r = 0; r < s->nrows; ++r) {
        int p = s->piv[r];
        GF f = w[p];
        if (!f) continue;

        const GF *e = s->echelon + (size_t)r * s->ncols;
        for (int j = p; j < s->ncols; ++j)
            w[j] ^= gf_mul(f, e[j]);
    }

    int p = 0;
    while (p < s->ncols && !w[p]) ++p;
    if (p == s->ncols) return 0;
    if (s->nrows >= s->cap) return -1;

    GF inv = gf_inv(w[p]);
    for (int j = p; j < s->ncols; ++j)
        w[j] = gf_mul(w[j], inv);

    /* ピボット列の昇順位置に挿入 */
    int pos = 0;
    while (pos < s->nrows && s->piv[pos] < p)
        ++pos;

    if (pos < s->nrows) {
        memmove(s->echelon + (size_t)(pos + 1) * s->ncols,
                s->echelon + (size_t)pos * s->ncols,
                (size_t)(s->nrows - pos) * s->ncols);
        memmove(s->piv + pos + 1, s->piv + pos,
                (size_t)(s->nrows - pos) * sizeof(int));
    }

    memcpy(s->echelon + (size_t)pos * s->ncols, w,
           (size_t)s->ncols);
    s->piv[pos] = p;
    ++s->nrows;

    return 1;
}
#endif /* COMMON_B_rs_add */

#ifdef COMMON_B_syndrome_extend
#undef COMMON_B_syndrome_extend
static void syndrome_extend(const Tab*S){
    const int vi[3]={0,QQ-1,QQ-Q}, vj[3]={1,Q,QQ};
    for(int p=0;p<S->G->n;p++) if(!S->G->ind[p]){
        int hi=S->G->pi[p]-QQ, hj=S->G->pj[p]; fe acc=0;
        for(int v=0;v<3;v++) acc^=*Tp(S,hi+vi[v],hj+vj[v]);
        *Tp(S,S->G->pi[p],S->G->pj[p])=acc; }
}
#endif /* COMMON_B_syndrome_extend */

#ifdef COMMON_B_syndrome_table
#undef COMMON_B_syndrome_table
static void syndrome_table(const Tab*S,const int*pos,const fe*val,int t){
    memset(S->T,0,sizeof(fe)*(size_t)(S->G->imax-S->G->imin+1)*S->W);
    for(int u=0;u<t;u++){ int k=pos[u]; fe e=val[u]; int le=glog[e];
        for(int p=0;p<S->G->n;p++){ long long ex=((long long)S->G->pi[p]*LX[k]+(long long)S->G->pj[p]*LY[k]+le)%FO; if(ex<0)ex+=FO; *Tp(S,S->G->pi[p],S->G->pj[p])^=gexp[ex]; } }
}
#endif /* COMMON_B_syndrome_table */

#ifdef COMMON_B_values_from_syndrome
#undef COMMON_B_values_from_syndrome
static int values_from_syndrome(const Tab*S,const int*Z,int nz,int*pos,fe*val){
    if(nz==0) return 0; Poly*G=S->G; int nr=G->nind, W=nz+1;
    if(!mem_check("value system",(double)nr*W*sizeof(fe))) return -1;
    fe*B=malloc(sizeof(fe)*(size_t)nr*W); int r=0;
    for(int p=0;p<G->n;p++) if(G->ind[p]){ for(int c=0;c<nz;c++) B[(size_t)r*W+c]=monval(LX[Z[c]],LY[Z[c]],G->pi[p],G->pj[p]); B[(size_t)r*W+nz]=*Tp(S,G->pi[p],G->pj[p]); r++; }
    int*lr=malloc(sizeof(int)*W),ok=1;
    for(int c=0;c<nz&&ok;c++){ int p=c; while(p<nr&&!B[(size_t)p*W+c])p++; if(p==nr){ok=0;break;}
        if(p!=c) for(int k=0;k<W;k++){ fe t=B[(size_t)p*W+k]; B[(size_t)p*W+k]=B[(size_t)c*W+k]; B[(size_t)c*W+k]=t; }
        fe*Rw=B+(size_t)c*W; fe iv=inv(Rw[c]); for(int k=c;k<W;k++) Rw[k]=mul(Rw[k],iv); for(int k=c;k<W;k++) lr[k]=Rw[k]?glog[Rw[k]]:-1;
        for(int r2=0;r2<nr;r2++){ if(r2==c)continue; fe*D=B+(size_t)r2*W; fe f=D[c]; if(!f)continue; int lf=glog[f]; for(int k=c;k<W;k++) if(lr[k]>=0) D[k]^=gexp[lf+lr[k]]; } }
    int cnt=-1; if(ok){ for(int r2=nz;r2<nr;r2++) if(B[(size_t)r2*W+nz]) ok=0; }
    if(ok){ cnt=0; for(int c=0;c<nz;c++){ fe v=B[(size_t)c*W+nz]; if(v){ pos[cnt]=Z[c]; val[cnt]=v; cnt++; } } }
    free(B);free(lr); return cnt; }
#endif /* COMMON_B_values_from_syndrome */

#ifdef COMMON_B_verify
#undef COMMON_B_verify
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
#endif /* COMMON_B_verify */
