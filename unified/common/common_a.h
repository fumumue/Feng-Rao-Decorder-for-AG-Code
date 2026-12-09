/* common_a.h: 複数ファイルに全く同じ形で重複していた関数を1か所にまとめたもの。
 * 使い方: 関数が元あった場所で  #define COMMON_FN_<name>  と  #include "common_a.h"  を書く。
 * (インクルードガードは意図的に無し。COMMON_FN_<name> が定義されている関数だけが展開される) */

#ifdef COMMON_FN_ag_frvote_decode
#undef COMMON_FN_ag_frvote_decode
int ag_frvote_decode(int argc, char **argv, const uint16_t *received,
                     size_t received_len, size_t *error_positions,
                     uint16_t *error_values, size_t output_capacity,
                     size_t *error_count) {
  if (!argv || argc < 1 || !received || !error_count ||
      (output_capacity && (!error_positions || !error_values)))
    return -1;
  *error_count = 0;
  api_received = (const fe *)received;
  api_received_len = received_len;
  api_error_positions = error_positions;
  api_error_values = (fe *)error_values;
  api_output_capacity = output_capacity;
  api_error_count = error_count;
  api_mode = 1;
  api_completed = 0;
  api_owned_received = NULL;
  api_position_map = NULL;
  int rc = ag_frvote_run(argc, argv);
  free(api_owned_received);
  free(api_position_map);
  api_owned_received = NULL;
  api_position_map = NULL;
  api_mode = 0;
  api_received = NULL;
  api_error_positions = NULL;
  api_error_values = NULL;
  api_error_count = NULL;
  if (rc != 0)
    return rc;
  return api_completed ? 0 : -10;
}
#endif /* COMMON_FN_ag_frvote_decode */

#ifdef COMMON_FN_alloc_coefm
#undef COMMON_FN_alloc_coefm
static int alloc_coefm(int nl) {
  if (coefm) {
    for (int i = 0; i < coefm_rows; ++i)
      free(coefm[i]);
    free(coefm);
    coefm = NULL;
  }
  coefm = calloc((size_t)nl, sizeof(*coefm));
  if (!coefm)
    return -1;
  coefm_rows = nl;
  for (int i = 0; i < nl; ++i) {
    coefm[i] = calloc((size_t)i + 1, sizeof(**coefm));
    if (!coefm[i]) {
      for (int j = 0; j < i; ++j)
        free(coefm[j]);
      free(coefm);
      coefm = NULL;
      coefm_rows = 0;
      return -1;
    }
  }
  return 0;
}
#endif /* COMMON_FN_alloc_coefm */

#ifdef COMMON_FN_altc_alloc
#undef COMMON_FN_altc_alloc
static AltCode *altc_alloc(GF *F, int n, int r) {
  AltCode *A = calloc(1, sizeof *A);
  A->F = F;
  A->n = n;
  A->r = r;
  A->al = calloc((size_t)n, sizeof(fe));
  A->y = calloc((size_t)n, sizeof(fe));
  A->rb = calloc((size_t)n, sizeof(fe));
  A->val = calloc((size_t)n, sizeof(fe));
  A->pos = calloc((size_t)n, sizeof(int));
  return A;
}
#endif /* COMMON_FN_altc_alloc */

#ifdef COMMON_FN_altc_build
#undef COMMON_FN_altc_build
static void altc_build(AltCode *A) {
  GF *F = A->F;
  int n = A->n, r = A->r, m = F->m, W = (n + 63) / 64, R = m * r;
  A->W = W;
  uint64_t *H = calloc((size_t)R * (size_t)W, sizeof(uint64_t));
  for (int i = 0; i < n; ++i) {
    fe t = A->y[i];
    for (int j = 0; j < r; ++j) {
      for (int b = 0; b < m; ++b)
        if ((t >> b) & 1)
          H[(size_t)(j * m + b) * W + i / 64] |= 1ULL << (i % 64);
      t = gmul(F, t, A->al[i]);
    }
  }
  int *piv = malloc(sizeof(int) * (size_t)(n + 1)), rank = 0;
  for (int c = 0; c < n && rank < R; ++c) {
    int p = -1;
    for (int q = rank; q < R; ++q)
      if ((H[(size_t)q * W + c / 64] >> (c % 64)) & 1) {
        p = q;
        break;
      }
    if (p < 0)
      continue;
    if (p != rank)
      for (int w = 0; w < W; ++w) {
        uint64_t t = H[(size_t)p * W + w];
        H[(size_t)p * W + w] = H[(size_t)rank * W + w];
        H[(size_t)rank * W + w] = t;
      }
    for (int q = 0; q < R; ++q)
      if (q != rank && ((H[(size_t)q * W + c / 64] >> (c % 64)) & 1))
        for (int w = c / 64; w < W; ++w)
          H[(size_t)q * W + w] ^= H[(size_t)rank * W + w];
    piv[rank++] = c;
  }
  uint8_t *isp = calloc((size_t)n, 1);
  for (int q = 0; q < rank; ++q)
    isp[piv[q]] = 1;
  A->k = n - rank;
  if (A->k <= 0)
    die("the code has dimension 0 (parameters too strong for n=%d)", n);
  A->info = malloc(sizeof(int) * (size_t)A->k);
  A->gen = calloc((size_t)A->k * (size_t)W, sizeof(uint64_t));
  int u = 0;
  for (int f = 0; f < n; ++f)
    if (!isp[f]) {
      A->info[u] = f;
      uint64_t *row = A->gen + (size_t)u * W;
      row[f / 64] |= 1ULL << (f % 64);
      for (int q = 0; q < rank; ++q)
        if ((H[(size_t)q * W + f / 64] >> (f % 64)) & 1)
          row[piv[q] / 64] |= 1ULL << (piv[q] % 64);
      ++u;
    }
  free(H);
  free(piv);
  free(isp);
}
#endif /* COMMON_FN_altc_build */

#ifdef COMMON_FN_altc_decode_bm
#undef COMMON_FN_altc_decode_bm
static int altc_decode_bm(const AltCode *A, const uint8_t *rcv,
                          const uint8_t *era, uint8_t *out) {
  int n = A->n;
  for (int i = 0; i < n; ++i) {
    int er = era && era[i];
    A->rb[i] = er ? 0 : rcv[i];
    out[i] = A->rb[i];
  }
  int c = alt_decode(A->F, n, A->al, A->y, A->r, A->rb, era, A->pos, A->val);
  if (c < 0)
    return -1;
  for (int q = 0; q < c; ++q) {
    if (A->val[q] != 1)
      return -1; /* not a binary error pattern */
    out[A->pos[q]] ^= 1;
  }
  return c;
}
#endif /* COMMON_FN_altc_decode_bm */

#ifdef COMMON_FN_altc_decode_goppa
#undef COMMON_FN_altc_decode_goppa
static int altc_decode_goppa(const AltCode *A, const uint8_t *rcv,
                             uint8_t *out) {
  const GF *F = A->F;
  int t = A->g.deg;
  memcpy(out, rcv, (size_t)A->n);
  Poly *S = malloc(sizeof(Poly)), *r0 = malloc(sizeof(Poly)),
       *r1 = malloc(sizeof(Poly)), *t0 = malloc(sizeof(Poly)),
       *t1 = malloc(sizeof(Poly)), *q = malloc(sizeof(Poly)),
       *rem = malloc(sizeof(Poly)), *qt = malloc(sizeof(Poly)),
       *t2 = malloc(sizeof(Poly));
  int res = -1;
  goppa_syndrome(A, rcv, S);
  if (S->deg < 0) {
    res = 0;
    goto done;
  }
  pcopy(r0, &A->G2);
  pcopy(r1, S);
  t0->deg = -1;
  t1->deg = 0;
  t1->c[0] = 1;
  while (r1->deg >= t) { /* Euclid until deg r < t: sigma = t1, omega = r1 */
    pdivmod(F, r0, r1, q, rem);
    pmul(F, q, t1, qt);
    padd(t0, qt, t2);
    pcopy(r0, r1);
    pcopy(r1, rem);
    pcopy(t0, t1);
    pcopy(t1, t2);
  }
  if (t1->deg < 1 || t1->deg > t)
    goto done;
  int cnt = 0;
  for (int i = 0; i < A->n; ++i)
    if (!peval(F, t1, A->al[i])) {
      out[i] ^= 1;
      ++cnt;
    }
  if (cnt != t1->deg)
    goto done;
  goppa_syndrome(A, out, S);
  if (S->deg >= 0)
    goto done;
  res = cnt;
done:
  free(S);
  free(r0);
  free(r1);
  free(t0);
  free(t1);
  free(q);
  free(rem);
  free(qt);
  free(t2);
  return res;
}
#endif /* COMMON_FN_altc_decode_goppa */

#ifdef COMMON_FN_altc_encode
#undef COMMON_FN_altc_encode
static void altc_encode(const AltCode *A, const uint8_t *msg, uint8_t *cw) {
  int W = A->W;
  uint64_t *acc = calloc((size_t)W, sizeof(uint64_t));
  for (int u = 0; u < A->k; ++u)
    if (msg[u])
      for (int w = 0; w < W; ++w)
        acc[w] ^= A->gen[(size_t)u * W + w];
  for (int i = 0; i < A->n; ++i)
    cw[i] = (uint8_t)((acc[i / 64] >> (i % 64)) & 1);
  free(acc);
}
#endif /* COMMON_FN_altc_encode */

#ifdef COMMON_FN_any_newton_place
#undef COMMON_FN_any_newton_place
static int any_newton_place(int g) {
  for (int k = 0; k < ne; ++k)
    if (ed[k].len == 1) {
      NBas nb;
      memset(&nb, 0, sizeof nb);
      if (newton_basis(k, 2 * g + 6, &nb) == 0) {
        free(nb.rho);
        free(nb.ei);
        free(nb.ej);
        return 1;
      }
    }
  return 0;
}
#endif /* COMMON_FN_any_newton_place */

#ifdef COMMON_FN_b2_insert
#undef COMMON_FN_b2_insert
static int b2_insert(B2 *b, unsigned v, unsigned comb, unsigned *dep) {
  while (v) {
    int hb = hibit(v);
    if (!b->has[hb]) {
      b->has[hb] = 1;
      b->vec[hb] = v;
      b->comb[hb] = comb;
      return 1;
    }
    v ^= b->vec[hb];
    comb ^= b->comb[hb];
  }
  if (dep)
    *dep = comb;
  return 0;
}
#endif /* COMMON_FN_b2_insert */

#ifdef COMMON_FN_b2_reduce
#undef COMMON_FN_b2_reduce
static unsigned b2_reduce(const B2 *b, unsigned v, unsigned *mask) {
  *mask = 0;
  while (v) {
    int hb = hibit(v);
    if (!b->has[hb])
      return v;
    v ^= b->vec[hb];
    *mask ^= b->comb[hb];
  }
  return 0;
}
#endif /* COMMON_FN_b2_reduce */

#ifdef COMMON_FN_bases
#undef COMMON_FN_bases
int
bases (int a)
{
  int i = 0, j = 0, count = 0;


  for (i = 0; i < N - 1; i++)
    {
      for (j = 0; j < N - 1; j++)
	{
	  //      if(i+j<a){
	  base[count].n[0] = i;
	  base[count++].n[1] = j;
	  //    }
	  if (count > N * N)
	    {
	      printf ("baka\n");
	      break;
	    }
	}
    }

  //  printf("count=%d\n",count);
  //  exit(1);

  return count;
}
#endif /* COMMON_FN_bases */

#ifdef COMMON_FN_basis_L
#undef COMMON_FN_basis_L
static Mono *basis_L(const Code *C, int m0, const int *ms, int *count)
{
    int a = C->a, b = C->b, r = C->r, cnt = 0;
    int j, i, k;
    for (j = 0; j < a; j++) {
        int N = 0;
        for (i = 0; i < r; i++) N += floordiv(ms[i] + j, a);
        int D = N + floordiv(m0 - b * j, a);
        if (D >= 0) cnt += D + 1;
    }
    Mono *B = malloc(sizeof(Mono) * (cnt ? cnt : 1));
    int t = 0;
    for (j = 0; j < a; j++) {
        int ns[MAXR], N = 0;
        for (i = 0; i < r; i++) { ns[i] = floordiv(ms[i] + j, a); N += ns[i]; }
        int D = N + floordiv(m0 - b * j, a);
        for (k = 0; k <= D; k++) {
            B[t].j = j; B[t].k = k;
            for (i = 0; i < r; i++) B[t].ns[i] = ns[i];
            t++;
        }
    }
    *count = cnt;
    return B;
}
#endif /* COMMON_FN_basis_L */

#ifdef COMMON_FN_basis_syndrome
#undef COMMON_FN_basis_syndrome
static fe basis_syndrome(int basis_index) {
  if (use_poly && bas_ei && bas_ej) {
    int z = pp_at(bas_ei[basis_index], bas_ej[basis_index]);
    if (z >= 0)
      return pp_S[z];
  }
  fe acc = 0;
  for (int i = 0; i < nz_cnt; ++i) {
    int k = nz_idx[i];
    acc ^= mul(recv[k], basis_value_at(basis_index, k));
  }
  return acc;
}
#endif /* COMMON_FN_basis_syndrome */

#ifdef COMMON_FN_basis_value_at
#undef COMMON_FN_basis_value_at
static fe basis_value_at(int basis_index, int point_index) {
  if (use_poly && bas_ei && bas_ej)
    return mono_eval(PXv[point_index], PYv[point_index], bas_ei[basis_index],
                     bas_ej[basis_index]);
  return basis[basis_index].val[point_index];
}
#endif /* COMMON_FN_basis_value_at */

#ifdef COMMON_FN_bbgs_equation
#undef COMMON_FN_bbgs_equation
static int bbgs_equation(int x, int y) {
  int xpk = gf_pow(x, 1 << K);
  int term1 = trace2(gf_mul(y, gf_inv(xpk)), J);
  int ypj = gf_pow(y, 1 << J);
  int term2 = trace2(gf_mul(ypj, gf_inv(x)), K);
  return (term1 ^ term2) == 1;
}
#endif /* COMMON_FN_bbgs_equation */

#ifdef COMMON_FN_bc_decode
#undef COMMON_FN_bc_decode
static int bc_decode(const BinCode *B, const uint8_t *rcv, const uint8_t *era,
                     uint8_t *out) {
  if (B->kind == BC_GOLAY) {
    uint32_t v = 0;
    for (int i = 0; i < 23; ++i)
      v |= (uint32_t)(rcv[i] & 1) << i;
    uint32_t e = B->gtab[gol_rem(v)], c = v ^ e;
    int cnt = __builtin_popcount(e);
    for (int i = 0; i < 23; ++i)
      out[i] = (uint8_t)((c >> i) & 1);
    if (B->ext) {
      int par = __builtin_popcount(c) & 1;
      out[23] = (uint8_t)par;
      cnt += (rcv[23] & 1) != par;
      if (cnt > 3)
        return -1; /* 4 errors: detected */
    }
    return cnt;
  }
  if (B->kind == BC_HAD)
    return fht_decode(B, rcv, out, 0);
  if (B->kind == BC_RM)
    return (g_fht && B->rm_r == 1) ? fht_decode(B, rcv, out, 1)
                                   : rm_decode(B, rcv, out);
  if (B->kind == BC_GOPPA)
    return altc_decode_goppa(B->alt, rcv, out);
  return altc_decode_bm(B->alt, rcv, era, out);
}
#endif /* COMMON_FN_bc_decode */

#ifdef COMMON_FN_bc_encode
#undef COMMON_FN_bc_encode
static void bc_encode(const BinCode *B, const uint8_t *msg, uint8_t *cw) {
  if (B->kind == BC_GOLAY) {
    uint32_t m = 0;
    for (int j = 0; j < 12; ++j)
      m |= (uint32_t)(msg[j] & 1) << j;
    uint32_t v = m << 11;
    v |= gol_rem(v);
    for (int i = 0; i < 23; ++i)
      cw[i] = (uint8_t)((v >> i) & 1);
    if (B->ext)
      cw[23] = (uint8_t)(__builtin_popcount(v) & 1);
  } else if (B->kind == BC_HAD) {
    unsigned a = 0;
    for (int j = 0; j < B->k; ++j)
      a |= (unsigned)(msg[j] & 1) << j;
    for (int x = 0; x < B->n; ++x)
      cw[x] = (uint8_t)(__builtin_popcount(a & (unsigned)x) & 1);
  } else if (B->kind == BC_RM) {
    memset(cw, 0, (size_t)B->n);
    for (int u = 0; u < B->k; ++u)
      if (msg[u])
        for (int j = 0; j < B->n; ++j)
          cw[j] ^= B->gsys[(size_t)u * B->n + j];
  } else
    altc_encode(B->alt, msg, cw);
}
#endif /* COMMON_FN_bc_encode */

#ifdef COMMON_FN_bc_from_alt
#undef COMMON_FN_bc_from_alt
static BinCode *bc_from_alt(AltCode *A, const char *name, int t) {
  BinCode *B = calloc(1, sizeof *B);
  snprintf(B->name, sizeof B->name, "%s", name);
  B->kind = A->goppa ? BC_GOPPA : BC_ALT;
  B->n = A->n;
  B->k = A->k;
  B->t = t;
  B->dmin = 2 * t + 1;
  B->info = A->info;
  B->alt = A;
  return B;
}
#endif /* COMMON_FN_bc_from_alt */

#ifdef COMMON_FN_bc_golay
#undef COMMON_FN_bc_golay
static BinCode *bc_golay(int ext) {
  BinCode *B = calloc(1, sizeof *B);
  B->kind = BC_GOLAY;
  B->ext = ext;
  B->n = ext ? 24 : 23;
  B->k = 12;
  B->t = 3;
  B->dmin = ext ? 8 : 7;
  snprintf(B->name, sizeof B->name, "Golay[%d,12,%d]", B->n, B->dmin);
  B->info = malloc(sizeof(int) * 12);
  for (int j = 0; j < 12; ++j)
    B->info[j] = 11 + j;
  B->gtab = golay_table();
  return B;
}
#endif /* COMMON_FN_bc_golay */

#ifdef COMMON_FN_bc_had
#undef COMMON_FN_bc_had
static BinCode *bc_had(int m) {
  if (m < 2 || m > MAXM)
    die("Hadamard code needs 2 <= m <= %d", MAXM);
  BinCode *B = calloc(1, sizeof *B);
  B->kind = BC_HAD;
  B->n = 1 << m;
  B->k = m;
  B->rm_m = m;
  B->dmin = 1 << (m - 1);
  B->t = (B->dmin - 1) / 2;
  snprintf(B->name, sizeof B->name, "Hadamard[%d,%d,%d]", B->n, m, B->dmin);
  B->info = malloc(sizeof(int) * (size_t)m);
  for (int j = 0; j < m; ++j)
    B->info[j] = 1 << j; /* c(e_j) = a_j: systematic */
  return B;
}
#endif /* COMMON_FN_bc_had */

#ifdef COMMON_FN_bc_parse
#undef COMMON_FN_bc_parse
static BinCode *bc_parse(const char *spec, unsigned poly) {
  char buf[128], *tok[8];
  int nt = 0;
  snprintf(buf, sizeof buf, "%s", spec);
  for (char *p = strtok(buf, ":"); p && nt < 8; p = strtok(NULL, ":"))
    tok[nt++] = p;
  if (!nt)
    die("empty code spec");
  int v[8] = {0};
  for (int i = 1; i < nt; ++i)
    v[i] = atoi(tok[i]);
  char name[128];
  if (!strcmp(tok[0], "golay"))
    return bc_golay(0);
  if (!strcmp(tok[0], "golay24"))
    return bc_golay(1);
  if (!strcmp(tok[0], "had") && nt >= 2)
    return bc_had(v[1]);
  if (!strcmp(tok[0], "rm") && nt >= 3)
    return bc_rm(v[1], v[2]);
  if (!strcmp(tok[0], "bch") && nt >= 3) {
    int n = nt > 3 ? v[3] : 0, b = nt > 4 ? v[4] : 1;
    AltCode *A = make_bch(v[1], poly, v[2], n, b);
    snprintf(name, sizeof name, "BCH[%d,%d,>=%d] GF(2^%d) b=%d", A->n, A->k,
             2 * v[2] + 1, v[1], b);
    return bc_from_alt(A, name, v[2]);
  }
  if (!strcmp(tok[0], "goppa") && nt >= 3) {
    AltCode *A = make_goppa(v[1], poly, v[2], nt > 3 ? v[3] : 0);
    snprintf(name, sizeof name, "Goppa[%d,%d,>=%d] GF(2^%d) deg g=%d", A->n,
             A->k, 2 * v[2] + 1, v[1], v[2]);
    return bc_from_alt(A, name, v[2]);
  }
  if (!strcmp(tok[0], "alt") && nt >= 4) {
    AltCode *A = make_alt(v[1], poly, v[3], v[2]);
    snprintf(name, sizeof name, "alternant[%d,>=%d,>=%d] GF(2^%d)", A->n, A->k,
             2 * v[3] + 1, v[1]);
    return bc_from_alt(A, name, v[3]);
  }
  die("bad code spec '%s' (bch:m:t[:n[:b]] | golay | golay24 | goppa:m:t[:n] | "
      "alt:m:n:t | rm:r:m | had:m)",
      spec);
  return NULL;
}
#endif /* COMMON_FN_bc_parse */

#ifdef COMMON_FN_bc_rm
#undef COMMON_FN_bc_rm
static BinCode *bc_rm(int r, int m) {
  if (m < 1 || m > MAXM || r < 0 || r > m)
    die("Reed-Muller needs 0 <= r <= m <= %d", MAXM);
  int n = 1 << m, k = 0;
  BinCode *B = calloc(1, sizeof *B);
  B->kind = BC_RM;
  B->rm_r = r;
  B->rm_m = m;
  B->n = n;
  for (int S = 0; S < n; ++S)
    if (__builtin_popcount(S) <= r)
      ++k;
  B->k = k;
  B->dmin = 1 << (m - r);
  B->t = (B->dmin - 1) / 2;
  snprintf(B->name, sizeof B->name, "RM(%d,%d)[%d,%d,%d]", r, m, n, k, B->dmin);
  B->mon = malloc(sizeof(unsigned) * (size_t)k);
  int u = 0;
  for (int d = r; d >= 0; --d) /* highest degree first */
    for (int S = 0; S < n; ++S)
      if (__builtin_popcount(S) == d)
        B->mon[u++] = (unsigned)S;
  uint8_t *G = malloc((size_t)k * (size_t)n);
  for (int i = 0; i < k; ++i)
    for (int pt = 0; pt < n; ++pt)
      G[(size_t)i * n + pt] = ((unsigned)pt & B->mon[i]) == B->mon[i];
  B->info = malloc(sizeof(int) * (size_t)k);
  int rank = 0;
  for (int c = 0; c < n && rank < k; ++c) { /* Gauss-Jordan -> systematic */
    int pv = -1;
    for (int q = rank; q < k; ++q)
      if (G[(size_t)q * n + c]) {
        pv = q;
        break;
      }
    if (pv < 0)
      continue;
    if (pv != rank)
      for (int j = 0; j < n; ++j) {
        uint8_t t = G[(size_t)pv * n + j];
        G[(size_t)pv * n + j] = G[(size_t)rank * n + j];
        G[(size_t)rank * n + j] = t;
      }
    for (int q = 0; q < k; ++q)
      if (q != rank && G[(size_t)q * n + c])
        for (int j = 0; j < n; ++j)
          G[(size_t)q * n + j] ^= G[(size_t)rank * n + j];
    B->info[rank++] = c;
  }
  if (rank != k)
    die("Reed-Muller generator has rank %d != %d", rank, k);
  B->gsys = G;
  return B;
}
#endif /* COMMON_FN_bc_rm */

#ifdef COMMON_FN_bm
#undef COMMON_FN_bm
static int bm(const GF *F, const fe *u, int N, fe *C) {
  fe *B = calloc((size_t)N + 2, sizeof(fe)), *Tt = calloc((size_t)N + 2, sizeof(fe));
  memset(C, 0, sizeof(fe) * (size_t)(N + 1));
  C[0] = 1;
  B[0] = 1;
  int L = 0, m = 1;
  fe b = 1;
  for (int k = 0; k < N; ++k) {
    fe d = u[k];
    for (int i = 1; i <= L; ++i)
      d ^= gmul(F, C[i], u[k - i]);
    if (!d) {
      ++m;
      continue;
    }
    fe coef = gdiv(F, d, b);
    if (2 * L <= k) {
      memcpy(Tt, C, sizeof(fe) * (size_t)(N + 1));
      for (int i = 0; i + m <= N; ++i)
        C[i + m] ^= gmul(F, coef, B[i]);
      L = k + 1 - L;
      memcpy(B, Tt, sizeof(fe) * (size_t)(N + 1));
      b = d;
      m = 1;
    } else {
      for (int i = 0; i + m <= N; ++i)
        C[i + m] ^= gmul(F, coef, B[i]);
      ++m;
    }
  }
  free(B);
  free(Tt);
  return L;
}
#endif /* COMMON_FN_bm */

#ifdef COMMON_FN_build_mk_basis
#undef COMMON_FN_build_mk_basis
static int build_mk_basis(int degree, EvalBasis *out)
{
    static int bb[MK_BBCAP][2];

    int cnt = mkbase(bb);
    int n = 0;

    while (n < cnt &&
           bb[n][0] + bb[n][1] <= degree)
        ++n;

    return build_basis_from_list(bb, n, out);
}
#endif /* COMMON_FN_build_mk_basis */

#ifdef COMMON_FN_build_omega_buckets
#undef COMMON_FN_build_omega_buckets
static void build_omega_buckets(void)
{
    free(wstart); free(wlist);
    wstart = calloc(FS + 2, sizeof(int)); wlist = malloc(sizeof(int) * npts);
    for (int k = 0; k < npts; ++k) wstart[basis[1].val[k] + 1]++;
    for (int v = 0; v < FS; ++v) wstart[v + 1] += wstart[v];
    int *fill = malloc(sizeof(int) * (FS + 1)); memcpy(fill, wstart, sizeof(int) * (FS + 1));
    for (int k = 0; k < npts; ++k) wlist[fill[basis[1].val[k]]++] = k;
    free(fill);
}
#endif /* COMMON_FN_build_omega_buckets */

#ifdef COMMON_FN_cdiv_
#undef COMMON_FN_cdiv_
static int cdiv_(int a,int b){ return -fdiv_(-a,b); }
#endif /* COMMON_FN_cdiv_ */

#ifdef COMMON_FN_check_locator_zeros
#undef COMMON_FN_check_locator_zeros
static void check_locator_zeros(
    const EvalBasis *A,
    const GF *ker,
    int dim,
    const int *cand,
    int nc)
{
    const int k1 = A->count;

    GF *z = malloc((size_t)nD);

    if (z) {
        for (int v = 0; v < dim; ++v) {
            memset(z, 0, (size_t)nD);

            for (int i = 0; i < k1; ++i) {
                GF c = ker[(size_t)v * k1 + i];

                if (!c)
                    continue;

                const GF *mf = mt[c];
                const GF *ap = A->v + (size_t)i * nD;

                for (int p = 0; p < nD; ++p)
                    z[p] ^= mf[ap[p]];
            }

            int zeros = 0;

            for (int p = 0; p < nD; ++p)
                if (!z[p])
                    ++zeros;

            printf("  L%d: zeros at %d of %d points\n",
                   v + 1, zeros, nD);
        }
    }

    free(z);

    printf("  common zeros:");

    for (int c = 0; c < nc && c < 64; ++c)
        printf(" %d", cand[c]);

    if (nc > 64)
        printf(" ... (%d in total)", nc);
    else
        printf(" (%d in total)", nc);

    printf("\n");

    if (g_injected) {
        uint8_t *is_common = calloc((size_t)nD, 1);

        if (!is_common)
            return;

        for (int c = 0; c < nc; ++c)
            is_common[cand[c]] = 1;

        int injected_n = 0;
        int missed = 0;

        for (int p = 0; p < nD; ++p) {
            if (!g_injected[p])
                continue;

            ++injected_n;

            if (!is_common[p]) {
                ++missed;

                if (missed <= 20)
                    printf("  NG: injected position %d "
                           "is NOT a common zero\n", p);
            }
        }

        printf("  check: %d of %d injected positions "
               "are common zeros -> %s\n",
               injected_n - missed, injected_n,
               missed ? "NG" : "OK");

        free(is_common);
    }
}
#endif /* COMMON_FN_check_locator_zeros */

#ifdef COMMON_FN_choose_h
#undef COMMON_FN_choose_h
static int choose_h(int g0,int g1,int g2,int target,int min_f,
                    int *h0,int *h1,int *h2){
    int best=1<<30, found=0;
    for(int x=0;x<=g0;x++){
        for(int y=0;y<=g1;y++){
            int rem=target-x-Q*y;
            int z=rem<=0?0:(rem+Q-2)/(Q-1);
            if(z<0)z=0;
            if(z>g2)continue;
            int dh=divisor_degree(x,y,z);
            int df=divisor_degree(g0-x,g1-y,g2-z);
            if(dh>=target && df>=min_f && dh<best){
                best=dh; *h0=x; *h1=y; *h2=z; found=1;
            }
        }
    }
    return found;
}
#endif /* COMMON_FN_choose_h */

#ifdef COMMON_FN_cls_name
#undef COMMON_FN_cls_name
static const char *cls_name(int c) {
  return c == 0 ? "OK" : (c == 1 ? "FAILED (detected)" : "MISCORRECTED");
}
#endif /* COMMON_FN_cls_name */

#ifdef COMMON_FN_cmp_entry
#undef COMMON_FN_cmp_entry
static int cmp_entry(const void *a, const void *b)
{
    uint32_t x = ((const Entry *)a)->idx, y = ((const Entry *)b)->idx;
    return (x > y) - (x < y);
}
#endif /* COMMON_FN_cmp_entry */

#ifdef COMMON_FN_code_subset
#undef COMMON_FN_code_subset
static int code_subset(const Code *A, const Code *B)
{
    for (int i = 0; i < A->k; ++i)
        if (!ech_contains(&B->ech, A->rows[i]))
            return 0;
    return 1;
}
#endif /* COMMON_FN_code_subset */

#ifdef COMMON_FN_codegen_init_fast
#undef COMMON_FN_codegen_init_fast
static int codegen_init_fast(CodeGen *g, const EvalBasis *H)
{
    memset(g, 0, sizeof(*g));

    const int r = H->count;

    if (r <= 0 || r > nD)
        return 0;

    int *perm = malloc((size_t)nD * sizeof(int));
    GF *col = malloc((size_t)r);
    int *sel = malloc((size_t)r * sizeof(int));
    RowSpace rs;

    if (!perm || !col || !sel || !rs_init(&rs, r, r)) {
        free(perm);
        free(col);
        free(sel);
        return 0;
    }

    /* 列の順序をランダムにする (固定の乱数。符号語の乱数とは独立) */

    uint64_t st = 0x5DEECE66DULL;

    for (int p = 0; p < nD; ++p)
        perm[p] = p;

    for (int p = nD - 1; p > 0; --p) {
        int j = (int)(rng_next(&st) % (uint64_t)(p + 1));
        int t = perm[p];
        perm[p] = perm[j];
        perm[j] = t;
    }

    int ns = 0;

    for (int t = 0; t < nD && ns < r; ++t) {
        int j = perm[t];

        for (int i = 0; i < r; ++i)
            col[i] = H->v[(size_t)i * nD + j];

        int res = rs_add(&rs, col);

        if (res < 0)
            break;

        if (res > 0)
            sel[ns++] = j;
    }

    rs_free(&rs);
    free(col);
    free(perm);

    if (ns < r) {
        free(sel);
        return 0;
    }

    /* HP[i][k] = H[i][sel[k]] を作り、LU 分解 */

    GF *lu = malloc((size_t)r * r);
    int *lperm = malloc((size_t)r * sizeof(int));
    GF *dinv = malloc((size_t)r);
    GF *rhs = malloc((size_t)r);
    uint8_t *isp = calloc((size_t)nD, 1);

    if (!lu || !lperm || !dinv || !rhs || !isp) {
        free(lu);
        free(lperm);
        free(dinv);
        free(rhs);
        free(isp);
        free(sel);
        return 0;
    }

    for (int i = 0; i < r; ++i)
        for (int k = 0; k < r; ++k)
            lu[(size_t)i * r + k] =
                H->v[(size_t)i * nD + sel[k]];

    int okLU = 1;

    for (int k = 0; k < r && okLU; ++k) {
        int p = k;

        while (p < r && !lu[(size_t)p * r + k])
            ++p;

        if (p == r) {
            okLU = 0;
            break;
        }

        lperm[k] = p;

        if (p != k) {
            GF *a = lu + (size_t)k * r;
            GF *b = lu + (size_t)p * r;

            for (int j = 0; j < r; ++j) {
                GF t = a[j];
                a[j] = b[j];
                b[j] = t;
            }
        }

        GF *rk = lu + (size_t)k * r;
        GF inv = gf_inv(rk[k]);
        const GF *mi = mt[inv];

        dinv[k] = inv;

        for (int i = k + 1; i < r; ++i) {
            GF *ri = lu + (size_t)i * r;

            if (!ri[k])
                continue;

            GF f = mi[ri[k]];     /* f = ri[k] / rk[k] */
            const GF *mf = mt[f];

            ri[k] = f;            /* L の要素を保存 */

            for (int j = k + 1; j < r; ++j)
                ri[j] ^= mf[rk[j]];
        }
    }

    if (!okLU) {
        free(lu);
        free(lperm);
        free(dinv);
        free(rhs);
        free(isp);
        free(sel);
        return 0;
    }

    for (int k = 0; k < r; ++k)
        isp[sel[k]] = 1;

    g->fast = 1;
    g->H = H;
    g->rank = r;
    g->pcol = sel;
    g->lu = lu;
    g->lperm = lperm;
    g->udiag_inv = dinv;
    g->rhs = rhs;
    g->isp = isp;

    return 1;
}
#endif /* COMMON_FN_codegen_init_fast */

#ifdef COMMON_FN_codegen_init_slow
#undef COMMON_FN_codegen_init_slow
static int codegen_init_slow(CodeGen *g, const EvalBasis *H)
{
    memset(g, 0, sizeof(*g));

    RowSpace rs;

    if (!rs_init(&rs, H->count, nD))
        return 0;

    for (int i = 0; i < H->count; ++i) {
        if (rs_add(
                &rs,
                H->v + (size_t)i * nD) < 0) {
            rs_free(&rs);
            return 0;
        }
    }

    g->rank = rs.nrows;

    g->m = malloc((size_t)(g->rank ? g->rank : 1) * nD);

    g->piv = malloc(
        (size_t)(g->rank ? g->rank : 1) * sizeof(int));

    g->isp = calloc((size_t)nD, 1);

    if (!g->m || !g->piv || !g->isp) {
        codegen_free(g);
        rs_free(&rs);
        return 0;
    }

    memcpy(g->m, rs.echelon,
           (size_t)g->rank * nD);

    memcpy(g->piv, rs.piv,
           (size_t)g->rank * sizeof(int));

    for (int r = 0; r < g->rank; ++r)
        g->isp[g->piv[r]] = 1;

    rs_free(&rs);

    return 1;
}
#endif /* COMMON_FN_codegen_init_slow */

#ifdef COMMON_FN_codes_equal
#undef COMMON_FN_codes_equal
static int codes_equal(const Code *A, const Code *B)
{
    if (A->k != B->k)
        return 0;
    for (int i = 0; i < B->k; ++i)
        if (!ech_contains(&A->ech, B->rows[i]))
            return 0;
    return 1;
}
#endif /* COMMON_FN_codes_equal */

#ifdef COMMON_FN_coef_at
#undef COMMON_FN_coef_at
static fe coef_at(int px, int py) {
  for (int t = 0; t < T; ++t)
    if (TX[t] == px && TY[t] == py)
      return TC[t];
  return 0;
}
#endif /* COMMON_FN_coef_at */

#ifdef COMMON_FN_common_setup
#undef COMMON_FN_common_setup
static int common_setup(int nres_wanted)
{
    if (gf_init() != 0 || enumerate_points() != 0) {
        fprintf(stderr, "curve setup failed\n");
        return -1;
    }
    if (build_basis(RMAX) != 0) {
        fprintf(stderr, "basis setup failed\n");
        return -1;
    }
    if (setup_reserved(nres_wanted) != 0) {
        fprintf(stderr, "not enough fibres\n");
        return -1;
    }
    return 0;
}
#endif /* COMMON_FN_common_setup */

#ifdef COMMON_FN_common_zeros
#undef COMMON_FN_common_zeros
static int common_zeros(
    const EvalBasis *A,
    const GF *ker,
    int dim,
    int *cand,
    GF *z)
{
    const int k1 = A->count;

    memset(z, 0, (size_t)nD);

    for (int i = 0; i < k1; ++i) {
        GF c = ker[i];

        if (!c)
            continue;

        const GF *mf = mt[c];
        const GF *ap = A->v + (size_t)i * nD;

        for (int p = 0; p < nD; ++p)
            z[p] ^= mf[ap[p]];
    }

    int nc = 0;

    for (int p = 0; p < nD; ++p)
        if (!z[p])
            cand[nc++] = p;

    for (int v = 1; v < dim && nc > 0; ++v) {
        const GF *kv = ker + (size_t)v * k1;
        int m = 0;

        for (int c = 0; c < nc; ++c) {
            int p = cand[c];
            GF s = 0;

            for (int i = 0; i < k1; ++i)
                s ^= gf_mul(kv[i], A->v[(size_t)i * nD + p]);

            if (!s)
                cand[m++] = p;
        }

        nc = m;
    }

    return nc;
}
#endif /* COMMON_FN_common_zeros */

#ifdef COMMON_FN_compute_sigma
#undef COMMON_FN_compute_sigma
static fe *compute_sigma(const Place *P, int N) {
  size_t sz = (size_t)N * KD;
  fe *sg = calloc(sz, sizeof(fe)), *G = malloc(sz * sizeof(fe)),
     *Gs = malloc(sz * sizeof(fe));
  fe *pr = malloc(sz * sizeof(fe)), *iv = malloc(sz * sizeof(fe)),
     *dl = malloc(sz * sizeof(fe));
  if (KD == 1)
    sg[0] = P->p[0];
  else
    sg[1] = 1; /* root of the factor: theta (or -p0 = p0) */
  int iters = 1;
  while ((1 << iters) < N)
    iters++;
  iters += 2;
  for (int it = 0; it <= iters; it++) {
    memset(G, 0, sz * sizeof(fe));
    memset(Gs, 0, sz * sizeof(fe));
    for (int t = 0; t < T; t++) {
      int sh = P->wx * TX[t] + P->wy * TY[t] - P->w0;
      int r = -P->b * TX[t] + P->a * TY[t];
      if (sh >= N)
        continue;
      s_pow(sg, r, N, pr);
      for (int k = 0; k + sh < N; k++)
        for (int c = 0; c < KD; c++)
          SC(G, k + sh)[c] ^= mul(TC[t], SC(pr, k)[c]);
      if (r & 1) {
        s_pow(sg, r - 1, N, pr);
        for (int k = 0; k + sh < N; k++)
          for (int c = 0; c < KD; c++)
            SC(Gs, k + sh)[c] ^= mul(TC[t], SC(pr, k)[c]);
      }
    }
    if (it == iters) {
      for (size_t k = 0; k < sz; k++)
        if (G[k]) {
          fprintf(stderr, "Newton iteration did not converge\n");
          exit(1);
        }
      break;
    }
    if (k_zero(Gs)) {
      fprintf(stderr, "multiple root of the edge polynomial\n");
      exit(1);
    }
    s_inv(Gs, iv, N);
    s_mul(G, iv, dl, N);
    for (size_t k = 0; k < sz; k++)
      sg[k] ^= dl[k];
  }
  free(G);
  free(Gs);
  free(pr);
  free(iv);
  free(dl);
  return sg;
}
#endif /* COMMON_FN_compute_sigma */

#ifdef COMMON_FN_compute_syndrome_slow
#undef COMMON_FN_compute_syndrome_slow
static void compute_syndrome_slow(
    const EvalBasis *A,
    const EvalBasis *B,
    const GF *received,
    GF *S,
    GF *tmp)
{
    int k1 = A->count;
    int k2 = B->count;

    for (int i = 0; i < k1; ++i) {
        for (int p = 0; p < nD; ++p) {
            tmp[p] = gf_mul(
                received[p],
                A->v[(size_t)i * nD + p]);
        }

        for (int j = 0; j < k2; ++j) {
            GF s = 0;

            for (int p = 0; p < nD; ++p) {
                s ^= gf_mul(
                    tmp[p],
                    B->v[(size_t)j * nD + p]);
            }

            S[(size_t)i * k2 + j] = s;
        }
    }
}
#endif /* COMMON_FN_compute_syndrome_slow */

#ifdef COMMON_FN_count_basis_upto
#undef COMMON_FN_count_basis_upto
static int count_basis_upto(int rho) {
  int n = 0;
  for (int i = 0; i < nbasis; ++i)
    if (basis[i].rho <= rho)
      ++n;
  return n;
}
#endif /* COMMON_FN_count_basis_upto */

#ifdef COMMON_FN_curve_degree
#undef COMMON_FN_curve_degree
static int curve_degree(void)
{
    int d = 0;

    for (int i = 0; i < curve->nterms; ++i) {
        int x = curve->t[i][0] + curve->t[i][1];
        if (x > d)
            d = x;
    }

    return d;
}
#endif /* COMMON_FN_curve_degree */

#ifdef COMMON_FN_cv_load
#undef COMMON_FN_cv_load
static void cv_load(Curve *c) {
  c->T = T;
  for (int t = 0; t < T; ++t) {
    c->X[t] = TX[t];
    c->Y[t] = TY[t];
    c->C[t] = TC[t];
  }
}
#endif /* COMMON_FN_cv_load */

#ifdef COMMON_FN_cv_normalize
#undef COMMON_FN_cv_normalize
static int cv_normalize(int need_place) {
  Curve orig, res;
  cv_load(&orig);
  if (orig.T < 2)
    return 0;
  cvn = 0;
  cv_budget = 400;
  if (cv_xmonic(&orig) && (!need_place || cv_trial(&orig)))
    return 0; /* already supported: leave untouched */
  if (!cv_search(&orig, 5, need_place, &res)) {
    /* at least try to reach a monic model, so the usual diagnostics apply */
    cvn = 0;
    cv_budget = 400;
    if (cv_xmonic(&orig) || !cv_search(&orig, 3, 0, &res))
      return 0;
  }
  printf("# curve normalisation: the given model is not directly supported by "
         "the Newton engine;\n#   using an equivalent model (affine-plane "
         "automorphism, same rational points up to relabelling):\n");
  for (int z = 0; z < cvn; ++z) {
    if (cvs[z].kind == 0)
      printf("#   swap X <-> Y\n");
    else
      printf("#   %s -> %s + %u * %s^%d   (c as field element, integer "
             "representation)\n",
             cvs[z].kind == 1 ? "Y" : "X", cvs[z].kind == 1 ? "Y" : "X",
             (unsigned)cvs[z].c, cvs[z].kind == 1 ? "X" : "Y", cvs[z].k);
  }
  printf("#   new model (i,j,coef):");
  for (int t = 0; t < res.T; ++t)
    printf(" %d,%d,%u;", res.X[t], res.Y[t], (unsigned)res.C[t]);
  printf("\n");
  cv_store(&res);
  return 1;
}
#endif /* COMMON_FN_cv_normalize */

#ifdef COMMON_FN_cv_search
#undef COMMON_FN_cv_search
static int cv_search(const Curve *cur, int depth, int need_place, Curve *res) {
  int monic = cv_xmonic(cur);
  if (monic && (!need_place || cv_trial(cur))) {
    *res = *cur;
    return 1;
  }
  if (depth == 0 || --cv_budget < 0)
    return 0;
  Curve nx;
  if (!monic) {
    cv_swap(cur, &nx);
    if (cv_xmonic(&nx)) {
      cvs[cvn++] = (typeof(cvs[0])){0, 0, 0};
      if (cv_search(&nx, depth - 1, need_place, res))
        return 1;
      cvn--;
    }
    int tried = 0;
    for (int a = 1; a < FS && tried < 2; ++a)
      if (cv_subst(cur, &nx, 1, (fe)a, 1) && cv_xmonic(&nx)) {
        ++tried;
        cvs[cvn++] = (typeof(cvs[0])){1, (fe)a, 1};
        if (cv_search(&nx, depth - 1, need_place, res))
          return 1;
        cvn--;
      }
    return 0;
  }
  /* monic but no certified place: split places off long edges */
  Curve save;
  cv_load(&save);
  cv_store(cur);
  g_trial = 1;
  g_trial_fail = 0;
  int g = build_edges();
  struct {
    int onY, k;
    fe c;
  } cand[64];
  int nc = 0;
  if (!g_trial_fail) {
    genus_g = g;
    for (int k = 0; k < ne && nc < 60; ++k) {
      if (!ed[k].inf || ed[k].len < 2)
        continue;
      Poly *facs = malloc(sizeof(*facs) * (PMAXD + 1));
      if (!facs)
        continue;
      int nf = split_edge(k, facs);
      for (int f = 0; f < nf && !g_trial_fail && nc < 60; ++f) {
        if (facs[f].deg != 1 || !facs[f].c[0])
          continue;
        fe u0 = inv(facs[f].c[0]); /* x^ex y^ey = u0 at this place */
        int ex = ed[k].ex, ey = ed[k].ey;
        if (ey == 1 && ex <= 0)
          cand[nc++] = (typeof(cand[0])){1, -ex, u0};
        else if (ey == -1 && ex >= 0)
          cand[nc++] = (typeof(cand[0])){1, ex, inv(u0)};
        else if (ex == 1 && ey <= 0)
          cand[nc++] = (typeof(cand[0])){0, -ey, u0};
        else if (ex == -1 && ey >= 0)
          cand[nc++] = (typeof(cand[0])){0, ey, inv(u0)};
      }
      free(facs);
    }
  }
  g_trial = 0;
  cv_store(&save);
  for (int z = 0; z < nc; ++z)
    if (cv_subst(cur, &nx, cand[z].onY, cand[z].c, cand[z].k)) {
      cvs[cvn++] = (typeof(cvs[0])){cand[z].onY ? 1 : 2, cand[z].c, cand[z].k};
      if (cv_search(&nx, depth - 1, need_place, res))
        return 1;
      cvn--;
    }
  return 0;
}
#endif /* COMMON_FN_cv_search */

#ifdef COMMON_FN_cv_store
#undef COMMON_FN_cv_store
static void cv_store(const Curve *c) {
  T = c->T;
  for (int t = 0; t < c->T; ++t) {
    TX[t] = c->X[t];
    TY[t] = c->Y[t];
    TC[t] = c->C[t];
  }
}
#endif /* COMMON_FN_cv_store */

#ifdef COMMON_FN_cv_subst
#undef COMMON_FN_cv_subst
static int cv_subst(const Curve *in, Curve *out, int onY, fe cc, int k) {
  enum { CAP = 4096 };
  static int X[CAP], Y[CAP];
  static fe C[CAP];
  int n = 0;
  for (int t = 0; t < in->T; ++t) {
    int i = in->X[t], j = in->Y[t], e = onY ? j : i;
    for (int l = 0; l <= e; ++l) {
      if ((e & l) != l)
        continue; /* C(e,l) is odd iff l is a bit-subset of e */
      fe cf = mul(in->C[t], gpow(cc, e - l));
      int ni = onY ? i + k * (e - l) : l;
      int nj = onY ? l : j + k * (e - l);
      int f = 0;
      for (int z = 0; z < n; ++z)
        if (X[z] == ni && Y[z] == nj) {
          C[z] ^= cf;
          f = 1;
          break;
        }
      if (!f) {
        if (n >= CAP)
          return 0;
        X[n] = ni;
        Y[n] = nj;
        C[n] = cf;
        n++;
      }
    }
  }
  out->T = 0;
  for (int z = 0; z < n; ++z)
    if (C[z]) {
      if (out->T >= MAXTERM)
        return 0;
      out->X[out->T] = X[z];
      out->Y[out->T] = Y[z];
      out->C[out->T] = C[z];
      out->T++;
    }
  return out->T >= 2;
}
#endif /* COMMON_FN_cv_subst */

#ifdef COMMON_FN_cv_swap
#undef COMMON_FN_cv_swap
static void cv_swap(const Curve *in, Curve *out) {
  out->T = in->T;
  for (int t = 0; t < in->T; ++t) {
    out->X[t] = in->Y[t];
    out->Y[t] = in->X[t];
    out->C[t] = in->C[t];
  }
}
#endif /* COMMON_FN_cv_swap */

#ifdef COMMON_FN_cv_trial
#undef COMMON_FN_cv_trial
static int cv_trial(const Curve *c) {
  Curve save;
  cv_load(&save);
  cv_store(c);
  g_trial = 1;
  g_trial_fail = 0;
  int ok = 0;
  if (cv_xmonic(c)) {
    int g = build_edges();
    if (!g_trial_fail) {
      genus_g = g;
      ne_inf_orbits();
      if (!g_trial_fail && use_newton)
        for (int k = 0; k < ne && !ok; ++k)
          if (ed[k].len == 1) {
            NBas nb;
            memset(&nb, 0, sizeof nb);
            int rcnb = newton_basis(k, 2 * g + 6, &nb);
            if (getenv("AG_CVDEBUG"))
              fprintf(stderr,
                      "[cv] edge %d len1 inf=%d w=(%d,%d) newton_basis=%d\n", k,
                      ed[k].inf, ed[k].wx, ed[k].wy, rcnb);
            if (rcnb == 0) {
              ok = 1;
              free(nb.rho);
              free(nb.ei);
              free(nb.ej);
            }
          }
    }
  }
  if (getenv("AG_CVDEBUG")) {
    fprintf(stderr, "[cv] trial ok=%d monic=%d g=%d terms:", ok, cv_xmonic(c),
            genus_g);
    for (int t = 0; t < c->T; ++t)
      fprintf(stderr, " %d,%d,%u", c->X[t], c->Y[t], (unsigned)c->C[t]);
    fprintf(stderr, "\n");
    for (int k = 0; k < ne; ++k)
      fprintf(stderr, "[cv]   E%d v=(%d,%d) e=(%d,%d) len=%d inf=%d\n", k,
              ed[k].vx, ed[k].vy, ed[k].ex, ed[k].ey, ed[k].len, ed[k].inf);
  }
  g_trial = 0;
  cv_store(&save);
  return ok;
}
#endif /* COMMON_FN_cv_trial */

#ifdef COMMON_FN_cv_xmonic
#undef COMMON_FN_cv_xmonic
static int cv_xmonic(const Curve *c) {
  int dx = 0, top = 0, pure = 0;
  for (int t = 0; t < c->T; ++t)
    if (c->X[t] > dx)
      dx = c->X[t];
  for (int t = 0; t < c->T; ++t)
    if (c->X[t] == dx) {
      top++;
      if (c->Y[t] == 0)
        pure = 1;
    }
  return top == 1 && pure;
}
#endif /* COMMON_FN_cv_xmonic */

#ifdef COMMON_FN_dfr_of
#undef COMMON_FN_dfr_of
static int dfr_of(const int *inH_arr, int M, int span) {
  int best = 1 << 30;
  for (int s = M + 1; s <= M + span; ++s) {
    int c = 0;
    for (int a = 0; a <= s; ++a)
      if (inH_arr[a] && inH_arr[s - a])
        c++;
    if (c < best)
      best = c;
  }
  return best;
}
#endif /* COMMON_FN_dfr_of */

#ifdef COMMON_FN_die
#undef COMMON_FN_die
static void die(const char *f, ...) {
  va_list ap;
  va_start(ap, f);
  fprintf(stderr, "error: ");
  vfprintf(stderr, f, ap);
  fputc('\n', stderr);
  va_end(ap);
  exit(1);
}
#endif /* COMMON_FN_die */

#ifdef COMMON_FN_dim_intersection
#undef COMMON_FN_dim_intersection
static int dim_intersection(const Code *A, const Code *B)
{
    Ech e;
    int rank;

    ech_copy(&e, &A->ech, B->k);
    for (int i = 0; i < B->k; ++i)
        ech_insert(&e, B->rows[i]);
    rank = e.rank;
    ech_free(&e);
    return A->k + B->k - rank;
}
#endif /* COMMON_FN_dim_intersection */

#ifdef COMMON_FN_div_diff
#undef COMMON_FN_div_diff
static int div_diff(const Div *A, const Div *B, Div *E)
{
    int all[4 * MAXD], na = 0;

    memset(E, 0, sizeof *E);
    E->a = A->a - B->a;
    for (int i = 0; i < A->npos; ++i) all[na++] = A->pos[i];
    for (int i = 0; i < A->nneg; ++i) all[na++] = A->neg[i];
    for (int i = 0; i < B->npos; ++i) all[na++] = B->pos[i];
    for (int i = 0; i < B->nneg; ++i) all[na++] = B->neg[i];
    for (int i = 0; i < na; ++i) {
        int p = all[i], seen = 0, cnt;
        for (int j = 0; j < i; ++j)
            if (all[j] == p)
                seen = 1;
        if (seen)
            continue;
        cnt = has_point(A->pos, A->npos, p) - has_point(A->neg, A->nneg, p) -
              has_point(B->pos, B->npos, p) + has_point(B->neg, B->nneg, p);
        if (cnt == 1 && E->npos < MAXD)
            E->pos[E->npos++] = p;
        else if (cnt == -1 && E->nneg < MAXD)
            E->neg[E->nneg++] = p;
        else if (cnt != 0)
            return -1;
    }
    return 0;
}
#endif /* COMMON_FN_div_diff */

#ifdef COMMON_FN_div_inf
#undef COMMON_FN_div_inf
static Div div_inf(int a)
{
    Div d;

    memset(&d, 0, sizeof d);
    d.a = a;
    return d;
}
#endif /* COMMON_FN_div_inf */

#ifdef COMMON_FN_dotv
#undef COMMON_FN_dotv
static fe dotv(const fe *a, const fe *b, int n) {
  fe s = 0;
  for (int k = 0; k < n; ++k)
    if (a[k] && b[k])
      s ^= gexp[glog[a[k]] + glog[b[k]]];
  return s;
}
#endif /* COMMON_FN_dotv */

#ifdef COMMON_FN_ech_contains
#undef COMMON_FN_ech_contains
static int ech_contains(const Ech *e, const uint16_t *vec)
{
    static uint16_t tmp[MAX_POINTS];

    memcpy(tmp, vec, sizeof(uint16_t) * (size_t)e->ncols);
    return ech_reduce(e, tmp) < 0;
}
#endif /* COMMON_FN_ech_contains */

#ifdef COMMON_FN_ech_copy
#undef COMMON_FN_ech_copy
static void ech_copy(Ech *dst, const Ech *src, int extra)
{
    ech_init(dst, src->ncols, src->cap + extra);
    for (int i = 0; i < src->rank; ++i) {
        dst->v[i] = malloc(sizeof(uint16_t) * (size_t)src->ncols);
        memcpy(dst->v[i], src->v[i], sizeof(uint16_t) * (size_t)src->ncols);
        dst->piv[i] = src->piv[i];
    }
    dst->rank = src->rank;
}
#endif /* COMMON_FN_ech_copy */

#ifdef COMMON_FN_ech_free
#undef COMMON_FN_ech_free
static void ech_free(Ech *e)
{
    for (int i = 0; i < e->rank; ++i)
        free(e->v[i]);
    free(e->v);
    free(e->piv);
    e->v = NULL;
    e->piv = NULL;
    e->rank = 0;
}
#endif /* COMMON_FN_ech_free */

#ifdef COMMON_FN_ech_init
#undef COMMON_FN_ech_init
static void ech_init(Ech *e, int ncols, int cap)
{
    e->ncols = ncols;
    e->rank = 0;
    e->cap = cap;
    e->v = calloc((size_t)cap, sizeof *e->v);
    e->piv = calloc((size_t)cap, sizeof(int));
}
#endif /* COMMON_FN_ech_init */

#ifdef COMMON_FN_ech_insert
#undef COMMON_FN_ech_insert
static int ech_insert(Ech *e, const uint16_t *vec)
{
    uint16_t *w;
    int p;

    if (e->rank >= e->cap)
        return 0;
    w = malloc(sizeof(uint16_t) * (size_t)e->ncols);
    memcpy(w, vec, sizeof(uint16_t) * (size_t)e->ncols);
    p = ech_reduce(e, w);
    if (p < 0) {
        free(w);
        return 0;
    }
    uint16_t inv = gf_inv(w[p]);
    for (int k = p; k < e->ncols; ++k)
        w[k] = gf_mul(w[k], inv);
    e->v[e->rank] = w;
    e->piv[e->rank] = p;
    ++e->rank;
    return 1;
}
#endif /* COMMON_FN_ech_insert */

#ifdef COMMON_FN_ech_reduce
#undef COMMON_FN_ech_reduce
static int ech_reduce(const Ech *e, uint16_t *w)
{
    for (int i = 0; i < e->rank; ++i) {
        uint16_t c = w[e->piv[i]];
        const uint16_t *b = e->v[i];
        if (c == 0)
            continue;
        for (int k = e->piv[i]; k < e->ncols; ++k)
            if (b[k] != 0)
                w[k] ^= gf_mul(c, b[k]);
    }
    for (int k = 0; k < e->ncols; ++k)
        if (w[k] != 0)
            return k;
    return -1;
}
#endif /* COMMON_FN_ech_reduce */

#ifdef COMMON_FN_egcd
#undef COMMON_FN_egcd
static void egcd(int a, int b, int *x, int *y) {
  if (b == 0) {
    *x = (a >= 0) ? 1 : -1;
    *y = 0;
    return;
  }
  int x1, y1;
  egcd(b, a % b, &x1, &y1);
  *x = y1;
  *y = x1 - (a / b) * y1;
}
#endif /* COMMON_FN_egcd */

#ifdef COMMON_FN_eval_curve
#undef COMMON_FN_eval_curve
static GF eval_curve(GF x, GF y)
{
    GF f = 0;

    for (int i = 0; i < curve->nterms; ++i) {
        const unsigned short *t = curve->t[i];

        GF v = (GF)t[3];

        v = gf_mul(v, gf_pow(x, t[0]));
        v = gf_mul(v, gf_pow(y, t[1]));

        f ^= v;
    }

    return f;
}
#endif /* COMMON_FN_eval_curve */

#ifdef COMMON_FN_eval_mon
#undef COMMON_FN_eval_mon
static int eval_mon(Mon m, Point p) {
  return gf_mul(gf_pow(p.x, m.a), gf_pow(p.y, m.b));
}
#endif /* COMMON_FN_eval_mon */

#ifdef COMMON_FN_evaluate
#undef COMMON_FN_evaluate
static int *evaluate(const Code *C, const Mono *B, int cnt)
{
    int *E = malloc(sizeof(int) * (size_t)(cnt ? cnt : 1) * C->n);
    for (int t = 0; t < cnt; t++)
        for (int p = 0; p < C->n; p++) {
            int x = C->px[p], y = C->py[p];
            int v = gf_mul(gf_pow(y, B[t].j), gf_pow(x, B[t].k));
            for (int i = 0; i < C->r; i++)
                if (B[t].ns[i]) v = gf_mul(v, gf_pow(gf_sub(x, C->roots[i]), -B[t].ns[i]));
            E[(size_t)t * C->n + p] = v;
        }
    return E;
}
#endif /* COMMON_FN_evaluate */

#ifdef COMMON_FN_ext_known_b
#undef COMMON_FN_ext_known_b
static fe ext_known_b(const fe *f, int b, int m, int n, fe *an) {
  return use_poly ? poly_ext_known(f, b, m, n, an) : ext_known(f, m, n, an);
}
#endif /* COMMON_FN_ext_known_b */

#ifdef COMMON_FN_fdiv_
#undef COMMON_FN_fdiv_
static int fdiv_(int a,int b){ int d=a/b; if((a%b!=0)&&((a<0)!=(b<0))) d--; return d; }
#endif /* COMMON_FN_fdiv_ */

#ifdef COMMON_FN_fht_decode
#undef COMMON_FN_fht_decode
static int fht_decode(const BinCode *B, const uint8_t *rcv, uint8_t *out,
                      int allow_complement) {
  int n = B->n;
  int *F = malloc(sizeof(int) * (size_t)n);
  for (int x = 0; x < n; ++x)
    F[x] = rcv[x] ? -1 : 1;
  fwht(F, n);
  int best = -1, bv = -1, ties = 0;
  for (int a = 0; a < n; ++a) {
    int v = allow_complement ? abs(F[a]) : F[a];
    if (v > bv) {
      bv = v;
      best = a;
      ties = 1;
    } else if (v == bv)
      ++ties;
  }
  int a0 = allow_complement && F[best] < 0;
  int cnt = 0;
  for (int x = 0; x < n; ++x) {
    out[x] = (uint8_t)((__builtin_popcount((unsigned)(best & x)) & 1) ^ a0);
    cnt += out[x] != rcv[x];
  }
  free(F);
  return ties > 1 ? -1 : cnt;
}
#endif /* COMMON_FN_fht_decode */

#ifdef COMMON_FN_find_curve
#undef COMMON_FN_find_curve
static const CurveDef *find_curve(const char *name)
{
    for (int i = 0; i < NCURVES; ++i)
        if (!strcmp(CURVES[i].name, name))
            return &CURVES[i];

    return NULL;
}
#endif /* COMMON_FN_find_curve */

#ifdef COMMON_FN_flag
#undef COMMON_FN_flag
static int flag(const char *a, const char *name) {
  return a[0] == '-' && (!strcmp(a + 1, name) || (a[1] == '-' && !strcmp(a + 2, name)));
}
#endif /* COMMON_FN_flag */

#ifdef COMMON_FN_floordiv
#undef COMMON_FN_floordiv
static int floordiv(int a, int b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }
#endif /* COMMON_FN_floordiv */

#ifdef COMMON_FN_fr_apply
#undef COMMON_FN_fr_apply
static inline void fr_apply(fe *Ri, fe *Ci, int j, int ncol, int needc, int p,
                            fe cc) {
  int s = slot_of_row[p];
  int lf = glog[cc];
  if (fr_simd) {
    uint8_t *rb = (uint8_t *)Ri;
    const uint8_t *pb = (const uint8_t *)plr[s];
    size_t po = ((size_t)fr_ncol[p] + 63) & ~(size_t)63;
    fr_axpyp(rb + j, rb + fr_stride + j, pb + j, pb + po + j, cc,
             (size_t)(ncol - j));
    if (needc)
      fr_axpy(Ci, (const fe *)plc[s], cc, (size_t)p + 1);
    return;
  } else {
    const uint8_t *lr = plr[s];
    for (int jj = j; jj < ncol; ++jj)
      Ri[jj] ^= E0f[lf + packed_log_get(lr, (size_t)jj)];
  }
  if (needc) {
    const uint8_t *lc = plc[s];
    for (int k = 0; k <= p; ++k)
      Ci[k] ^= E0f[lf + packed_log_get(lc, (size_t)k)];
  }
}
#endif /* COMMON_FN_fr_apply */

#ifdef COMMON_FN_fr_extract_simd
#undef COMMON_FN_fr_extract_simd
static int fr_extract_simd(int nl, int *pos, int cap, int *nfound,
                           int *overflow) {
  if (!fr_simd || npts < 64)
    return -1;
  int i0 = -1, imax = -1;
  for (int i = 0; i < nl; ++i)
    if (piv_of_row[i] < 0) {
      if (i0 < 0)
        i0 = i;
      imax = i;
    }
  if (i0 < 0)
    return -1;
  double tx0 = now(), tx1, tx2;
  fe *acc = calloc((size_t)npts + 64, sizeof(fe));
  int *S = malloc(sizeof(int) * (size_t)npts);
  if (!acc || !S) {
    free(acc);
    free(S);
    return -1;
  }
  for (int k = 0; k <= i0; ++k)
    if (coefm[i0][k])
      fr_axpy(acc, basis[k].val, coefm[i0][k], (size_t)npts);
  int ns = 0;
  for (int idx = 0; idx < npts; ++idx)
    if (!acc[idx])
      S[ns++] = idx;
  free(acc);
  tx1 = now();
  if ((double)ns * (double)(imax + 1) > 6e7) { /* matrix too large */
    if (getenv("AG_XDEBUG"))
      fprintf(stderr, "[extract] FALLBACK scalar: ns=%d imax=%d\n", ns, imax);
    free(S);
    return -1;
  }
  fe *Vs = malloc((size_t)(imax + 1) * (size_t)(ns ? ns : 1) * sizeof(fe));
  fe *a2 = calloc((size_t)(ns ? ns : 1) + 64, sizeof(fe));
  char *alive = malloc((size_t)(ns ? ns : 1));
  if (!Vs || !a2 || !alive) {
    free(S);
    free(Vs);
    free(a2);
    free(alive);
    return -1;
  }
  for (int k = 0; k <= imax; ++k)
    for (int t = 0; t < ns; ++t)
      Vs[(size_t)k * ns + t] = basis[k].val[S[t]];
  tx2 = now();
  memset(alive, 1, (size_t)ns);
  int nalive = ns;
  for (int i = i0 + 1; i <= imax && nalive; ++i) {
    if (piv_of_row[i] >= 0)
      continue;
    memset(a2, 0, (size_t)ns * sizeof(fe));
    for (int k = 0; k <= i; ++k)
      if (coefm[i][k])
        fr_axpy(a2, Vs + (size_t)k * ns, coefm[i][k], (size_t)ns);
    for (int t = 0; t < ns; ++t)
      if (alive[t] && a2[t]) {
        alive[t] = 0;
        nalive--;
      }
  }
  int nf = 0, ov = 0;
  for (int t = 0; t < ns; ++t)
    if (alive[t]) {
      if (nf < cap)
        pos[nf++] = S[t];
      else
        ov = 1;
    }
  if (getenv("AG_XDEBUG"))
    fprintf(stderr,
            "[extract] simd mode %d: first row %.3f s (survivors ns=%d), "
            "matrix %.3f s (imax=%d), rows %.3f s\n",
            fr_simd, tx1 - tx0, ns, tx2 - tx1, imax, now() - tx2);
  *nfound = nf;
  *overflow = ov;
  free(S);
  free(Vs);
  free(a2);
  free(alive);
  return 0;
}
#endif /* COMMON_FN_fr_extract_simd */

#ifdef COMMON_FN_fr_get
#undef COMMON_FN_fr_get
static inline fe fr_get(const fe *R, int j) {
  if (fr_simd) {
    const uint8_t *b = (const uint8_t *)R;
    return (fe)(b[j] | ((unsigned)b[(size_t)j + fr_stride] << 8));
  }
  return R[j];
}
#endif /* COMMON_FN_fr_get */

#ifdef COMMON_FN_fr_locator_is_minimal
#undef COMMON_FN_fr_locator_is_minimal
static int fr_locator_is_minimal(int basis_row) {
  int b = basis[basis_row].rho;
  for (int q = 0; q < ngenH; ++q) {
    int a = b - genH[q];
    if (a >= 0 && a < SGMAX && in_H[a]) {
      int ia = idx_of_ord[a];
      if (ia >= 0 && ia < basis_row && piv_of_row[ia] < 0)
        return 0;
    }
  }
  return 1;
}
#endif /* COMMON_FN_fr_locator_is_minimal */

#ifdef COMMON_FN_fr_nib_tables
#undef COMMON_FN_fr_nib_tables
static inline void fr_nib_tables(fe c, uint8_t tl[3][16], uint8_t th[3][16]) {
  unsigned bs[12], x = c;
  for (int b = 0; b < 12; ++b) {
    bs[b] = x;
    x <<= 1;
    if (x & (unsigned)FS)
      x ^= FPOLY;
  }
  for (int k = 0; k < 3; ++k) {
    unsigned v[16];
    v[0] = 0;
    for (int n = 1; n < 16; ++n)
      v[n] = v[n & (n - 1)] ^ bs[4 * k + __builtin_ctz((unsigned)n)];
    for (int n = 0; n < 16; ++n) {
      tl[k][n] = (uint8_t)(v[n] & 0xFF);
      th[k][n] = (uint8_t)(v[n] >> 8);
    }
  }
}
#endif /* COMMON_FN_fr_nib_tables */

#ifdef COMMON_FN_fr_run_group
#undef COMMON_FN_fr_run_group
static void fr_run_group(int b0, int ia, int ib, int nl) {
  int n = ib - ia;
  fe *R[FR_GMAX], *C[FR_GMAX];
  int nc[FR_GMAX], needc[FR_GMAX], act[FR_GMAX], maxn = 0, nact = n;
  for (int r = 0; r < n; ++r) {
    int i = ia + r;
    R[r] = red_blk + (size_t)(i - b0) * fr_stride;
    needc[r] = (i < nl);
    C[r] = compact_fr_mode ? fr_coef_blk + (size_t)(i - b0) * fr_coef_stride
                           : (needc[r] ? coefm[i] : NULL);
    nc[r] = fr_ncol[i];
    act[r] = 1;
    if (nc[r] > maxn)
      maxn = nc[r];
  }
  for (int j = 0; j < maxn && nact; ++j) {
    int p = row_of_col[j];
    for (int r = 0; r < n; ++r) {
      if (!act[r])
        continue;
      if (j >= nc[r]) {
        act[r] = 0;
        nact--;
        fr_pos[ia + r] = nc[r];
        continue;
      }
      fe v = fr_get(R[r], j);
      if (!v)
        continue;
      if (p < 0) {
        act[r] = 0;
        nact--;
        fr_pos[ia + r] = j;
        continue;
      }
      fr_apply(R[r], C[r], j, nc[r], needc[r], p, mul(v, pivinv[p]));
    }
  }
  for (int r = 0; r < n; ++r)
    if (act[r])
      fr_pos[ia + r] = nc[r];
}
#endif /* COMMON_FN_fr_run_group */

#ifdef COMMON_FN_fr_set
#undef COMMON_FN_fr_set
static inline void fr_set(fe *R, int j, fe v) {
  if (fr_simd) {
    uint8_t *b = (uint8_t *)R;
    b[j] = (uint8_t)(v & 0xFF);
    b[(size_t)j + fr_stride] = (uint8_t)(v >> 8);
  } else
    R[j] = v;
}
#endif /* COMMON_FN_fr_set */

#ifdef COMMON_FN_free_coefm
#undef COMMON_FN_free_coefm
static void free_coefm(void) {
  if (coefm) {
    for (int i = 0; i < coefm_rows; ++i)
      free(coefm[i]);
    free(coefm);
    coefm = NULL;
  }
  coefm_rows = 0;
}
#endif /* COMMON_FN_free_coefm */

#ifdef COMMON_FN_free_pivot_rows
#undef COMMON_FN_free_pivot_rows
static void free_pivot_rows(void) {
  if (plr) {
    for (int i = 0; i < MAXT; ++i)
      free(plr[i]);
    free(plr);
    plr = NULL;
  }
  if (plc) {
    for (int i = 0; i < MAXT; ++i)
      free(plc[i]);
    free(plc);
    plc = NULL;
  }
}
#endif /* COMMON_FN_free_pivot_rows */

#ifdef COMMON_FN_frv_build_sparse
#undef COMMON_FN_frv_build_sparse
static int frv_build_sparse(void) {
  for (int g = 0; g < ngen; ++g) {
    int lim = pp_upto[gens[g].b], nnz = 0;
    for (int p = 0; p < lim; ++p)
      nnz += gens[g].f[p] != 0;
    frv_support_idx[g] = nnz ? malloc((size_t)nnz * sizeof(int)) : NULL;
    frv_support_val[g] = nnz ? malloc((size_t)nnz * sizeof(fe)) : NULL;
    if (nnz && (!frv_support_idx[g] || !frv_support_val[g]))
      return -1;
    frv_support_n[g] = nnz;
    int z = 0;
    for (int p = 0; p < lim; ++p)
      if (gens[g].f[p]) {
        frv_support_idx[g][z] = p;
        frv_support_val[g][z] = gens[g].f[p];
        ++z;
      }
  }
  for (int i = 0; i <= M_EXT; ++i) {
    frv_ancestor[i] = -1;
    if (!in_H[i] || is_piv[i])
      continue;
    for (int g = 0; g < ngen; ++g) {
      int a = i - gens[g].b;
      if (a >= 0 && in_H[a]) {
        frv_ancestor[i] = g;
        break;
      }
    }
  }
  frv_support_ready = 1;
  /* The convolution path replaces O(M_EXT^2) candidate scans by a small
   * number of O(N log N) exact convolutions.  If it cannot be allocated, the
   * original exact scan remains available. */
  (void)frv_build_vote_convolutions();
  return 0;
}
#endif /* COMMON_FN_frv_build_sparse */

#ifdef COMMON_FN_frv_build_vote_convolutions
#undef COMMON_FN_frv_build_vote_convolutions
static int frv_build_vote_convolutions(void) {
  const int L = M_EXT + 1;
  const int need = 2 * L - 1;
  int ntt_n = 1;
  while (ntt_n < need && ntt_n < (1 << 23)) ntt_n <<= 1;
  if (ntt_n < need || (uint64_t)(M_EXT + 1) >= FRV_NTT_MOD)
    return -1;
  uint32_t *fb = calloc((size_t)ntt_n, sizeof(uint32_t));
  uint32_t *fa = calloc((size_t)ntt_n, sizeof(uint32_t));
  size_t count_len = (size_t)(M_EXT - M_SYND);
  uint32_t *counts = calloc((size_t)ngen * count_len, sizeof(uint32_t));
  if (!fb || !fa || !counts) {
    free(fb); free(fa); free(counts);
    return -1;
  }
  for (int j = 0; j <= M_EXT; ++j)
    if (in_H[j] && !colused[j])
      fb[j] = 1;
  frv_ntt(fb, ntt_n, 0);
  for (int g = 0; g < ngen; ++g) {
    memset(fa, 0, (size_t)ntt_n * sizeof(uint32_t));
    for (int i = 0; i <= M_EXT; ++i)
      if (frv_ancestor[i] == g)
        fa[i] = 1;
    frv_ntt(fa, ntt_n, 0);
    for (int k = 0; k < ntt_n; ++k)
      fa[k] = (uint32_t)((uint64_t)fa[k] * fb[k] % FRV_NTT_MOD);
    frv_ntt(fa, ntt_n, 1);
    uint32_t *dst = counts + (size_t)g * count_len;
    for (int n = M_SYND + 1; n <= M_EXT; ++n)
      dst[n - (M_SYND + 1)] = fa[n];
  }
  free(fb);
  free(fa);
  free(frv_vote_counts);
  frv_vote_counts = counts;
  frv_vote_count_len = (int)count_len;
  frv_vote_conv_ready = 1;
  return 0;
}
#endif /* COMMON_FN_frv_build_vote_convolutions */

#ifdef COMMON_FN_frv_known_syndromes_nonzero
#undef COMMON_FN_frv_known_syndromes_nonzero
static int frv_known_syndromes_nonzero(void) {
  for (int p = 0; p < NPT; ++p)
    if (pp_w[p] <= M_SYND && pp_S[p])
      return 1;
  return 0;
}
#endif /* COMMON_FN_frv_known_syndromes_nonzero */

#ifdef COMMON_FN_frv_mod_pow
#undef COMMON_FN_frv_mod_pow
static uint32_t frv_mod_pow(uint32_t a, uint32_t e) {
  uint64_t r = 1, x = a;
  while (e) {
    if (e & 1u) r = (r * x) % FRV_NTT_MOD;
    x = (x * x) % FRV_NTT_MOD;
    e >>= 1;
  }
  return (uint32_t)r;
}
#endif /* COMMON_FN_frv_mod_pow */

#ifdef COMMON_FN_frv_ntt
#undef COMMON_FN_frv_ntt
static void frv_ntt(uint32_t *a, int n, int invert) {
  for (int i = 1, j = 0; i < n; ++i) {
    int bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      uint32_t t = a[i]; a[i] = a[j]; a[j] = t;
    }
  }
  for (int len = 2; len <= n; len <<= 1) {
    uint32_t wlen = frv_mod_pow(FRV_NTT_ROOT,
                                (FRV_NTT_MOD - 1u) / (uint32_t)len);
    if (invert) wlen = frv_mod_pow(wlen, FRV_NTT_MOD - 2u);
    for (int i = 0; i < n; i += len) {
      uint64_t w = 1;
      int half = len >> 1;
      for (int j = 0; j < half; ++j) {
        uint32_t u = a[i + j];
        uint32_t v = (uint32_t)((uint64_t)a[i + j + half] * w % FRV_NTT_MOD);
        uint32_t x = u + v;
        if (x >= FRV_NTT_MOD) x -= FRV_NTT_MOD;
        uint32_t y = u >= v ? u - v : u + FRV_NTT_MOD - v;
        a[i + j] = x;
        a[i + j + half] = y;
        w = w * wlen % FRV_NTT_MOD;
      }
    }
  }
  if (invert) {
    uint32_t invn = frv_mod_pow((uint32_t)n, FRV_NTT_MOD - 2u);
    for (int i = 0; i < n; ++i)
      a[i] = (uint32_t)((uint64_t)a[i] * invn % FRV_NTT_MOD);
  }
}
#endif /* COMMON_FN_frv_ntt */

#ifdef COMMON_FN_fwht
#undef COMMON_FN_fwht
static void fwht(int *a, int n) {
  for (int h = 1; h < n; h <<= 1)
    for (int i = 0; i < n; i += h << 1)
      for (int j = i; j < i + h; ++j) {
        int x = a[j], y = a[j + h];
        a[j] = x + y;
        a[j + h] = x - y;
      }
}
#endif /* COMMON_FN_fwht */

#ifdef COMMON_FN_gab_decode
#undef COMMON_FN_gab_decode
static int gab_decode(const Gab *G, const fe *y, fe *out) {
  const GF *F = G->F;
  int n = G->n, r = n - G->k, m = F->m;
  fe s[16], A[64], rhs[8];
  memcpy(out, y, sizeof(fe) * (size_t)n);
  int nz = 0;
  for (int i = 0; i < r; ++i) {
    fe a = 0;
    for (int j = 0; j < n; ++j)
      a ^= gmul(F, y[j], G->hp[i * n + j]);
    s[i] = a;
    nz |= a;
  }
  if (!nz)
    return 0;
  int tau, found = 0;
  fe lam[8];
  for (tau = r / 2; tau >= 1; --tau) {
    /* sum_{l=0}^{tau} Lambda_l s_{i-l}^[l] = 0, i = tau..2tau-1, Lambda_tau=1 */
    for (int row = 0; row < tau; ++row) {
      for (int l = 0; l < tau; ++l)
        A[row * tau + l] = gfrob(F, s[row + tau - l], l);
      rhs[row] = gfrob(F, s[row], tau);
    }
    if (gf_solve(F, A, rhs, tau) == 0) {
      for (int l = 0; l < tau; ++l)
        lam[l] = rhs[l];
      found = 1;
      break;
    }
  }
  if (!found)
    return -1;
  /* root space of Lambda(x) = sum_{l<tau} lam_l x^[l] + x^[tau]  (dim tau) */
  fe a[8];
  int na = 0;
  B2 kb;
  memset(&kb, 0, sizeof kb);
  for (int u = 0; u < m; ++u) {
    fe x = (fe)(1u << u), img = gfrob(F, x, tau);
    for (int l = 0; l < tau; ++l)
      img ^= gmul(F, lam[l], gfrob(F, x, l));
    unsigned dep;
    if (!b2_insert(&kb, img, 1u << u, &dep)) {
      if (na >= 8)
        return -1;
      a[na++] = (fe)dep;
    }
  }
  if (na != tau)
    return -1;
  /* z_u = sum_j B_uj h_j from  s_i^[m-i] = sum_u a_u^[m-i] z_u, i < tau */
  fe M[64], zr[8];
  for (int i = 0; i < tau; ++i) {
    for (int u = 0; u < tau; ++u)
      M[i * tau + u] = gfrob(F, a[u], m - i);
    zr[i] = gfrob(F, s[i], m - i);
  }
  if (gf_solve(F, M, zr, tau))
    return -1;
  B2 hb;
  memset(&hb, 0, sizeof hb);
  for (int j = 0; j < n; ++j)
    if (!b2_insert(&hb, G->h[j], 1u << j, NULL))
      return -1;
  for (int j = 0; j < n; ++j)
    out[j] = y[j];
  for (int u = 0; u < tau; ++u) {
    unsigned mask;
    if (b2_reduce(&hb, zr[u], &mask))
      return -1;
    for (int j = 0; j < n; ++j)
      if ((mask >> j) & 1)
        out[j] ^= a[u];
  }
  for (int i = 0; i < r; ++i) { /* verify */
    fe acc = 0;
    for (int j = 0; j < n; ++j)
      acc ^= gmul(F, out[j], G->hp[i * n + j]);
    if (acc)
      return -1;
  }
  return tau;
}
#endif /* COMMON_FN_gab_decode */

#ifdef COMMON_FN_gab_encode
#undef COMMON_FN_gab_encode
static void gab_encode(const Gab *G, const fe *msg, fe *cw) {
  for (int j = 0; j < G->n; ++j) {
    fe acc = 0;
    for (int i = 0; i < G->k; ++i)
      acc ^= gmul(G->F, msg[i], G->gp[i * G->n + j]);
    cw[j] = acc;
  }
}
#endif /* COMMON_FN_gab_encode */

#ifdef COMMON_FN_gab_message
#undef COMMON_FN_gab_message
static int gab_message(const Gab *G, const fe *cw, fe *msg) {
  int k = G->k;
  fe *A = malloc(sizeof(fe) * (size_t)k * (size_t)k);
  for (int j = 0; j < k; ++j) {
    for (int i = 0; i < k; ++i)
      A[j * k + i] = G->gp[i * G->n + j];
    msg[j] = cw[j];
  }
  int rc = gf_solve(G->F, A, msg, k);
  free(A);
  return rc;
}
#endif /* COMMON_FN_gab_message */

#ifdef COMMON_FN_gab_new
#undef COMMON_FN_gab_new
static Gab *gab_new(GF *F, int n, int k) {
  if (n > F->m)
    die("Gabidulin needs n <= m (n=%d, m=%d)", n, F->m);
  if (n < 2 || k < 1 || k >= n)
    die("Gabidulin needs 1 <= k < n");
  Gab *G = calloc(1, sizeof *G);
  G->F = F;
  G->n = n;
  G->k = k;
  G->g = malloc(sizeof(fe) * (size_t)n);
  G->h = malloc(sizeof(fe) * (size_t)n);
  for (int j = 0; j < n; ++j)
    G->g[j] = F->exp[j]; /* 1, a, a^2, ...: independent over GF(2) */
  int N = n - 1;
  fe *A = malloc(sizeof(fe) * (size_t)N * (size_t)N), *b = malloc(sizeof(fe) * (size_t)N);
  for (int i = 0; i < N; ++i) { /* sum_j h_j g_j^[i] = 0, i = 0..n-2, h_{n-1}=1 */
    for (int j = 0; j < N; ++j)
      A[i * N + j] = gfrob(F, G->g[j], i);
    b[i] = gfrob(F, G->g[n - 1], i);
  }
  if (gf_solve(F, A, b, N))
    die("Gabidulin: Moore matrix is singular");
  for (int j = 0; j < N; ++j)
    G->h[j] = b[j];
  G->h[n - 1] = 1;
  /* H rows must be h_j^[i-(n-k-1)], i = 0..n-k-1 (then H G^T = 0 follows from
   * sum_j h_j g_j^[e] = 0 for e = 0..n-2); absorb the shift into h */
  for (int j = 0; j < n; ++j)
    G->h[j] = gfrob(F, G->h[j], F->m - (n - k - 1));
  free(A);
  free(b);
  G->gp = malloc(sizeof(fe) * (size_t)k * (size_t)n);
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < n; ++j)
      G->gp[i * n + j] = gfrob(F, G->g[j], i);
  G->hp = malloc(sizeof(fe) * (size_t)(n - k) * (size_t)n);
  for (int i = 0; i < n - k; ++i)
    for (int j = 0; j < n; ++j)
      G->hp[i * n + j] = gfrob(F, G->h[j], i);
  return G;
}
#endif /* COMMON_FN_gab_new */

#ifdef COMMON_FN_gauss
#undef COMMON_FN_gauss
int
gauss ()
{
  unsigned short m[N][N] = { {7, 2, 5}, {2, 5, 2}, {5, 2, 7} };	// The matrix
  unsigned short b[N] = { 5, 7, 0 };
  unsigned short mm[N] = { 0 };

  printf ("The coefficient matrix is : \n");
  for (int i = 0; i < N; i++)
    {
      for (int j = 0; j < N; j++)
	{
	  printf ("%d ", m[i][j]);
	  if (j == N - 1)
	    {
	      printf ("\n");
	    }
	}
    }

  printf ("\nUse Gauss method to solve equations : \n");
  for (int i = 0; i < N; i++)
    {
      for (int j = i + 1; j < N; j++)
	{
	  unsigned short coef = mlt (fg[m[j][i]], oinv (fg[m[i][i]]));
	  unsigned short del[N];

	  for (int k = 0; k < N; k++)
	    {
	      del[k] = gf[mlt (fg[m[i][k]], coef)];
	    }
	  //for(int ii=0;ii<N;ii++)
	  //mm[ii]=m[j][ii];
	  vec_diff (del, m[j]);
	  b[j] ^= gf[mlt (fg[b[i]], coef)];
	}
    }

  for (int i = N - 1; i >= 0; i--)
    {
      unsigned short x = gf[oinv (fg[m[i][i]])];
      m[i][i] = gf[mlt (fg[m[i][i]], fg[x])];
      b[i] = gf[mlt (fg[b[i]], fg[x])];

      for (int j = 0; j < i; j++)
	{
	  b[j] ^= gf[mlt (fg[b[i]], fg[m[j][i]])];
	  m[j][i] = 0;
	}
    }

  for (int i = 0; i < N; i++)
    {
      for (int j = 0; j < N; j++)
	{
	  printf ("%d ", m[i][j]);
	  if (j == N - 1)
	    {
	      printf ("\n");
	    }
	}
    }

  for (int i = 0; i < N; i++)
    {
      printf ("%d ", b[i]);
    }

  return 0;
}
#endif /* COMMON_FN_gauss */

#ifdef COMMON_FN_gcdi
#undef COMMON_FN_gcdi
static int gcdi(int a, int b) {
  a = abs(a);
  b = abs(b);
  while (b) {
    int t = a % b;
    a = b;
    b = t;
  }
  return a;
}
#endif /* COMMON_FN_gcdi */

#ifdef COMMON_FN_generate_bbgs_curve
#undef COMMON_FN_generate_bbgs_curve
static int generate_bbgs_curve(
    unsigned int q,
    unsigned int a,
    unsigned int b,
    MP *curve_out)
{
    if (!curve_out || q < 2 || a == 0 || b == 0)
        return 0;

    if (a > UINT_MAX - b)
        return 0;

    unsigned int p;

    if (!get_characteristic(q, &p))
        return 0;

    unsigned int c = a + b;

    if (gcd_int(a, b) != 1)
        return 0;

    if (c >= BBGS_MAX_TERMS)
        return 0;

    uint64_t qpower;  /* 曲線の式の指数 Q = q^(c-1) (体の位数 q^c ではない) */

    if (!pow_u64(q, c - 1, &qpower))
        return 0;

    if (qpower > USHRT_MAX)
        return 0;

    memset(curve_out, 0, sizeof(*curve_out));

    unsigned int t = 0;
    uint64_t xq, yq;

    /* 第1群: x^(Q-q^i) y^(q^(a+i)), i = 0,...,b-1 */

    for (unsigned int i = 0; i < b; ++i) {
        if (!pow_u64(q, i, &xq) ||
            !pow_u64(q, a + i, &yq))
            return 0;

        if (xq > qpower || yq > USHRT_MAX)
            return 0;

        curve_out->x[t].n[0] =
            (unsigned short)(qpower - xq);
        curve_out->x[t].n[1] = (unsigned short)yq;
        curve_out->x[t].n[2] = 0;
        curve_out->x[t].a = 1;

        ++t;
    }

    /* 第2群: x^(Q-q^(b+i)) y^(q^i), i = 0,...,a-1 */

    for (unsigned int i = 0; i < a; ++i) {
        if (!pow_u64(q, b + i, &xq) ||
            !pow_u64(q, i, &yq))
            return 0;

        if (xq > qpower || yq > USHRT_MAX)
            return 0;

        curve_out->x[t].n[0] =
            (unsigned short)(qpower - xq);
        curve_out->x[t].n[1] = (unsigned short)yq;
        curve_out->x[t].n[2] = 0;
        curve_out->x[t].a = 1;

        ++t;
    }

    /* 最終項: -x^Q */

    curve_out->x[t].n[0] = (unsigned short)qpower;
    curve_out->x[t].n[1] = 0;
    curve_out->x[t].n[2] = 0;
    curve_out->x[t].a = (unsigned short)(p - 1);

    ++t;

    return (int)t;
}
#endif /* COMMON_FN_generate_bbgs_curve */

#ifdef COMMON_FN_get_characteristic
#undef COMMON_FN_get_characteristic
static int get_characteristic(unsigned int q, unsigned int *p)
{
    if (q < 2 || !p)
        return 0;

    unsigned int prime = 0;

    for (unsigned int d = 2; d <= q / d; ++d) {
        if (q % d == 0) {
            prime = d;
            break;
        }
    }

    if (!prime)
        prime = q;

    unsigned int n = q;

    while (n % prime == 0)
        n /= prime;

    if (n != 1)
        return 0;

    *p = prime;
    return 1;
}
#endif /* COMMON_FN_get_characteristic */

#ifdef COMMON_FN_gf_add
#undef COMMON_FN_gf_add
static inline int gf_add(int a, int b) { return P == 2 ? (a ^ b) : ADDT[(size_t)a * Q + b]; }
#endif /* COMMON_FN_gf_add */

#ifdef COMMON_FN_gf_neg
#undef COMMON_FN_gf_neg
static inline int gf_neg(int a) { return NEGT[a]; }
#endif /* COMMON_FN_gf_neg */

#ifdef COMMON_FN_gf_new
#undef COMMON_FN_gf_new
static GF *gf_new(int m, unsigned poly) {
  if (m < 2 || m > MAXM)
    die("--m must be in 2..%d", MAXM);
  if (!poly)
    poly = DEFPOLY[m];
  GF *F = calloc(1, sizeof *F);
  F->m = m;
  F->size = 1 << m;
  F->ord = F->size - 1;
  F->poly = poly;
  F->exp = malloc(sizeof(fe) * (2 * F->ord + 4));
  F->log = malloc(sizeof(fe) * F->size);
  unsigned x = 1;
  for (int i = 0; i < F->ord; ++i) {
    if (i > 0 && x == 1)
      die("polynomial 0x%X is not primitive of degree %d", poly, m);
    F->exp[i] = (fe)x;
    F->log[x] = (fe)i;
    x <<= 1;
    if (x & (unsigned)F->size)
      x ^= poly;
  }
  if (x != 1)
    die("polynomial 0x%X is not primitive of degree %d", poly, m);
  for (int i = F->ord; i < 2 * F->ord + 4; ++i)
    F->exp[i] = F->exp[i - F->ord];
  F->log[0] = 0;
  return F;
}
#endif /* COMMON_FN_gf_new */

#ifdef COMMON_FN_gf_sub
#undef COMMON_FN_gf_sub
static inline int gf_sub(int a, int b) { return gf_add(a, NEGT[b]); }
#endif /* COMMON_FN_gf_sub */

#ifdef COMMON_FN_gfrob
#undef COMMON_FN_gfrob
static fe gfrob(const GF *F, fe a, int i) { /* a^(2^i) = a^[i] */
  for (; i > 0; --i)
    a = gmul(F, a, a);
  return a;
}
#endif /* COMMON_FN_gfrob */

#ifdef COMMON_FN_gol_rem
#undef COMMON_FN_gol_rem
static uint32_t gol_rem(uint32_t v) {
  for (int i = 22; i >= 11; --i)
    if ((v >> i) & 1)
      v ^= GOLAY_G << (i - 11);
  return v;
}
#endif /* COMMON_FN_gol_rem */

#ifdef COMMON_FN_golay_table
#undef COMMON_FN_golay_table
static uint32_t *golay_table(void) {
  uint32_t *tab = malloc(2048 * sizeof(uint32_t));
  for (int i = 0; i < 2048; ++i)
    tab[i] = 0xFFFFFFFFu;
  tab[0] = 0;
  for (int a = 0; a < 23; ++a) {
    tab[gol_rem(1u << a)] = 1u << a;
    for (int b = a + 1; b < 23; ++b) {
      tab[gol_rem((1u << a) | (1u << b))] = (1u << a) | (1u << b);
      for (int c = b + 1; c < 23; ++c) {
        uint32_t e = (1u << a) | (1u << b) | (1u << c);
        tab[gol_rem(e)] = e;
      }
    }
  }
  for (int i = 0; i < 2048; ++i)
    if (tab[i] == 0xFFFFFFFFu)
      die("Golay generator polynomial check failed (not a perfect code)");
  return tab;
}
#endif /* COMMON_FN_golay_table */

#ifdef COMMON_FN_grand_nz
#undef COMMON_FN_grand_nz
static fe grand_nz(const GF *F) { return (fe)(1 + rnd() % (uint64_t)F->ord); }
#endif /* COMMON_FN_grand_nz */

#ifdef COMMON_FN_grs_decode
#undef COMMON_FN_grs_decode
static int grs_decode(GRS *G, const fe *rcv, const uint8_t *era, fe *out) {
  for (int i = 0; i < G->n; ++i) {
    int er = era && era[i];
    G->rb[i] = er ? 0 : rcv[i];
    out[i] = G->rb[i];
  }
  int c = alt_decode(G->F, G->n, G->al, G->y, G->n - G->k, G->rb, era, G->pos,
                     G->val);
  G->found = c;
  if (c < 0)
    return -1;
  for (int q = 0; q < c; ++q)
    out[G->pos[q]] ^= G->val[q];
  return c;
}
#endif /* COMMON_FN_grs_decode */

#ifdef COMMON_FN_grs_encode
#undef COMMON_FN_grs_encode
static void grs_encode(const GRS *G, const fe *msg, fe *cw) {
  for (int i = 0; i < G->n; ++i) {
    fe acc = 0;
    for (int j = G->k - 1; j >= 0; --j)
      acc = (fe)(gmul(G->F, acc, G->al[i]) ^ msg[j]);
    cw[i] = gmul(G->F, G->v[i], acc);
  }
}
#endif /* COMMON_FN_grs_encode */

#ifdef COMMON_FN_grs_message
#undef COMMON_FN_grs_message
static void grs_message(const GRS *G, const fe *cw, fe *msg) {
  const GF *F = G->F;
  int k = G->k;
  fe *M = calloc((size_t)k + 1, sizeof(fe)), *Q = calloc((size_t)k + 1, sizeof(fe));
  M[0] = 1;
  for (int i = 0; i < k; ++i) { /* M <- M * (x + al_i) */
    for (int j = i + 1; j >= 1; --j)
      M[j] = (fe)(M[j - 1] ^ gmul(F, G->al[i], M[j]));
    M[0] = gmul(F, G->al[i], M[0]);
  }
  memset(msg, 0, sizeof(fe) * (size_t)k);
  for (int i = 0; i < k; ++i) {
    Q[k - 1] = M[k];
    for (int j = k - 1; j >= 1; --j)
      Q[j - 1] = (fe)(M[j] ^ gmul(F, G->al[i], Q[j]));
    fe den = 0;
    for (int j = k - 1; j >= 0; --j)
      den = (fe)(gmul(F, den, G->al[i]) ^ Q[j]);
    fe sc = gdiv(F, gdiv(F, cw[i], G->v[i]), den);
    for (int j = 0; j < k; ++j)
      msg[j] ^= gmul(F, sc, Q[j]);
  }
  free(M);
  free(Q);
}
#endif /* COMMON_FN_grs_message */

#ifdef COMMON_FN_grs_new
#undef COMMON_FN_grs_new
static GRS *grs_new(GF *F, int n, int k, int shuffle, int randv) {
  if (n > F->ord)
    die("GRS length n=%d exceeds 2^m-1=%d", n, F->ord);
  if (k < 1 || k >= n)
    die("GRS needs 1 <= k < n");
  GRS *G = calloc(1, sizeof *G);
  G->F = F;
  G->n = n;
  G->k = k;
  G->al = malloc(sizeof(fe) * (size_t)n);
  G->v = malloc(sizeof(fe) * (size_t)n);
  G->y = malloc(sizeof(fe) * (size_t)n);
  G->rb = malloc(sizeof(fe) * (size_t)n);
  G->val = malloc(sizeof(fe) * (size_t)n);
  G->pos = malloc(sizeof(int) * (size_t)n);
  fe *perm = malloc(sizeof(fe) * (size_t)F->ord);
  for (int i = 0; i < F->ord; ++i)
    perm[i] = F->exp[i];
  if (shuffle)
    for (int i = F->ord - 1; i > 0; --i) {
      int j = (int)(rnd() % (uint64_t)(i + 1));
      fe t = perm[i];
      perm[i] = perm[j];
      perm[j] = t;
    }
  for (int i = 0; i < n; ++i) {
    G->al[i] = perm[i];
    G->v[i] = randv ? grand_nz(F) : 1;
  }
  free(perm);
  for (int i = 0; i < n; ++i) { /* dual multipliers  1/(v_i prod (a_i-a_l)) */
    fe p = G->v[i];
    for (int l = 0; l < n; ++l)
      if (l != i)
        p = gmul(F, p, G->al[i] ^ G->al[l]);
    G->y[i] = ginv(F, p);
  }
  return G;
}
#endif /* COMMON_FN_grs_new */

#ifdef COMMON_FN_has_point
#undef COMMON_FN_has_point
static int has_point(const int *list, int n, int p)
{
    for (int i = 0; i < n; ++i)
        if (list[i] == p)
            return 1;
    return 0;
}
#endif /* COMMON_FN_has_point */

#ifdef COMMON_FN_hibit
#undef COMMON_FN_hibit
static int hibit(unsigned v) { return 31 - __builtin_clz(v); }
#endif /* COMMON_FN_hibit */

#ifdef COMMON_FN_hull
#undef COMMON_FN_hull
static int hull(int *hx, int *hy) {
  int idx[MAXTERM], n = T;
  for (int i = 0; i < n; i++)
    idx[i] = i;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      if (TX[idx[j]] < TX[idx[i]] ||
          (TX[idx[j]] == TX[idx[i]] && TY[idx[j]] < TY[idx[i]])) {
        int t = idx[i];
        idx[i] = idx[j];
        idx[j] = t;
      }
  int h[2 * MAXTERM], k = 0;
  for (int i = 0; i < n; i++) {
    while (k >= 2 && cross(TX[h[k - 2]], TY[h[k - 2]], TX[h[k - 1]],
                           TY[h[k - 1]], TX[idx[i]], TY[idx[i]]) <= 0)
      k--;
    h[k++] = idx[i];
  }
  for (int i = n - 2, t = k + 1; i >= 0; i--) {
    while (k >= t && cross(TX[h[k - 2]], TY[h[k - 2]], TX[h[k - 1]],
                           TY[h[k - 1]], TX[idx[i]], TY[idx[i]]) <= 0)
      k--;
    h[k++] = idx[i];
  }
  k--;
  for (int i = 0; i < k; i++) {
    hx[i] = TX[h[i]];
    hy[i] = TY[h[i]];
  }
  return k;
}
#endif /* COMMON_FN_hull */

#ifdef COMMON_FN_in_tab
#undef COMMON_FN_in_tab
static inline int in_tab(const STab*S,int i,int j){ return S->q*i + (S->q+1)*j <= S->M; }
#endif /* COMMON_FN_in_tab */

#ifdef COMMON_FN_init_field
#undef COMMON_FN_init_field
static int init_field(int m) {
  if (m == 1) {
    Q = 8;
    IRR = 0x0b;
  } else if (m == 2) {
    Q = 32;
    IRR = 0x25;
  } else
    return 0;
  J = (m % 2) ? m : m + 1;
  K = 2 * m + 1 - J;
  return 1;
}
#endif /* COMMON_FN_init_field */

#ifdef COMMON_FN_inv
#undef COMMON_FN_inv
static inline fe inv(fe a) { return gexp[FO - glog[a]]; }
#endif /* COMMON_FN_inv */

#ifdef COMMON_FN_inv2
#undef COMMON_FN_inv2
int
inv2 (int a, int b)
{
  int i = 0;

  for (i = 0; i < N; i++)
    {
      if (b == gf[mlt (fg[a], i)])
	return i;
    }

}
#endif /* COMMON_FN_inv2 */

#ifdef COMMON_FN_is_principal
#undef COMMON_FN_is_principal
static int is_principal(const Div *E)
{
    int d = rr_space(E, NULL);
    return d < 0 ? -1 : d >= 1;
}
#endif /* COMMON_FN_is_principal */

#ifdef COMMON_FN_jrange
#undef COMMON_FN_jrange
static int jrange(int A1,int A2,int A0,int i,int *lo,int *hi){
    *lo=cdiv_(A0-i,QQ); int h1=A1-Q*i, h2=fdiv_(A2+(Q+1)*i,Q); *hi=h1<h2?h1:h2; return *hi>=*lo; }
#endif /* COMMON_FN_jrange */

#ifdef COMMON_FN_k_inv
#undef COMMON_FN_k_inv
static void k_inv(fe *out, const fe *a) {
  if (KD == 1) {
    out[0] = inv(a[0]);
    return;
  }
  k_pow_u64(out, a, KQD - 2);
}
#endif /* COMMON_FN_k_inv */

#ifdef COMMON_FN_k_mul
#undef COMMON_FN_k_mul
static void k_mul(fe *dst, const fe *a, const fe *b) {
  for (int i = 0; i < KD; ++i)
    dst[i] = 0;
  k_mul_acc(dst, a, b);
}
#endif /* COMMON_FN_k_mul */

#ifdef COMMON_FN_k_mul_acc
#undef COMMON_FN_k_mul_acc
static inline void k_mul_acc(fe *dst, const fe *a, const fe *b) {
  if (KD == 1) {
    dst[0] ^= mul(a[0], b[0]);
    return;
  }
  fe t[16] = {0};
  for (int i = 0; i < KD; ++i)
    if (a[i])
      for (int j = 0; j < KD; ++j)
        if (b[j])
          t[i + j] ^= mul(a[i], b[j]);
  for (int k = 2 * KD - 2; k >= KD; --k) {
    fe c = t[k];
    if (!c)
      continue;
    for (int l = 0; l < KD; ++l)
      t[k - KD + l] ^= mul(c, KP[l]);
    t[k] = 0;
  }
  for (int i = 0; i < KD; ++i)
    dst[i] ^= t[i];
}
#endif /* COMMON_FN_k_mul_acc */

#ifdef COMMON_FN_k_pow_u64
#undef COMMON_FN_k_pow_u64
static void k_pow_u64(fe *out, const fe *a, uint64_t n) {
  fe res[8] = {0}, base[8], tmp[8];
  res[0] = 1;
  for (int i = 0; i < KD; ++i)
    base[i] = a[i];
  while (n) {
    if (n & 1) {
      k_mul(tmp, res, base);
      for (int i = 0; i < KD; ++i)
        res[i] = tmp[i];
    }
    n >>= 1;
    if (n) {
      k_mul(tmp, base, base);
      for (int i = 0; i < KD; ++i)
        base[i] = tmp[i];
    }
  }
  for (int i = 0; i < KD; ++i)
    out[i] = res[i];
}
#endif /* COMMON_FN_k_pow_u64 */

#ifdef COMMON_FN_k_setup
#undef COMMON_FN_k_setup
static void k_setup(const Place *P) {
  KD = P->d;
  for (int i = 0; i < 8; ++i)
    KP[i] = P->p[i];
  KQD = 1;
  for (int i = 0; i < KD; ++i)
    KQD *= (uint64_t)FS;
}
#endif /* COMMON_FN_k_setup */

#ifdef COMMON_FN_k_zero
#undef COMMON_FN_k_zero
static int k_zero(const fe *a) {
  for (int i = 0; i < KD; ++i)
    if (a[i])
      return 0;
  return 1;
}
#endif /* COMMON_FN_k_zero */

#ifdef COMMON_FN_kidx
#undef COMMON_FN_kidx
static size_t kidx(int i, int a, int b) {
  return ((size_t)i * (size_t)kotter_stride_a + (size_t)a) *
             (size_t)kotter_stride_b +
         (size_t)b;
}
#endif /* COMMON_FN_kidx */

#ifdef COMMON_FN_kotter_eval_derivative
#undef COMMON_FN_kotter_eval_derivative
static int kotter_eval_derivative(const fe *f, int i, fe X, fe Y, fe *out) {
  if (!X || !Y)
    return 0;
  fe FX = kotter_partial_curve(X, Y, 1);
  fe FY = kotter_partial_curve(X, Y, 0);
  fe X2 = mul(X, X), Y2 = mul(Y, Y);
  fe dXdx = 0, dYdx = 0;
  switch (kotter_axis) {
  case 0: /* x=Y^-1 */
    if (!FX)
      return 0;
    dXdx = mul(mul(FY, Y2), inv(FX));
    dYdx = Y2;
    break;
  case 1: /* x=X */
    if (!FY)
      return 0;
    dXdx = 1;
    dYdx = mul(FX, inv(FY));
    break;
  case 2: /* x=X^-1 */
    if (!FY)
      return 0;
    dXdx = X2;
    dYdx = mul(mul(FX, X2), inv(FY));
    break;
  default: /* x=Y */
    if (!FX)
      return 0;
    dXdx = mul(FY, inv(FX));
    dYdx = 1;
    break;
  }
  fe acc = 0;
  for (int a = 0; a <= kotter_amax; ++a)
    for (int b = 0; b < kotter_kappa; ++b) {
      fe c = f[kidx(i, a, b)];
      if (!c)
        continue;
      int I = kotter_zi[b], J = kotter_zj[b];
      if (kotter_axis == 0)
        J -= a;
      else if (kotter_axis == 1)
        I += a;
      else if (kotter_axis == 2)
        I -= a;
      else
        J += a;
      if (I & 1)
        acc ^= mul(c, mul(mono_eval(X, Y, I - 1, J), dXdx));
      if (J & 1)
        acc ^= mul(c, mul(mono_eval(X, Y, I, J - 1), dYdx));
    }
  *out = acc;
  return 1;
}
#endif /* COMMON_FN_kotter_eval_derivative */

#ifdef COMMON_FN_kotter_mu
#undef COMMON_FN_kotter_mu
static fe kotter_mu(const fe *f, int i, int j, int r) {
  fe mu = 0;
  for (int a = 0; a <= kotter_amax; ++a)
    for (int c = 0; c < kotter_kappa; ++c) {
      fe fc = f[kidx(i, a, c)];
      if (!fc)
        continue;
      const KPoly *p = &kotter_C[j][c];
      for (int z = 0; z < p->n; ++z) {
        const KTerm *t = &p->t[z];
        fe s = kotter_syndrome(a + t->a + r, t->b);
        if (s)
          mu ^= mul(fc, mul(t->v, s));
      }
    }
  return mu;
}
#endif /* COMMON_FN_kotter_mu */

#ifdef COMMON_FN_kotter_nf
#undef COMMON_FN_kotter_nf
static int kotter_nf(int p, uint8_t *mark, int *list, int *nout) {
  if (p < 0 || p >= NPT)
    return 0;
  memset(mark, 0, (size_t)NPT);
  mark[p] = 1;
  for (int r = p; r >= 0; --r)
    if (mark[r] && pp_dep[r]) {
      mark[r] = 0;
      int q = pp_q[r];
      if (q < 0 || q >= r)
        return 0;
      mark[q] ^= 1;
      for (int c = 0; c < pp_nlow; ++c) {
        int v = pp_low[(size_t)r * pp_nlow + c];
        if (v < 0 || v >= r)
          return 0;
        mark[v] ^= 1;
      }
    }
  int n = 0;
  for (int r = 0; r < NPT; ++r)
    if (mark[r]) {
      if (pp_dep[r])
        return 0;
      list[n++] = r;
    }
  *nout = n;
  return 1;
}
#endif /* COMMON_FN_kotter_nf */

#ifdef COMMON_FN_kotter_partial_curve
#undef COMMON_FN_kotter_partial_curve
static fe kotter_partial_curve(fe X, fe Y, int dx) {
  fe acc = 0;
  for (int t = 0; t < T; ++t) {
    int e = dx ? TX[t] : TY[t];
    if (e & 1) {
      int I = TX[t] - (dx ? 1 : 0);
      int J = TY[t] - (dx ? 0 : 1);
      acc ^= mul(TC[t], mono_eval(X, Y, I, J));
    }
  }
  return acc;
}
#endif /* COMMON_FN_kotter_partial_curve */

#ifdef COMMON_FN_kotter_prepare_module
#undef COMMON_FN_kotter_prepare_module
static int kotter_prepare_module(int edge, NBas *B) {
  if (!use_poly || !B || edge < 0 || edge >= ne)
    return 0;
  /* Generic one-point Apéry module. Choose the inverse coordinate with
   * larger pole order as x; this keeps the module rank kappa manageable.
   * The curve polynomial is read from TX/TY/TC, not matched to fixed terms. */
  if (ed[edge].len != 1 || (ed[edge].wx == 0 && ed[edge].wy == 0))
    return 0;
  if (abs(ed[edge].wx) > abs(ed[edge].wy))
    kotter_axis = ed[edge].wx < 0 ? 1 : 2;
  else
    kotter_axis = ed[edge].wy > 0 ? 0 : 3;
  kotter_kappa = (kotter_axis == 1 || kotter_axis == 2) ? abs(ed[edge].wx)
                                                        : abs(ed[edge].wy);
  if (kotter_kappa < 1 || kotter_kappa > 128 ||
      B->n <= kotter_kappa) /* EXTENSION_POINT: module-rank cap */
    return 0;
  for (int b = 0; b < kotter_kappa; ++b) {
    int h = 0;
    while (h < B->n && B->rho[h] % kotter_kappa != b)
      ++h;
    if (h == B->n)
      return 0;
    kotter_lam[b] = B->rho[h];
    kotter_zi[b] = B->ei[h];
    kotter_zj[b] = B->ej[h];
  }
  int lmax = 0;
  for (int b = 0; b < kotter_kappa; ++b)
    if (kotter_lam[b] > lmax)
      lmax = kotter_lam[b];
  kotter_maxw = 2 * lmax;
  if (kotter_maxw >= (int)(sizeof(kotter_E) / sizeof(kotter_E[0])) ||
      kotter_maxw > pp_Mx)
    return 0;
  kotter_amax = M_SYND / kotter_kappa + 8;
  if (kotter_amax < kotter_maxw / kotter_kappa + 4)
    kotter_amax = kotter_maxw / kotter_kappa + 4;
  size_t dn = (size_t)(kotter_amax + 1) * kotter_kappa;
  fe *dense = calloc(dn, sizeof(fe));
  uint8_t *mark = malloc((size_t)NPT);
  int *list = malloc((size_t)NPT * sizeof(int));
  if (!dense || !mark || !list) {
    free(dense);
    free(mark);
    free(list);
    return 0;
  }

  /* E[w] converts the canonical Newton monomial of pole order w into the
   * Apéry module basis x^a z_b.  The recursion is triangular in pole order. */
  for (int w = 0; w <= kotter_maxw; ++w) {
    int pcan = pp_rep[w];
    if (pcan < 0)
      continue;
    int b = w % kotter_kappa;
    int a = (w - kotter_lam[b]) / kotter_kappa;
    if (a < 0) {
      free(dense);
      free(mark);
      free(list);
      return 0;
    }
    int I = kotter_zi[b], J = kotter_zj[b];
    if (kotter_axis == 0)
      J -= a;
    else if (kotter_axis == 1)
      I += a;
    else if (kotter_axis == 2)
      I -= a;
    else
      J += a;
    int p = pp_at(I, J), nn = 0;
    if (!kotter_nf(p, mark, list, &nn)) {
      free(dense);
      free(mark);
      free(list);
      return 0;
    }
    memset(dense, 0, dn * sizeof(fe));
    dense[(size_t)a * kotter_kappa + b] = 1;
    int saw_top = 0;
    for (int q = 0; q < nn; ++q) {
      int r = list[q], wr = pp_w[r];
      if (wr == w) {
        if (r != pcan) {
          free(dense);
          free(mark);
          free(list);
          return 0;
        }
        saw_top = 1;
      } else if (wr < w)
        kotter_toggle_poly(dense, &kotter_E[wr]);
      else {
        free(dense);
        free(mark);
        free(list);
        return 0;
      }
    }
    if (!saw_top ||
        !kpoly_from_dense(&kotter_E[w], dense, kotter_amax + 1, kotter_kappa)) {
      free(dense);
      free(mark);
      free(list);
      return 0;
    }
  }

  /* Multiplication table z_j*z_c in the Apéry basis. */
  for (int j = 0; j < kotter_kappa; ++j)
    for (int c = 0; c < kotter_kappa; ++c) {
      int p = pp_at(kotter_zi[j] + kotter_zi[c], kotter_zj[j] + kotter_zj[c]);
      int nn = 0;
      if (!kotter_nf(p, mark, list, &nn)) {
        free(dense);
        free(mark);
        free(list);
        return 0;
      }
      memset(dense, 0, dn * sizeof(fe));
      for (int q = 0; q < nn; ++q)
        kotter_toggle_poly(dense, &kotter_E[pp_w[list[q]]]);
      if (!kpoly_from_dense(&kotter_C[j][c], dense, kotter_amax + 1,
                            kotter_kappa)) {
        free(dense);
        free(mark);
        free(list);
        return 0;
      }
    }
  free(dense);
  free(mark);
  free(list);
  kotter_stride_a = kotter_amax + 1;
  kotter_stride_b = kotter_kappa;
  size_t fn = (size_t)kotter_kappa * kotter_stride_a * kotter_stride_b;
  kotter_f = calloc(fn, sizeof(fe));
  kotter_g = calloc(fn, sizeof(fe));
  if (!kotter_f || !kotter_g)
    return 0;
  for (int i = 0; i < kotter_kappa; ++i)
    kotter_f[kidx(i, 0, i)] = 1;
  kotter_xmul_ready = 1;
  return 1;
}
#endif /* COMMON_FN_kotter_prepare_module */

#ifdef COMMON_FN_kotter_rho
#undef COMMON_FN_kotter_rho
static int kotter_rho(const fe *f, int i) {
  int d = -1;
  for (int a = 0; a <= kotter_amax; ++a)
    for (int b = 0; b < kotter_kappa; ++b)
      if (f[kidx(i, a, b)]) {
        int w = a * kotter_kappa + kotter_lam[b];
        if (w > d)
          d = w;
      }
  return d;
}
#endif /* COMMON_FN_kotter_rho */

#ifdef COMMON_FN_kotter_syndrome
#undef COMMON_FN_kotter_syndrome
static fe kotter_syndrome(int a, int b) {
  if (a < 0)
    return 0;
  int I = kotter_zi[b], J = kotter_zj[b];
  if (kotter_axis == 0)
    J -= a;
  else if (kotter_axis == 1)
    I += a;
  else if (kotter_axis == 2)
    I -= a;
  else
    J += a;
  int p = pp_at(I, J);
  if (p < 0 || pp_w[p] > M_SYND)
    return 0;
  return pp_S[p];
}
#endif /* COMMON_FN_kotter_syndrome */

#ifdef COMMON_FN_kotter_toggle_poly
#undef COMMON_FN_kotter_toggle_poly
static void kotter_toggle_poly(fe *dense, const KPoly *p) {
  for (int i = 0; i < p->n; ++i) {
    const KTerm *t = &p->t[i];
    dense[(size_t)t->a * kotter_kappa + t->b] ^= t->v;
  }
}
#endif /* COMMON_FN_kotter_toggle_poly */

#ifdef COMMON_FN_kpoly_from_dense
#undef COMMON_FN_kpoly_from_dense
static int kpoly_from_dense(KPoly *p, const fe *d, int na, int k) {
  int n = 0;
  for (int a = 0; a < na; ++a)
    for (int b = 0; b < k; ++b)
      n += d[(size_t)a * k + b] != 0;
  p->t = n ? malloc((size_t)n * sizeof(*p->t)) : NULL;
  if (n && !p->t)
    return 0;
  p->n = n;
  int z = 0;
  for (int a = 0; a < na; ++a)
    for (int b = 0; b < k; ++b) {
      fe v = d[(size_t)a * k + b];
      if (v)
        p->t[z++] = (KTerm){a, b, v};
    }
  return 1;
}
#endif /* COMMON_FN_kpoly_from_dense */

#ifdef COMMON_FN_lex
#undef COMMON_FN_lex
MP
lex (MP f)
{
  MP g = { 0 };
  int i, j, k;
  mterm m = { 0 };


  for (i = 0; i < terms (f); i++)
    {
      m = mLT (f);
      f = mdel (f, m);
      g.x[i] = m;
    }

  return g;
}
#endif /* COMMON_FN_lex */

#ifdef COMMON_FN_locator_zeros
#undef COMMON_FN_locator_zeros
static int locator_zeros(const Mon *Amon, int na, const int *c, int *zeros) {
  int nz = 0;
  for (int p = 0; p < npts; ++p) {
    int val = 0;
    for (int a = 0; a < na; ++a)
      if (c[a])
        val ^= gf_mul(c[a], eval_mon(Amon[a], pts[p]));
    if (!val)
      zeros[nz++] = p;
  }
  return nz;
}
#endif /* COMMON_FN_locator_zeros */

#ifdef COMMON_FN_log2_binom
#undef COMMON_FN_log2_binom
static double log2_binom(int n, int t)
{
    double s = 0.0;

    for (int i = 1; i <= t; ++i)
        s += my_log2((double)(n - t + i)) - my_log2((double)i);

    return s;
}
#endif /* COMMON_FN_log2_binom */

#ifdef COMMON_FN_mLT
#undef COMMON_FN_mLT
mterm
mLT (MP f)
{
  int i, j = 0, k, l;
  mterm m = { 0 }, mm;


  for (i = 0; i < terms (f); i++)
    {
      mm = term (f, i);
      k = degterm (mm);
      if (j < K)
	{
	  m = f.x[i];
	}
      else if (j == k)
	{
	  for (l = 0; l < V; l++)
	    if (m.n[l] < f.x[i].n[l])
	      {
		m = f.x[i];
		return m;
	      }

	}
    }

  return m;
}
#endif /* COMMON_FN_mLT */

#ifdef COMMON_FN_make_alt
#undef COMMON_FN_make_alt
static AltCode *make_alt(int m, unsigned poly, int t, int n) {
  GF *F = gf_new(m, poly);
  if (n <= 0)
    n = F->ord;
  if (n > F->ord)
    die("alternant length n=%d exceeds 2^m-1=%d (alpha_i must be nonzero)", n,
        F->ord);
  if (t < 1 || 2 * t >= n)
    die("alternant needs 1 <= t and 2t < n");
  AltCode *A = altc_alloc(F, n, 2 * t);
  fe *perm = malloc(sizeof(fe) * (size_t)F->ord);
  for (int i = 0; i < F->ord; ++i)
    perm[i] = F->exp[i];
  for (int i = F->ord - 1; i > 0; --i) { /* Fisher-Yates */
    int j = (int)(rnd() % (uint64_t)(i + 1));
    fe tmp = perm[i];
    perm[i] = perm[j];
    perm[j] = tmp;
  }
  for (int i = 0; i < n; ++i) {
    A->al[i] = perm[i];
    A->y[i] = grand_nz(F);
  }
  free(perm);
  altc_build(A);
  return A;
}
#endif /* COMMON_FN_make_alt */

#ifdef COMMON_FN_make_bbgs_curve
#undef COMMON_FN_make_bbgs_curve
static int make_bbgs_curve(
    unsigned int q,
    unsigned int a,
    unsigned int b,
    CurveDef *out)
{
    if (!out)
        return 0;

    if (q < 2 || (q & (q - 1)) != 0)
        return 0;

    unsigned int p;

    if (!get_characteristic(q, &p) || p != 2)
        return 0;

    MP mp;

    int n = generate_bbgs_curve(q, a, b, &mp);

    if (n <= 0 || n > BBGS_MAX_TERMS)
        return 0;

    unsigned int c = a + b;
    uint64_t field_size;

    if (!pow_u64(q, c, &field_size))
        return 0;

    if (field_size > MAXQ)
        return 0;

    unsigned int v = (unsigned int)field_size;
    int m = 0;

    while (v > 1 && (v & 1u) == 0) {
        v >>= 1;
        ++m;
    }

    if (v != 1 || m < 1 || m > 8)
        return 0;

    static const unsigned poly_table[9] = {
        0x00, 0x03, 0x07, 0x0B, 0x13,
        0x25, 0x43, 0x89, 0x11D
    };

    for (int i = 0; i < n; ++i) {
        bbgs_buf[i][0] = mp.x[i].n[0];
        bbgs_buf[i][1] = mp.x[i].n[1];
        bbgs_buf[i][2] = mp.x[i].n[2];
        bbgs_buf[i][3] = mp.x[i].a;
    }

    out->name = "bbgs";
    out->m = m;
    out->poly = poly_table[m];
    out->nterms = n;
    out->t = bbgs_buf;

    return 1;
}
#endif /* COMMON_FN_make_bbgs_curve */

#ifdef COMMON_FN_make_bch
#undef COMMON_FN_make_bch
static AltCode *make_bch(int m, unsigned poly, int t, int n, int b) {
  GF *F = gf_new(m, poly);
  if (n <= 0)
    n = F->ord;
  if (n > F->ord)
    die("BCH length n=%d exceeds 2^m-1=%d (use a larger --m)", n, F->ord);
  if (t < 1 || 2 * t >= n)
    die("BCH needs 1 <= t and 2t < n");
  /* n | 2^m-1, n < 2^m-1: cyclic code of length n (beta of order n);
   * otherwise primitive or shortened primitive BCH code */
  fe beta = (n < F->ord && F->ord % n == 0) ? F->exp[F->ord / n] : F->exp[1];
  AltCode *A = altc_alloc(F, n, 2 * t);
  for (int i = 0; i < n; ++i) {
    A->al[i] = gpow(F, beta, i);
    A->y[i] = gpow(F, A->al[i], b);
  }
  altc_build(A);
  return A;
}
#endif /* COMMON_FN_make_bch */

#ifdef COMMON_FN_max_deg
#undef COMMON_FN_max_deg
static int max_deg(void)
{
    return g_w2 ? MK2_MAXW : MK_MAXDEG;
}
#endif /* COMMON_FN_max_deg */

#ifdef COMMON_FN_mdel
#undef COMMON_FN_mdel
MP
mdel (MP f, mterm m)
{
  int i, j, k;

  m = mLT (f);
  for (i = 0; i < terms (f); i++)
    {
      if (m.n[0] == f.x[i].n[0] && m.n[1] == f.x[i].n[1]
	  && m.n[2] == f.x[i].n[1])
	{
	  for (j = 0; j < V; j++)
	    f.x[i].n[j] = 0;
	  f.x[i].a ^= m.a;
	}
    }

  return f;
}
#endif /* COMMON_FN_mdel */

#ifdef COMMON_FN_mdivLT
#undef COMMON_FN_mdivLT
MP
mdivLT (MP f, mterm m)
{
  int i, j, k;
  MP g;
  mterm mm;

  g = f;

  for (i = 0; i < terms (f); i++)
    {
      m = term (f, i);
      if (degterm (mm) >= degterm (m))
	{
	  for (j = 0; j < V; j++)
	    {
	      if (f.x[i].n[j] >= m.n[j])
		{
		  f.x[i].n[j] -= m.n[j];
		}
	      else
		{
		  return g;
		}
	    }
	}
      else
	{
	  return f;
	}
    }
}
#endif /* COMMON_FN_mdivLT */

#ifdef COMMON_FN_mem_check
#undef COMMON_FN_mem_check
static int mem_check(const char*what,double need){ double lim=mem_limit_bytes(); if(need<=lim) return 1;
  fprintf(stderr,"warning: %s needs %.0f MB > memory budget %.0f MB: search cut off\n",what,need/1048576.0,lim/1048576.0); return 0; }
#endif /* COMMON_FN_mem_check */

#ifdef COMMON_FN_mk_basis
#undef COMMON_FN_mk_basis
static int mk_basis(int q,int bound,int *bi,int *bj){ int n=0; for(int j=0;j<q;j++) for(int i=0;q*i+(q+1)*j<=bound;i++){bi[n]=i;bj[n]=j;n++;} return n; }
#endif /* COMMON_FN_mk_basis */

#ifdef COMMON_FN_mon_index
#undef COMMON_FN_mon_index
static int mon_index(const Mon *H, int nh, int a, int b) {
  for (int h = 0; h < nh; ++h)
    if (H[h].a == a && H[h].b == b)
      return h;
  return -1;
}
#endif /* COMMON_FN_mon_index */

#ifdef COMMON_FN_mono_eval
#undef COMMON_FN_mono_eval
static fe mono_eval(fe x, fe y, int i, int j) {
  if (i == 0 && j == 0)
    return 1;
  if ((i != 0 && !x) || (j != 0 && !y))
    return 0;
  long long ex =
      ((long long)i * (x ? glog[x] : 0) + (long long)j * (y ? glog[y] : 0)) %
      FO;
  if (ex < 0)
    ex += FO;
  return gexp[ex];
}
#endif /* COMMON_FN_mono_eval */

#ifdef COMMON_FN_mono_eval_row
#undef COMMON_FN_mono_eval_row
static void mono_eval_row(fe *out, int n, const int *lx, const int *ly, int i,
                          int j) {
  if (i == 0 && j == 0) {
    for (int k = 0; k < n; ++k)
      out[k] = 1;
    return;
  }
  int ie = i % FO, je = j % FO;
  if (ie < 0)
    ie += FO;
  if (je < 0)
    je += FO;
  const uint64_t magic = ((uint64_t)1 << 40) / (uint64_t)FO + 1;
  for (int k = 0; k < n; ++k) {
    int a = lx[k], b = ly[k];
    if ((i != 0 && a < 0) || (j != 0 && b < 0)) {
      out[k] = 0;
      continue;
    }
    uint32_t ex = (uint32_t)(ie * (a < 0 ? 0 : a) + je * (b < 0 ? 0 : b));
    uint32_t q = (uint32_t)(((uint64_t)ex * magic) >> 40);
    out[k] = gexp[ex - q * (uint32_t)FO];
  }
}
#endif /* COMMON_FN_mono_eval_row */

#ifdef COMMON_FN_monomial_value
#undef COMMON_FN_monomial_value
static uint16_t monomial_value(const Basis *f, uint16_t x, uint16_t y)
{
    uint16_t y4 = gf_pow(y, 4);
    uint16_t z = (uint16_t)(gf_pow(x, 5) ^ y4);             /* x^5 + y^4   */
    uint16_t w = (uint16_t)(gf_mul(x, y4) ^ gf_pow(z, 4));  /* x y^4 + z^4 */
    uint16_t v = gf_pow(x, (unsigned)f->a);

    v = gf_mul(v, gf_pow(y, (unsigned)f->b));
    v = gf_mul(v, gf_pow(z, (unsigned)f->c));
    v = gf_mul(v, gf_pow(w, (unsigned)f->d));
    return v;
}
#endif /* COMMON_FN_monomial_value */

#ifdef COMMON_FN_monval
#undef COMMON_FN_monval
static inline fe monval(int lx,int ly,int i,int j){ long long e=((long long)i*lx+(long long)j*ly)%FO; if(e<0) e+=FO; return gexp[e]; }
#endif /* COMMON_FN_monval */

#ifdef COMMON_FN_more
#undef COMMON_FN_more
int
more (int a, int b)
{
  int i, j, k;

  printf ("in more\n");
  if (b >= I - 1)
    {
      return S[a][b] ^ S[a][b - I + 2];
    }
  else
    {
      printf ("%d %d\n", S[a][b + I - 1], S[a][b + 1]);
      return S[a][b + I - 1] ^ S[a][b + 1];
    }

}
#endif /* COMMON_FN_more */

#ifdef COMMON_FN_mterml
#undef COMMON_FN_mterml
MP
mterml (MP f, mterm m)
{
  int i, j, k;

  for (i = 0; i < terms (f); i++)
    {
      for (j = 0; j < V; j++)
	f.x[i].n[j] += m.n[j];
      f.x[i].a = gf[mlt (fg[f.x[i].a], fg[m.a])];
    }

  return f;
}
#endif /* COMMON_FN_mterml */

#ifdef COMMON_FN_mtermul
#undef COMMON_FN_mtermul
MP
mtermul (MP f, mterm o)
{
  int i, j, k;

  for (i = 0; i < terms (f); i++)
    {
      for (j = 0; j < V; j++)
	f.x[i].n[j] += o.n[j];
      f.x[i].a = gf[mlt (fg[f.x[i].a], fg[o.a])];
    }

  return f;
}
#endif /* COMMON_FN_mtermul */

#ifdef COMMON_FN_my_log2
#undef COMMON_FN_my_log2
static double my_log2(double x)
{
    /* x > 0。libm を使わない簡易版 */
    int e = 0;

    while (x >= 2.0) { x /= 2.0; ++e; }
    while (x < 1.0)  { x *= 2.0; --e; }

    double y = (x - 1.0) / (x + 1.0);
    double y2 = y * y;
    double term = y;
    double sum = 0.0;

    for (int k = 1; k < 60; k += 2) {
        sum += term / k;
        term *= y2;
    }

    return (double)e + 2.0 * sum / 0.69314718055994530942;
}
#endif /* COMMON_FN_my_log2 */

#ifdef COMMON_FN_nb_fdiv
#undef COMMON_FN_nb_fdiv
static long nb_fdiv(long a, long b) { /* floor(a/b), b > 0 */
  long q = a / b;
  if ((a % b) && (a < 0))
    --q;
  return q;
}
#endif /* COMMON_FN_nb_fdiv */

#ifdef COMMON_FN_nb_upto
#undef COMMON_FN_nb_upto
static int nb_upto(int R)
{
    int n = 0;
    for (int i = 0; i < nbasis; ++i)
        if (basis[i].rho <= R)
            ++n;
    return n;
}
#endif /* COMMON_FN_nb_upto */

#ifdef COMMON_FN_newton_basis
#undef COMMON_FN_newton_basis
static int newton_basis(int e, int Mx, NBas *out) {
  if (ed[e].len != 1)
    return -1; /* a single place exists only on a primitive edge */
  long ca[MAXEDGE + 1], cb[MAXEDGE + 1], ck[MAXEDGE + 1];
  int nc = 0;
  for (int k = 0; k < ne; ++k)
    if (k != e) {
      ca[nc] = ed[k].wx;
      cb[nc] = ed[k].wy;
      ck[nc] = 0;
      nc++;
    }
  ca[nc] = ed[e].wx; /* pole order -w_e.(i,j) <= M  <=>  w_e.(i,j) + M >= 0 */
  cb[nc] = ed[e].wy;
  ck[nc] = Mx;
  nc++;
  int *ri = malloc(sizeof(int) * (Mx + 1)),
      *rj = malloc(sizeof(int) * (Mx + 1));
  char *have = calloc(Mx + 1, 1);
  int bad = 0;
  for (int dir = 0; dir < 2 && !bad; ++dir)
    for (int i = dir ? -1 : 0;; i += dir ? -1 : 1) {
      if (i > (1 << 20) || i < -(1 << 20)) {
        bad = 1;
        break;
      }
      long jl = -(1L << 40), jh = (1L << 40);
      double rl = -1e18, rh = 1e18;
      int empty = 0;
      for (int c = 0; c < nc && !empty; ++c) {
        long v = ca[c] * i + ck[c];
        if (cb[c] == 0) {
          if (v < 0)
            empty = 1;
        } else if (cb[c] > 0) {
          long l = -nb_fdiv(v, cb[c]);
          if (l > jl)
            jl = l;
          double r = -(double)v / (double)cb[c];
          if (r > rl)
            rl = r;
        } else {
          long h = nb_fdiv(v, -cb[c]);
          if (h < jh)
            jh = h;
          double r = (double)v / (double)(-cb[c]);
          if (r < rh)
            rh = r;
        }
      }
      if (empty || rl > rh + 1e-9)
        break; /* convex region: slices are contiguous in i */
      for (long j = jl; j <= jh; ++j) {
        int w = -(int)(ed[e].wx * (long)i + ed[e].wy * j);
        if (w < 0 || w > Mx) {
          bad = 1;
          break;
        }
        int neg = (i < 0 || j < 0);
        if (!have[w]) {
          have[w] = 1;
          ri[w] = i;
          rj[w] = (int)j;
        } else if (neg == 0 && (ri[w] < 0 || rj[w] < 0)) {
          ri[w] = i; /* prefer a representative without negative exponents */
          rj[w] = (int)j;
        }
      }
      if (bad)
        break;
    }
  int cnt = 0;
  for (int w = 0; w <= Mx; ++w)
    cnt += have[w];
  int ok =
      !bad && have[0] && ri[0] == 0 && rj[0] == 0 && cnt == Mx + 1 - genus_g;
  int laurent = 0;
  if (ok)
    for (int w = 0; w <= Mx; ++w)
      if (have[w] && (ri[w] < 0 || rj[w] < 0))
        laurent = 1;
  if (ok && laurent) {
    /* negative exponents need: the only point of the model on x=0 or y=0 is
     * the origin, i.e. F(0,y) and F(x,0) are single monomials */
    int tx0 = 0, ty0 = 0;
    for (int t = 0; t < T; ++t) {
      tx0 += (TX[t] == 0);
      ty0 += (TY[t] == 0);
    }
    if (tx0 > 1 || ty0 > 1)
      ok = 0;
  }
  if (ok) {
    out->n = cnt;
    out->laurent = laurent;
    out->rho = malloc(sizeof(int) * cnt);
    out->ei = malloc(sizeof(int) * cnt);
    out->ej = malloc(sizeof(int) * cnt);
    int k = 0;
    for (int w = 0; w <= Mx; ++w)
      if (have[w]) {
        out->rho[k] = w;
        out->ei[k] = ri[w];
        out->ej[k] = rj[w];
        k++;
      }
  }
  free(ri);
  free(rj);
  free(have);
  return ok ? 0 : -1;
}
#endif /* COMMON_FN_newton_basis */

#ifdef COMMON_FN_noize_decode
#undef COMMON_FN_noize_decode
int noize_decode(int argc, char **argv, const uint16_t *received,
                     size_t received_len, size_t *error_positions,
                     uint16_t *error_values, size_t output_capacity,
                     size_t *error_count) {
  if (!argv || argc < 1 || !received || !error_count ||
      (output_capacity && (!error_positions || !error_values)))
    return -1;
  *error_count = 0;
  api_received = (const fe *)received;
  api_received_len = received_len;
  api_error_positions = error_positions;
  api_error_values = (fe *)error_values;
  api_output_capacity = output_capacity;
  api_error_count = error_count;
  api_mode = 1;
  api_completed = 0;
  api_owned_received = NULL;
  api_position_map = NULL;
  int rc = noize_run(argc, argv);
  free(api_owned_received);
  free(api_position_map);
  api_owned_received = NULL;
  api_position_map = NULL;
  api_mode = 0;
  api_received = NULL;
  api_error_positions = NULL;
  api_error_values = NULL;
  api_error_count = NULL;
  if (rc != 0)
    return rc;
  return api_completed ? 0 : -10;
}
#endif /* COMMON_FN_noize_decode */

#ifdef COMMON_FN_nullspace_gf
#undef COMMON_FN_nullspace_gf
static int nullspace_gf(fe *A, int E, int K, fe **out) {
  int *pc = malloc(sizeof(int) * (K + 1));
  int rk = 0;
  int *lr = malloc(sizeof(int) * K);
  fe *tmp = malloc(sizeof(fe) * K);
  for (int c = 0; c < K && rk < E; ++c) {
    int p = rk;
    while (p < E && !A[(size_t)p * K + c])
      p++;
    if (p == E)
      continue;
    if (p != rk) {
      memcpy(tmp, A + (size_t)p * K, K * sizeof(fe));
      memcpy(A + (size_t)p * K, A + (size_t)rk * K, K * sizeof(fe));
      memcpy(A + (size_t)rk * K, tmp, K * sizeof(fe));
    }
    fe *R = A + (size_t)rk * K;
    fe iv = inv(R[c]);
    for (int col = c; col < K; ++col)
      R[col] = mul(R[col], iv);
    for (int col = c; col < K; ++col)
      lr[col] = R[col] ? glog[R[col]] : -1;
#pragma omp parallel for schedule(static)
    for (int ii = rk + 1; ii < E; ++ii) {
      fe *Dr = A + (size_t)ii * K;
      fe f = Dr[c];
      if (!f)
        continue;
      int lf = glog[f];
      for (int col = c; col < K; ++col) {
        int x = lr[col];
        if (x >= 0)
          Dr[col] ^= gexp[lf + x];
      }
    }
    pc[rk++] = c;
  }
  char *isp = calloc(K, 1);
  for (int i = 0; i < rk; ++i)
    isp[pc[i]] = 1;
  int dim = K - rk;
  fe *B = calloc((size_t)(dim ? dim : 1) * K, sizeof(fe));
  int bi = 0;
  for (int f = 0; f < K; ++f) {
    if (isp[f])
      continue;
    fe *x = B + (size_t)bi * K;
    x[f] = 1;
    for (int i = rk - 1; i >= 0; --i) {
      int c = pc[i];
      const fe *R = A + (size_t)i * K;
      fe s = 0;
      for (int col = c + 1; col < K; ++col)
        if (R[col] && x[col])
          s ^= mul(R[col], x[col]);
      x[c] = s;
    }
    bi++;
  }
  free(pc);
  free(lr);
  free(tmp);
  free(isp);
  *out = B;
  return dim;
}
#endif /* COMMON_FN_nullspace_gf */

#ifdef COMMON_FN_obase
#undef COMMON_FN_obase
mterm
obase (int a, int b)
{
  int i, j, k;
  mterm c = { 0 };

  c.n[0] = a;
  c.n[1] = b;


  return c;
}
#endif /* COMMON_FN_obase */

#ifdef COMMON_FN_oinv
#undef COMMON_FN_oinv
unsigned short
oinv (unsigned short a)
{
  int i;


  for (i = 0; i < N; i++)
    {
      if (gf[mlt (fg[a], i)] == 1)
	return (unsigned short) i;
    }

}
#endif /* COMMON_FN_oinv */

#ifdef COMMON_FN_otrace
#undef COMMON_FN_otrace
unsigned short
otrace (mterm a, int i, int j, int k)
{
  unsigned short u;

  if (i == 0 && j == 0)
    return 0;

  u =
    mlt (mlt (mltn (a.n[0], i), mltn (a.n[1], j)),
	 mlt (mltn (a.n[2], k), a.a));

  return gf[u];
}
#endif /* COMMON_FN_otrace */

#ifdef COMMON_FN_packed_log_bytes
#undef COMMON_FN_packed_log_bytes
static inline size_t packed_log_bytes(size_t n) { return n * sizeof(uint16_t); }
#endif /* COMMON_FN_packed_log_bytes */

#ifdef COMMON_FN_packed_log_get
#undef COMMON_FN_packed_log_get
static inline uint16_t packed_log_get(const uint8_t *p, size_t i) {
  return ((const uint16_t *)p)[i];
}
#endif /* COMMON_FN_packed_log_get */

#ifdef COMMON_FN_packed_log_set
#undef COMMON_FN_packed_log_set
static inline void packed_log_set(uint8_t *p, size_t i, uint16_t v) {
  ((uint16_t *)p)[i] = v;
}
#endif /* COMMON_FN_packed_log_set */

#ifdef COMMON_FN_param
#undef COMMON_FN_param
void
param (int n, int g)
{
  int i, j, h, ij, t, delta, ips;

  //  g=6;
  j = I - 2;
  //  ij=k+g-1;
  //  ij=1;
  //  exit(1);
  //    n-=4;
  printf ("n=%d ", n);
  printf ("k=%d\n", U);
  printf ("d=%d\n", U - g + 1);
  printf ("t=%d~%d\n", (U - g) / 2);

  delta = 1;
  ips = 0;
  while (delta * I < Q * Q * Q)
    {
      for (ips = 0; ips < I; ips++)
	{
	  if (U + ((I * (I - 1)) / 2) == delta * I + ips)
	    printf ("ips=%d delta=%d\n", ips, delta);
	}
      delta++;

    }

}
#endif /* COMMON_FN_param */

#ifdef COMMON_FN_parse_list
#undef COMMON_FN_parse_list
static int parse_list(const char *str, int *out, int maxn)
{
    int n = 0;
    const char *p = str;
    while (*p) {
        char *end;
        long v = strtol(p, &end, 10);
        if (end == p) return -1;
        if (n >= maxn) return -1;
        out[n++] = (int)v;
        p = end;
        if (*p == ',') p++;
        else if (*p) return -1;
    }
    return n;
}
#endif /* COMMON_FN_parse_list */

#ifdef COMMON_FN_parse_uint
#undef COMMON_FN_parse_uint
static int parse_uint(
    const char *s,
    unsigned int *v)
{
    char *e = NULL;

    if (!s[0] || s[0] == '-')
        return 0;

    errno = 0;

    unsigned long x = strtoul(s, &e, 10);

    if (errno == ERANGE || !e || *e ||
        x > UINT_MAX)
        return 0;

    *v = (unsigned int)x;

    return 1;
}
#endif /* COMMON_FN_parse_uint */

#ifdef COMMON_FN_pderiv
#undef COMMON_FN_pderiv
static void pderiv(const Poly *a, Poly *r) { /* characteristic 2 */
  r->deg = a->deg - 1;
  for (int i = 0; i <= r->deg; ++i)
    r->c[i] = (i % 2 == 0) ? a->c[i + 1] : 0;
  ptrim(r);
}
#endif /* COMMON_FN_pderiv */

#ifdef COMMON_FN_pdiv_exact
#undef COMMON_FN_pdiv_exact
static Poly pdiv_exact(const Poly *a, const Poly *b) /* assumes b | a */
{
  Poly r = *a, q;
  memset(&q, 0, sizeof q);
  q.deg = a->deg - b->deg;
  fe ib = inv(b->c[b->deg]);
  for (int i = q.deg; i >= 0; --i) {
    fe f = mul(r.c[i + b->deg], ib);
    q.c[i] = f;
    for (int j = 0; j <= b->deg; ++j)
      r.c[i + j] ^= mul(f, b->c[j]);
  }
  return q;
}
#endif /* COMMON_FN_pdiv_exact */

#ifdef COMMON_FN_pdivides
#undef COMMON_FN_pdivides
static int pdivides(const Poly *b, const Poly *a) {
  Poly r = *a;
  if (a->deg < b->deg)
    return 0;
  pmod(&r, b);
  for (int i = 0; i <= r.deg; ++i)
    if (r.c[i])
      return 0;
  return 1;
}
#endif /* COMMON_FN_pdivides */

#ifdef COMMON_FN_pdivmod
#undef COMMON_FN_pdivmod
static void pdivmod(const GF *F, const Poly *a, const Poly *b, Poly *q,
                    Poly *r) {
  if (r != a)
    pcopy(r, a);
  if (q) {
    q->deg = a->deg >= b->deg ? a->deg - b->deg : -1;
    if (q->deg >= 0)
      memset(q->c, 0, sizeof(fe) * (size_t)(q->deg + 1));
  }
  fe ib = ginv(F, b->c[b->deg]);
  while (r->deg >= b->deg) {
    fe f = gmul(F, r->c[r->deg], ib);
    int sh = r->deg - b->deg;
    if (q)
      q->c[sh] = f;
    for (int i = 0; i <= b->deg; ++i)
      r->c[i + sh] ^= gmul(F, f, b->c[i]);
    ptrim(r);
  }
}
#endif /* COMMON_FN_pdivmod */

#ifdef COMMON_FN_pe
#undef COMMON_FN_pe
static void pe(GF x)
{
    if (!x) printf("0");
    else printf("g^%d", LOGT[x]);
}
#endif /* COMMON_FN_pe */

#ifdef COMMON_FN_pgcd
#undef COMMON_FN_pgcd
static void pgcd(const GF *F, const Poly *a, const Poly *b, Poly *g) {
  Poly x, y, r;
  pcopy(&x, a);
  pcopy(&y, b);
  while (y.deg >= 0) {
    pdivmod(F, &x, &y, NULL, &r);
    pcopy(&x, &y);
    pcopy(&y, &r);
  }
  pcopy(g, &x);
}
#endif /* COMMON_FN_pgcd */

#ifdef COMMON_FN_pick
#undef COMMON_FN_pick
static void pick(int n, int cnt, int *dst, const uint8_t *excl) {
  int avail = n;
  if (excl)
    for (int i = 0; i < n; ++i)
      avail -= excl[i] != 0;
  if (cnt > avail)
    die("cannot place %d distinct positions among %d available", cnt, avail);
  for (int e = 0; e < cnt; ++e) {
    int p, dup;
    do {
      p = (int)(rnd() % (uint64_t)n);
      dup = excl && excl[p];
      for (int k = 0; k < e; ++k)
        if (dst[k] == p)
          dup = 1;
    } while (dup);
    dst[e] = p;
  }
}
#endif /* COMMON_FN_pick */

#ifdef COMMON_FN_pirreducible
#undef COMMON_FN_pirreducible
static int pirreducible(const GF *F, const Poly *g) {
  Poly P, x, d, t;
  x.deg = 1;
  x.c[0] = 0;
  x.c[1] = 1;
  if (g->deg == 1)
    return 1;
  pdivmod(F, &x, g, NULL, &P);
  for (int i = 1; i <= g->deg / 2; ++i) {
    for (int s = 0; s < F->m; ++s) { /* P <- P^(2^m) = P^Q */
      psqr_mod(F, &P, g, &t);
      pcopy(&P, &t);
    }
    padd(&P, &x, &d);
    if (d.deg < 0)
      return 0;
    pgcd(F, g, &d, &t);
    if (t.deg > 0)
      return 0;
  }
  return 1;
}
#endif /* COMMON_FN_pirreducible */

#ifdef COMMON_FN_place_series
#undef COMMON_FN_place_series
static void place_series(const Place *P, int ehi, int J, PSer *S) {
  k_setup(P);
  int c[4] = {0, P->wx * (dx_deg - 1), P->wy * J,
              P->wx * (dx_deg - 1) + P->wy * J};
  int vmin = c[0];
  for (int i = 1; i < 4; i++)
    if (c[i] < vmin)
      vmin = c[i];
  int rc[4] = {0, -P->b * (dx_deg - 1), P->a * J,
               -P->b * (dx_deg - 1) + P->a * J};
  int rmin = rc[0], rmax = rc[0];
  for (int i = 1; i < 4; i++) {
    if (rc[i] < rmin)
      rmin = rc[i];
    if (rc[i] > rmax)
      rmax = rc[i];
  }
  S->vmin = vmin;
  S->rmin = rmin;
  S->rmax = rmax;
  int N = ehi - vmin + 1;
  S->N = N > 0 ? N : 0;
  S->pw = NULL;
  if (N <= 0)
    return;
  size_t sz = (size_t)N * KD;
  fe *sg = compute_sigma(P, N), *si = malloc(sz * sizeof(fe));
  s_inv(sg, si, N);
  int R = rmax - rmin + 1;
  S->pw = calloc((size_t)R * sz, sizeof(fe));
  fe *z = S->pw + (size_t)(0 - rmin) * sz;
  z[0] = 1;
  for (int r = 1; r <= rmax; r++)
    s_mul(S->pw + (size_t)(r - 1 - rmin) * sz, sg,
          S->pw + (size_t)(r - rmin) * sz, N);
  for (int r = -1; r >= rmin; r--)
    s_mul(S->pw + (size_t)(r + 1 - rmin) * sz, si,
          S->pw + (size_t)(r - rmin) * sz, N);
  free(sg);
  free(si);
}
#endif /* COMMON_FN_place_series */

#ifdef COMMON_FN_plane_decoding_radius
#undef COMMON_FN_plane_decoding_radius
static int plane_decoding_radius(int syndrome_order)
{
    if (plane_tau_override>=0) return plane_tau_override;
    return (syndrome_order-3*plane_genus+1)/2;
}
#endif /* COMMON_FN_plane_decoding_radius */

#ifdef COMMON_FN_plane_enumerate
#undef COMMON_FN_plane_enumerate
static int plane_enumerate(int print_points)
{
    if (FIELD_M>10) {
        fprintf(stderr,"plane-polynomial enumeration is limited to m<=10 (quadratic point scan).\n");
        return -1;
    }
    npts=0;
    if (print_points) puts("# Affine points (x,y):");
    for (uint32_t x=0; x<FIELD_SIZE; ++x)
        for (uint32_t y=0; y<FIELD_SIZE; ++y)
            if (plane_eval_poly((uint16_t)x,(uint16_t)y)==0) {
                if (npts>=MAX_POINTS) { fprintf(stderr,"point capacity exceeded\n"); return -1; }
                pts[npts].x=(uint16_t)x; pts[npts].y=(uint16_t)y;
                if (print_points) printf("%u,%u\n",x,y);
                ++npts;
            }
    if (!npts) { fprintf(stderr,"the equation has no affine rational points\n"); return -1; }
    return 0;
}
#endif /* COMMON_FN_plane_enumerate */

#ifdef COMMON_FN_plane_eval_basis
#undef COMMON_FN_plane_eval_basis
static uint16_t plane_eval_basis(const void *data,const Point *p)
{
    const PlaneBasisTerm *t=data;
    return gf_mul(gf_pow(p->x,t->a),gf_pow(p->y,t->b));
}
#endif /* COMMON_FN_plane_eval_basis */

#ifdef COMMON_FN_plane_eval_poly
#undef COMMON_FN_plane_eval_poly
static uint16_t plane_eval_poly(uint16_t x, uint16_t y)
{
    uint16_t v = 0;
    for (int i=0; i<plane_nterms; ++i) {
        const PlaneTerm *t=&plane_terms[i];
        uint16_t z=gf_mul(t->c, gf_pow(x,t->ax));
        z=gf_mul(z,gf_pow(y,t->ay));
        v ^= z;
    }
    return v;
}
#endif /* COMMON_FN_plane_eval_poly */

#ifdef COMMON_FN_plane_make_basis_term
#undef COMMON_FN_plane_make_basis_term
static int plane_make_basis_term(int rho, void **term_data)
{
    for (unsigned b=0; b<plane_dy; ++b) {
        if (rho < (int)(b*plane_wy)) continue;
        unsigned rem=(unsigned)rho-b*plane_wy;
        if (rem%plane_wx==0) {
            PlaneBasisTerm *t=malloc(sizeof(*t));
            if (!t) return -1;
            t->a=rem/plane_wx; t->b=b; *term_data=t; return 1;
        }
    }
    return 0;
}
#endif /* COMMON_FN_plane_make_basis_term */

#ifdef COMMON_FN_plane_print_basis
#undef COMMON_FN_plane_print_basis
static void plane_print_basis(const void *data)
{
    const PlaneBasisTerm *t=data;
    if (!t->a && !t->b) { printf("1"); return; }
    if (t->a) printf("x^%u",t->a);
    if (t->a && t->b) printf("*");
    if (t->b) printf("y^%u",t->b);
}
#endif /* COMMON_FN_plane_print_basis */

#ifdef COMMON_FN_plane_print_point
#undef COMMON_FN_plane_print_point
static void plane_print_point(const Point *p) { printf("(%u,%u)",p->x,p->y); }
#endif /* COMMON_FN_plane_print_point */

#ifdef COMMON_FN_pmod
#undef COMMON_FN_pmod
static void pmod(Poly *a, const Poly *b) /* a mod b, b monic or not */
{
  fe ib = inv(b->c[b->deg]);
  while (a->deg >= b->deg && !(a->deg == 0 && a->c[0] == 0)) {
    fe f = mul(a->c[a->deg], ib);
    int sh = a->deg - b->deg;
    for (int i = 0; i <= b->deg; ++i)
      a->c[i + sh] ^= mul(f, b->c[i]);
    a->c[a->deg] = 0;
    if (a->deg == 0)
      break;
    a->deg--;
    ptrim(a);
    if (a->deg < b->deg)
      break;
  }
}
#endif /* COMMON_FN_pmod */

#ifdef COMMON_FN_pmonic
#undef COMMON_FN_pmonic
static Poly pmonic(Poly p) {
  fe i = inv(p.c[p.deg]);
  for (int k = 0; k <= p.deg; ++k)
    p.c[k] = mul(p.c[k], i);
  return p;
}
#endif /* COMMON_FN_pmonic */

#ifdef COMMON_FN_poly_ext_known
#undef COMMON_FN_poly_ext_known
static fe poly_ext_known(const fe *f, int b, int m, int n, fe *an) {
  int r = pp_rep[m], ri = pp_i[r], rj = pp_j[r];
  fe known = 0, a = 0;
  for (int p = 0; p < pp_upto[b]; ++p)
    if (f[p]) {
      int t = pp_shift(p, ri, rj);
      if (pp_w[t] < n)
        known ^= mul(f[p], pp_S[t]);
      else {
        a ^= mul(f[p], pp_lam[t]);
        known ^= mul(f[p], pp_K[t]);
      }
    }
  *an = a;
  return known;
}
#endif /* COMMON_FN_poly_ext_known */

#ifdef COMMON_FN_poly_ext_known_sparse
#undef COMMON_FN_poly_ext_known_sparse
static fe poly_ext_known_sparse(int g, int m, int n, fe *an) {
  int r = pp_rep[m], ri = pp_i[r], rj = pp_j[r];
  fe known = 0, a = 0;
  for (int z = 0; z < frv_support_n[g]; ++z) {
    int p = frv_support_idx[g][z];
    fe c = frv_support_val[g][z];
    int t = pp_shift(p, ri, rj);
    if (pp_w[t] < n)
      known ^= mul(c, pp_S[t]);
    else {
      a ^= mul(c, pp_lam[t]);
      known ^= mul(c, pp_K[t]);
    }
  }
  *an = a;
  return known;
}
#endif /* COMMON_FN_poly_ext_known_sparse */

#ifdef COMMON_FN_poly_finalize
#undef COMMON_FN_poly_finalize
static void poly_finalize(int n, fe x) {
  for (int p = pp_ws[n]; p < pp_we[n]; ++p)
    pp_S[p] = (fe)(mul(pp_lam[p], x) ^ pp_K[p]);
}
#endif /* COMMON_FN_poly_finalize */

#ifdef COMMON_FN_poly_nonzero
#undef COMMON_FN_poly_nonzero
static int poly_nonzero(const fe *f, int b, int k) {
  fe acc = 0;
  for (int p = 0; p < pp_upto[b]; ++p)
    if (f[p])
      acc ^= mul(f[p], mono_eval(PXv[k], PYv[k], pp_i[p], pp_j[p]));
  return acc != 0;
}
#endif /* COMMON_FN_poly_nonzero */

#ifdef COMMON_FN_poly_nonzero_sparse
#undef COMMON_FN_poly_nonzero_sparse
static int poly_nonzero_sparse(int g, int k) {
  fe acc = 0;
  for (int z = 0; z < frv_support_n[g]; ++z) {
    int p = frv_support_idx[g][z];
    acc ^= mul(frv_support_val[g][z],
               mono_eval(PXv[k], PYv[k], pp_i[p], pp_j[p]));
  }
  return acc != 0;
}
#endif /* COMMON_FN_poly_nonzero_sparse */

#ifdef COMMON_FN_poly_prepare
#undef COMMON_FN_poly_prepare
static void poly_prepare(int n) {
  for (int p = pp_ws[n]; p < pp_we[n]; ++p) {
    if (!pp_dep[p]) {
      pp_lam[p] = 1;
      pp_K[p] = 0;
    } else {
      int q = pp_q[p];
      fe k = pp_K[q];
      for (int c = 0; c < pp_nlow; ++c)
        k ^= pp_S[pp_low[p * pp_nlow + c]];
      pp_lam[p] = pp_lam[q];
      pp_K[p] = k;
    }
  }
}
#endif /* COMMON_FN_poly_prepare */

#ifdef COMMON_FN_poly_selfcheck
#undef COMMON_FN_poly_selfcheck
static int poly_selfcheck(void) {
  int bad = 0, tested = 0;
  for (int p = 0; p < NPT; ++p)
    if (pp_dep[p] && pp_w[p] <= M_SYND) {
      fe v = pp_S[pp_q[p]];
      for (int c = 0; c < pp_nlow; ++c)
        v ^= pp_S[pp_low[p * pp_nlow + c]];
      tested++;
      if (v != pp_S[p])
        bad++;
    }
  (void)tested;
  return bad;
}
#endif /* COMMON_FN_poly_selfcheck */

#ifdef COMMON_FN_poly_setup_impl
#undef COMMON_FN_poly_setup_impl
static int poly_setup_impl(int e, int Mx, NBas *B) {
  /* 1. all lattice points of the cone */
  long ca[MAXEDGE + 1], cb[MAXEDGE + 1], ck[MAXEDGE + 1];
  int nc = 0;
  for (int k = 0; k < ne; ++k)
    if (k != e) {
      ca[nc] = ed[k].wx;
      cb[nc] = ed[k].wy;
      ck[nc] = 0;
      nc++;
    }
  ca[nc] = ed[e].wx;
  cb[nc] = ed[e].wy;
  ck[nc] = Mx;
  nc++;
  size_t cap = 1 << 14, n0 = 0;
  PPt *P = malloc(cap * sizeof *P);
  int bad = 0;
  if (hermitian_q > 0 || poly_force_regular) {
    /*
     * Hermitian affine coordinate ring:
     *   y^q + y + x^(q+1) = 0.
     * Its regular one-point monomials are x^i y^j (i >= 0, j >= 0),
     * and y^q is reduced by y^q = y + x^(q+1).  The generic toric cone
     * also contains Laurent monomials (for example x^i/y), which are not
     * regular on the affine curve.  Enumerate the actual polynomial
     * semigroup instead of that larger toric cone.
     */
    int wx = hermitian_q, wy = hermitian_q + 1;
    if (poly_force_regular)
      single_inf_weights(e, &wx, &wy);
    for (int i = 0; i <= Mx / wx; ++i) {
      int jmax = (Mx - wx * i) / wy;
      for (int j = 0; j <= jmax; ++j) {
        if (n0 == cap) {
          cap *= 2;
          PPt *tmp = realloc(P, cap * sizeof *P);
          if (!tmp) {
            free(P);
            return -1;
          }
          P = tmp;
        }
        P[n0].i = i;
        P[n0].j = j;
        P[n0].w = wx * i + wy * j;
        P[n0].depth = 0;
        ++n0;
      }
    }
  } else {
    for (int dir = 0; dir < 2 && !bad; ++dir)
      for (int i = dir ? -1 : 0;; i += dir ? -1 : 1) {
        if (i > (1 << 20) || i < -(1 << 20)) {
          bad = 1;
          break;
        }
        long jl = -(1L << 40), jh = (1L << 40);
        double rl = -1e18, rh = 1e18;
        int empty = 0;
        for (int c = 0; c < nc && !empty; ++c) {
          long v = ca[c] * i + ck[c];
          if (cb[c] == 0) {
            if (v < 0)
              empty = 1;
          } else if (cb[c] > 0) {
            long l = -nb_fdiv(v, cb[c]);
            if (l > jl)
              jl = l;
            double r = -(double)v / (double)cb[c];
            if (r > rl)
              rl = r;
          } else {
            long h = nb_fdiv(v, -cb[c]);
            if (h < jh)
              jh = h;
            double r = (double)v / (double)(-cb[c]);
            if (r < rh)
              rh = r;
          }
        }
        if (empty || rl > rh + 1e-9)
          break;
        for (long j = jl; j <= jh; ++j) {
          int w = -(int)(ed[e].wx * (long)i + ed[e].wy * j);
          if (w < 0 || w > Mx) {
            bad = 1;
            break;
          }
          if (n0 == cap) {
            cap *= 2;
            PPt *tmp = realloc(P, cap * sizeof *P);
            if (!tmp) {
              free(P);
              return -1;
            }
            P = tmp;
          }
          P[n0].i = i;
          P[n0].j = (int)j;
          P[n0].w = w;
          P[n0].depth = 0;
          n0++;
        }
        if (bad)
          break;
      }
  }
  if (bad || n0 == 0) {
    free(P);
    return -1;
  }
  /* 2. the two terms of F on the pole edge */
  long vmin = 1L << 40;
  for (int s = 0; s < T; ++s) {
    long v = ed[e].wx * (long)TX[s] + ed[e].wy * (long)TY[s];
    if (v < vmin)
      vmin = v;
  }
  int tA = -1, tB = -1;
  for (int s = 0; s < T; ++s)
    if (ed[e].wx * (long)TX[s] + ed[e].wy * (long)TY[s] == vmin) {
      if (tA < 0)
        tA = s;
      else if (tB < 0)
        tB = s;
      else
        tA = -2;
    }
  if (tA < 0 || tB < 0 || T > MAXTERM) {
    free(P);
    return -1;
  }
  const int dx = TX[tB] - TX[tA], dy = TY[tB] - TY[tA];
  /* 3. box index (unsorted) */
  int imin = 1 << 30, imax = -(1 << 30), jmin = 1 << 30, jmax = -(1 << 30);
  for (size_t p = 0; p < n0; ++p) {
    if (P[p].i < imin)
      imin = P[p].i;
    if (P[p].i > imax)
      imax = P[p].i;
    if (P[p].j < jmin)
      jmin = P[p].j;
    if (P[p].j > jmax)
      jmax = P[p].j;
  }
  pp_bi0 = imin;
  pp_bj0 = jmin;
  pp_bw = imax - imin + 1;
  pp_bh = jmax - jmin + 1;
  if ((double)pp_bw * pp_bh > 2e8) {
    free(P);
    return -1;
  }
  pp_box = malloc(sizeof(int) * (size_t)pp_bw * pp_bh);
  for (size_t x = 0; x < (size_t)pp_bw * pp_bh; ++x)
    pp_box[x] = -1;
  for (size_t p = 0; p < n0; ++p)
    pp_box[(size_t)(P[p].i - imin) * pp_bh + (P[p].j - jmin)] = (int)p;
  /* 4. dependent points and chain depth */
  char *dep = calloc(n0, 1);
  int *nb = malloc(sizeof(int) * n0);
  for (size_t p = 0; p < n0; ++p) {
    int hi = P[p].i - TX[tA], hj = P[p].j - TY[tA], ok = 1;
    for (int s = 0; s < T && ok; ++s)
      if (pp_at(hi + TX[s], hj + TY[s]) < 0)
        ok = 0;
    dep[p] = ok;
    nb[p] = ok ? pp_at(P[p].i + dx, P[p].j + dy) : -1;
    P[p].depth = ok ? -1 : 0;
  }
  for (int changed = 1; changed;) {
    changed = 0;
    for (size_t p = 0; p < n0; ++p)
      if (dep[p] && P[p].depth < 0 && nb[p] >= 0 && P[nb[p]].depth >= 0) {
        P[p].depth = P[nb[p]].depth + 1;
        changed = 1;
      }
  }
  int ok = 1;
  for (size_t p = 0; p < n0; ++p)
    if (P[p].depth < 0)
      ok = 0;
  /* 5. exactly one independent point per pole order, M+1-g in total */
  int *cnt = calloc(Mx + 1, sizeof(int)), nrep = 0;
  for (size_t p = 0; p < n0 && ok; ++p)
    if (!dep[p]) {
      if (++cnt[P[p].w] > 1)
        ok = 0;
      nrep++;
    }
  if (nrep != Mx + 1 - genus_g)
    ok = 0;
  free(cnt);
  if (ok) { /* axis points: negative exponents need x,y != 0 positions */
    int laurent = 0;
    for (size_t p = 0; p < n0; ++p)
      if (P[p].i < 0 || P[p].j < 0)
        laurent = 1;
    if (laurent) {
      int tx0 = 0, ty0 = 0;
      for (int s = 0; s < T; ++s) {
        tx0 += (TX[s] == 0);
        ty0 += (TY[s] == 0);
      }
      if (tx0 > 1 || ty0 > 1)
        ok = 0;
    }
    B->laurent = laurent;
  }
  free(dep);
  free(nb);
  free(pp_box);
  if (!ok) {
    free(P);
    return -1;
  }
  /* 6. sort by (pole order, chain depth) and rebuild everything */
  qsort(P, n0, sizeof *P, pp_cmp);
  NPT = (int)n0;
  pp_i = malloc(sizeof(int) * n0);
  pp_j = malloc(sizeof(int) * n0);
  pp_w = malloc(sizeof(int) * n0);
  pp_q = malloc(sizeof(int) * n0);
  pp_dep = malloc(sizeof(int) * n0);
  pp_nlow = T - 2;
  pp_low = malloc(sizeof(int) * n0 * (pp_nlow > 0 ? pp_nlow : 1));
  pp_box = malloc(sizeof(int) * (size_t)pp_bw * pp_bh);
  for (size_t x = 0; x < (size_t)pp_bw * pp_bh; ++x)
    pp_box[x] = -1;
  for (size_t p = 0; p < n0; ++p) {
    pp_i[p] = P[p].i;
    pp_j[p] = P[p].j;
    pp_w[p] = P[p].w;
    pp_box[(size_t)(P[p].i - imin) * pp_bh + (P[p].j - jmin)] = (int)p;
  }
  pp_Mx = Mx;
  pp_rep = malloc(sizeof(int) * (Mx + 1));
  pp_ws = malloc(sizeof(int) * (Mx + 2));
  pp_we = malloc(sizeof(int) * (Mx + 2));
  pp_upto = malloc(sizeof(int) * (Mx + 2));
  for (int w = 0; w <= Mx; ++w) {
    pp_rep[w] = -1;
    pp_ws[w] = pp_we[w] = 0;
  }
  for (size_t p = 0; p < n0; ++p) {
    int hi = pp_i[p] - TX[tA], hj = pp_j[p] - TY[tA], isdep = 1;
    for (int s = 0; s < T; ++s)
      if (pp_at(hi + TX[s], hj + TY[s]) < 0)
        isdep = 0;
    pp_dep[p] = isdep;
    if (!isdep)
      pp_rep[pp_w[p]] = (int)p;
    else {
      pp_q[p] = pp_at(pp_i[p] + dx, pp_j[p] + dy);
      int c = 0;
      for (int s = 0; s < T; ++s)
        if (s != tA && s != tB)
          pp_low[p * pp_nlow + c++] = pp_at(hi + TX[s], hj + TY[s]);
    }
    if (pp_ws[pp_w[p]] == 0 && pp_we[pp_w[p]] == 0)
      pp_ws[pp_w[p]] = (int)p;
    pp_we[pp_w[p]] = (int)p + 1;
  }
  {
    int cum = 0;
    for (int w = 0; w <= Mx; ++w) {
      if (pp_we[w] > 0)
        cum = pp_we[w];
      pp_upto[w] = cum;
    }
  }
  /* 7. the basis = the independent points; B in pole-order order */
  for (int k = 0; k < B->n; ++k) {
    int r = pp_rep[B->rho[k]];
    if (r < 0) {
      free(P);
      return -1; /* cannot happen: same pole-order set */
    }
    B->ei[k] = pp_i[r];
    B->ej[k] = pp_j[r];
  }
  pp_S = calloc(n0, sizeof(fe));
  pp_lam = calloc(n0, sizeof(fe));
  pp_K = calloc(n0, sizeof(fe));
  pivb = calloc(SGMAX, sizeof(int));
  free(P);
  return 0;
}
#endif /* COMMON_FN_poly_setup_impl */

#ifdef COMMON_FN_poly_syndromes
#undef COMMON_FN_poly_syndromes
static void poly_syndromes(void) {
  for (int p = 0; p < NPT; ++p) {
    if (pp_w[p] > M_SYND) {
      pp_S[p] = 0;
      continue;
    }
    fe acc = 0;
    for (int z = 0; z < nz_cnt; ++z) {
      int k = nz_idx[z];
      acc ^= mul(recv[k], mono_eval(PXv[k], PYv[k], pp_i[p], pp_j[p]));
    }
    pp_S[p] = acc;
  }
}
#endif /* COMMON_FN_poly_syndromes */

#ifdef COMMON_FN_poly_xdisc
#undef COMMON_FN_poly_xdisc
static fe poly_xdisc(const fe *f, int b, int m) {
  int r = pp_rep[m], ri = pp_i[r], rj = pp_j[r];
  fe acc = 0;
  for (int p = 0; p < pp_upto[b]; ++p)
    if (f[p])
      acc ^= mul(f[p], pp_S[pp_shift(p, ri, rj)]);
  return acc;
}
#endif /* COMMON_FN_poly_xdisc */

#ifdef COMMON_FN_pow_u64
#undef COMMON_FN_pow_u64
static int pow_u64(uint64_t q, unsigned int n, uint64_t *r)
{
    uint64_t v = 1;

    for (unsigned int i = 0; i < n; ++i) {
        if (q && v > UINT64_MAX / q)
            return 0;
        v *= q;
    }

    *r = v;
    return 1;
}
#endif /* COMMON_FN_pow_u64 */

#ifdef COMMON_FN_pp_at
#undef COMMON_FN_pp_at
static inline int pp_at(int i, int j) {
  i -= pp_bi0;
  j -= pp_bj0;
  if (i < 0 || i >= pp_bw || j < 0 || j >= pp_bh)
    return -1;
  return pp_box[(size_t)i * pp_bh + j];
}
#endif /* COMMON_FN_pp_at */

#ifdef COMMON_FN_pp_cmp
#undef COMMON_FN_pp_cmp
static int pp_cmp(const void *a, const void *b) {
  const PPt *x = a, *y = b;
  if (x->w != y->w)
    return x->w - y->w;
  if (x->depth != y->depth)
    return x->depth - y->depth;
  return x->i - y->i;
}
#endif /* COMMON_FN_pp_cmp */

#ifdef COMMON_FN_pp_shift
#undef COMMON_FN_pp_shift
static inline int pp_shift(int p, int ri, int rj) {
  int t = pp_at(pp_i[p] + ri, pp_j[p] + rj);
  if (t < 0) {
    fprintf(stderr, "internal error: product leaves the lattice cone\n");
    exit(1);
  }
  return t;
}
#endif /* COMMON_FN_pp_shift */

#ifdef COMMON_FN_print_bits
#undef COMMON_FN_print_bits
static void print_bits(const char *tag, const uint8_t *b, int n) {
  printf("# %s ", tag);
  for (int i = 0; i < n; ++i)
    putchar('0' + b[i]);
  putchar('\n');
}
#endif /* COMMON_FN_print_bits */

#ifdef COMMON_FN_print_error_vector
#undef COMMON_FN_print_error_vector
static void print_error_vector(const char *name, const int *pos, const fe *val,
                               int n) {
  printf("\n%s: weight=%d\n", name, n);
  for (int i = 0; i < n; i++)
    printf("  point-index=%d  (x,y)=(0x%03x,0x%03x)  e=0x%03x\n", pos[i],
           (unsigned)PX[pos[i]], (unsigned)PY[pos[i]], (unsigned)val[i]);
}
#endif /* COMMON_FN_print_error_vector */

#ifdef COMMON_FN_print_fr_locator_equations
#undef COMMON_FN_print_fr_locator_equations
static void print_fr_locator_equations(int nl, int quiet) {
  if (!show_locator_equations || quiet)
    return;
  puts("# FR error-position equations (common-zero system):");
  int count = 0;
  for (int i = 0; i < nl; ++i) {
    if (piv_of_row[i] >= 0)
      continue;
    printf("#   L_%d(P) = ", count++);
    int first = 1;
    for (int k = 0; k <= i; ++k) {
      fe c = coefm[i][k];
      if (!c)
        continue;
      printf("%s0x%03X*h_%d(P)", first ? "" : " + ", (unsigned)c, k);
      first = 0;
    }
    if (first)
      printf("0");
    puts(" = 0");
  }
  puts("# Error positions are the common zeros of these locator equations.");
}
#endif /* COMMON_FN_print_fr_locator_equations */

#ifdef COMMON_FN_print_ilist
#undef COMMON_FN_print_ilist
static void print_ilist(const char *tag, const int *p, int c) {
  printf("# %s (%d):", tag, c);
  for (int i = 0; i < c; ++i)
    printf(" %d", p[i]);
  putchar('\n');
}
#endif /* COMMON_FN_print_ilist */

#ifdef COMMON_FN_print_list
#undef COMMON_FN_print_list
static void print_list(const char *title, Entry *e, int n, int with_val,
                       int print_all)
{
    qsort(e, (size_t)n, sizeof(Entry), cmp_entry);
    printf("# %s (%d):\n", title, n);
    printf("#   %5s  %7s  %s\n", "no.", "index", "(x,y)  value");
    for (int i = 0; i < n; ++i) {
        if (!print_all && i == LIST_SHOWN) {
            printf("#   ... (%d more, use -a to list all)\n", n - i);
            break;
        }
        printf("#   %5d  %7u  (%u,%u)", i + 1, e[i].idx, pts[e[i].idx].x,
               pts[e[i].idx].y);
        if (with_val)
            printf("  e=%u", e[i].val);
        printf("\n");
    }
}
#endif /* COMMON_FN_print_list */

#ifdef COMMON_FN_print_locator_polys
#undef COMMON_FN_print_locator_polys
static void print_locator_polys(
    const EvalBasis *A,
    const GF *ker,
    int dim)
{
    int k1 = A->count;

    printf("\nError locator functions "
           "(kernel of S^T, dim=%d; a = primitive element):\n",
           dim);

    for (int v = 0; v < dim; ++v) {
        printf("  L%d(x,y) =", v + 1);

        int first = 1;

        for (int i = 0; i < k1; ++i) {
            GF c = ker[(size_t)v * k1 + i];

            if (!c)
                continue;

            printf("%s", first ? " " : " + ");
            first = 0;

            int ex = A->ex[i];
            int ey = A->ey[i];
            int wrote = 0;

            if (c != 1) {
                printf("a^%d", logt[c]);
                wrote = 1;
            }

            if (ex) {
                printf("%sx", wrote ? "*" : "");
                if (ex > 1)
                    printf("^%d", ex);
                wrote = 1;
            }

            if (ey) {
                printf("%sy", wrote ? "*" : "");
                if (ey > 1)
                    printf("^%d", ey);
                wrote = 1;
            }

            if (!wrote)
                printf("1");
        }

        if (first)
            printf(" 0");

        printf("\n");
    }
}
#endif /* COMMON_FN_print_locator_polys */

#ifdef COMMON_FN_print_point
#undef COMMON_FN_print_point
static void print_point(const char *name, int idx)
{
    printf("#   %s = (%u,%u)\n", name, pts[idx].x, pts[idx].y);
}
#endif /* COMMON_FN_print_point */

#ifdef COMMON_FN_print_poly_basis
#undef COMMON_FN_print_poly_basis
static void print_poly_basis(const char *name, const Poly *P) {
  printf("\n%s: %d independent monomials\n", name, P->nind);
  for (int k = 0; k < P->n; k++)
    if (P->ind[k])
      printf("  x^(%d) y^(%d)\n", P->pi[k], P->pj[k]);
}
#endif /* COMMON_FN_print_poly_basis */

#ifdef COMMON_FN_print_syndromes
#undef COMMON_FN_print_syndromes
static void print_syndromes(const Tab *S) {
  printf("\nSYNDROME (all lattice entries; * = independent basis entry)\n");
  for (int p = 0; p < S->G->n; p++)
    printf("  (%d,%d)%s : 0x%03x\n", S->G->pi[p], S->G->pj[p],
           S->G->ind[p] ? " *" : "  ",
           (unsigned)*Tp(S, S->G->pi[p], S->G->pj[p]));
}
#endif /* COMMON_FN_print_syndromes */

#ifdef COMMON_FN_psqr_mod
#undef COMMON_FN_psqr_mod
static void psqr_mod(const GF *F, const Poly *p, const Poly *g, Poly *out) {
  Poly t;
  if (p->deg < 0) {
    out->deg = -1;
    return;
  }
  t.deg = 2 * p->deg;
  memset(t.c, 0, sizeof(fe) * (size_t)(t.deg + 1));
  for (int i = 0; i <= p->deg; ++i)
    t.c[2 * i] = gmul(F, p->c[i], p->c[i]);
  pdivmod(F, &t, g, NULL, out);
}
#endif /* COMMON_FN_psqr_mod */

#ifdef COMMON_FN_q_power
#undef COMMON_FN_q_power
static uint16_t q_power(uint16_t a)
{
    return gf_pow(a, SUZUKI_Q);
}
#endif /* COMMON_FN_q_power */

#ifdef COMMON_FN_random_codeword_fast
#undef COMMON_FN_random_codeword_fast
static void random_codeword_fast(
    const CodeGen *g,
    GF *word,
    uint64_t *state)
{
    const int r = g->rank;
    const EvalBasis *H = g->H;

    for (int p = 0; p < nD; ++p) {
        word[p] = g->isp[p]
            ? 0
            : (GF)(rng_next(state) & (uint64_t)(Q - 1));
    }

    /* rhs = H * word  (pivot 座標は 0 なので、自由座標の寄与だけ) */

    GF *b = g->rhs;

    for (int i = 0; i < r; ++i) {
        const GF *hi = H->v + (size_t)i * nD;
        GF s = 0;

        for (int j = 0; j < nD; ++j)
            s ^= mt[hi[j]][word[j]];

        b[i] = s;
    }

    /* 行の入れ替えを b に適用してから、前進代入 (L は単位下三角) */

    for (int k = 0; k < r; ++k) {
        int p = g->lperm[k];

        if (p != k) {
            GF t = b[k];
            b[k] = b[p];
            b[p] = t;
        }
    }

    for (int k = 0; k < r; ++k) {
        GF bk = b[k];

        if (!bk)
            continue;

        const GF *mb = mt[bk];

        for (int i = k + 1; i < r; ++i)
            b[i] ^= mb[g->lu[(size_t)i * r + k]];
    }

    /* 後退代入 (U) : x = U^-1 b。char 2 なので符号は不要 */

    for (int k = r - 1; k >= 0; --k) {
        const GF *rk = g->lu + (size_t)k * r;
        GF v = b[k];

        for (int j = k + 1; j < r; ++j)
            v ^= mt[rk[j]][word[g->pcol[j]]];

        word[g->pcol[k]] = mt[g->udiag_inv[k]][v];
    }
}
#endif /* COMMON_FN_random_codeword_fast */

#ifdef COMMON_FN_random_codeword_slow
#undef COMMON_FN_random_codeword_slow
static void random_codeword_slow(
    const CodeGen *g,
    GF *word,
    uint64_t *state)
{
    for (int p = 0; p < nD; ++p) {
        word[p] = g->isp[p]
            ? 0
            : (GF)(rng_next(state) & (uint64_t)(Q - 1));
    }

    for (int r = g->rank - 1; r >= 0; --r) {
        int p = g->piv[r];

        const GF *row =
            g->m + (size_t)r * nD;

        GF s = 0;

        for (int j = p + 1; j < nD; ++j)
            s ^= gf_mul(row[j], word[j]);

        word[p] = s;
    }
}
#endif /* COMMON_FN_random_codeword_slow */

#ifdef COMMON_FN_rank
#undef COMMON_FN_rank
int
rank (int mat[][100], int n)
{
  int ltmp[100], tmp, a_tmp[100], b_tmp[100];
  int i, j, k;
  int count;
  int all_zero;

  for (i = 0; i < n; i++)
    {
      all_zero = 0;
      if (mat[i][i] == 0)
	{
	  for (j = 0; j < n; j++)
	    {
	      if (mat[j][i] != 0)
		{
		  for (k = 0; k < n; k++)
		    {
		      tmp = mat[i][k];
		      mat[i][k] = mat[j][k];
		      mat[j][k] = tmp;
		    }
		}
	      else if (j == n - 1)
		all_zero = 1;
	    }
	}



      if (!all_zero)
	{
	  for (j = i + 1; j < n; j++)
	    {
	      for (k = 0; k < n; k++)
		{
		  a_tmp[k] = mlt (mat[i][k], mat[j][i]);
		  b_tmp[k] = mlt (mat[j][k], mat[i][i]);
		}
	      for (k = 0; k < n; k++)
		mat[j][k] = fg[gf[b_tmp[k]] ^ gf[a_tmp[k]]];
	    }
	}
    }


  count = 0;
  for (i = 0; i < n; i++)
    {
      if (mat[i][n] == 0)
	count++;
    }

  return (n - count);
}
#endif /* COMMON_FN_rank */

#ifdef COMMON_FN_rank_error
#undef COMMON_FN_rank_error
static void rank_error(const GF *F, int n, int tau, fe *e) {
  fe a[MAXM];
  unsigned bm[MAXM];
  B2 ba, bb;
  memset(&ba, 0, sizeof ba);
  memset(&bb, 0, sizeof bb);
  for (int u = 0; u < tau;) {
    fe x = (fe)(1 + rnd() % (uint64_t)F->ord);
    if (b2_insert(&ba, x, 0, NULL))
      a[u++] = x;
  }
  for (int u = 0; u < tau;) {
    unsigned x = (unsigned)(rnd() % (1ull << n));
    if (b2_insert(&bb, x, 0, NULL))
      bm[u++] = x;
  }
  for (int j = 0; j < n; ++j) {
    e[j] = 0;
    for (int u = 0; u < tau; ++u)
      if ((bm[u] >> j) & 1)
        e[j] ^= a[u];
  }
}
#endif /* COMMON_FN_rank_error */

#ifdef COMMON_FN_rank_weight
#undef COMMON_FN_rank_weight
static int rank_weight(const GF *F, const fe *e, int n) {
  B2 b;
  memset(&b, 0, sizeof b);
  int rk = 0;
  for (int j = 0; j < n; ++j)
    if (e[j])
      rk += b2_insert(&b, e[j], 0, NULL);
  (void)F;
  return rk;
}
#endif /* COMMON_FN_rank_weight */

#ifdef COMMON_FN_resolve_and_store
#undef COMMON_FN_resolve_and_store
static void resolve_and_store(Result *R) {
  double t0 = now();
  int resolved = 0;
  if (!R->overflow && R->nfound > 0) {
    if (R->nfound > R->T)
      printf("#   %d common zeros > t = %d: resolving by error values\n",
             R->nfound, R->T);
    resolved = resolve_by_values(R->pos, &R->nfound);
    if (!resolved)
      puts("#   could not compute the error values.");
  }
  R->resolved = resolved;
  for (int m = 0; m < R->nfound; ++m)
    R->val[m] = resolved ? err_val[m] : 0;
  R->t_resolve = now() - t0;
}
#endif /* COMMON_FN_resolve_and_store */

#ifdef COMMON_FN_resolve_and_store_fr_forney
#undef COMMON_FN_resolve_and_store_fr_forney
static void resolve_and_store_fr_forney(Result *R) {
  if (use_kotter_values) {
    double t0 = now();
    int resolved = 0;
    if (kotter_ready && !R->overflow && R->nfound > 0)
      resolved = resolve_by_kotter(R->pos, &R->nfound);
    if (resolved)
      puts("# FR: error values via Kötter generalized Forney update");
    else if (!R->overflow && R->nfound > 0)
      puts("# FR: Kötter update failed verification; no fallback was used.");
    R->resolved = resolved;
    for (int i = 0; i < R->nfound; ++i)
      R->val[i] = resolved ? err_val[i] : 0;
    R->t_resolve = now() - t0;
  } else if (use_forney_values) {
    double t0 = now();
    int resolved = 0;
    if (!R->overflow && R->nfound > 0)
      resolved = resolve_by_forney_functions(R->pos, &R->nfound);
    if (resolved)
      puts("# FR: error values via verified multivariate Forney functions");
    else if (!R->overflow && R->nfound > 0)
      puts("# FR: Forney-function evaluation failed verification; no fallback "
           "was used.");
    R->resolved = resolved;
    for (int i = 0; i < R->nfound; ++i)
      R->val[i] = resolved ? err_val[i] : 0;
    R->t_resolve = now() - t0;
  } else {
    /* Default: one augmented elimination.  The interpolation-based Forney
     * path needs a separate row-rank pass and a second inverse, and showed
     * no speed advantage in the current tests. */
    resolve_and_store(R);
  }
}
#endif /* COMMON_FN_resolve_and_store_fr_forney */

#ifdef COMMON_FN_resolve_by_forney_functions
#undef COMMON_FN_resolve_by_forney_functions
static int resolve_by_forney_functions(int *found, int *nfound) {
  int n = *nfound, m = count_basis_upto(M_SYND);
  if (n <= 0 || n > MAXT || m < n)
    return 0;

  int R = n + 32 < m ? n + 32 : m;
  int cap = R;
  int *row_id = malloc((size_t)cap * sizeof(*row_id));
  fe *work = calloc((size_t)cap * (size_t)n, sizeof(*work));
  fe *aug2 = NULL;
  fe *sy = malloc((size_t)n * sizeof(*sy));
  fe *vals = malloc((size_t)n * sizeof(*vals));
  int ok = 0;
  if (!row_id || !work || !sy || !vals)
    goto done;

  for (;;) {
    for (int a = 0; a < R; ++a) {
      row_id[a] = a;
      for (int k = 0; k < n; ++k)
        work[(size_t)a * n + k] = basis_value_at(a, found[k]);
    }
    int rank = 0;
    for (int c = 0; c < n; ++c) {
      int pivot = -1;
      for (int a = rank; a < R; ++a)
        if (work[(size_t)a * n + c]) {
          pivot = a;
          break;
        }
      if (pivot < 0)
        continue;
      if (pivot != rank) {
        for (int k = 0; k < n; ++k) {
          fe t = work[(size_t)pivot * n + k];
          work[(size_t)pivot * n + k] = work[(size_t)rank * n + k];
          work[(size_t)rank * n + k] = t;
        }
        int ti = row_id[pivot];
        row_id[pivot] = row_id[rank];
        row_id[rank] = ti;
      }
      fe iv = inv(work[(size_t)rank * n + c]);
      for (int k = c; k < n; ++k)
        work[(size_t)rank * n + k] = mul(work[(size_t)rank * n + k], iv);
      for (int a = rank + 1; a < R; ++a) {
        fe f = work[(size_t)a * n + c];
        if (!f)
          continue;
        for (int k = c; k < n; ++k)
          work[(size_t)a * n + k] ^= mul(f, work[(size_t)rank * n + k]);
      }
      ++rank;
      if (rank == n)
        break;
    }
    if (rank == n)
      break;
    if (R == m)
      goto done;
    int next = m;
    fe *tmp = realloc(work, (size_t)next * (size_t)n * sizeof(*work));
    int *tmpid = realloc(row_id, (size_t)next * sizeof(*row_id));
    if (!tmp || !tmpid) {
      if (tmp)
        work = tmp;
      if (tmpid)
        row_id = tmpid;
      goto done;
    }
    work = tmp;
    row_id = tmpid;
    cap = next;
    R = next;
    (void)cap;
  }

  /* V[k,c] = h_{row_id[c]}(P_k).  Invert V^T to obtain the
   * coefficients of the interpolating functions f_i. */
  aug2 = calloc((size_t)n * (size_t)(2 * n), sizeof(*aug2));
  if (!aug2)
    goto done;
  for (int k = 0; k < n; ++k) {
    for (int c = 0; c < n; ++c)
      aug2[(size_t)k * (2 * n) + c] = basis_value_at(row_id[c], found[k]);
    aug2[(size_t)k * (2 * n) + n + k] = 1;
  }
  for (int c = 0; c < n; ++c) {
    int pivot = c;
    while (pivot < n && !aug2[(size_t)pivot * (2 * n) + c])
      ++pivot;
    if (pivot == n)
      goto done;
    if (pivot != c)
      for (int k = 0; k < 2 * n; ++k) {
        fe t = aug2[(size_t)pivot * (2 * n) + k];
        aug2[(size_t)pivot * (2 * n) + k] = aug2[(size_t)c * (2 * n) + k];
        aug2[(size_t)c * (2 * n) + k] = t;
      }
    fe iv = inv(aug2[(size_t)c * (2 * n) + c]);
    for (int k = 0; k < 2 * n; ++k)
      aug2[(size_t)c * (2 * n) + k] = mul(aug2[(size_t)c * (2 * n) + k], iv);
    for (int a = 0; a < n; ++a)
      if (a != c) {
        fe f = aug2[(size_t)a * (2 * n) + c];
        if (!f)
          continue;
        for (int k = 0; k < 2 * n; ++k)
          aug2[(size_t)a * (2 * n) + k] ^=
              mul(f, aug2[(size_t)c * (2 * n) + k]);
      }
  }
  for (int c = 0; c < n; ++c)
    sy[c] = synd1(row_id[c]);
  for (int i = 0; i < n; ++i) {
    fe e = 0;
    for (int c = 0; c < n; ++c)
      e ^= mul(aug2[(size_t)c * (2 * n) + n + i], sy[c]);
    vals[i] = e;
  }

  /* Verify the recovered values against the complete available syndrome
   * sequence before accepting them.  This prevents an underdetermined
   * interpolation from being mistaken for a successful Forney evaluation. */
  for (int a = 0; a < m; ++a) {
    fe check = 0;
    for (int i = 0; i < n; ++i)
      if (vals[i])
        check ^= mul(vals[i], basis_value_at(a, found[i]));
    if (check != synd1(a))
      goto done;
  }
  {
    int keep = 0;
    for (int i = 0; i < n; ++i)
      if (vals[i]) {
        found[keep] = found[i];
        err_val[keep] = vals[i];
        ++keep;
      }
    *nfound = keep;
  }
  ok = 1;
done:
  free(row_id);
  free(work);
  free(aug2);
  free(sy);
  free(vals);
  return ok;
}
#endif /* COMMON_FN_resolve_by_forney_functions */

#ifdef COMMON_FN_resolve_by_kotter
#undef COMMON_FN_resolve_by_kotter
static int resolve_by_kotter(int *found, int *nfound) {
  if (!kotter_xmul_ready || !found || !nfound || *nfound <= 0 || *nfound > MAXT)
    return 0;
  const int k = kotter_kappa, A = kotter_amax,
            stride = kotter_stride_a * kotter_stride_b;
  memset(kotter_f, 0, (size_t)k * stride * sizeof(fe));
  memset(kotter_g, 0, (size_t)k * stride * sizeof(fe));
  for (int i = 0; i < k; ++i)
    kotter_f[kidx(i, 0, i)] = 1;
  fe *oldf = malloc((size_t)stride * sizeof(fe));
  if (!oldf)
    return 0;
  fe *oldf2 = malloc((size_t)stride * sizeof(fe));
  if (!oldf2) {
    free(oldf);
    return 0;
  }
  for (int m = 0; m <= M_SYND; ++m) {
    for (int i = 0; i < k; ++i) {
      int j = (m - i) % k;
      if (j < 0)
        j += k;
      /* The paper's "pair i,j" is unordered.  Process {i,j} once,
       * applying the symmetric update to (f_i,g_j) and (f_j,g_i). */
      if (i > j)
        continue;
      int di = kotter_rho(kotter_f, i), dj = kotter_rho(kotter_f, j);
      if (di < 0 || dj < 0 || (m - di - kotter_lam[j]) % k ||
          (m - dj - kotter_lam[i]) % k) {
        free(oldf);
        free(oldf2);
        return 0;
      }
      int ri = (m - di - kotter_lam[j]) / k;
      int rj = (m - dj - kotter_lam[i]) / k;
      fe mui = kotter_mu(kotter_f, i, j, ri);
      fe muj = (i == j) ? mui : kotter_mu(kotter_f, j, i, rj);
      if (mui != muj) {
        free(oldf);
        free(oldf2);
        return 0;
      }
      int p = (di + dj - m) / k - 1;
      fe *fi = kotter_f + (size_t)i * stride;
      fe *gj = kotter_g + (size_t)j * stride;
      fe *fj = kotter_f + (size_t)j * stride;
      fe *gi = kotter_g + (size_t)i * stride;
      if (!mui || p >= 0) {
        if (mui) {
          for (int a = 0; a <= A; ++a) {
            int src = a - p;
            if (src < 0)
              continue;
            for (int b = 0; b < k; ++b) {
              fe v = gj[(size_t)src * k + b];
              if (v)
                fi[(size_t)a * k + b] ^= mul(mui, v);
              if (i != j) {
                v = gi[(size_t)src * k + b];
                if (v)
                  fj[(size_t)a * k + b] ^= mul(mui, v);
              }
            }
          }
        }
      } else {
        int sh = -p;
        memcpy(oldf, fi, (size_t)stride * sizeof(fe));
        if (i != j)
          memcpy(oldf2, fj, (size_t)stride * sizeof(fe));
        fe im = inv(mui);
        for (int a = 0; a <= A; ++a)
          for (int b = 0; b < k; ++b) {
            size_t z = (size_t)a * k + b;
            fe v = (a >= sh) ? oldf[(size_t)(a - sh) * k + b] : 0;
            if (gj[z])
              v ^= mul(mui, gj[z]);
            fi[z] = v;
            if (i != j) {
              v = (a >= sh) ? oldf2[(size_t)(a - sh) * k + b] : 0;
              if (gi[z])
                v ^= mul(mui, gi[z]);
              fj[z] = v;
            }
          }
        for (int a = 0; a <= A; ++a)
          for (int b = 0; b < k; ++b) {
            size_t z = (size_t)a * k + b;
            gj[z] = mul(im, oldf[z]);
            if (i != j)
              gi[z] = mul(im, oldf2[z]);
          }
      }
    }
  }
  free(oldf2);
  free(oldf);
  int n = *nfound;
  fe *vals = malloc((size_t)n * sizeof(fe));
  if (!vals)
    return 0;
  for (int u = 0; u < n; ++u) {
    fe X = PXv[found[u]], Y = PYv[found[u]], sum = 0;
    for (int i = 0; i < k; ++i) {
      fe fp = 0;
      if (!kotter_eval_derivative(kotter_f, i, X, Y, &fp)) {
        free(vals);
        return 0;
      }
      fe gp = 0;
      for (int a = 0; a <= kotter_amax; ++a)
        for (int b = 0; b < k; ++b) {
          fe c = kotter_g[kidx(i, a, b)];
          if (c) {
            int I = kotter_zi[b], J = kotter_zj[b];
            if (kotter_axis == 0)
              J -= a;
            else if (kotter_axis == 1)
              I += a;
            else if (kotter_axis == 2)
              I -= a;
            else
              J += a;
            gp ^= mul(c, mono_eval(X, Y, I, J));
          }
        }
      sum ^= mul(fp, gp);
    }
    if (!sum) {
      free(vals);
      return 0;
    }
    vals[u] = inv(sum);
  }
  /* Independent full syndrome verification. */
  int nb = count_basis_upto(M_SYND);
  for (int a = 0; a < nb; ++a) {
    fe check = 0;
    for (int u = 0; u < n; ++u)
      check ^= mul(vals[u], basis_value_at(a, found[u]));
    if (check != synd1(a)) {
      free(vals);
      return 0;
    }
  }
  for (int u = 0; u < n; ++u)
    err_val[u] = vals[u];
  free(vals);
  return 1;
}
#endif /* COMMON_FN_resolve_by_kotter */

#ifdef COMMON_FN_right_inverse
#undef COMMON_FN_right_inverse
static int right_inverse(const fe *U, int r, int n, fe *R) {
  int W = n + r;
  fe *Aug = calloc((size_t)r * W, sizeof(fe));
  for (int i = 0; i < r; ++i) {
    memcpy(Aug + (size_t)i * W, U + (size_t)i * n, n * sizeof(fe));
    Aug[(size_t)i * W + n + i] = 1;
  }
  int *P = malloc(sizeof(int) * r);
  int rk = 0;
  int *lr = malloc(sizeof(int) * W);
  for (int c = 0; c < n && rk < r; ++c) {
    int p = rk;
    while (p < r && !Aug[(size_t)p * W + c])
      p++;
    if (p == r)
      continue;
    if (p != rk)
      for (int k = 0; k < W; ++k) {
        fe t = Aug[(size_t)p * W + k];
        Aug[(size_t)p * W + k] = Aug[(size_t)rk * W + k];
        Aug[(size_t)rk * W + k] = t;
      }
    fe *Rw = Aug + (size_t)rk * W;
    fe iv = inv(Rw[c]);
    for (int k = c; k < W; ++k)
      Rw[k] = mul(Rw[k], iv);
    for (int k = c; k < W; ++k)
      lr[k] = Rw[k] ? glog[Rw[k]] : -1;
#pragma omp parallel for schedule(static)
    for (int ii = 0; ii < r; ++ii) {
      if (ii == rk)
        continue;
      fe *Dr = Aug + (size_t)ii * W;
      fe f = Dr[c];
      if (!f)
        continue;
      int lf = glog[f];
      for (int k = c; k < W; ++k) {
        int x = lr[k];
        if (x >= 0)
          Dr[k] ^= gexp[lf + x];
      }
    }
    P[rk++] = c;
  }
  if (rk < r) {
    free(Aug);
    free(P);
    free(lr);
    return -1;
  }
  memset(R, 0, sizeof(fe) * (size_t)n * r);
  for (int a = 0; a < r; ++a)
    for (int b = 0; b < r; ++b)
      R[(size_t)P[a] * r + b] = Aug[(size_t)a * W + n + b];
  free(Aug);
  free(P);
  free(lr);
  return 0;
}
#endif /* COMMON_FN_right_inverse */

#ifdef COMMON_FN_rm_decode
#undef COMMON_FN_rm_decode
static int rm_decode(const BinCode *B, const uint8_t *rcv, uint8_t *out) {
  int n = B->n, m = B->rm_m, k = B->k;
  uint8_t *w = malloc((size_t)n), *a = calloc((size_t)k, 1);
  memcpy(w, rcv, (size_t)n);
  int res = -1, i = 0;
  for (int d = B->rm_r; d >= 0; --d) {
    int i0 = i;
    for (; i < k && __builtin_popcount(B->mon[i]) == d; ++i) {
      unsigned S = B->mon[i], C = ~S & (unsigned)(n - 1);
      long ones = 0, checks = 1L << (m - d);
      for (unsigned t = C;; t = (t - 1) & C) {
        int par = 0;
        for (unsigned s = S;; s = (s - 1) & S) {
          par ^= w[t | s];
          if (!s)
            break;
        }
        ones += par;
        if (!t)
          break;
      }
      if (2 * ones == checks)
        goto done; /* tie: failure */
      a[i] = 2 * ones > checks;
    }
    for (int q = i0; q < i; ++q)
      if (a[q])
        for (int pt = 0; pt < n; ++pt)
          if (((unsigned)pt & B->mon[q]) == B->mon[q])
            w[pt] ^= 1;
  }
  memset(out, 0, (size_t)n);
  for (int q = 0; q < k; ++q)
    if (a[q])
      for (int pt = 0; pt < n; ++pt)
        if (((unsigned)pt & B->mon[q]) == B->mon[q])
          out[pt] ^= 1;
  int cnt = 0;
  for (int pt = 0; pt < n; ++pt)
    cnt += out[pt] != rcv[pt];
  if (cnt <= B->t)
    res = cnt;
done:
  free(w);
  free(a);
  return res;
}
#endif /* COMMON_FN_rm_decode */

#ifdef COMMON_FN_rs_free
#undef COMMON_FN_rs_free
static void rs_free(RowSpace *s)
{
    free(s->echelon);
    free(s->piv);
    free(s->w);
    memset(s, 0, sizeof(*s));
}
#endif /* COMMON_FN_rs_free */

#ifdef COMMON_FN_rs_init
#undef COMMON_FN_rs_init
static int rs_init(RowSpace *s, int cap, int ncols)
{
    memset(s, 0, sizeof(*s));

    s->cap = cap;
    s->ncols = ncols;

    s->echelon = calloc(
        (size_t)(cap ? cap : 1) * ncols, 1);

    s->piv = malloc(
        (size_t)(cap ? cap : 1) * sizeof(int));

    s->w = malloc((size_t)ncols);

    if (!s->echelon || !s->piv || !s->w) {
        free(s->echelon);
        free(s->piv);
        free(s->w);
        memset(s, 0, sizeof(*s));
        return 0;
    }

    return 1;
}
#endif /* COMMON_FN_rs_init */

#ifdef COMMON_FN_run_bincode
#undef COMMON_FN_run_bincode
static void run_bincode(const BinCode *B, int trials, int nerr, int nera,
                        int verbose, int showv) {
  int n = B->n, k = B->k;
  if (nera && B->kind != BC_ALT)
    die("--erasures is supported for bch / alt codes (and grs, concat)");
  if (nerr + nera > n)
    die("too many errors/erasures for n=%d", n);
  uint8_t *msg = malloc((size_t)k), *cw = malloc((size_t)n),
          *rv = malloc((size_t)n), *out = malloc((size_t)n),
          *era = calloc((size_t)n, 1);
  int *ep = malloc(sizeof(int) * (size_t)(nerr + nera + 1));
  Stat st = {0};
  int quiet = trials > 1 && !verbose;
  for (int tr = 0; tr < trials; ++tr) {
    for (int j = 0; j < k; ++j)
      msg[j] = (uint8_t)(rnd() & 1);
    double t0 = now();
    bc_encode(B, msg, cw);
    st.t_enc += now() - t0;
    for (int j = 0; j < k; ++j)
      if (cw[B->info[j]] != msg[j])
        die("internal error: encoder is not systematic on info positions");
    memcpy(rv, cw, (size_t)n);
    memset(era, 0, (size_t)n);
    pick(n, nerr, ep, NULL);
    for (int e = 0; e < nerr; ++e)
      rv[ep[e]] ^= 1;
    int *xp = malloc(sizeof(int) * (size_t)(nera + 1));
    uint8_t *used = calloc((size_t)n, 1);
    for (int e = 0; e < nerr; ++e)
      used[ep[e]] = 1;
    pick(n, nera, xp, used);
    for (int e = 0; e < nera; ++e) {
      era[xp[e]] = 1;
      rv[xp[e]] = 0;
    }
    free(used);
    t0 = now();
    int res = bc_decode(B, rv, nera ? era : NULL, out);
    st.t_dec += now() - t0;
    int cls = res < 0 ? 1 : (memcmp(out, cw, (size_t)n) ? 2 : 0);
    if (cls == 0)
      for (int j = 0; j < k; ++j)
        if (out[B->info[j]] != msg[j])
          cls = 2;
    stat_add(&st, cls);
    if (!quiet) {
      sort_ints(ep, nerr);
      printf("# trial %d: %d errors + %d erasures -> %s", tr + 1, nerr, nera,
             cls_name(cls));
      if (res >= 0)
        printf(", %d bit flips applied", res);
      putchar('\n');
      if (nerr <= 64 && (verbose || trials == 1))
        print_ilist("error positions", ep, nerr);
      if (showv && n <= 512) {
        print_bits("message  ", msg, k);
        print_bits("codeword ", cw, n);
        print_bits("received ", rv, n);
        print_bits("decoded  ", out, n);
      }
    }
    free(xp);
  }
  char what[64];
  snprintf(what, sizeof what, "%d errors%s", nerr, nera ? " + erasures" : "");
  stat_print(&st, what);
}
#endif /* COMMON_FN_run_bincode */

#ifdef COMMON_FN_run_concat
#undef COMMON_FN_run_concat
static void run_concat(GRS *G, const BinCode *In, int trials, int nerr,
                       int verbose, int showv) {
  int no = G->n, ko = G->k, m = G->F->m, ni = In->n;
  long N = (long)no * ni;
  if (In->k < m)
    die("inner code has k=%d < m=%d: choose an inner code with k >= m", In->k,
        m);
  if (nerr > N)
    die("too many errors for %ld bits", N);
  fe *msg = malloc(sizeof(fe) * (size_t)ko), *dm = malloc(sizeof(fe) * (size_t)ko),
     *cw = malloc(sizeof(fe) * (size_t)no), *rs = malloc(sizeof(fe) * (size_t)no),
     *os = malloc(sizeof(fe) * (size_t)no);
  uint8_t *bits = malloc((size_t)N), *ib = malloc((size_t)In->k),
          *era = calloc((size_t)no, 1), *dec = malloc((size_t)ni);
  int *ep = malloc(sizeof(int) * (size_t)(nerr + 1));
  Stat st = {0};
  int quiet = trials > 1 && !verbose;
  for (int tr = 0; tr < trials; ++tr) {
    for (int j = 0; j < ko; ++j)
      msg[j] = (fe)(rnd() % (uint64_t)G->F->size);
    double t0 = now();
    grs_encode(G, msg, cw);
    for (int i = 0; i < no; ++i) {
      memset(ib, 0, (size_t)In->k);
      for (int b = 0; b < m; ++b)
        ib[b] = (uint8_t)((cw[i] >> b) & 1);
      bc_encode(In, ib, bits + (long)i * ni);
    }
    st.t_enc += now() - t0;
    pick((int)N, nerr, ep, NULL);
    for (int e = 0; e < nerr; ++e)
      bits[ep[e]] ^= 1;
    t0 = now();
    int nera = 0;
    for (int i = 0; i < no; ++i) {
      int c = bc_decode(In, bits + (long)i * ni, NULL, dec), ok = c >= 0;
      fe sym = 0;
      if (ok) {
        for (int j = 0; j < In->k; ++j) {
          uint8_t v = dec[In->info[j]];
          if (j < m)
            sym |= (fe)(v << j);
          else if (v)
            ok = 0; /* shortened-bit violated: unreliable block */
        }
      }
      era[i] = !ok;
      nera += !ok;
      rs[i] = ok ? sym : 0;
    }
    int res = grs_decode(G, rs, nera ? era : NULL, os);
    st.t_dec += now() - t0;
    int cls = res < 0 ? 1 : (memcmp(os, cw, sizeof(fe) * (size_t)no) ? 2 : 0);
    if (cls == 0) {
      grs_message(G, os, dm);
      if (memcmp(dm, msg, sizeof(fe) * (size_t)ko))
        cls = 2;
    }
    stat_add(&st, cls);
    if (!quiet) {
      printf("# trial %d: %d bit errors -> inner erasures %d of %d blocks -> "
             "%s\n",
             tr + 1, nerr, nera, no, cls_name(cls));
      if (showv && res >= 0)
        printf("# outer decoder located %d symbol positions\n", res);
    }
  }
  char what[64];
  snprintf(what, sizeof what, "%d random bit errors", nerr);
  stat_print(&st, what);
}
#endif /* COMMON_FN_run_concat */

#ifdef COMMON_FN_run_grs
#undef COMMON_FN_run_grs
static void run_grs(GRS *G, int trials, int nerr, int nera, int verbose,
                    int showv) {
  int n = G->n, k = G->k;
  const GF *F = G->F;
  fe *msg = malloc(sizeof(fe) * (size_t)k), *dm = malloc(sizeof(fe) * (size_t)k),
     *cw = malloc(sizeof(fe) * (size_t)n), *rv = malloc(sizeof(fe) * (size_t)n),
     *out = malloc(sizeof(fe) * (size_t)n);
  uint8_t *era = calloc((size_t)n, 1), *used = calloc((size_t)n, 1);
  int *ep = malloc(sizeof(int) * (size_t)(nerr + 1)),
      *xp = malloc(sizeof(int) * (size_t)(nera + 1));
  fe *ev = malloc(sizeof(fe) * (size_t)(nerr + 1));
  Stat st = {0};
  int quiet = trials > 1 && !verbose;
  if (nerr + nera > n)
    die("too many errors/erasures for n=%d", n);
  for (int tr = 0; tr < trials; ++tr) {
    for (int j = 0; j < k; ++j)
      msg[j] = (fe)(rnd() % (uint64_t)F->size);
    double t0 = now();
    grs_encode(G, msg, cw);
    st.t_enc += now() - t0;
    memcpy(rv, cw, sizeof(fe) * (size_t)n);
    memset(era, 0, (size_t)n);
    memset(used, 0, (size_t)n);
    pick(n, nerr, ep, NULL);
    for (int e = 0; e < nerr; ++e) {
      ev[e] = grand_nz(F);
      rv[ep[e]] ^= ev[e];
      used[ep[e]] = 1;
    }
    pick(n, nera, xp, used);
    for (int e = 0; e < nera; ++e) {
      era[xp[e]] = 1;
      rv[xp[e]] = (fe)(rnd() % (uint64_t)F->size); /* garbage, ignored */
    }
    t0 = now();
    int res = grs_decode(G, rv, nera ? era : NULL, out);
    st.t_dec += now() - t0;
    int cls = res < 0 ? 1 : (memcmp(out, cw, sizeof(fe) * (size_t)n) ? 2 : 0);
    if (cls == 0) {
      grs_message(G, out, dm);
      if (memcmp(dm, msg, sizeof(fe) * (size_t)k))
        cls = 2;
    }
    stat_add(&st, cls);
    if (!quiet) {
      printf("# trial %d: %d errors + %d erasures -> %s", tr + 1, nerr, nera,
             cls_name(cls));
      if (res >= 0)
        printf(", %d error values found", res);
      putchar('\n');
      if (showv) {
        printf("# injected (position:value):");
        for (int e = 0; e < nerr; ++e)
          printf(" %d:%u", ep[e], (unsigned)ev[e]);
        printf("\n# decoded  (position:value):");
        if (res > 0)
          for (int q = 0; q < G->found; ++q)
            printf(" %d:%u", G->pos[q], (unsigned)G->val[q]);
        putchar('\n');
      }
    }
  }
  char what[64];
  snprintf(what, sizeof what, "%d errors + %d erasures", nerr, nera);
  stat_print(&st, what);
}
#endif /* COMMON_FN_run_grs */

#ifdef COMMON_FN_run_rank
#undef COMMON_FN_run_rank
static void run_rank(Gab *G, int trials, int nerr, int verbose, int showv) {
  int n = G->n, k = G->k;
  const GF *F = G->F;
  if (nerr > n)
    die("rank weight cannot exceed n");
  fe *msg = malloc(sizeof(fe) * (size_t)k), *dm = malloc(sizeof(fe) * (size_t)k),
     *cw = malloc(sizeof(fe) * (size_t)n), *rv = malloc(sizeof(fe) * (size_t)n),
     *out = malloc(sizeof(fe) * (size_t)n), *e = malloc(sizeof(fe) * (size_t)n);
  Stat st = {0};
  int quiet = trials > 1 && !verbose;
  for (int tr = 0; tr < trials; ++tr) {
    for (int j = 0; j < k; ++j)
      msg[j] = (fe)(rnd() % (uint64_t)F->size);
    double t0 = now();
    gab_encode(G, msg, cw);
    st.t_enc += now() - t0;
    rank_error(F, n, nerr, e);
    for (int j = 0; j < n; ++j)
      rv[j] = cw[j] ^ e[j];
    t0 = now();
    int res = gab_decode(G, rv, out);
    st.t_dec += now() - t0;
    int cls = res < 0 ? 1 : (memcmp(out, cw, sizeof(fe) * (size_t)n) ? 2 : 0);
    if (cls == 0) {
      if (gab_message(G, out, dm) || memcmp(dm, msg, sizeof(fe) * (size_t)k))
        cls = 2;
    }
    stat_add(&st, cls);
    if (!quiet) {
      printf("# trial %d: rank-%d error (rank_weight=%d) -> %s", tr + 1, nerr,
             rank_weight(F, e, n), cls_name(cls));
      if (res >= 0)
        printf(", decoded error has rank %d", res);
      putchar('\n');
      if (showv) {
        printf("# error vector   :");
        for (int j = 0; j < n; ++j)
          printf(" %u", (unsigned)e[j]);
        printf("\n# found (r-e)    :");
        if (res >= 0)
          for (int j = 0; j < n; ++j)
            printf(" %u", (unsigned)(rv[j] ^ out[j]));
        putchar('\n');
      }
    }
  }
  char what[64];
  snprintf(what, sizeof what, "rank-%d errors", nerr);
  stat_print(&st, what);
}
#endif /* COMMON_FN_run_rank */

#ifdef COMMON_FN_s_inv
#undef COMMON_FN_s_inv
static void s_inv(const fe *a, fe *r, int n) {
  fe i0[8];
  k_inv(i0, a);
  for (int i = 0; i < KD; ++i)
    SC(r, 0)[i] = i0[i];
  for (int k = 1; k < n; k++) {
    fe s[8] = {0};
    for (int j = 1; j <= k; j++) {
      const fe *aj = SC(a, j), *rk = SC(r, k - j);
      if (k_zero(aj) || k_zero(rk))
        continue;
      k_mul_acc(s, aj, rk);
    }
    k_mul(SC(r, k), s, i0);
  }
}
#endif /* COMMON_FN_s_inv */

#ifdef COMMON_FN_s_mul
#undef COMMON_FN_s_mul
static void s_mul(const fe *a, const fe *b, fe *r, int n) {
  memset(r, 0, (size_t)n * KD * sizeof(fe));
  if (KD == 1) {
    for (int i = 0; i < n; i++) {
      if (!a[i])
        continue;
      int la = glog[a[i]];
      for (int j = 0; i + j < n; j++)
        if (b[j])
          r[i + j] ^= gexp[la + glog[b[j]]];
    }
    return;
  }
  for (int i = 0; i < n; i++) {
    const fe *ai = SC(a, i);
    if (k_zero(ai))
      continue;
    for (int j = 0; i + j < n; j++) {
      const fe *bj = SC(b, j);
      if (k_zero(bj))
        continue;
      k_mul_acc(SC(r, i + j), ai, bj);
    }
  }
}
#endif /* COMMON_FN_s_mul */

#ifdef COMMON_FN_s_pow
#undef COMMON_FN_s_pow
static void s_pow(const fe *a, long long r, int n, fe *out) {
  size_t sz = (size_t)n * KD;
  fe *base = malloc(sz * sizeof(fe)), *res = calloc(sz, sizeof(fe)),
     *tmp = malloc(sz * sizeof(fe));
  if (r < 0) {
    s_inv(a, base, n);
    r = -r;
  } else
    memcpy(base, a, sz * sizeof(fe));
  res[0] = 1;
  while (r) {
    if (r & 1) {
      s_mul(res, base, tmp, n);
      memcpy(res, tmp, sz * sizeof(fe));
    }
    r >>= 1;
    if (r) {
      s_mul(base, base, tmp, n);
      memcpy(base, tmp, sz * sizeof(fe));
    }
  }
  memcpy(out, res, sz * sizeof(fe));
  free(base);
  free(res);
  free(tmp);
}
#endif /* COMMON_FN_s_pow */

#ifdef COMMON_FN_schur_dim
#undef COMMON_FN_schur_dim
static int schur_dim(Code *C)
{
    Ech e;
    static uint16_t prod[MAX_POINTS];
    int cap = C->k * (C->k + 1) / 2;

    if (C->sqdim >= 0)
        return C->sqdim;
    if (cap > (int)nD)
        cap = (int)nD;
    ech_init(&e, (int)nD, cap > 0 ? cap : 1);
    for (int i = 0; i < C->k && e.rank < cap; ++i)
        for (int j = i; j < C->k && e.rank < cap; ++j) {
            for (uint32_t t = 0; t < nD; ++t)
                prod[t] = gf_mul(C->rows[i][t], C->rows[j][t]);
            ech_insert(&e, prod);
        }
    C->sqdim = e.rank;
    ech_free(&e);
    return C->sqdim;
}
#endif /* COMMON_FN_schur_dim */

#ifdef COMMON_FN_semigroup_echelon
#undef COMMON_FN_semigroup_echelon
static int semigroup_echelon(LSp *L, const Place *P, int m, int *polev) {
  int dim = L->dim, K = L->K, J = L->J;
  PSer S;
  place_series(P, -1, J, &S);
  fe *phi = calloc((size_t)dim * m, sizeof(fe));
#pragma omp parallel for schedule(static)
  for (int d = 0; d < dim; ++d) {
    const fe *b = L->B + (size_t)d * K;
    for (int col = 0; col < K; ++col) {
      fe x = b[col];
      if (!x)
        continue;
      int j = col / dx_deg, i = col % dx_deg;
      int v = P->wx * i + P->wy * j, r = -P->b * i + P->a * j;
      const fe *pw = S.pw + (size_t)(r - S.rmin) * S.N;
      for (int s = 1; s <= m; ++s) {
        int t = -s - v;
        if (t < 0)
          continue;
        if (t >= S.N)
          break;
        fe cf = pw[t];
        if (cf)
          phi[(size_t)d * m + s - 1] ^= mul(cf, x);
      }
    }
  }
  free(S.pw);
  char *used = calloc(dim, 1);
  for (int s = m; s >= 1; --s) {
    int p = -1;
    for (int d = 0; d < dim; ++d)
      if (!used[d] && phi[(size_t)d * m + s - 1]) {
        p = d;
        break;
      }
    if (p < 0)
      continue;
    fe iv = inv(phi[(size_t)p * m + s - 1]);
    for (int t = 0; t < m; ++t)
      phi[(size_t)p * m + t] = mul(phi[(size_t)p * m + t], iv);
    for (int c = 0; c < K; ++c)
      L->B[(size_t)p * K + c] = mul(L->B[(size_t)p * K + c], iv);
#pragma omp parallel for schedule(static)
    for (int d = 0; d < dim; ++d) {
      if (d == p || used[d])
        continue;
      fe f = phi[(size_t)d * m + s - 1];
      if (!f)
        continue;
      for (int t = 0; t < m; ++t)
        phi[(size_t)d * m + t] ^= mul(f, phi[(size_t)p * m + t]);
      for (int c = 0; c < K; ++c)
        L->B[(size_t)d * K + c] ^= mul(f, L->B[(size_t)p * K + c]);
    }
    used[p] = 1;
    polev[p] = s;
  }
  int nconst = 0;
  for (int d = 0; d < dim; ++d)
    if (!used[d]) {
      polev[d] = 0;
      nconst++;
    }
  free(phi);
  free(used);
  return nconst;
}
#endif /* COMMON_FN_semigroup_echelon */

#ifdef COMMON_FN_setup_reserved
#undef COMMON_FN_setup_reserved
static int setup_reserved(int s)
{
    nres = 0;
    memset(is_res_x, 0, sizeof is_res_x);
    for (uint32_t x = 1; x < FIELD_SIZE && nres < s; ++x)
        if (count_of_x[x] == (int)MAX_FIBER) {
            resx[nres] = (int)x;
            resq[nres] = first_of_x[x];
            is_res_x[x] = 1;
            ++nres;
        }
    if (nres != s)
        return -1;
    nD = 0;
    for (uint32_t k = 0; k < npts; ++k)
        if (!is_res_x[pts[k].x])
            dlist[nD++] = k;
    return 0;
}
#endif /* COMMON_FN_setup_reserved */

#ifdef COMMON_FN_show_error_values
#undef COMMON_FN_show_error_values
static void show_error_values(const char *name, const Result *R) {
  printf("# %s error details (%d injected, %d recovered)\n", name, NUM_ERRORS,
         R->nfound);
  puts("# pos       (X,Y)          error     before    after     corrected  "
       "match");
  for (int e = 0; e < NUM_ERRORS; ++e) {
    fe got = 0;
    int found = 0;
    int p = true_pos[e];
    for (int k = 0; k < R->nfound; ++k) {
      if (R->pos[k] == p) {
        got = R->val[k];
        found = 1;
        break;
      }
    }
    /* This simulator transmits the all-zero codeword.  Thus before=0,
       after=the injected symbol, and corrected=after XOR decoded error. */
    fe before = 0;
    fe after = recv ? recv[p] : true_val[e];
    fe corrected = found ? (fe)(after ^ got) : after;
    printf("# %-9d (%03X,%03X)   0x%03X    0x%03X    0x%03X    0x%03X    %s\n",
           p, (unsigned)PXv[p], (unsigned)PYv[p], (unsigned)true_val[e],
           (unsigned)before, (unsigned)after, (unsigned)corrected,
           found && got == true_val[e] && corrected == before
               ? "OK"
               : (found ? "MISMATCH" : "MISSING"));
  }
  puts("# Position condition: (X,Y) is a common zero of the displayed "
       "L_i(X,Y).");
}
#endif /* COMMON_FN_show_error_values */

#ifdef COMMON_FN_single_inf_weights
#undef COMMON_FN_single_inf_weights
static int single_inf_weights(int e, int *wx, int *wy) {
  int ninf = 0;
  for (int k = 0; k < ne; ++k)
    if (ed[k].inf)
      ninf++;
  if (ninf != 1 || !ed[e].inf || ed[e].len != 1 || ed[e].wx >= 0 ||
      ed[e].wy >= 0)
    return 0;
  *wx = -ed[e].wx;
  *wy = -ed[e].wy;
  return 1;
}
#endif /* COMMON_FN_single_inf_weights */

#ifdef COMMON_FN_solve_L_laurent
#undef COMMON_FN_solve_L_laurent
static int solve_L_laurent(
    const int *mult, int Jfix, int Jstep, int Jmax,
    int verbose, LSp *out){
  int degD = 0, maxm = 0;
  for (int q = 0; q < np; q++) {
    degD += mult[q] * pl[q].d;
    if (mult[q] > maxm)
      maxm = mult[q];
  }
  int certifiable = degD >= 2 * genus_g - 1, expected = degD - genus_g + 1;
  int J = (Jfix >= 0) ? Jfix : (maxm / 4 + 16);
  if (J < 8)
    J = 8;
  fe *Bv = NULL;
  int dim = 0, K = 0, lastdim = -1, stable = 0;
  for (;;) {
    K = dx_deg * (J + 1);
    int ehi_q[MAXORB];
    PSer S[MAXORB];
    size_t E = 0;
    for (int q = 0; q < np; q++) {
      ehi_q[q] = -mult[q] - 1;
      place_series(&pl[q], ehi_q[q], J, &S[q]);
      E += (size_t)S[q].N * pl[q].d;
    }
    if ((double)E * K > 9e8) {
      fprintf(stderr, "matrix too large (E=%zu, K=%d)\n", E, K);
      exit(1);
    }
    fe *Mx = calloc((size_t)((E > 0 && K > 0) ? E * K : 1), sizeof(fe));
    size_t off = 0;
    for (int q = 0; q < np; q++) {
      int d = pl[q].d;
      if (S[q].N > 0) {
        size_t sz = (size_t)S[q].N * d;
        for (int j = 0; j <= J; j++)
          for (int i = 0; i < dx_deg; i++) {
            int col = j * dx_deg + i;
            int v = pl[q].wx * i + pl[q].wy * j, r = -pl[q].b * i + pl[q].a * j;
            const fe *pw = S[q].pw + (size_t)(r - S[q].rmin) * sz;
            for (int t = 0; v + t <= ehi_q[q]; t++)
              for (int k = 0; k < d; k++) {
                size_t row = off + (size_t)(v + t - S[q].vmin) * d + k;
                Mx[row * K + col] = pw[(size_t)t * d + k];
              }
          }
      }
      off += (size_t)S[q].N * d;
      free(S[q].pw);
    }
    int *pc = malloc(sizeof(int) * (K + 1));
    size_t rk = 0;
    int *lr = malloc(sizeof(int) * K);
    fe *tmprow = malloc(sizeof(fe) * K);
    for (int c = 0; c < K && rk < E; c++) {
      size_t p = rk;
      while (p < E && !Mx[p * K + c])
        p++;
      if (p == E)
        continue;
      if (p != rk) {
        memcpy(tmprow, Mx + p * K, K * sizeof(fe));
        memcpy(Mx + p * K, Mx + rk * K, K * sizeof(fe));
        memcpy(Mx + rk * K, tmprow, K * sizeof(fe));
      }
      fe *R = Mx + rk * K;
      fe iv = inv(R[c]);
      for (int col = c; col < K; col++)
        R[col] = mul(R[col], iv);
      for (int col = c; col < K; col++)
        lr[col] = R[col] ? glog[R[col]] : -1;
#pragma omp parallel for schedule(static)
      for (long long ii = (long long)rk + 1; ii < (long long)E; ii++) {
        fe *Dr = Mx + (size_t)ii * K;
        fe f = Dr[c];
        if (!f)
          continue;
        int lf = glog[f];
        for (int col = c; col < K; col++) {
          int x = lr[col];
          if (x >= 0)
            Dr[col] ^= gexp[lf + x];
        }
      }
      pc[rk++] = c;
    }
    char *isp = calloc(K, 1);
    for (size_t i = 0; i < rk; i++)
      isp[pc[i]] = 1;
    dim = K - (int)rk;
    free(Bv);
    Bv = calloc((size_t)(dim ? dim : 1) * K, sizeof(fe));
    int bi = 0;
    for (int f = 0; f < K; f++) {
      if (isp[f])
        continue;
      fe *x = Bv + (size_t)bi * K;
      x[f] = 1;
      for (long long i = (long long)rk - 1; i >= 0; i--) {
        int c = pc[i];
        const fe *R = Mx + (size_t)i * K;
        fe s = 0;
        for (int col = c + 1; col < K; col++)
          if (R[col] && x[col])
            s ^= mul(R[col], x[col]);
        x[c] = s;
      }
      bi++;
    }
    free(Mx);
    free(pc);
    free(lr);
    free(tmprow);
    free(isp);
    if (verbose) {
      printf("#   J=%d: unknowns %d, equations %zu, dim L(D) = %d", J, K, E,
             dim);
      if (certifiable)
        printf("  (Riemann-Roch: %d)", expected);
      printf("\n");
      fflush(stdout);
    }
    if (Jfix >= 0)
      break;
    if (certifiable) {
      if (dim == expected)
        break;
      if (dim > expected) {
        fprintf(stderr,
                "dimension exceeds Riemann-Roch: curve assumptions violated\n");
        break;
      }
    } else {
      if (dim == lastdim) {
        stable++;
        if (stable >= 2)
          break;
      } else
        stable = 0;
      lastdim = dim;
    }
    if (J >= Jmax) {
      fprintf(stderr, "warning: Jmax reached, basis may be incomplete\n");
      break;
    }
    int deficit = certifiable ? expected - dim : 0;
    int st = Jstep;
    if (certifiable && deficit / 6 + 1 > st)
      st = deficit / 6 + 1;
    J += st;
    if (J > Jmax)
      J = Jmax;
  }
  out->dim = dim;
  out->K = K;
  out->J = J;
  out->B = Bv;
  if (certifiable && dim != expected)
    return -1;
  return 0;
}
#endif /* COMMON_FN_solve_L_laurent */

#ifdef COMMON_FN_solve_rows
#undef COMMON_FN_solve_rows
static int solve_rows(const Code *c, const GF *S, const int *Z, int nz, long total, long nsel, GF *sol)
{
    int n = c->n, K2 = c->B.cnt, cols = nz + 1;
    GF *aug = calloc((size_t)nsel * cols + 1, sizeof(GF));
    int *piv = malloc(sizeof(int) * (nsel + 1));
    for (long r = 0; r < nsel; ++r) {
        long idx = (nsel == total) ? r : (long)(rnd() % (uint64_t)total);
        int i = (int)(idx / K2), j = (int)(idx % K2);
        for (int k = 0; k < nz; ++k)
            aug[(size_t)r * cols + k] = gmul(c->A.v[(size_t)i * n + Z[k]], c->B.v[(size_t)j * n + Z[k]]);
        aug[(size_t)r * cols + nz] = S[(size_t)i * K2 + j];
    }
    int rank = rref(aug, (int)nsel, cols, piv);
    int good = (rank == nz);
    for (int r = 0; r < rank && good; ++r)
        if (piv[r] == nz) good = 0;
    if (good) for (int k = 0; k < nz; ++k) sol[k] = aug[(size_t)k * cols + nz];
    free(aug); free(piv);
    return good;
}
#endif /* COMMON_FN_solve_rows */

#ifdef COMMON_FN_sort_ints
#undef COMMON_FN_sort_ints
static void sort_ints(int *a, int n) {
  for (int i = 1; i < n; ++i) {
    int x = a[i], j = i - 1;
    while (j >= 0 && a[j] > x) {
      a[j + 1] = a[j];
      --j;
    }
    a[j + 1] = x;
  }
}
#endif /* COMMON_FN_sort_ints */

#ifdef COMMON_FN_stab_init
#undef COMMON_FN_stab_init
static void stab_init(STab*S,int q,int M){ S->q=q; S->M=M; S->I=M/q; S->J=M/(q+1); S->T=calloc((size_t)(S->I+1)*(S->J+1),sizeof(fe)); }
#endif /* COMMON_FN_stab_init */

#ifdef COMMON_FN_stat_add
#undef COMMON_FN_stat_add
static void stat_add(Stat *s, int cls) {
  s->trials++;
  if (cls == 0)
    s->ok++;
  else if (cls == 1)
    s->fail++;
  else
    s->wrong++;
}
#endif /* COMMON_FN_stat_add */

#ifdef COMMON_FN_stat_print
#undef COMMON_FN_stat_print
static void stat_print(const Stat *s, const char *what) {
  printf("# summary of %d trials with %s: ok %d, detected failure %d, "
         "miscorrection %d\n",
         s->trials, what, s->ok, s->fail, s->wrong);
  printf("# time: encode %.4f s, decode %.4f s (total over %d trials)\n",
         s->t_enc, s->t_dec, s->trials);
}
#endif /* COMMON_FN_stat_print */

#ifdef COMMON_FN_suzuki_decoding_radius
#undef COMMON_FN_suzuki_decoding_radius
static int suzuki_decoding_radius(int syndrome_order)
{
    return (syndrome_order - 3 * 14 + 1) / 2;
}
#endif /* COMMON_FN_suzuki_decoding_radius */

#ifdef COMMON_FN_suzuki_eval_basis
#undef COMMON_FN_suzuki_eval_basis
static uint16_t suzuki_eval_basis(const void *data, const Point *point)
{
    const SuzukiBasisTerm *f = (const SuzukiBasisTerm *)data;
    uint16_t x = point->x, y = point->y;
    uint16_t y4 = gf_pow(y, 4);
    uint16_t z = (uint16_t)(gf_pow(x, 5) ^ y4);
    uint16_t w = (uint16_t)(gf_mul(x, y4) ^ gf_pow(z, 4));
    uint16_t v = gf_pow(x, (unsigned)f->a);
    v = gf_mul(v, gf_pow(y, (unsigned)f->b));
    v = gf_mul(v, gf_pow(z, (unsigned)f->c));
    v = gf_mul(v, gf_pow(w, (unsigned)f->d));
    return v;
}
#endif /* COMMON_FN_suzuki_eval_basis */

#ifdef COMMON_FN_suzuki_make_basis_term
#undef COMMON_FN_suzuki_make_basis_term
static int suzuki_make_basis_term(int s, void **term_data)
{
    int found = 0, fa = 0, fb = 0, fc = 0, fd = 0;
    for (int d = 0; 13 * d <= s && !found; ++d)
        for (int c = 0; 13 * d + 12 * c <= s && !found; ++c)
            for (int b = 0; 13 * d + 12 * c + 10 * b <= s && !found; ++b) {
                int r = s - 13 * d - 12 * c - 10 * b;
                if (r % 8 == 0) {
                    found = 1; fa = r / 8; fb = b; fc = c; fd = d;
                }
            }
    if (!found) return 0;
    SuzukiBasisTerm *t = (SuzukiBasisTerm *)malloc(sizeof(*t));
    if (!t) return -1;
    t->a = fa; t->b = fb; t->c = fc; t->d = fd;
    *term_data = t;
    return 1;
}
#endif /* COMMON_FN_suzuki_make_basis_term */

#ifdef COMMON_FN_suzuki_print_basis
#undef COMMON_FN_suzuki_print_basis
static void suzuki_print_basis(const void *data)
{
    const SuzukiBasisTerm *f = (const SuzukiBasisTerm *)data;
    int printed = 0;
    if (f->a) { printf("x^%d", f->a); printed = 1; }
    if (f->b) { printf("%sy^%d", printed ? "*" : "", f->b); printed = 1; }
    if (f->c) { printf("%sz^%d", printed ? "*" : "", f->c); printed = 1; }
    if (f->d) { printf("%sw^%d", printed ? "*" : "", f->d); printed = 1; }
    if (!printed) printf("1");
}
#endif /* COMMON_FN_suzuki_print_basis */

#ifdef COMMON_FN_suzuki_print_point
#undef COMMON_FN_suzuki_print_point
static void suzuki_print_point(const Point *p)
{
    printf("(%u,%u)", p->x, p->y);
}
#endif /* COMMON_FN_suzuki_print_point */

#ifdef COMMON_FN_suzuki_run
#undef COMMON_FN_suzuki_run
static int suzuki_run(int q_req, int nerr, int Mreq, int trials, int verbose,
                      int fixed_val, int list_values, int only_list) {
  int q = q_req > 0 ? q_req : 8, ex = 0;
  while ((1 << ex) < q)
    ++ex;
  if ((1 << ex) != q || (ex % 2) == 0 || ex > 9) {
    fprintf(stderr,
            "--curve suzuki needs --q = 2^(2n+1) (2, 8, 32, 128, 512); got %d\n",
            q);
    return 1;
  }
  sz_q = q;
  sz_q0 = 1 << ((ex - 1) / 2);
  sz_g = sz_q0 * (q - 1);
  if (nerr < 0 || trials < 1) {
    fprintf(stderr, "invalid --errors or -n\n");
    return 1;
  }
  sz_M = Mreq > 0 ? Mreq : 2 * nerr + 3 * sz_g - 1;
  if (sz_M < 3 * sz_g + 1)
    sz_M = 3 * sz_g + 1;
  sz_tau = (sz_M - 3 * sz_g + 1) / 2;
  sz_ldeg = sz_tau + sz_g;
  sz_rowmax = sz_M - q;
  printf("# Suzuki curve: y^%d + y = x^%d (x^%d + x)  over GF(2^%d)  "
         "(q=%d, q0=%d, genus g=%d)\n",
         q, sz_q0, q, FM, q, sz_q0, sz_g);
  if (sz_enumerate() != 0) {
    fprintf(stderr, "Suzuki point enumeration failed\n");
    sz_free_all();
    return 1;
  }
  printf("# %d affine rational points (+1 at infinity); semigroup <%d,%d,%d,%d>\n",
         sz_np, q, q + sz_q0, q + 2 * sz_q0, q + 2 * sz_q0 + 1);
  printf("# one-point code: M = %d, g = %d, designed t <= %d, locators in "
         "L(%d P_inf)\n",
         sz_M, sz_g, sz_tau, sz_ldeg);
  if (only_list) {
    sz_free_all();
    return 0;
  }
  if (nerr > sz_tau) {
    fprintf(stderr,
            "# %d errors exceed the designed bound t <= %d for M = %d; raise "
            "--M (need M >= %d) or lower --errors\n",
            nerr, sz_tau, sz_M, 2 * nerr + 3 * sz_g - 1);
    sz_free_all();
    return 1;
  }
  if (sz_np <= sz_M + sz_g) {
    fprintf(stderr,
            "# the curve has only n = %d rational points, but M + g = %d >= "
            "n: use a larger field (--m) or smaller M/errors\n",
            sz_np, sz_M + sz_g);
    sz_free_all();
    return 1;
  }
  if (nerr > sz_np || sz_build_basis() != 0) {
    fprintf(stderr, "Suzuki basis setup failed\n");
    sz_free_all();
    return 1;
  }
  printf("# basis: %d monomials x^a y^b z^c w^d, one per semigroup element "
         "<= M\n",
         sz_nb);
  fe *r = malloc((size_t)sz_np * sizeof(fe));
  int *tp = malloc(((size_t)nerr + 1) * sizeof(int));
  unsigned char *used = malloc((size_t)sz_np);
  int good = 0;
  for (int tr = 1; tr <= trials; ++tr) {
    memset(r, 0, (size_t)sz_np * sizeof(fe));
    memset(used, 0, (size_t)sz_np);
    for (int e = 0; e < nerr; ++e) {
      int p;
      do
        p = (int)(rnd() % (uint64_t)sz_np);
      while (used[p]);
      used[p] = 1;
      tp[e] = p;
      r[p] = fixed_val > 0 ? (fe)fixed_val : (fe)(1 + rnd() % (uint64_t)(FS - 1));
    }
    int vb = (trials == 1) || verbose;
    if (vb && trials > 1)
      printf("# trial %d\n", tr);
    if (vb)
      printf("# %d errors injected\n", nerr);
    int ok = sz_decode(r, tp, nerr, vb, list_values, NULL);
    if (ok)
      ++good;
    if (!vb)
      printf("# trial %d: SUZUKI %s\n", tr, ok ? "ok" : "FAIL");
  }
  if (trials > 1)
    printf("# summary of %d trials with %d errors: SUZUKI %d/%d\n", trials,
           nerr, good, trials);
  free(r);
  free(tp);
  free(used);
  sz_free_all();
  return good == trials ? 0 : 3;
}
#endif /* COMMON_FN_suzuki_run */

#ifdef COMMON_FN_syn_free
#undef COMMON_FN_syn_free
static void syn_free(void)
{
    free(g_syn.xp);
    free(g_syn.yp);
    free(g_syn.need);
    free(g_syn.vany);
    free(g_syn.mom);
    free(g_syn.pos);
    memset(&g_syn, 0, sizeof(g_syn));
}
#endif /* COMMON_FN_syn_free */

#ifdef COMMON_FN_syn_prepare
#undef COMMON_FN_syn_prepare
static int syn_prepare(const EvalBasis *A, const EvalBasis *B)
{
    syn_free();

    int k1 = A->count;
    int k2 = B->count;

    int maxu = 0, maxv = 0;

    for (int i = 0; i < k1; ++i) {
        if (A->ex[i] > maxu) maxu = A->ex[i];
        if (A->ey[i] > maxv) maxv = A->ey[i];
    }

    int bu = 0, bv = 0;

    for (int j = 0; j < k2; ++j) {
        if (B->ex[j] > bu) bu = B->ex[j];
        if (B->ey[j] > bv) bv = B->ey[j];
    }

    maxu += bu;
    maxv += bv;

    g_syn.NU = (size_t)maxu + 1;
    g_syn.NV = (size_t)maxv + 1;

    size_t NU = g_syn.NU;
    size_t NV = g_syn.NV;

    g_syn.xp = malloc(NU * nD);
    g_syn.yp = malloc(NV * nD);
    g_syn.need = calloc(NU * NV, 1);
    g_syn.vany = calloc(NV, 1);
    g_syn.mom = calloc(NU * NV, 1);
    g_syn.pos = malloc((size_t)nD * sizeof(int));

    if (!g_syn.xp || !g_syn.yp || !g_syn.need ||
        !g_syn.vany || !g_syn.mom || !g_syn.pos) {
        syn_free();
        return 0;
    }

    for (int p = 0; p < nD; ++p) {
        g_syn.xp[p] = 1;
        g_syn.yp[p] = 1;
    }

    for (size_t u = 1; u < NU; ++u)
        for (int p = 0; p < nD; ++p)
            g_syn.xp[u * nD + p] =
                gf_mul(g_syn.xp[(u - 1) * nD + p], D[p].x);

    for (size_t v = 1; v < NV; ++v)
        for (int p = 0; p < nD; ++p)
            g_syn.yp[v * nD + p] =
                gf_mul(g_syn.yp[(v - 1) * nD + p], D[p].y);

    for (int i = 0; i < k1; ++i) {
        for (int j = 0; j < k2; ++j) {
            size_t u = (size_t)(A->ex[i] + B->ex[j]);
            size_t v = (size_t)(A->ey[i] + B->ey[j]);

            g_syn.need[u * NV + v] = 1;
            g_syn.vany[v] = 1;
        }
    }

    g_syn.ready = 1;

    return 1;
}
#endif /* COMMON_FN_syn_prepare */

#ifdef COMMON_FN_synd_fast
#undef COMMON_FN_synd_fast
static inline fe synd_fast(int a, int b, int shi, int shj) {
  if (!bas_ei || !bas_ej) {
    fprintf(stderr, "bas_ei/bas_ej not set\n");
    abort();
  }
  int t = pp_at(bas_ei[a] + bas_ei[b] + shi, bas_ej[a] + bas_ej[b] + shj);
  if (t < 0) {
    fprintf(stderr, "synd_fast: lattice point not in table (a=%d b=%d)\n", a,
            b);
    abort();
  }
  return pp_S[t];
}
#endif /* COMMON_FN_synd_fast */

#ifdef COMMON_FN_synd_fast2
#undef COMMON_FN_synd_fast2
static inline fe synd_fast2(int a, int b, int shi, int shj) {
  int t = pp_at(bas_ei[a] + bas_ei[b] + shi, bas_ej[a] + bas_ej[b] + shj);
  return pp_S[t];
}
#endif /* COMMON_FN_synd_fast2 */

#ifdef COMMON_FN_syndrome
#undef COMMON_FN_syndrome
static void syndrome(const Code *C, const int *r, int *s)
{
    for (int i = 0; i < C->nH; i++) {
        int acc = 0;
        for (int k = 0; k < C->n; k++) {
            int h = C->H[(size_t)i * C->n + k];
            if (h && r[k]) acc = gf_add(acc, gf_mul(h, r[k]));
        }
        s[i] = acc;
    }
}
#endif /* COMMON_FN_syndrome */

#ifdef COMMON_FN_sz_build_basis
#undef COMMON_FN_sz_build_basis
static int sz_build_basis(void) {
  const int q = sz_q, q0 = sz_q0, M = sz_M;
  const int wy = q + q0, wz = q + 2 * q0, ww = q + 2 * q0 + 1;
  sz_rho = malloc((size_t)(M + 1) * sizeof(int));
  sz_cnt = malloc((size_t)(M + 1) * sizeof(int));
  int *ea = malloc((size_t)(M + 1) * sizeof(int)), *eb = malloc((size_t)(M + 1) * sizeof(int)),
      *ec = malloc((size_t)(M + 1) * sizeof(int)), *ed = malloc((size_t)(M + 1) * sizeof(int));
  if (!sz_rho || !sz_cnt || !ea || !eb || !ec || !ed) {
    free(ea);
    free(eb);
    free(ec);
    free(ed);
    return -1;
  }
  int nb = 0;
  for (int s = 0; s <= M; ++s) {
    int found = 0, fa = 0, fb = 0, fc2 = 0, fd = 0;
    for (int d = 0; ww * d <= s && !found; ++d)
      for (int c = 0; ww * d + wz * c <= s && !found; ++c)
        for (int b = 0; ww * d + wz * c + wy * b <= s && !found; ++b) {
          int r = s - ww * d - wz * c - wy * b;
          if (r % q == 0) {
            found = 1;
            fa = r / q;
            fb = b;
            fc2 = c;
            fd = d;
          }
        }
    if (found) {
      sz_rho[nb] = s;
      ea[nb] = fa;
      eb[nb] = fb;
      ec[nb] = fc2;
      ed[nb] = fd;
      ++nb;
    }
    sz_cnt[s] = nb;
  }
  sz_nb = 0;
  sz_val = calloc((size_t)nb + 1, sizeof(fe *));
  if (!sz_val) {
    free(ea);
    free(eb);
    free(ec);
    free(ed);
    return -1;
  }
  sz_nb = nb;
  for (int i = 0; i < nb; ++i) {
    sz_val[i] = malloc((size_t)sz_np * sizeof(fe));
    if (!sz_val[i]) {
      free(ea);
      free(eb);
      free(ec);
      free(ed);
      return -1;
    }
  }
  for (int k = 0; k < sz_np; ++k) {
    fe x = sz_px[k], y = sz_py[k];
    fe y2 = gpow(y, 2 * q0);
    fe z = (fe)(gpow(x, 2 * q0 + 1) ^ y2);
    fe w = (fe)(mul(x, y2) ^ gpow(z, 2 * q0));
    for (int i = 0; i < nb; ++i)
      sz_val[i][k] = mul(mul(gpow(x, ea[i]), gpow(y, eb[i])),
                         mul(gpow(z, ec[i]), gpow(w, ed[i])));
  }
  free(ea);
  free(eb);
  free(ec);
  free(ed);
  return 0;
}
#endif /* COMMON_FN_sz_build_basis */

#ifdef COMMON_FN_sz_charpoly
#undef COMMON_FN_sz_charpoly
static int sz_charpoly(fe *H, int n, fe *g) {
  for (int k = 0; k + 2 < n; ++k) {
    int p = -1;
    for (int i = k + 1; i < n; ++i)
      if (H[(size_t)i * n + k]) {
        p = i;
        break;
      }
    if (p < 0)
      continue;
    if (p != k + 1) {
      for (int j = 0; j < n; ++j) {
        fe t = H[(size_t)p * n + j];
        H[(size_t)p * n + j] = H[(size_t)(k + 1) * n + j];
        H[(size_t)(k + 1) * n + j] = t;
      }
      for (int i = 0; i < n; ++i) {
        fe t = H[(size_t)i * n + p];
        H[(size_t)i * n + p] = H[(size_t)i * n + k + 1];
        H[(size_t)i * n + k + 1] = t;
      }
    }
    fe iv = inv(H[(size_t)(k + 1) * n + k]);
    for (int i = k + 2; i < n; ++i) {
      if (!H[(size_t)i * n + k])
        continue;
      fe f = mul(H[(size_t)i * n + k], iv);
      for (int j = 0; j < n; ++j)
        H[(size_t)i * n + j] ^= mul(f, H[(size_t)(k + 1) * n + j]);
      for (int r = 0; r < n; ++r)
        H[(size_t)r * n + k + 1] ^= mul(f, H[(size_t)r * n + i]);
    }
  }
  fe **pol = calloc((size_t)n + 1, sizeof(fe *));
  if (!pol)
    return 0;
  for (int k = 0; k <= n; ++k) {
    pol[k] = calloc((size_t)k + 1, sizeof(fe));
    if (!pol[k]) {
      for (int j = 0; j < k; ++j)
        free(pol[j]);
      free(pol);
      return 0;
    }
  }
  pol[0][0] = 1;
  for (int k = 1; k <= n; ++k) {
    fe prod = 1;
    for (int d = 0; d < k; ++d) {
      pol[k][d + 1] ^= pol[k - 1][d];
      pol[k][d] ^= mul(H[(size_t)(k - 1) * n + k - 1], pol[k - 1][d]);
    }
    for (int i = 1; i <= k - 1; ++i) {
      prod = mul(prod, H[(size_t)(k - i) * n + k - i - 1]);
      if (!prod)
        break;
      fe c = mul(H[(size_t)(k - i - 1) * n + k - 1], prod);
      if (!c)
        continue;
      for (int d = 0; d <= k - i - 1; ++d)
        pol[k][d] ^= mul(c, pol[k - i - 1][d]);
    }
  }
  for (int d = 0; d <= n; ++d)
    g[d] = pol[n][d];
  for (int k = 0; k <= n; ++k)
    free(pol[k]);
  free(pol);
  return 1;
}
#endif /* COMMON_FN_sz_charpoly */

#ifdef COMMON_FN_sz_count_upto
#undef COMMON_FN_sz_count_upto
static int sz_count_upto(int rho) {
  if (rho < 0)
    return 0;
  if (rho > sz_M)
    rho = sz_M;
  return sz_cnt[rho];
}
#endif /* COMMON_FN_sz_count_upto */

#ifdef COMMON_FN_sz_decode
#undef COMMON_FN_sz_decode
static int sz_decode(const fe *r, const int *true_pos, int nerr, int verbose,
                     int list_values, int *nfound_out) {
  const int np = sz_np, nb = sz_nb, M = sz_M, q = sz_q;
  int ok = 0;
  int *nz = malloc((size_t)np * sizeof(int));
  int nzc = 0;
  for (int k = 0; k < np; ++k)
    if (r[k])
      nz[nzc++] = k;
  int nrows = sz_count_upto(sz_rowmax);
  int nl = sz_count_upto(sz_ldeg);
  if (nl > nrows)
    nl = nrows;
  fe **red = calloc((size_t)nrows + 1, sizeof(fe *));
  fe **coef = calloc((size_t)nrows + 1, sizeof(fe *));
  int *piv = malloc(((size_t)nrows + 1) * sizeof(int));
  int *rowc = malloc(((size_t)nb + 1) * sizeof(int));
  fe *pivinv = malloc(((size_t)nrows + 1) * sizeof(fe));
  fe *u = malloc(((size_t)nzc + 1) * sizeof(fe));
  const int maxt = sz_tau + 2;
  int *R = malloc((size_t)(maxt + 1) * sizeof(int)),
      *C = malloc((size_t)(maxt + 1) * sizeof(int));
  fe *xv = calloc((size_t)np, sizeof(fe));
  int *found = malloc((size_t)(maxt + 1) * sizeof(int));
  fe *errv = malloc((size_t)(maxt + 1) * sizeof(fe));
  fe *S0 = NULL, *SX = NULL, *S0i = NULL, *Q = NULL, *gp = NULL, *aug = NULL;
  int *roots = NULL;
  int nfound = 0, overflow = 0, resolved = 0, tt = 0;
  if (!nz || !red || !coef || !piv || !rowc || !pivinv || !u || !R || !C ||
      !xv || !found || !errv)
    goto done;
  for (int j = 0; j < nb; ++j)
    rowc[j] = -1;
  for (int i = 0; i < nrows; ++i) {
    int ncol = sz_count_upto(M - sz_rho[i]);
    red[i] = malloc((size_t)(ncol + 1) * sizeof(fe));
    coef[i] = calloc((size_t)i + 1, sizeof(fe));
    if (!red[i] || !coef[i])
      goto done;
    for (int n = 0; n < nzc; ++n)
      u[n] = mul(r[nz[n]], sz_val[i][nz[n]]);
    for (int j = 0; j < ncol; ++j) {
      fe acc = 0;
      for (int n = 0; n < nzc; ++n)
        acc ^= mul(u[n], sz_val[j][nz[n]]);
      red[i][j] = acc;
    }
    coef[i][i] = 1;
    piv[i] = -1;
    for (int j = 0; j < ncol; ++j) {
      fe v = red[i][j];
      if (!v)
        continue;
      int p = rowc[j];
      if (p >= 0) {
        fe f = mul(v, pivinv[p]);
        for (int jj = j; jj < ncol; ++jj)
          red[i][jj] ^= mul(f, red[p][jj]);
        for (int k = 0; k <= p; ++k)
          coef[i][k] ^= mul(f, coef[p][k]);
      } else {
        piv[i] = j;
        rowc[j] = i;
        pivinv[i] = inv(v);
        break;
      }
    }
  }
  int nloc = 0;
  for (int i = 0; i < nl; ++i)
    if (piv[i] < 0)
      ++nloc;
  for (int i = 0; i < nrows; ++i)
    if (piv[i] >= 0) {
      if (tt >= maxt) {
        if (verbose)
          puts("# SUZUKI: too many pivots (more errors than the designed "
               "bound)");
        goto done;
      }
      R[tt] = i;
      C[tt] = piv[i];
      ++tt;
    }
  if (verbose) {
    printf("# SUZUKI: %d error locators with rho <= %d\n", nloc, sz_ldeg);
    printf("# SUZUKI: staircase of %d elements -> estimated number of errors "
           "t = %d\n",
           tt, tt);
  }
  if (tt == 0) {
    if (verbose)
      puts("# SUZUKI: no errors.");
    ok = (nerr == 0);
    goto done;
  }
  for (int a = 0; a < tt; ++a)
    for (int b = 0; b < tt; ++b)
      if (sz_rho[R[a]] + sz_rho[C[b]] + q > M) {
        if (verbose)
          puts("# SUZUKI: syndromes too short to form the shifted matrix.");
        goto done;
      }
  for (int n = 0; n < nzc; ++n)
    xv[nz[n]] = sz_px[nz[n]];
  S0 = malloc((size_t)tt * tt * sizeof(fe));
  SX = malloc((size_t)tt * tt * sizeof(fe));
  S0i = malloc((size_t)tt * tt * sizeof(fe));
  Q = malloc((size_t)tt * tt * sizeof(fe));
  gp = malloc(((size_t)tt + 1) * sizeof(fe));
  if (!S0 || !SX || !S0i || !Q || !gp)
    goto done;
  for (int a = 0; a < tt; ++a) {
    for (int n = 0; n < nzc; ++n)
      u[n] = mul(r[nz[n]], sz_val[R[a]][nz[n]]);
    for (int b = 0; b < tt; ++b) {
      fe a0 = 0, ax = 0;
      for (int n = 0; n < nzc; ++n) {
        fe t = mul(u[n], sz_val[C[b]][nz[n]]);
        a0 ^= t;
        ax ^= mul(t, xv[nz[n]]);
      }
      S0[(size_t)a * tt + b] = a0;
      SX[(size_t)a * tt + b] = ax;
    }
  }
  if (!sz_mat_inverse(S0, S0i, tt)) {
    if (verbose)
      puts("# SUZUKI: S0 is singular (rank deficient).");
    goto done;
  }
  for (int a = 0; a < tt; ++a)
    for (int b = 0; b < tt; ++b) {
      fe acc = 0;
      for (int k = 0; k < tt; ++k)
        acc ^= mul(S0i[(size_t)a * tt + k], SX[(size_t)k * tt + b]);
      Q[(size_t)a * tt + b] = acc;
    }
  if (!sz_charpoly(Q, tt, gp))
    goto done;
  roots = malloc((size_t)FS * sizeof(int));
  if (!roots)
    goto done;
  int nroots = 0;
  for (int th = 0; th < FS; ++th) {
    fe acc = gp[tt];
    for (int i = tt - 1; i >= 0; --i)
      acc = (fe)(mul(acc, (fe)th) ^ gp[i]);
    if (!acc)
      roots[nroots++] = th;
  }
  if (verbose)
    printf("# SUZUKI: g(theta) of degree %d has %d distinct roots in GF(2^%d)\n",
           tt, nroots, FM);
  for (int m = 0; m < nroots; ++m) {
    int xr = roots[m];
    for (int j = 0; j < sz_count[xr]; ++j) {
      int idx = sz_first[xr] + j, vanish = 1;
      for (int i = 0; i < nl && vanish; ++i) {
        if (piv[i] >= 0)
          continue;
        fe acc = 0;
        for (int k = 0; k <= i; ++k)
          if (coef[i][k])
            acc ^= mul(coef[i][k], sz_val[k][idx]);
        if (acc)
          vanish = 0;
      }
      if (vanish) {
        if (nfound < maxt)
          found[nfound++] = idx;
        else
          overflow = 1;
      }
    }
  }
  if (!overflow && nfound > 0) {
    if (nfound > tt && verbose)
      printf("# SUZUKI: %d common zeros > t = %d: resolving by error values\n",
             nfound, tt);
    int n = nfound, mrows = nb;
    aug = malloc((size_t)mrows * ((size_t)n + 1) * sizeof(fe));
    if (aug) {
      const size_t st = (size_t)n + 1;
      for (int a = 0; a < mrows; ++a) {
        for (int k = 0; k < n; ++k)
          aug[(size_t)a * st + k] = sz_val[a][found[k]];
        fe s = 0;
        for (int i2 = 0; i2 < nzc; ++i2)
          s ^= mul(r[nz[i2]], sz_val[a][nz[i2]]);
        aug[(size_t)a * st + n] = s;
      }
      int good = 1;
      for (int c = 0; c < n && good; ++c) {
        int p = -1;
        for (int a = c; a < mrows; ++a)
          if (aug[(size_t)a * st + c]) {
            p = a;
            break;
          }
        if (p < 0) {
          good = 0;
          break;
        }
        if (p != c)
          for (int k = 0; k <= n; ++k) {
            fe t = aug[(size_t)p * st + k];
            aug[(size_t)p * st + k] = aug[(size_t)c * st + k];
            aug[(size_t)c * st + k] = t;
          }
        fe iv = inv(aug[(size_t)c * st + c]);
        for (int k = c; k <= n; ++k)
          aug[(size_t)c * st + k] = mul(aug[(size_t)c * st + k], iv);
        for (int a = 0; a < mrows; ++a) {
          fe f = aug[(size_t)a * st + c];
          if (a == c || !f)
            continue;
          for (int k = c; k <= n; ++k)
            aug[(size_t)a * st + k] ^= mul(f, aug[(size_t)c * st + k]);
        }
      }
      if (good)
        for (int a = n; a < mrows; ++a)
          if (aug[(size_t)a * st + n]) {
            good = 0;
            break;
          }
      if (good) {
        int keep = 0;
        for (int k = 0; k < n; ++k)
          if (aug[(size_t)k * st + n]) {
            found[keep] = found[k];
            errv[keep] = aug[(size_t)k * st + n];
            ++keep;
          }
        nfound = keep;
        resolved = 1;
      }
    }
    if (!resolved && verbose)
      puts("# SUZUKI: could not compute the error values.");
  }
  if (nfound_out)
    *nfound_out = nfound;
  {
    int same = 0;
    for (int m = 0; m < nfound && resolved; ++m)
      if (r[found[m]] && errv[m] == r[found[m]])
        ++same;
    ok = resolved && !overflow && nfound == nerr && same == nerr;
    if (verbose) {
      if (list_values)
        for (int m = 0; m < nfound; ++m)
          printf("#   decoded error %d: position %d (x=%u,y=%u)  value=%u\n",
                 m + 1, found[m], sz_px[found[m]], sz_py[found[m]],
                 resolved ? errv[m] : 0);
      printf("# SUZUKI %d of %d errors recovered with the correct value, %d "
             "reported -> %s\n",
             same, nerr, nfound, ok ? "OK" : "MISMATCH");
    }
  }
done:
  if (red)
    for (int i = 0; i < nrows; ++i)
      free(red[i]);
  if (coef)
    for (int i = 0; i < nrows; ++i)
      free(coef[i]);
  free(red);
  free(coef);
  free(piv);
  free(rowc);
  free(pivinv);
  free(u);
  free(R);
  free(C);
  free(xv);
  free(found);
  free(errv);
  free(S0);
  free(SX);
  free(S0i);
  free(Q);
  free(gp);
  free(aug);
  free(roots);
  free(nz);
  (void)true_pos;
  return ok;
}
#endif /* COMMON_FN_sz_decode */

#ifdef COMMON_FN_sz_enumerate
#undef COMMON_FN_sz_enumerate
static int sz_enumerate(void) {
  const int q = sz_q, q0 = sz_q0;
  fe *fib = malloc((size_t)FS * (size_t)q * sizeof(fe));
  int *fc = calloc((size_t)FS, sizeof(int));
  sz_first = malloc((size_t)FS * sizeof(int));
  sz_count = malloc((size_t)FS * sizeof(int));
  if (!fib || !fc || !sz_first || !sz_count) {
    free(fib);
    free(fc);
    return -1;
  }
  for (int y = 0; y < FS; ++y) {
    int v = gpow((fe)y, q) ^ y;
    if (fc[v] >= q) {
      free(fib);
      free(fc);
      return -1;
    }
    fib[(size_t)v * q + fc[v]++] = (fe)y;
  }
  size_t total = 0;
  for (int x = 0; x < FS; ++x) {
    int rhs = mul(gpow((fe)x, q0), (fe)(gpow((fe)x, q) ^ x));
    total += (size_t)fc[rhs];
  }
  sz_px = malloc((total + 1) * sizeof(fe));
  sz_py = malloc((total + 1) * sizeof(fe));
  if (!sz_px || !sz_py) {
    free(fib);
    free(fc);
    return -1;
  }
  size_t np = 0;
  for (int x = 0; x < FS; ++x) {
    int rhs = mul(gpow((fe)x, q0), (fe)(gpow((fe)x, q) ^ x));
    sz_first[x] = (int)np;
    sz_count[x] = fc[rhs];
    for (int j = 0; j < fc[rhs]; ++j) {
      sz_px[np] = (fe)x;
      sz_py[np] = fib[(size_t)rhs * q + j];
      ++np;
    }
  }
  sz_np = (int)np;
  free(fib);
  free(fc);
  return 0;
}
#endif /* COMMON_FN_sz_enumerate */

#ifdef COMMON_FN_sz_free_all
#undef COMMON_FN_sz_free_all
static void sz_free_all(void) {
  free(sz_px);
  free(sz_py);
  free(sz_first);
  free(sz_count);
  free(sz_rho);
  free(sz_cnt);
  if (sz_val)
    for (int i = 0; i < sz_nb; ++i)
      free(sz_val[i]);
  free(sz_val);
  sz_px = sz_py = NULL;
  sz_first = sz_count = sz_rho = sz_cnt = NULL;
  sz_val = NULL;
  sz_nb = 0;
}
#endif /* COMMON_FN_sz_free_all */

#ifdef COMMON_FN_sz_mat_inverse
#undef COMMON_FN_sz_mat_inverse
static int sz_mat_inverse(const fe *m, fe *out, int n) {
  fe *wk = malloc((size_t)n * n * sizeof(fe));
  if (!wk)
    return 0;
  memcpy(wk, m, (size_t)n * n * sizeof(fe));
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j)
      out[(size_t)i * n + j] = 0;
    out[(size_t)i * n + i] = 1;
  }
  for (int c = 0; c < n; ++c) {
    int p = -1;
    for (int r = c; r < n; ++r)
      if (wk[(size_t)r * n + c]) {
        p = r;
        break;
      }
    if (p < 0) {
      free(wk);
      return 0;
    }
    if (p != c)
      for (int i = 0; i < n; ++i) {
        fe t = wk[(size_t)p * n + i];
        wk[(size_t)p * n + i] = wk[(size_t)c * n + i];
        wk[(size_t)c * n + i] = t;
        t = out[(size_t)p * n + i];
        out[(size_t)p * n + i] = out[(size_t)c * n + i];
        out[(size_t)c * n + i] = t;
      }
    fe iv = inv(wk[(size_t)c * n + c]);
    for (int i = 0; i < n; ++i) {
      wk[(size_t)c * n + i] = mul(wk[(size_t)c * n + i], iv);
      out[(size_t)c * n + i] = mul(out[(size_t)c * n + i], iv);
    }
    for (int r = 0; r < n; ++r) {
      fe f = wk[(size_t)r * n + c];
      if (r == c || !f)
        continue;
      for (int i = 0; i < n; ++i) {
        wk[(size_t)r * n + i] ^= mul(f, wk[(size_t)c * n + i]);
        out[(size_t)r * n + i] ^= mul(f, out[(size_t)c * n + i]);
      }
    }
  }
  free(wk);
  return 1;
}
#endif /* COMMON_FN_sz_mat_inverse */

#ifdef COMMON_FN_term
#undef COMMON_FN_term
mterm
term (MP f, unsigned int i)
{

  return f.x[i];

}
#endif /* COMMON_FN_term */

#ifdef COMMON_FN_test
#undef COMMON_FN_test
int
test (unsigned short x, unsigned short y)
{
  int count = 0, f1, f2, f3;

  f1 = gf[mlt (x, x)];
  f2 = gf[mlt (3, x)];
  f3 = gf[mlt (6, y)];

  if ((f1 ^ f2 ^ f3) == 0)
    {
      printf ("%d %d\n", gf[x], gf[y]);
      count++;
    }

  return count;
}
#endif /* COMMON_FN_test */

#ifdef COMMON_FN_total_time
#undef COMMON_FN_total_time
static double total_time(const Result *R) {
  return R->t_main + R->t_extract + R->t_resolve;
}
#endif /* COMMON_FN_total_time */

#ifdef COMMON_FN_trace2
#undef COMMON_FN_trace2
static int trace2(int z, int r) {
  int s = 0;
  for (int i = 0; i < r; ++i) {
    s ^= z;
    z = gf_mul(z, z);
  }
  return s;
}
#endif /* COMMON_FN_trace2 */

#ifdef COMMON_FN_vaxpy_b
#undef COMMON_FN_vaxpy_b
static void vaxpy_b(fe *f, fe c, const fe *piv, int bpiv) {
  if (!use_poly) {
    vec_axpy(f, c, piv);
    return;
  }
  for (int p = 0; p < pp_upto[bpiv]; ++p)
    if (piv[p])
      f[p] ^= mul(c, piv[p]);
}
#endif /* COMMON_FN_vaxpy_b */

#ifdef COMMON_FN_vec_diff
#undef COMMON_FN_vec_diff
void
vec_diff (unsigned short a[N], unsigned short b[N])
{
  /* Calcurate the difference of two vectors. Be caution that b[N] changes. */
  for (int i = 0; i < N; i++)
    {
      b[i] ^= a[i];
    }
}
#endif /* COMMON_FN_vec_diff */

#ifdef COMMON_FN_vmul_b
#undef COMMON_FN_vmul_b
static void vmul_b(fe *out, int c, const fe *f, int bsrc) {
  if (!use_poly) {
    vec_mul(out, basis[idx_of_ord[c]].val, f);
    return;
  }
  int r = pp_rep[c], ri = pp_i[r], rj = pp_j[r];
  for (int p = 0; p < pp_upto[bsrc]; ++p)
    if (f[p])
      out[pp_shift(p, ri, rj)] = f[p];
}
#endif /* COMMON_FN_vmul_b */

#ifdef COMMON_FN_vnew
#undef COMMON_FN_vnew
static fe *vnew(void) {
  size_t n = (size_t)(npts > NPT ? npts : NPT);
  fe *v = calloc(n, sizeof(fe));
  if (!v) {
    fprintf(stderr, "out of memory\n");
    exit(1);
  }
  return v;
}
#endif /* COMMON_FN_vnew */

#ifdef COMMON_FN_xdisc_b
#undef COMMON_FN_xdisc_b
static fe xdisc_b(const fe *f, int b, int m, int n) {
  if (use_poly)
    return poly_xdisc(f, b, m);
  return xdisc(f, m, n);
}
#endif /* COMMON_FN_xdisc_b */
