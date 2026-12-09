/* csprng.h : 256ビットのシードで決まる暗号論的乱数生成器 (ChaCha20, fast key erasure)
 *
 *  - シードは32バイト(256ビット)。同じシードなら必ず同じ列が出る(再現実験用)。
 *  - 構成: 鍵を使って ChaCha20 で 512バイト作り、先頭32バイトを「次の鍵」にして、
 *          残りの480バイトを出力に回す。使い終わった鍵はメモリ上に残らない。
 *  - csprng_init_os() は OS の乱数からシードを作る(鍵生成など、再現が不要なとき用)。
 *  - 使い方: #include "csprng.h" を1つの .c で書く(static inline なので複数でも可)。
 *
 *  注意: シードは秘密にすること。同じシードを別の用途で使い回さないこと。
 *        乱数列の再現性が必要なテスト用と、本番の鍵生成用は、シードを必ず分けること。
 */
#ifndef CSPRNG_H
#define CSPRNG_H
#include <stdint.h>
#include <stddef.h>
#include <string.h>
#include <stdlib.h>
#include <errno.h>
#include <stdio.h>
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
#  include <stdlib.h>
#elif defined(__linux__)
#  include <sys/random.h>
#endif

#define CSPRNG_SEED_BYTES 32
#define CSPRNG_BUF_BYTES 512

typedef struct {
    uint8_t key[32];
    uint8_t buf[CSPRNG_BUF_BYTES];
    size_t  pos;                    /* buf の使用済み位置。pos==CSPRNG_BUF_BYTES で空 */
} csprng_t;

/* ---- ChaCha20 ブロック関数 (RFC 8439) ---- */
#define CSP_ROTL(v, n) (((v) << (n)) | ((v) >> (32 - (n))))
#define CSP_QR(a, b, c, d) \
    a += b; d ^= a; d = CSP_ROTL(d, 16); \
    c += d; b ^= c; b = CSP_ROTL(b, 12); \
    a += b; d ^= a; d = CSP_ROTL(d, 8);  \
    c += d; b ^= c; b = CSP_ROTL(b, 7)

static inline uint32_t csp_load32(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}
static inline void csp_store32(uint8_t *p, uint32_t v) {
    p[0] = (uint8_t)v; p[1] = (uint8_t)(v >> 8); p[2] = (uint8_t)(v >> 16); p[3] = (uint8_t)(v >> 24);
}

/* key: 32バイト, counter: 32ビット, nonce: 12バイト -> out: 64バイト */
static inline void chacha20_block(uint8_t out[64], const uint8_t key[32],
                                  uint32_t counter, const uint8_t nonce[12]) {
    uint32_t s[16], x[16];
    s[0] = 0x61707865; s[1] = 0x3320646e; s[2] = 0x79622d32; s[3] = 0x6b206574;
    for (int i = 0; i < 8; i++) s[4 + i] = csp_load32(key + 4 * i);
    s[12] = counter;
    for (int i = 0; i < 3; i++) s[13 + i] = csp_load32(nonce + 4 * i);
    memcpy(x, s, sizeof x);
    for (int r = 0; r < 10; r++) {
        CSP_QR(x[0], x[4], x[8],  x[12]); CSP_QR(x[1], x[5], x[9],  x[13]);
        CSP_QR(x[2], x[6], x[10], x[14]); CSP_QR(x[3], x[7], x[11], x[15]);
        CSP_QR(x[0], x[5], x[10], x[15]); CSP_QR(x[1], x[6], x[11], x[12]);
        CSP_QR(x[2], x[7], x[8],  x[13]); CSP_QR(x[3], x[4], x[9],  x[14]);
    }
    for (int i = 0; i < 16; i++) csp_store32(out + 4 * i, x[i] + s[i]);
}

/* 鍵から 512バイトを作り、先頭32バイトを次の鍵にし、残りを出力用にする */
static inline void csprng_refill(csprng_t *g) {
    static const uint8_t nonce[12] = {0};
    for (uint32_t i = 0; i < CSPRNG_BUF_BYTES / 64; i++)
        chacha20_block(g->buf + 64 * i, g->key, i, nonce);
    memcpy(g->key, g->buf, 32);
    volatile uint8_t *v = g->buf;               /* 鍵に使った部分を消す */
    for (int i = 0; i < 32; i++) v[i] = 0;
    g->pos = 32;
}

/* 256ビット(32バイト)のシードで初期化 */
static inline void csprng_init(csprng_t *g, const uint8_t seed[CSPRNG_SEED_BYTES]) {
    memcpy(g->key, seed, 32);
    g->pos = CSPRNG_BUF_BYTES;
}

/* OS の乱数から取った256ビットで初期化 */
static inline void csprng_init_os(csprng_t *g) {
    uint8_t seed[32];
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__) || defined(__NetBSD__)
    arc4random_buf(seed, sizeof seed);
#elif defined(__linux__)
    size_t n = 0;
    while (n < sizeof seed) {
        ssize_t r = getrandom(seed + n, sizeof seed - n, 0);
        if (r < 0) { if (errno == EINTR) continue; abort(); }
        n += (size_t)r;
    }
#else
#  error "この環境の OS 乱数が未対応です。csprng_init() に自分でシードを渡してください"
#endif
    csprng_init(g, seed);
    volatile uint8_t *v = seed;
    for (int i = 0; i < 32; i++) v[i] = 0;
}

static inline void csprng_bytes(csprng_t *g, void *dst, size_t n) {
    uint8_t *p = (uint8_t *)dst;
    while (n) {
        if (g->pos >= CSPRNG_BUF_BYTES) csprng_refill(g);
        size_t k = CSPRNG_BUF_BYTES - g->pos;
        if (k > n) k = n;
        memcpy(p, g->buf + g->pos, k);
        memset(g->buf + g->pos, 0, k);           /* 出した分は消す */
        g->pos += k; p += k; n -= k;
    }
}

static inline uint64_t csprng_u64(csprng_t *g) {
    uint8_t b[8]; uint64_t v = 0;
    csprng_bytes(g, b, 8);
    for (int i = 7; i >= 0; i--) v = (v << 8) | b[i];
    return v;
}

/* 0..n-1 の一様乱数 (n>0)。% n の偏りを棄却法で避ける */
static inline uint64_t csprng_below(csprng_t *g, uint64_t n) {
    uint64_t t = (0 - n) % n, x;                 /* t = 2^64 mod n */
    do { x = csprng_u64(g); } while (x < t);
    return x % n;
}

/* 0..n-1 の並べ替え(Fisher-Yates)。a は長さ n の配列 */
static inline void csprng_shuffle_u16(csprng_t *g, uint16_t *a, size_t n) {
    for (size_t i = n; i > 1; i--) {
        size_t j = (size_t)csprng_below(g, i);
        uint16_t t = a[i - 1]; a[i - 1] = a[j]; a[j] = t;
    }
}

/* ======================================================================
 *  rand() / srand() の置き換え用(プログラム全体で1つの乱数生成器を使う)
 *
 *   csp_srand(seed)  : srand(seed) の代わり
 *   csp_srand_auto() : srand(time) や srand(clock()) の代わり(毎回違う列)
 *   csp_rand()       : rand() の代わり。0 〜 0x7fffffff の値を返す
 *
 *  256ビットのシードを指定するには、環境変数 CSPRNG_SEED に16進数64文字を入れる。
 *      CSPRNG_SEED=000102...1f ./program
 *  CSPRNG_SEED があれば、csp_srand(seed) の seed は使われず、それが最優先になる。
 *  CSPRNG_SEED が無いとき:
 *    - csp_srand(seed)  : 32ビットの seed から決まる列(再現実験用。安全性は32ビット分しかない)
 *    - csp_srand_auto() と、srand を呼ばずに csp_rand() を呼んだとき : OS の乱数(毎回違う)
 * ====================================================================== */
static csprng_t csp_g_state;
static int csp_g_ready = 0;

static inline int csp_hexval(int c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

/* 環境変数 CSPRNG_SEED から256ビットを読む。無ければ0、あれば1。書式が不正ならエラー終了 */
static inline int csp_seed_from_env(uint8_t seed[32]) {
    const char *e = getenv("CSPRNG_SEED");
    if (!e || !*e) return 0;
    size_t n = strlen(e);
    if (n != 64) { fprintf(stderr, "CSPRNG_SEED は16進数64文字(256ビット)で指定してください\n"); exit(2); }
    for (int i = 0; i < 32; i++) {
        int h = csp_hexval((unsigned char)e[2 * i]), l = csp_hexval((unsigned char)e[2 * i + 1]);
        if (h < 0 || l < 0) { fprintf(stderr, "CSPRNG_SEED に16進数以外の文字があります\n"); exit(2); }
        seed[i] = (uint8_t)(h * 16 + l);
    }
    return 1;
}

static inline void csp_srand(unsigned s) {
    uint8_t seed[32];
    if (!csp_seed_from_env(seed)) {
        memset(seed, 0, sizeof seed);
        csp_store32(seed, (uint32_t)s);
    }
    csprng_init(&csp_g_state, seed);
    csp_g_ready = 1;
}

static inline void csp_srand_auto(void) {
    uint8_t seed[32];
    if (csp_seed_from_env(seed)) csprng_init(&csp_g_state, seed);
    else csprng_init_os(&csp_g_state);
    csp_g_ready = 1;
}

static inline int csp_rand(void) {
    uint32_t v;
    if (!csp_g_ready) csp_srand_auto();
    csprng_bytes(&csp_g_state, &v, 4);
    return (int)(v & 0x7fffffffu);
}

#endif /* CSPRNG_H */
