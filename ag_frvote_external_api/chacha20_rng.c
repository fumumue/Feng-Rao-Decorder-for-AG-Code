#include "chacha20_rng.h"

#include <string.h>

static uint32_t load32_le(const uint8_t *p) {
  return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) |
         ((uint32_t)p[3] << 24);
}

static void store32_le(uint8_t *p, uint32_t x) {
  p[0] = (uint8_t)x;
  p[1] = (uint8_t)(x >> 8);
  p[2] = (uint8_t)(x >> 16);
  p[3] = (uint8_t)(x >> 24);
}

static uint32_t rotl32(uint32_t x, unsigned n) {
  return (x << n) | (x >> (32u - n));
}

#define QR(a, b, c, d) do { \
  a += b; d ^= a; d = rotl32(d, 16); \
  c += d; b ^= c; b = rotl32(b, 12); \
  a += b; d ^= a; d = rotl32(d, 8);  \
  c += d; b ^= c; b = rotl32(b, 7);  \
} while (0)

static void chacha20_block(const chacha20_rng *rng, uint32_t counter,
                           uint8_t out[64]) {
  static const uint32_t sigma[4] = {
      UINT32_C(0x61707865), UINT32_C(0x3320646e),
      UINT32_C(0x79622d32), UINT32_C(0x6b206574)};
  uint32_t x[16], initial[16];
  for (int i = 0; i < 4; ++i)
    initial[i] = sigma[i];
  for (int i = 0; i < 8; ++i)
    initial[4 + i] = rng->key[i];
  initial[12] = counter;
  initial[13] = rng->nonce[0];
  initial[14] = rng->nonce[1];
  initial[15] = rng->nonce[2];
  memcpy(x, initial, sizeof x);

  for (int i = 0; i < 10; ++i) {
    QR(x[0], x[4], x[8], x[12]);
    QR(x[1], x[5], x[9], x[13]);
    QR(x[2], x[6], x[10], x[14]);
    QR(x[3], x[7], x[11], x[15]);
    QR(x[0], x[5], x[10], x[15]);
    QR(x[1], x[6], x[11], x[12]);
    QR(x[2], x[7], x[8], x[13]);
    QR(x[3], x[4], x[9], x[14]);
  }
  for (int i = 0; i < 16; ++i)
    store32_le(out + 4 * i, x[i] + initial[i]);
  memset(x, 0, sizeof x);
  memset(initial, 0, sizeof initial);
}
#undef QR

int chacha20_rng_init(chacha20_rng *rng, const uint8_t key[32],
                      const uint8_t nonce[12], uint32_t initial_counter) {
  if (!rng || !key || !nonce)
    return -1;
  memset(rng, 0, sizeof *rng);
  for (int i = 0; i < 8; ++i)
    rng->key[i] = load32_le(key + 4 * i);
  for (int i = 0; i < 3; ++i)
    rng->nonce[i] = load32_le(nonce + 4 * i);
  rng->next_counter = initial_counter;
  rng->offset = sizeof rng->block;
  rng->initialized = 1;
  return 0;
}

int chacha20_rng_read(chacha20_rng *rng, void *dst, size_t len) {
  if (!rng || !rng->initialized || (len && !dst))
    return -1;
  if (len == 0)
    return 0;

  /* Check the complete request before changing state. */
  size_t buffered = rng->offset < sizeof rng->block
                        ? sizeof rng->block - rng->offset
                        : 0;
  size_t missing = len > buffered ? len - buffered : 0;
  uint64_t blocks = (uint64_t)(missing / sizeof rng->block) +
                    (missing % sizeof rng->block != 0);
  if (blocks > (UINT64_C(1) << 32) - rng->next_counter)
    return -1;

  uint8_t *out = dst;
  while (len) {
    if (rng->offset == sizeof rng->block) {
      chacha20_block(rng, (uint32_t)rng->next_counter, rng->block);
      ++rng->next_counter;
      rng->offset = 0;
    }
    size_t available = sizeof rng->block - rng->offset;
    size_t take = len < available ? len : available;
    memcpy(out, rng->block + rng->offset, take);
    out += take;
    len -= take;
    rng->offset += take;
  }
  return 0;
}

void chacha20_rng_clear(chacha20_rng *rng) {
  if (rng)
    memset(rng, 0, sizeof *rng);
}
