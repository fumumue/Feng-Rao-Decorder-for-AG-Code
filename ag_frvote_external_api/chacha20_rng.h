#ifndef CHACHA20_RNG_H
#define CHACHA20_RNG_H

/*
 * Header-only, portable RFC 8439 ChaCha20 stream generator.
 *
 * Include this header in any C translation unit that needs the API; no
 * separate object file or library is required. Each chacha20_rng object owns
 * its own key, nonce, counter and output buffer.
 *
 * IMPORTANT: ChaCha20 is a deterministic stream cipher, not an entropy source.
 * Callers must get the 32-byte key from an OS CSPRNG or secure key store, and
 * must never reuse a key/nonce pair. This module does not obtain entropy or
 * allocate nonces.
 */
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  uint32_t key[8];
  uint32_t nonce[3];
  uint64_t next_counter; /* 0..2^32; 2^32 means the stream is exhausted */
  uint8_t block[64];
  size_t offset;          /* next unread byte; 64 means no buffered bytes */
  int initialized;
} chacha20_rng;

static inline uint32_t chacha20_rng_load32_le(const uint8_t *p) {
  return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) |
         ((uint32_t)p[3] << 24);
}

static inline void chacha20_rng_store32_le(uint8_t *p, uint32_t x) {
  p[0] = (uint8_t)x;
  p[1] = (uint8_t)(x >> 8);
  p[2] = (uint8_t)(x >> 16);
  p[3] = (uint8_t)(x >> 24);
}

static inline uint32_t chacha20_rng_rotl32(uint32_t x, unsigned n) {
  return (x << n) | (x >> (32u - n));
}

#define CHACHA20_RNG_QR(a, b, c, d) do { \
  (a) += (b); (d) ^= (a); (d) = chacha20_rng_rotl32((d), 16); \
  (c) += (d); (b) ^= (c); (b) = chacha20_rng_rotl32((b), 12); \
  (a) += (b); (d) ^= (a); (d) = chacha20_rng_rotl32((d), 8);  \
  (c) += (d); (b) ^= (c); (b) = chacha20_rng_rotl32((b), 7);  \
} while (0)

static inline void chacha20_rng_block(const chacha20_rng *rng,
                                      uint32_t counter, uint8_t out[64]) {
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
    CHACHA20_RNG_QR(x[0], x[4], x[8], x[12]);
    CHACHA20_RNG_QR(x[1], x[5], x[9], x[13]);
    CHACHA20_RNG_QR(x[2], x[6], x[10], x[14]);
    CHACHA20_RNG_QR(x[3], x[7], x[11], x[15]);
    CHACHA20_RNG_QR(x[0], x[5], x[10], x[15]);
    CHACHA20_RNG_QR(x[1], x[6], x[11], x[12]);
    CHACHA20_RNG_QR(x[2], x[7], x[8], x[13]);
    CHACHA20_RNG_QR(x[3], x[4], x[9], x[14]);
  }
  for (int i = 0; i < 16; ++i)
    chacha20_rng_store32_le(out + 4 * i, x[i] + initial[i]);
  memset(x, 0, sizeof x);
  memset(initial, 0, sizeof initial);
}

/* Initialize using a 256-bit key, a 96-bit nonce, and a 32-bit block counter.
 * Returns 0 on success, -1 for invalid pointers. */
static inline int chacha20_rng_init(chacha20_rng *rng, const uint8_t key[32],
                                    const uint8_t nonce[12],
                                    uint32_t initial_counter) {
  if (!rng || !key || !nonce)
    return -1;
  memset(rng, 0, sizeof *rng);
  for (int i = 0; i < 8; ++i)
    rng->key[i] = chacha20_rng_load32_le(key + 4 * i);
  for (int i = 0; i < 3; ++i)
    rng->nonce[i] = chacha20_rng_load32_le(nonce + 4 * i);
  rng->next_counter = initial_counter;
  rng->offset = sizeof rng->block;
  rng->initialized = 1;
  return 0;
}

/* Fill dst with len bytes. Streaming reads of any length are supported.
 * Returns -1 on invalid state/pointers or counter exhaustion. Capacity is
 * checked before changing the generator state. */
static inline int chacha20_rng_read(chacha20_rng *rng, void *dst, size_t len) {
  if (!rng || !rng->initialized || (len && !dst))
    return -1;
  if (len == 0)
    return 0;

  size_t buffered = rng->offset < sizeof rng->block
                        ? sizeof rng->block - rng->offset
                        : 0;
  size_t missing = len > buffered ? len - buffered : 0;
  uint64_t blocks = (uint64_t)(missing / sizeof rng->block) +
                    (missing % sizeof rng->block != 0);
  if (rng->next_counter > (UINT64_C(1) << 32) ||
      blocks > (UINT64_C(1) << 32) - rng->next_counter)
    return -1;

  uint8_t *out = (uint8_t *)dst;
  while (len) {
    if (rng->offset == sizeof rng->block) {
      chacha20_rng_block(rng, (uint32_t)rng->next_counter, rng->block);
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

/* Clear key material and buffered output from the RNG object. */
static inline void chacha20_rng_clear(chacha20_rng *rng) {
  if (rng)
    memset(rng, 0, sizeof *rng);
}

#undef CHACHA20_RNG_QR

#ifdef __cplusplus
}
#endif
#endif /* CHACHA20_RNG_H */
