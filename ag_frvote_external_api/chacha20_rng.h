#ifndef CHACHA20_RNG_H
#define CHACHA20_RNG_H

/* Portable RFC 8439 ChaCha20 stream generator.
 *
 * The 32-byte key must be generated from a cryptographically secure source.
 * The 12-byte nonce must be unique for every stream under the same key.
 * This module does not obtain entropy or manage nonce uniqueness for callers.
 */
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  uint32_t key[8];
  uint32_t nonce[3];
  uint64_t next_counter; /* permits detecting exhaustion at 2^32 blocks */
  uint8_t block[64];
  size_t offset;          /* next unread byte; 64 means no buffered bytes */
  int initialized;
} chacha20_rng;

/* Initialize a stream at the supplied 32-bit block counter. Returns 0 on
 * success, -1 for invalid pointers. The common initial counter is zero. */
int chacha20_rng_init(chacha20_rng *rng, const uint8_t key[32],
                      const uint8_t nonce[12], uint32_t initial_counter);

/* Fill dst with len bytes. Returns 0 on success; returns -1 on invalid state,
 * invalid pointers, or if the request would exhaust/wrap the 32-bit counter.
 * A failed capacity check leaves the generator unchanged. */
int chacha20_rng_read(chacha20_rng *rng, void *dst, size_t len);

/* Clear key material and internal buffered output. */
void chacha20_rng_clear(chacha20_rng *rng);

#ifdef __cplusplus
}
#endif
#endif
