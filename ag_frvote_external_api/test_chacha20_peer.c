#include "chacha20_rng.h"

int chacha20_peer_first_byte(void) {
  const uint8_t key[32] = {0};
  const uint8_t nonce[12] = {0};
  uint8_t byte = 0;
  chacha20_rng rng;
  if (chacha20_rng_init(&rng, key, nonce, 0) != 0 ||
      chacha20_rng_read(&rng, &byte, sizeof byte) != 0)
    return -1;
  chacha20_rng_clear(&rng);
  return byte;
}
