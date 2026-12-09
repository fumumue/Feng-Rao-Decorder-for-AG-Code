#include "chacha20_rng.h"

#include <stdio.h>
#include <string.h>

int chacha20_peer_first_byte(void);

static int from_hex(const char *s, uint8_t *out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    unsigned x;
    if (sscanf(s + 2 * i, "%2x", &x) != 1)
      return -1;
    out[i] = (uint8_t)x;
  }
  return s[2 * n] == '\0' ? 0 : -1;
}

int main(void) {
  /* RFC 8439, section 2.3.2, block-function test vector. */
  static const char key_hex[] =
      "000102030405060708090a0b0c0d0e0f"
      "101112131415161718191a1b1c1d1e1f";
  static const char nonce_hex[] = "000000090000004a00000000";
  static const char expected_hex[] =
      "10f1e7e4d13b5915500fdd1fa32071c4"
      "c7d1f4c733c068030422aa9ac3d46c4e"
      "d2826446079faa0914c2d705d98b02a2"
      "b5129cd1de164eb9cbd083e8a2503c4e";
  uint8_t key[32], nonce[12], expected[64], got[64], split[64];
  chacha20_rng rng, rng_split;
  if (from_hex(key_hex, key, sizeof key) ||
      from_hex(nonce_hex, nonce, sizeof nonce) ||
      from_hex(expected_hex, expected, sizeof expected))
    return 1;
  if (chacha20_rng_init(&rng, key, nonce, 1) != 0 ||
      chacha20_rng_read(&rng, got, sizeof got) != 0 ||
      memcmp(got, expected, sizeof got) != 0) {
    fputs("RFC 8439 block vector failed\n", stderr);
    return 1;
  }

  if (chacha20_rng_init(&rng, key, nonce, 0) != 0 ||
      chacha20_rng_init(&rng_split, key, nonce, 0) != 0 ||
      chacha20_rng_read(&rng, got, sizeof got) != 0 ||
      chacha20_rng_read(&rng_split, split, 13) != 0 ||
      chacha20_rng_read(&rng_split, split + 13, sizeof split - 13) != 0 ||
      memcmp(got, split, sizeof got) != 0) {
    fputs("stream/split-read consistency test failed\n", stderr);
    return 1;
  }
  if (chacha20_peer_first_byte() != 0x76) {
    fputs("multi-translation-unit/header-only test failed\n", stderr);
    return 1;
  }

  chacha20_rng_clear(&rng);
  if (chacha20_rng_read(&rng, got, 1) == 0) {
    fputs("cleared-state test failed\n", stderr);
    return 1;
  }
  puts("ChaCha20 CSPRNG tests passed");
  return 0;
}
