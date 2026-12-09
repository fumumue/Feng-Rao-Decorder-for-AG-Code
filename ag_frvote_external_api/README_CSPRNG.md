# ChaCha20 CSPRNG module (csprng branch)

`chacha20_rng.h` is a portable, header-only implementation of the RFC 8439
20-round ChaCha20 stream function. Any C module can `#include "chacha20_rng.h"`
and use its own `chacha20_rng` instance; no library or extra object file is
needed. It accepts a 32-byte (256-bit) key and a 12-byte nonce.

## Build and test

From this directory:

```sh
make test-csprng
```

This compiles two separate C translation units with strict warnings, links them
without a ChaCha20 implementation object, and tests the RFC 8439 block vector,
split reads, and multi-module header use.

Minimal use:

```c
#include "chacha20_rng.h"

uint8_t key[32];       /* obtain from an OS CSPRNG or a secure key store */
uint8_t nonce[12];     /* unique for this key; never reuse a key/nonce pair */
chacha20_rng rng;
uint8_t bytes[128];

if (chacha20_rng_init(&rng, key, nonce, 0) != 0 ||
    chacha20_rng_read(&rng, bytes, sizeof bytes) != 0) {
    /* handle initialization/read failure */
}
chacha20_rng_clear(&rng);
```

The API supports streaming reads of arbitrary sizes and detects exhaustion
instead of wrapping the 32-bit block counter. `chacha20_rng_clear` zeros the
state. Each translation unit may include this header; each stream should use a
unique key/nonce pair. The module deliberately does not choose an OS entropy
source or generate/manage nonces. A fixed key is useful for reproducible
simulations but is not secure key management.

## Integration status

The module is an independent, linkable header API. The existing
`unified_codes.c` experiment code still uses legacy RNG paths; they have not
yet been routed through this module. Do not treat the current application
executable as fully CSPRNG-backed until that integration and its tests are
completed.
