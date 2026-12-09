# ChaCha20 CSPRNG module (csprng branch)

This directory now includes a small, standalone, portable ChaCha20 stream
module that C applications can link directly. It implements the RFC 8439
20-round ChaCha20 block function and accepts a 32-byte (256-bit) key and a
12-byte nonce.

## Build and test

From this directory:

```sh
make test-csprng
```

This compiles the module with strict warnings and runs the RFC 8439 block test
vector, plus a split-read consistency test. To link it into another C program:

```sh
cc -std=c11 -O2 -Wall -Wextra -Werror -I. your_program.c chacha20_rng.c -o your_program
```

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

`chacha20_rng_read` supports streaming reads of arbitrary sizes and returns an
error rather than wrapping the 32-bit block counter. `chacha20_rng_clear`
zeros the structure. This module deliberately does not choose an OS entropy
source or generate/manage nonces: callers must obtain keys securely and ensure
nonce uniqueness. A fixed key is useful for reproducible simulations but is
not a secure key-management strategy.

## Integration status

The module is an independent linkable API. The existing `unified_codes.c`
experiment code still uses its legacy RNG paths; they have not yet been routed
through this module. Do not treat the current application executable as having
been converted to a CSPRNG until that integration and its tests are completed.
