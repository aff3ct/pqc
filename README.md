# AFF3CT Post-Quantum Cryptography Modules

This repository provides **StreamPU modules for post-quantum cryptography (PQC)** within the
[AFF3CT](https://aff3ct.github.io/) ecosystem.

Current implementations: [BIKE](https://bikesuite.org/), [Classic McEliece](https://classic.mceliece.org/index.html),
[HQC](https://pqc-hqc.org/), and **ML-KEM-768** specified by [NIST FIPS 203](https://doi.org/10.6028/NIST.FIPS.203).

> ML-KEM is a key-encapsulation mechanism, not public-key encryption. Only ML-KEM-768 is currently
> integrated. ML-KEM-512 and ML-KEM-1024 are not claimed to be supported.

## Dependencies

The code-based modules require GF2X (tested with 1.3.0), NTL (11.5.1, built with GF2X support),
FLINT (3.1.3), and [StreamPU](https://github.com/aff3ct/StreamPU) (1.7.3). GF2X and FLINT are
detected through `pkg-config`; NTL is located through `NTL_DIR`. StreamPU can be installed and
located using `CMAKE_PREFIX_PATH`, or checked out as a Git repository in `streampu/`.

ML-KEM's arithmetic/hash implementation is self-contained and adds no cryptographic library dependency.

## Build and test

```sh
export NTL_DIR="<NTL installation prefix>"
export PKG_CONFIG_PATH="<GF2X pkgconfig>:<FLINT/GMP/MPFR pkgconfig>:${PKG_CONFIG_PATH}"
export CMAKE_PREFIX_PATH="<StreamPU installation prefix>:${CMAKE_PREFIX_PATH}"

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
cmake --install build
```

See [tests/README.md](tests/README.md) for the validation matrix, independent differential test,
sanitizer instructions, and the checklist for contributing another PQC scheme.

## ML-KEM-768 StreamPU API

Three StreamPU tasks expose the FIPS 203 internal deterministic interfaces:

| Task | Inputs | Outputs |
|---|---|---|
| `MLKEM_KeyGen` | `d || z` (64 bytes) | `ek` (1184 bytes), `dk` (2400 bytes) |
| `MLKEM_Encaps` | `ek` (1184 bytes), `m` (32 bytes) | `ct` (1088 bytes), `ss` (32 bytes) |
| `MLKEM_Decaps` | `dk` (2400 bytes), `ct` (1088 bytes) | `ss` (32 bytes) |

The `pqc-mlkem` example composes KeyGen -> Encaps -> Decaps in one StreamPU sequence and checks
that both parties derive the same shared secret. It obtains `d || z` and `m` from the
CSPRNG-backed `RandomVector` module; it is not a network protocol and it does not authenticate a peer.

**Randomness contract:** the `pqc-mlkem` example uses the existing `RandomVector` module
for `d || z` and `m`. Its `random_bytes()` backend obtains bytes from the operating-system CSPRNG:
Linux `getrandom()`, macOS/BSD `arc4random_buf()`, or Windows `BCryptGenRandom()`.
The existing `RandomVector<int>` socket type is preserved; ML-KEM validates each value is in
[0, 255] and converts it to a byte before calling the deterministic FIPS 203 interface.

These values are generated once per graph execution, not in an AES/video `work()` loop. CSPRNG
failures are propagated as exceptions; there is no fallback to `mt19937` for ML-KEM coins.
The generic `random_bits()`, BIKE/CM fixed-weight samplers, and other legacy random helpers have
not all been audited or upgraded by this change.

## Security scope

KATs and differential tests verify functional outputs only. They do not prove constant-time execution,
side-channel resistance, memory erasure, peer authentication, or FIPS validation/certification.
Branchless source code is not a machine-code constant-time proof. See [tests/README.md](tests/README.md).

## License

MIT.
