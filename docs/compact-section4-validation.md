# Section 4 validation

The implementation starts at `ecea880e1200b2fd20804891f6f0a6d0287bf1a0`,
with the unsigned Level III field correction in `f8698ff`. The baseline was
`8f58d40328fd2e5bce33e3d388a8227bd17e83f5`. Local runs used Debian 13
on x86-64, GCC 14.2.0, CMake 3.31.10 and Ninja 1.13.0. Precomputation used
SageMath 10.8 and the dependency revisions in the parameter manifests.

## Parameter and oracle checks

| Level | Parameter manifest SHA-256 |
| --- | --- |
| I | `3fc5db6de2f95d96e1f395e6dbb2ed6347653de5d00b0f282d39d22ff039e802` |
| III | `07de573374f070ace66cef6ae8e3f67be1c4c4d12810edec2e4428292384137f` |
| V | `8f85db7bb3690fe469b7e1bc22dca0e0c90b8e08ea1e91cb064bbc8b971b0f51` |

- `python3 scripts/precomp/check_section4_bounds.py` passed the exact and
  outward-rounded bounds and verified the generated outputs against their
  recorded SHA-256 digests.
- Sage confirmed primality of each `p` and the least prime above
  `p * 2^(2 * lambda)`. The generator checked connecting-ideal order and norm,
  curve and pairing data, and signed fixed-width round trips.
- `cmake --build build-precomp --target precomp --parallel 2` reproduced
  all three parameter manifests byte for byte in a fresh directory.
  The bound checker verified every regenerated file against its digest.
  The field kernel importer also reproduced its committed output.
- The quaternion test binary at each level passed `--seed=1
  --ml2-correctness-only`. These tests retain the independent canonical HNF
  span oracle. They also check exact rational reducedness, the order metric,
  dependent columns, large exponents, rounding ties and failure publication.
- The direct sampler fixture enumerates one representative of each box
  proposal and checks the inclusive norm boundary, zero, both coordinate
  signs, the exact denominator, RNG failure and the near-capacity screen.
- The modular-arithmetic oracle passed at all three widths. It checks two
  residue vectors with different divisibility by `N^2` and an ordered modular
  product with a negative operand, an `N`-lift and an aliased output.

## Local build commands

```bash
cmake -S . -B build-compact-debug -G Ninja \
  -DCMAKE_BUILD_TYPE=Debug -DSQISIGN_BUILD_TYPE=ref \
  -DENABLE_GMP=OFF -DENABLE_SIGN=ON -DENABLE_TESTS=ON \
  -DENABLE_KAT_TESTS=OFF -DENABLE_INTBIG_OVERFLOW_CHECK=ON \
  -DSQISIGN_TEST_REPS=1
cmake --build build-compact-debug --parallel 2
ctest --test-dir build-compact-debug -N
ctest --test-dir build-compact-debug --output-on-failure -j2 \
  -R 'sqisign_test_quaternion_lvl[135]$|sqisign_lvl[135]_CORRECTNESS$|sqisign_test_threadsafety_lvl[135]$|sqisign_test_verification_encoding_lvl[135]$'

cmake -S . -B build-compact-release -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DSQISIGN_BUILD_TYPE=ref \
  -DENABLE_GMP=OFF -DENABLE_SIGN=ON -DENABLE_TESTS=ON \
  -DENABLE_KAT_TESTS=OFF -DENABLE_INTBIG_OVERFLOW_CHECK=ON \
  -DSQISIGN_TEST_REPS=1
cmake --build build-compact-release --parallel 2
ctest --test-dir build-compact-release --output-on-failure -j2
```

The pre-change `8f58d40` Debug build passed all nine requested quaternion,
scheme and thread-safety cases in the same environment. On the changed tree,
the first two end-to-end cases passed before Level V exposed a remaining
8-bit debug assertion. The all-level suite also exposed old right-order HNF
assumptions and a coefficient bound in the new sampler test fixture. The
follow-up runs below use the corrected source and fixture. The first hosted
run exposed unsigned inputs above `INT_MAX` in the reused Level III reference
field. The fix splits the input across Montgomery digits without signed
narrowing and adds the multiplication-by-small boundary to the existing
known-value test.

The scheme cases use seed `1` and a 33-byte message. Quaternion and field
CTest cases print their seed for the randomized portion. Thread-safety tests
use the system RNG. KAT generation starts the AES-CTR DRBG with bytes 0 to 47
and writes its deterministic per-vector seed in each request and response.

## Final local results

| Configuration | Scope | Result |
| --- | --- | --- |
| Debug ref, overflow-check | Quaternion, scheme, thread safety and verification encoding at all levels | 12/12 passed |
| Release ref, overflow-check | Full CTest suite on the corrected field code | 39/39 passed |
| Release ref `GF_RADIX=32`, overflow-check | Field, quaternion, scheme and verification encoding | 15/15 passed. Level III field and signing passed their follow-up run |
| Release Broadwell, overflow-check | Field, scheme, verification encoding and cross-backend KAT verification | 12/12 and 3/3 passed. The follow-up field cases passed 3/3 |
| Verify-only Release with `ENABLE_KAT_TESTS=ON` | Verification encoding and all three `COMPACT_VECTOR_VERIFY` cases | 6/6 passed |
| GCC ASan and UBSan, ref with checked `ibz_t` | Verification encoding and all three KeyGen/Sign/Verify/Open cases | 6/6 passed |

The checks also verified that the three KAT request and response pairs
were byte-identical after regeneration with the corrected Release build.
Both Broadwell and 32-bit radix builds verified the reference fixtures.

For these variants, keep the Release options above and set the listed
overrides. After the build, run `ctest --test-dir BUILD --output-on-failure
-j2 -R 'EXPRESSION'` with the corresponding build directory and expression.

| Build | CMake overrides | CTest expression |
| --- | --- | --- |
| `build-compact-radix32` | `-DGF_RADIX=32 -DENABLE_KAT_TESTS=ON` | `sqisign_test_gf_lvl[135]_fp2?$\|sqisign_test_quaternion_lvl[135]$\|sqisign_lvl[135]_CORRECTNESS$\|sqisign_test_verification_encoding_lvl[135]$` |
| `build-compact-broadwell` | `-DSQISIGN_BUILD_TYPE=broadwell -DENABLE_KAT_TESTS=ON` | `sqisign_test_gf_lvl[135]_fp2?$\|sqisign_lvl[135]_CORRECTNESS$\|sqisign_test_verification_encoding_lvl[135]$` |
| `build-compact-verify` | `-DENABLE_SIGN=OFF -DENABLE_KAT_TESTS=ON -DENABLE_INTBIG_OVERFLOW_CHECK=OFF` | `COMPACT_VECTOR_VERIFY$\|sqisign_test_verification_encoding_lvl[135]$` |
| `build-compact-sanitize` | `-DCMAKE_BUILD_TYPE=UBSAN -DCMAKE_C_FLAGS='-fsanitize=address -fno-omit-frame-pointer'` | `sqisign_lvl[135]_CORRECTNESS$\|sqisign_test_verification_encoding_lvl[135]$` |

Set `ASAN_OPTIONS=detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1` for the
combined sanitizer run. Run `ctest -R COMPACT_VECTOR_VERIFY$` in each of
the 32-bit radix and Broadwell build directories for the additional KAT check.

## Hosted matrix and remaining verification

The hosted fixed-precision overflow and verify-only jobs passed for
`f8698ff`. All signing jobs passed their Debug and Release suites, including
ARM64, 32-bit radix, native i686, Broadwell and mini-gmp. The ARM64 Valgrind
Memcheck step also passed. The run records the sanitizer results by job.
[Hosted CMake run](https://github.com/pqc-lab-ku/compact-SQIsign/actions/runs/45868418230)

The local native-i686 link probe could not find 32-bit CRT and `libgcc` files.
Native ARM64 and the Clang MSan/LSan configurations run in the hosted matrix.
The manual self-hosted KAT workflow selects the new fixtures through CTest.
The GitHub integration returned HTTP 403 for the runner inventory, so runner
availability and the manual workflow remain unverified.

The attachment did not include the manuscript ZIP. The exact numerical
checks follow the supplied work brief and generated parameters. The original
TeX proof expressions and their connecting-ideal assumptions remain a
separate source verification item.
