# Compact SQIsign with Section 4 parameters

The `new-parameter` implementation uses the Round-2 SQIsign protocol with the
three primes and security levels listed below. The basis for this change was
`8f58d40328fd2e5bce33e3d388a8227bd17e83f5`. The formulas and runtime contracts
come from `CODEX_COMPACT_SQISIGN_SECTION4_TASK.md`. The ZIP identified in that
brief was unavailable during this implementation. Its TeX labels below identify
the corresponding algorithms as cited by the brief.

| Level | Prime | Security bits | Full torsion exponent | Response exponent | Effective challenge bits | Signed integer limbs |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| I | `3 * 2^324 - 1` | 128 | 324 | 163 | 128 | 34 |
| III | `27 * 2^500 - 1` | 192 | 500 | 253 | 192 | 53 |
| V | `17 * 2^664 - 1` | 256 | 664 | 335 | 256 | 69 |

The mixing degree is the least prime above `p * 2^(2 * lambda)` for both the
secret and commitment ideals. The manifests contain its exact hexadecimal
value and all generated file digests.

- [Level I manifest](../src/precomp/ref/lvl1/parameters.json)
- [Level III manifest](../src/precomp/ref/lvl3/parameters.json)
- [Level V manifest](../src/precomp/ref/lvl5/parameters.json)

## Algorithms and production callers

| Manuscript label | Implementation and caller |
| --- | --- |
| `alg:ML2`, `alg:PartialCholesky`, `alg:lazy-size-reduction` | `lll/ml2.c` handles dependent ambient generators for ideal construction, scalar multiplication, ideal product and intersection. It computes all Babai coefficients first, updates from the pre-update Gram row, permutes the exact Gram with the vector columns and removes exact zeros. L2 handles the ordered input bases. |
| `alg:IdealMultiplication` | `quat_lattice_mul_mlll` L2-reduces both numerator bases, forms 16 ordered products and restores the denominator after ML2. `quat_lideal_lideal_mul_reduced` checks right/left-order composability, uses the multiplicative norm and computes the reduced class Gram. `quat_lideal_right_transporter` uses the fractional inverse of the first ideal with denominator scaled by its norm. |
| `alg:SuitableIdeals` | `find_uv` in `dim2id2iso.c` forms `conjugate(J_t) * I'` for the smaller equivalent ideal `I'`. Multiplication by the inverse right scalar maps the sampled quaternion back to the original representative. The orientation follows the left ideal at the alternate order. |
| `alg:CompactIdealIntersection` | `quat_lideal_inter` checks that the two integral ideals lie in the same left order. `quat_lattice_intersect_mlll` takes the gcd of both norms and the 16 exact traces, clears a common denominator and reduces eight generators. The response path checks coprimality of the mixed-order pair before using the ordered product. |
| `alg:RandomIdealGivenNorm` | The prime branch of `quat_sampling_random_ideal_O0_given_norm` samples `gamma` and `beta` in ambient integer coordinates modulo `N`. These residues represent classes modulo `N*O0`. The constructor uses order coordinates only for the mod-`N` projection and then maps the eight generators back to the ambient weighted metric. It checks the resulting lattice index and cached norm. The auxiliary composite branch still uses `quat_represent_integer`. |
| `alg:LatticeSamplingWithoutUnimodular` | `quat_lattice_sample_from_ball_direct` draws independent uniform integer coefficients in the `14,6,4,5` box and returns a point of norm at most `B`, including zero. It screens by the four coordinate bounds before squaring. |
| `alg:RandomEquivalentQuaternionWithoutUnimodular` | `sample_response` supplies `(2^e_rsp - 1)` times the actual product of ideal norms and retries zero only. Arithmetic, invalid input, RNG failure and exhaustion have distinct internal statuses. Signing stops on these statuses and still retries a noncoprime commitment. |

The weighted ambient bilinear form is `diag(1,1,p,p)`. For an order given by
`B_O/r_O`, multiplying an order-coordinate vector by `B_O` before ML2 uses the
pullback form with common scale `r_O^2`. The trace and class Gram APIs use twice
the reduced norm. The direct sampler uses the reduced norm, so its integer
cutoff is exactly `r^2 * B`. The generic direct sampler allows 65,536 box trials
and the signing wrapper allows 256 zero results on the same lattice.

Lattice inclusion and equality check exact membership using the supplied
basis. The order discriminant uses `4p * abs(det(M)) / r^4` with cancellation.
The general `quat_lattice_mul`, `quat_lattice_hnf` and general dual-intersection
APIs remain available to their callers and the test oracles. The original
nonzero lattice-ball API remains available for arbitrary full-rank input and
uses its own certified box. Signing calls the direct API with the ordered,
compact product basis.

## Encoding and hashing

| Level | Field bytes | Public key bytes | Secret key bytes | Signature bytes | Bytes per response exponent |
| --- | ---: | ---: | ---: | ---: | ---: |
| I | 48 | 97 | 501 | 200 | 1 |
| III | 64 | 129 | 711 | 284 | 1 |
| V | 88 | 177 | 953 | 386 | 2 |

Field elements use the Round-2 padded little-endian format. The five secret
ideal integers have a separate `SECRET_IDEAL_BYTES` width of 48, 66 and 88.
Level III needs 66 bytes to cover the signed generator bound, so its secret
key has 711 bytes. The two response exponents use little-endian `uint16_t`
values internally. Decode checks their sum against `e_rsp` before verification.

The challenge ideal still uses the full `2^f` torsion. `HASH_ITERATIONS` is one
at each level since the challenge space exceeds `lambda`. `hash_to_challenge`
still performs the first and final SHAKE operations and clamps to `lambda`.

## Regeneration

Use SageMath 10.8 with these dependencies on `PYTHONPATH`.

- `deuring-2D` at `4f13120e6f4e2cfdbd81e94671fbf7ebeaf8be28`. This revision exposes `SuitableIdeals`. [Repository](https://github.com/Jonathke/deuring-2D)
- `Theta-SageMath` from `two-isogenies` at `0ea5020effabde4bdc5e6f425ba5b94209f0e58b`. [Repository](https://github.com/ThetaIsogenies/two-isogenies)

```bash
export PYTHONPATH=/path/to/two-isogenies/Theta-SageMath:/path/to/deuring-2D
cmake -S . -B build-precomp -G Ninja -DENABLE_TESTS=OFF
cmake --build build-precomp --target precomp --parallel 2
python3 scripts/precomp/check_section4_bounds.py
```

The per-level seeds are one. Each endomorphism worker uses `1 + q`, and output
is written in parameter order. `SQISIGN_PRECOMP_JOBS` controls the worker count
inside each level. The generator checks the alternate orders, connecting
ideals and pairings. It serializes signed `ibz_t` values with explicit full
sign extension. Both 32-bit and 64-bit field digits use the same 64-bit
quaternion limb representation.

The portable field implementation uses the Monty kernels for Level I and V,
plus the existing kernel for `27 * 2^500 - 1` at Level III. Broadwell preserves
that Level III implementation and adopts the generated BMI2/ADX assembly
and saturated Montgomery representation for the new Level I and V primes.
Both backends use the encoders in this branch. To reproduce the imported
kernels, check out the upstream repository at the indicated revision and run
this command. The ordinary C build uses the committed generated data.
[Upstream SQIsign](https://github.com/SQISign/the-sqisign/tree/f417ebd4c2c336ad6a9feb6f9255f95fc03acc41)

```bash
python3 scripts/precomp/import_field_kernels.py /path/to/the-sqisign
```

## References

- The outer protocol and challenge construction follow the Round-2 structure. [SQIsign specification v2.0.1](https://sqisign.org/spec/sqisign-20250707.pdf)
- The primes and security targets are the Round-3 choices, with the mixing prime derived from the specified bound. [SQIsign specification v3.0](https://sqisign.org/spec/sqisign-20260901.pdf)
