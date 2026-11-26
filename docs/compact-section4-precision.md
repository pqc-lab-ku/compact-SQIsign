# Fixed-precision ledger

`ibz_t` is signed two's complement in 64-bit limbs. The Section 4 target is
`ceil(log2(2^11 * p^6))` for KeyGen and
`ceil(log2(2^50 * (47/pi^2) * p^(13/2)))` for Sign. Common storage reserves the
sign bit and rounds up to a full limb. The generator brackets the squared
Sign formula with two rational bounds on pi.

| Level | KeyGen magnitude bits | Sign magnitude bits | Limbs | Positive magnitude capacity |
| --- | ---: | ---: | ---: | ---: |
| I | 1965 | 2169 | 34 | 2175 |
| III | 3040 | 3334 | 53 | 3391 |
| V | 4020 | 4395 | 69 | 4415 |

Below `C = 47/pi^2`, `F = 2^f`, `E = 2^e_rsp`, and `M = D_mix`.
`B_in` is the largest squared norm among the submitted integer generators.
The norm is evaluated in ambient numerator coordinates. For an ideal of
norm `N` and denominator `r`, the Section 4 reduced-basis estimate used here
is `max norm(b_i) <= C*p*N` for the rational basis. The corresponding bound
for numerator vectors is `r^2*C*p*N`. For an integral sublattice of `O0`, the
normalized denominator divides two. A left order and norm on an ideal are
part of its API contract.

## Arithmetic and caller bounds

| Route | Exact intermediates and conditions |
| --- | --- |
| ML2 on 4, 8 or 16 generators | Require `512 * B_in` to fit before constructing the Gram. The bit bound charges `p` only to coordinates 2 and 3. Near the limit, the exact diagonal is tested by checked arithmetic. Each coefficient, vector product, Gram product and sum during lazy reduction is checked. Euclidean span-only callers use identity metric. |
| L2 in product and intersection | Form the checked exact Gram `2*M^T*diag(1,1,p,p)*M` for each numerator basis. A common scale does not affect the reduction inequalities. Initial bases from compact ML2 use the reduced-basis estimate. On arbitrary initial bases, initial Gram and every L2 update are subject to capacity checks. |
| L2 in EquivalentPrimeNorm and SuitableIdeals | Division by `r^2*N` gives the integral trace class Gram. All applicable norm and Gram scales remain representable when the inputs obey the reduced-basis estimate. The returned lower-triangular quadratic form has diagonal entries `norm(b_i_num)/N` and off-diagonals `2*inner(b_i_num,b_j_num)/N`. |
| Mixing ideal | `2^11*p^2*M^2`. `M > p` holds for all three parameters. The modular norm and modular multiplication reduce `p` and their operands before products. The extra quotient for divisibility by `N^2` is computed from squares reduced by `N`, with a separate `bits(p)+bits(N)+3` admission check. |
| Known-norm constructors | For `O0`, the order-coordinate residues have magnitude below `N` and the weighted squared ambient norm is bounded by `(18 + 2*p)*N^2`. This covers the `N*O0` terms and gives `512*(18+2*p)*N^2` before ML2. Larger generic orders require their actual Gram admission. Runtime index checks use the reduced output basis. |
| Equivalent-prime scalar product | With coefficient bound 64 the sampled quaternion satisfies `norm(alpha)/N <= 256^2*C*p < 2^19*p`. For input norm `M` and denominator dividing two, the Gram budget before scalar-denominator cancellation is bounded by `512*16*(C*p*M)^2*256^2`. The scalar multiplication cancels a common content before its four-column reduction. |
| Same-order intersection | `2^11*C*p*N1*N2*max(N1,N2)/d^2` for integral `O0` ideals, with exact trace, gcd and denominator divisions. For sign's secret/challenge intersection use `N1 < 2^19*p`, `N2=F`. For its response/auxiliary intersection use `N1 < 2^19*p*E`, `N2 < E`. The numeric envelope uses `d >= 1`. |
| Ordered multiplication | Quaternion norm multiplicativity gives `512*C^2*p^2*r1^2*r2^2*N1*N2` for the 16 generators. The response uses the actual equivalent norms, bounded above by `2^38*p^2*F` after including the challenge. Inverse representatives keep their extra denominator until exact normalization. |
| Connecting ideals | The generated `q` are at most 181. Each generated connecting norm is strictly below `7*sqrt(p)` and its denominator divides two. The first reduced vector gives `N(I') < 2*sqrt(p)` by the rank-four covolume `p*N^2/4` and Gram–Schmidt ratio at least `0.86 - 0.55^2`. With these inputs the product bound also covers `conjugate(J_t) * I'`. |
| Direct response sampler | Bound `r^2 * max(max_i norm(b_i), 14*B)` with `B=(E-1)*N_actual`. The weighted coordinate threshold uses `floor(sqrt(r^2*B/p))`. Each surviving squared term is at most `r^2*B`. A sum too large to store exceeds the cutoff. Products and partial sums for the coefficient evaluation are checked before screening. |
| Membership, index and maximal-order checks | Each Laplace product for the determinant uses one factor from each row. If every ambient numerator vector has squared norm at most `X`, any determinant or partial sum is bounded by `24*X^2/p`. For an adjugate term one weighted row may be omitted, giving `6*X^(3/2)/sqrt(p)`. Adjugate evaluation, denominators and all minor operations are checked. Index cancels the two denominators before multiplying. The discriminant cancels the fourth power of the denominator using `4p*abs(det(M))`, avoiding a weighted Gram determinant and the eighth power. |
| Norm and debug checks | `quat_alg_norm` computes the weighted squared numerator and denominator square directly with checks. Prime-ideal Debug checks use modular norm. Isogeny membership checks use the exact reduced basis and checked minors. Sign's response product lattice is used for checked sampling, with no determinant or HNF normalization on that route. |

`scripts/precomp/check_section4_bounds.py` evaluates the production envelopes
using exact integers and outward-rounded rational bounds. The numbers below
are magnitude bits before rounding storage up to a 64-bit limb.

| Route | Level I | Level III | Level V |
| --- | ---: | ---: | ---: |
| Mixing ideal sampling | 1826 | 2799 | 3708 |
| Equivalent-prime scalar product before cancellation | 1848 | 2821 | 3730 |
| Secret/challenge intersection | 1353 | 2066 | 2720 |
| Ordered response product | 1682 | 2575 | 3392 |
| Direct response box | 1344 | 2057 | 2711 |
| Response/auxiliary intersection | 1518 | 2325 | 3061 |
| Response known-norm construction | 1351 | 2069 | 2723 |
| Connecting ideal product | 997 | 1535 | 2024 |

Invalid or unrepresentable L2/ML2, lattice and ideal operations fail before
publishing a new lattice or cached norm. Predicate APIs treat invalid
membership and unrepresentable checks as failure. The direct response sampler
distinguishes invalid input, precision failure, RNG failure and exhaustion.
The signing entry point propagates a fatal step as a signing failure.

Unchecked legacy HNF arithmetic remains under its original route caps.
The estimates use full-rank reduced input bases where cited, positive
denominator normalization, known prime norms in the prime sampler and the
stated ideal conditions. General inputs are subject to the per-operation
capacity checks in the table.

The brief corrects two local exponents to `11+16+16 = 43` and
`9+4+16+16 = 45`. The check script compares those corrected coefficients at
the normalized Sign scale against the three allocations. Checking the full
unsimplified expressions and IdealToIsogeny constants against their original
TeX remains dependent on the manuscript ZIP. The implementation uses the
actual connecting norms from the manifests in the independent checks above.

For secret-key serialization, the equivalent norm is below `2^19*p` and a
generator candidate has coefficient 1-norm at most 500. Its numerator is
bounded in absolute value by `2*500*sqrt(C*p*2^19*p) < 2^21*p`. Reserving the
sign bit therefore requires `bit_length(p) + 22` bits in the worst case.
Field encoding is padded independently. This bound is conditional on the
integral reduced-basis estimate and denominator dividing two, which also hold
for the equivalent ideal used by the secret-key serializer.

## Floating point

ML2 and L2 use binary64 mantissas and separate signed integer exponents.
Integer conversion keeps 53 bits, applies guard and sticky bits, rounds ties
to even and adjusts the exponent on carry. Babai coefficients round to even
and are written as exact integers with a fit check. Alignment includes the
extra bit needed when subtracting at a power-of-two boundary. Arithmetic
comparisons use signs, mantissas and exponents directly. The larger input
exponents fit comfortably in a C `int`. In rank four, Cholesky combines at
most four normalized inputs in a row, with mantissa cancellations either
exactly zero or bounded by the binary64 significand width. A nonpositive
pivot is rejected before it can act as a divisor.

The quaternion targets disable reassociation and contraction and compile
for binary64 without excess precision. They use SSE2 for 32-bit x86. L2 and
ML2 select round-to-nearest for their computation and restore the caller's
rounding mode. The verifier tests the exact rational constants `43/50` and
`11/20` in weighted Gram–Schmidt, separately from the floating reducer.
