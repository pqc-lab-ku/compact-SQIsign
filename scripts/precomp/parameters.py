from pathlib import Path

from sage.all import ZZ, set_random_seed


def read_parameters(path):
    values = {}
    for line in Path(path).read_text().splitlines():
        name, value = line.split('=')
        name = name.strip()
        if name in values:
            raise ValueError(f'duplicate parameter {name}')
        values[name] = int(value.strip(), 0)
    if values.keys() != {'lvl', 'p', 'lambda', 'num_orders'}:
        raise ValueError(f'invalid parameter file {path}')
    if values['lambda'] != {1: 128, 3: 192, 5: 256}[values['lvl']]:
        raise ValueError('security parameter does not match the level')
    return values


_parameters = read_parameters('sqisign_parameters.txt')
lvl, p, security_bits, num_orders = (
    ZZ(_parameters[name]) for name in ('lvl', 'p', 'lambda', 'num_orders')
)
f = (p + 1).valuation(2)
p_bits = p.bit_length()
e_rsp = (p_bits + 1) // 2
effective_challenge_bits = min(security_bits, f - e_rsp)
hash_iterations = 1 << (security_bits - effective_challenge_bits)
generation_seed = 1
set_random_seed(generation_seed)

# Sub-limb widths of the checked-in portable Montgomery kernels.
reference_radix = {
    3 * (1 << 324) - 1: {32: 28, 64: 55},
    27 * (1 << 500) - 1: {32: 29, 64: 57},
    17 * (1 << 664) - 1: {32: 28, 64: 61},
}


def mixing_degree():
    return (p << (2 * security_bits)).next_prime(proof=True)


def magnitude_bits():
    # Rational bounds for pi, used to bracket the squared Sign bound.
    scale = 10**30
    pi_lo = 3141592653589793238462643383279
    pi_hi = pi_lo + 1
    numerator = (2**100 * 47**2 * int(p)**13) * scale**4
    sign_bits = (numerator // pi_lo**4).bit_length()
    sign_bits = (sign_bits + 1) // 2
    assert numerator <= (1 << (2 * sign_bits)) * pi_lo**4
    assert numerator > (1 << (2 * (sign_bits - 1))) * pi_hi**4
    keygen_bits = (2**11 * int(p)**6 - 1).bit_length()
    return keygen_bits, sign_bits


ibz_limbs = (magnitude_bits()[1] + 64) // 64

