#!/usr/bin/env python3
"""Check exact or outward-rounded parameter and operation bounds."""

from fractions import Fraction
from math import isqrt
import hashlib
from pathlib import Path
import json


ROOT = Path(__file__).resolve().parents[2]
PI_LO = Fraction(3141592653589793238462643383279, 10**30)
PI_HI = PI_LO + Fraction(1, 10**30)
C = 47 / PI_LO**2


def magnitude_bits(bound):
    rounded_up = -(-bound.numerator // bound.denominator) if isinstance(bound, Fraction) else bound
    return (rounded_up - 1).bit_length()


def check(level):
    path = ROOT / f'src/precomp/ref/lvl{level}/parameters.json'
    data = json.loads(path.read_text())
    p, mix = int(data['p'], 16), int(data['mixing_degree'], 16)
    f, rsp = data['f'], data['response_exponent']
    snapshot = data['keygen_magnitude_bits'], data['sign_magnitude_bits']
    cap = 64 * data['integer_limbs'] - 1
    assert p.bit_length() == data['p_bits']
    assert (p + 1) % (1 << f) == 0 and (p + 1) % (2 << f) != 0
    assert rsp == (p.bit_length() + 1) // 2
    assert mix > (p << (2 * data['lambda']))
    assert data['integer_limbs'] == (snapshot[1] + 64) // 64
    assert snapshot[0] == magnitude_bits(2**11 * p**6)
    sign_square = 2**100 * 47**2 * p**13
    assert Fraction(sign_square, 2**(2 * snapshot[1])) <= PI_LO**4
    assert Fraction(sign_square, 2**(2 * (snapshot[1] - 1))) > PI_HI**4

    sqrt_p = isqrt(p) + 1
    eq = 2**19 * p
    response = 1 << rsp
    challenge = 1 << f
    j_max = max(int(order['connecting_norm']) for order in data['orders'])
    assert max(order['q'] for order in data['orders']) <= 181
    assert j_max**2 < 49 * p
    assert max(order['connecting_denominator'] for order in data['orders']) <= 2
    assert 2**16 * C * p < eq
    assert (2 * 500)**2 * C * p * eq < (2**21 * p)**2
    assert 8 * data['encoding_bytes']['SECRET_IDEAL_BYTES'] >= p.bit_length() + 22

    rsp_class_norm = eq**2 * challenge
    com_rsp_norm = eq * response
    cases = {
        'mixing ideal sampling': 2**11 * p**2 * mix**2,
        'equivalent-prime scalar product (before cancellation)': 512 * 16 * (C * p * mix)**2 * 256**2,
        'secret/challenge intersection': 2**11 * C * p * eq * challenge * max(eq, challenge),
        'ordered response product': 512 * C**2 * p**2 * 16 * rsp_class_norm,
        'direct response box': 4 * max(C * p * rsp_class_norm, 14 * (response - 1) * rsp_class_norm),
        'response/auxiliary intersection': 2**11 * C * p * com_rsp_norm * response * com_rsp_norm,
        'response known-norm construction': 512 * (18 + 2 * p) * com_rsp_norm**2,
        'connecting ideal product in SuitableIdeals': 512 * C**2 * p**2 * 16 * (2 * sqrt_p) * j_max,
        'corrected 2^43 coefficient at the Sign scale': 2**43 * C * p**6 * sqrt_p,
        'corrected 2^45 coefficient at the Sign scale': 2**45 * C * p**6 * sqrt_p,
    }
    print(f'lvl{level} magnitude capacity {cap}, theorem bits {snapshot}')
    for name, bound in cases.items():
        bits = magnitude_bits(bound)
        if bound >= (1 << cap):
            raise ValueError(f'lvl{level} {name} exceeds storage')
        print(f'  {bits:4}  {name}')
    for relative, digest in data['generated_sha256'].items():
        assert hashlib.sha256((path.parent / relative).read_bytes()).hexdigest() == digest


for level in (1, 3, 5):
    check(level)
