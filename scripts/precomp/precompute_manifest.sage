#!/usr/bin/env sage

import hashlib
import json
import re
from pathlib import Path
from sage.version import version as sage_version

from cformat import Ibz
from maxorders import Quat1, orders
from parameters import (lvl, p, p_bits, f, security_bits, e_rsp, effective_challenge_bits,
                        hash_iterations, ibz_limbs, magnitude_bits, mixing_degree,
                        generation_seed, reference_radix)

assert p.is_prime(proof=True)
D_mix = mixing_degree()
assert D_mix > p << (2 * security_bits)
assert D_mix.is_prime(proof=True)

keygen_bits, sign_bits = magnitude_bits()
for value in (0, 1, -1, -(2**128 + 17), 2**129 + 255, -2**(64 * ibz_limbs - 1)):
    words = [int(w, 16) for w in re.findall(r'0x([0-9a-f]+)ULL', Ibz(value)._literal())]
    data = b''.join(word.to_bytes(8, 'little') for word in words)
    assert int.from_bytes(data, 'little', signed=True) == value

header = Path('include/encoded_sizes.h').read_text()
sizes = {name: int(re.search(rf'^#define {name} (\d+)$', header, re.M)[1]) for name in (
    'FP_ENCODED_BYTES', 'PUBLICKEY_BYTES', 'SECRETKEY_BYTES', 'SIGNATURE_BYTES',
    'SECRET_IDEAL_BYTES', 'RESPONSE_EXPONENT_BYTES', 'RESPONSE_MATRIX_ENTRY_BYTES',
)}

paths = sorted([*Path('.').glob('*.c'), *Path('include').glob('*.h'), Path('sqisign_parameters.txt'),
                Path(f'../../../nistapi/lvl{lvl}/api.h')])
manifest = {
    'level': f'lvl{lvl}',
    'p': hex(p),
    'p_bits': int(p_bits),
    'lambda': int(security_bits),
    'f': int(f),
    'mixing_degree': hex(D_mix),
    'mixing_degree_bits': int(D_mix.bit_length()),
    'prime_verification': 'Sage Integer.is_prime(proof=True) and Integer.next_prime(proof=True)',
    'response_exponent': int(e_rsp),
    'challenge_exponent': int(f),
    'challenge_space_bits': int(f - e_rsp),
    'effective_challenge_bits': int(effective_challenge_bits),
    'hash_iterations': int(hash_iterations),
    'keygen_magnitude_bits': int(keygen_bits),
    'sign_magnitude_bits': int(sign_bits),
    'integer_limb_bits': int(64),
    'integer_limbs': int(ibz_limbs),
    'reference_radix': reference_radix[int(p)],
    'encoding_bytes': sizes,
    'orders': [{'q': int(q), 'order_denominator': int(mat.denominator()),
                'connecting_denominator': int(idl.denominator()),
                'connecting_norm': str(Quat1.ideal(list(map(Quat1, idl))).norm())}
               for q, _, mat, _, idl, _ in orders],
    'generation': {'sage_version': sage_version, 'seed': generation_seed,
                   'endomorphism_seed': 'seed + q',
                   'deuring_2d': '4f13120e6f4e2cfdbd81e94671fbf7ebeaf8be28',
                   'two_isogenies': '0ea5020effabde4bdc5e6f425ba5b94209f0e58b'},
    'generated_sha256': {str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths},
}
Path('parameters.json').write_text(json.dumps(manifest, indent=2, sort_keys=True) + '\n')
