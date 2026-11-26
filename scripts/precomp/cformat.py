#!/usr/bin/env python3
from sage.all import Integer

from parameters import ibz_limbs, reference_radix

class Ibz:
    def __init__(self, v):
        self.v = int(v)
    def _literal(self):
        width = 64 * ibz_limbs
        if not -(1 << (width - 1)) <= self.v < (1 << (width - 1)):
            raise OverflowError(f'{self.v} does not fit signed {width}-bit storage')
        data = self.v.to_bytes(width // 8, 'little', signed=True)
        limbs = [int.from_bytes(data[i:i + 8], 'little') for i in range(0, len(data), 8)]
        unsigned = sum(limb << (64 * i) for i, limb in enumerate(limbs))
        decoded = unsigned - (1 << width) if limbs[-1] >> 63 else unsigned
        assert decoded == self.v
        if self.v >= 0:
            while len(limbs) > 1 and limbs[-1] == 0:
                limbs.pop()
        return '{ ' + ', '.join(f'0x{x:x}ULL' for x in limbs) + ' }'

class FpEl:
    def __init__(self, n, p, montgomery=True):
        self.n = n
        self.p = p
        self.montgomery = montgomery
    def __get_radix(self, word_size, arith=None):
        if arith == "ref" or arith is None:
            return reference_radix[int(self.p)][word_size]
        elif arith == "broadwell":
            return word_size
        raise ValueError(f'Invalid arithmetic implementation type \"{arith}\"')
    def _literal(self, sz, arith=None):
        radix = self.__get_radix(sz, arith=arith)
        l = (int(self.p).bit_length() + radix - 1) // radix
        # If we're using Montgomery representation, we need to multiply
        # by the Montgomery factor R = 2^nw (n = limb number, w = radix)
        if self.montgomery:
            R = 1 << (radix * l)
        else:
            R = 1
        el = (self.n * R) % self.p
        vs = [(int(el) >> radix*i) % 2**radix for i in range(l)]
        literal = '{ ' + ', '.join(map(hex, vs)) + ' }'
        return '{ ' + literal + ' }' if arith == 'broadwell' else literal

class Object:
    def __init__(self, ty, name, obj):
        if '[' in ty:
            idx = ty.index('[')
            depth = ty.count('[]')
            def rec(os, d):
                assert d >= 0
                if not d:
                    return ()
                assert isinstance(os,list) or isinstance(os,tuple)
                r, = {rec(o, d-1) for o in os}
                return (len(os),) + r
            dims = rec(obj, depth)
            self.ty = ty[:idx], ''.join(f'[{d}]' for d in dims)
        else:
            self.ty = ty, ''
        self.name = name
        self.obj = obj

    def _declaration(self):
        return f'extern const {self.ty[0]} {self.name}{self.ty[1]};'

    def _literal(self):
        def rec(obj):
            if isinstance(obj, int):
                if obj < 256: return str(obj)
                else: return hex(obj)
            if isinstance(obj, Integer):
                if obj < 256: return str(obj)
                else: return hex(obj)
            if isinstance(obj, Ibz):
                return obj._literal()
            if isinstance(obj, FpEl):
                literal = "\n#if 0"
                for sz in (32, 64):
                    literal += f"\n#elif RADIX == {sz}"
                    if sz == 64:
                        literal += "\n#if defined(SQISIGN_GF_IMPL_BROADWELL)"
                        literal += f"\n{obj._literal(sz, 'broadwell')}"
                        literal += "\n#else"
                        literal += f"\n{obj._literal(sz, 'ref')}"
                        literal += "\n#endif"
                    else:
                        literal += f"\n{obj._literal(sz, 'ref')}"
                return literal + "\n#endif\n"
            if isinstance(obj, list) or isinstance(obj, tuple):
                return '{' + ', '.join(map(rec, obj)) + '}'
            if isinstance(obj, str):
                return obj
            raise NotImplementedError(f'unknown type {type(obj)} in Formatter')
        return rec(self.obj)

    def _definition(self):
        return f'const {self.ty[0]} {self.name}{self.ty[1]} = ' + self._literal() + ';'

class ObjectFormatter:
    def __init__(self, objs):
        self.objs = objs

    def header(self, file=None):
        for obj in self.objs:
            assert isinstance(obj, Object)
            print(obj._declaration(), file=file)

    def implementation(self, file=None):
        for obj in self.objs:
            assert isinstance(obj, Object)
            print(obj._definition(), file=file)
