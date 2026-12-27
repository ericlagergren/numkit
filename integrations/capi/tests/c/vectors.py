"""Expected results for the C tests, independent of numkit.

Python's decimal module (libmpdec) computes the arithmetic and mpmath the
elementary functions. This file encodes the BID words itself. Run it to
rewrite the vector files, or with --check to compare them.

Each line names a function, the rounding modes that share the result, the
operands, the result and the conditions. Words are hexadecimal with the most
significant digit first. A compare line ends with the order, the conditions
of the quiet and the signaling predicate and the total order.
"""
import random
import sys
from decimal import (
    ROUND_05UP, ROUND_CEILING, ROUND_DOWN, ROUND_FLOOR, ROUND_HALF_DOWN, ROUND_HALF_EVEN,
    ROUND_HALF_UP, ROUND_UP, Clamped, Context, Decimal, DivisionByZero, Inexact, InvalidOperation,
    Overflow, Rounded, Subnormal, Underflow)
from fractions import Fraction
from math import isqrt
from pathlib import Path

MODES = [ROUND_HALF_EVEN, ROUND_HALF_UP, ROUND_HALF_DOWN, 'half ceiling', 'half floor',
         ROUND_DOWN, ROUND_UP, ROUND_CEILING, ROUND_FLOOR, ROUND_05UP]
FLAGS = {Clamped: 0x1, DivisionByZero: 0x4, Inexact: 0x20, InvalidOperation: 0x40, Overflow: 0x80,
         Rounded: 0x100, Subnormal: 0x200, Underflow: 0x400}
SYNTAX, UNDEFINED = 0x2, 0x10


class Format:
    """One interchange format, from the parameters in IEEE 754 table 3.6."""

    def __init__(self, bits, digits, emax, trailing):
        self.bits, self.digits, self.emax, self.trailing = bits, digits, emax, trailing
        self.etiny = 2 - emax - digits
        self.etop = emax + 1 - digits
        self.name = f'bid{bits}'

    def raw(self, sign, coefficient, exponent):
        """Encode a finite number, including a coefficient that is too large."""
        biased, k = exponent - self.etiny, self.trailing + 3
        assert 0 <= biased < 3 << (self.bits - k - 3)
        word = biased << k | coefficient
        if coefficient >> k:
            assert coefficient >> (k - 2) == 0b100
            word = 0b11 << (self.bits - 3) | biased << (k - 2) | coefficient & ((1 << (k - 2)) - 1)
        return self.hex(sign, word)

    def hex(self, sign, word):
        return f'{sign << (self.bits - 1) | word:0{self.bits // 4}x}'

    def word(self, x):
        sign, digits, exponent = x.as_tuple()
        coefficient = int(''.join(map(str, digits)) or '0')
        head = {'F': 0b111100, 'n': 0b111110, 'N': 0b111111}.get(exponent)
        if head is None:
            return self.raw(sign, coefficient, exponent)
        if exponent == 'F':
            coefficient = 0
        return self.hex(sign, head << (self.bits - 7) | coefficient)

    def run(self, mode, f):
        """Apply f to a context in one mode. Return the result and conditions."""
        if mode.startswith('half '):
            # The two directed ties agree with these modes on either side of
            # zero, and with each other on the sign of the result.
            up = self.run(ROUND_HALF_UP, f)
            away = up[0].is_signed() == (mode == 'half floor')
            return up if away else self.run(ROUND_HALF_DOWN, f)
        cx = Context(prec=self.digits, rounding=mode, Emin=1 - self.emax, Emax=self.emax, clamp=1,
                     capitals=1, traps=[])
        z = f(cx)
        return z, sum(bit for signal, bit in FLAGS.items() if cx.flags[signal])


# The coefficient continuation has 20, 50 and 110 bits.
FORMATS = [Format(32, 7, 96, 20), Format(64, 16, 384, 50), Format(128, 34, 6144, 110)]


def grouped(name, operands, results, words):
    """Join the modes with equal results."""
    groups = {}
    for i, (z, flags) in enumerate(results):
        groups.setdefault((words(z), flags), []).append(str(i))
    for (z, flags), modes in groups.items():
        yield f'{name} {"".join(modes)} {" ".join(operands)} {z} {flags:x}'


def sqrt(cx, x):
    """Square root in any direction. libmpdec always rounds to even."""
    even = Context(prec=cx.prec, Emin=cx.Emin, Emax=cx.Emax, clamp=1, traps=[])
    z = even.sqrt(x)
    if not even.flags[Inexact]:
        for signal in FLAGS:
            cx.flags[signal] = even.flags[signal]
        return z
    _, digits, exponent = x.as_tuple()
    n = int(''.join(map(str, digits))) * 10**(100 + exponent % 2)
    # A nonzero digit stands for the rest of the irrational root.
    return cx.plus(Decimal(isqrt(n) * 10 + 1).scaleb(exponent // 2 - 51, Context(prec=100)))


ARITHMETIC = {
    'add': lambda cx, x, y: cx.add(x, y),
    'sub': lambda cx, x, y: cx.subtract(x, y),
    'mul': lambda cx, x, y: cx.multiply(x, y),
    'div': lambda cx, x, y: cx.divide(x, y),
    'fma': lambda cx, x, y, z: cx.fma(x, y, z),
    'sqrt': sqrt,
    'quantize': lambda cx, x, y: cx.quantize(x, y),
}


def operands(form, rng):
    """Special values, boundaries and random numbers for each operation."""
    p, top, tiny = form.digits, form.etop, form.etiny
    nines = '9' * p
    payload = '9' * (p - 1)
    half = '1' + '0' * (p - 1)
    special = ['0', '-0', '0E+3', 'Infinity', '-Infinity', 'NaN', f'-NaN{payload}', 'sNaN7',
               '-sNaN12']
    one = '1.50'
    pairs = [(a, one) for a in special] + [(one, a) for a in special]
    pairs += [('0', '-0'), ('-0', '-0'), ('0', '0E-3'), ('Infinity', '-Infinity'),
              ('Infinity', 'Infinity'), ('NaN1', 'sNaN2'), ('NaN1', '-NaN2'), ('0', 'Infinity')]
    pairs += [(half, '0.5'), (half, '-0.5'), (f'-{half}', '-1.5'), (nines, '0.5'),
              (f'{nines}E{top}', f'5E{top - 1}'), (f'-{nines}E{top}', f'-1E{top}'),
              (f'{nines}E{top}', '10'), (f'1E{tiny}', '0.5'), (f'-3E{tiny}', '0.5'),
              (f'1E{tiny}', f'1E{tiny}'), (f'{half}E{tiny}', '0.3'), ('1', '3'), ('-2', '3'),
              ('1', '8'), ('1.20', '-1.2'), (f'1E{top}', f'1E{tiny}'), ('100', '1E+2'),
              ('1.25', '1E-1'), ('-1.35', '1E-1'), ('1', f'1E{tiny}'), (f'1E{top}', '1E+2')]

    def number():
        size = rng.choice([1, 2, p // 2, p, p])
        n = rng.randrange(10**(size - 1), 10**size)
        return f'{rng.choice(["", "-"])}{n}E{rng.randint(-p, 3)}'

    pairs += [(number(), number()) for _ in range(6)]
    for name in ARITHMETIC:
        if name == 'fma':
            yield name, (nines, nines, f'-{int(nines)**2 // 10**p}E+{p}')
            yield name, (f'1E{top}', '1E+9', f'-1E{top}')
            for x, y in pairs[::2]:
                yield name, (x, y, rng.choice(['1', '-0.0', number(), number()]))
            for z in special:
                yield name, ('2', '-3', z)
            yield name, ('0', 'Infinity', '1')
            yield name, ('Infinity', '1', '-Infinity')
        elif name == 'sqrt':
            values = special + [f'{nines}E{top}', f'1E{tiny}', '2', '3E+1', '-1', '16', '1.44',
                                '0E-5', '6.25', '1E+5']
            for x in values + [number().lstrip('-') for _ in range(6)]:
                yield name, (x,)
        else:
            for pair in pairs:
                yield name, pair


TEXT = ['0', '-0', '+1', '1.50', '-1E+3', '1e3', '.5', '5.', '0.000001', '0.0000001', '-0E-20',
        'Infinity', '-inf', 'NaN', '-nan12', 'sNaN', 'sNaN007', '1E+999999999', '-1E-999999999',
        '0E+999999999', '123456789012345678901234567890123456789012',
        '-1.2345675000000000000000000000000000000001', '1.234567850000000', '99999995',
        '12345678901234565', '0.12345678901234567890123456789012345']
MALFORMED = ['.', '+', '-', 'E5', '1E', '1E+', '1..2', '1.2.3', '1,5', '0x10', '1f', 'infinit',
             'nan-1', '--1', '1e1.5', 'na', '\u0663', '1\u00a0']


def bid():
    rng = random.Random(754)
    for form in FORMATS:
        words = form.word
        for op, args in operands(form, rng):
            xs = [Decimal(x) for x in args]
            f = ARITHMETIC[op]
            results = [form.run(mode, lambda cx: f(cx, *xs)) for mode in MODES]
            if op == 'div' and xs[0].is_zero() and xs[1].is_zero():
                results = [(z, flags | UNDEFINED) for z, flags in results]
            yield from grouped(f'{form.name}_{op}', [words(x) for x in xs], results, words)

        for text in TEXT:
            results = [form.run(mode, lambda cx: cx.create_decimal(text)) for mode in MODES]
            yield from grouped(f'{form.name}_parse', [text], results, words)
        invalid = [(Decimal('NaN'), SYNTAX | FLAGS[InvalidOperation])] * 10
        for text in MALFORMED + ['NaN' + '1' * form.digits]:
            yield from grouped(f'{form.name}_parse', [text], invalid, words)

        p = form.digits
        n = rng.randrange(10**(p - 1), 10**p)
        values = ['-sNaN' + '9' * (p - 1), 'NaN', '-NaN5', 'sNaN', '-Infinity', f'-{n}E{form.etop}',
                  f'-{n}E{form.etiny}', f'-1E{1 - form.emax}', f'-{n // 10}E{form.etiny}', '-1.50',
                  f'-1E{form.etiny}', '-0E-3', '-0', '0', f'0E{form.etop}', f'0E{form.etiny}',
                  f'1E{form.etiny}', f'{n}E{-p - 5}', f'-{n}E{-p - 5}', f'{n}E{-p - 6}',
                  f'1E{1 - form.emax}', '1.5', '1.50', '15E+1', '150', f'{n}E{form.etop}',
                  'Infinity', 'NaN12']
        cx = Context(prec=p, Emin=1 - form.emax, Emax=form.emax, clamp=1, traps=[])
        classes = ['sNaN', 'NaN', '-Infinity', '-Normal', '-Subnormal', '-Zero', '+Zero',
                   '+Subnormal', '+Normal', '+Infinity']
        values = [Decimal(x) for x in values]
        for x in values:
            word = words(x)
            yield f'{form.name}_format {word} {x}'
            yield f'{form.name}_class {word} {classes.index(cx.number_class(x))}'
            yield f'{form.name}_is_negative {word} {int(x.is_signed())}'
            yield f'{form.name}_canonical {word} {word}'
            for y in values[::3]:
                cx.clear_flags()
                order = cx.compare(x, y)
                order = 2 if order.is_nan() else int(order)
                quiet = 0x40 if cx.flags[InvalidOperation] else 0
                loud = 0x40 if order == 2 else 0
                total = int(cx.compare_total(x, y))
                yield (f'{form.name}_compare {word} {words(y)} {order} {quiet:x} {loud:x} '
                       f'{total}')
        # IEEE 754 reads a coefficient above 10^p - 1 as zero.
        for sign, exponent in [(0, 0), (1, -3)]:
            yield (f'{form.name}_canonical {form.raw(sign, 10**p, exponent)} '
                   f'{form.raw(sign, 0, exponent)}')


FILES = {'bid.txt': bid}


def main():
    stale = []
    for name, lines in FILES.items():
        path = Path(__file__).with_name(name)
        text = ''.join(f'{line}\n' for line in lines())
        if sys.argv[1:] == ['--check']:
            if path.read_text() != text:
                stale.append(name)
        else:
            path.write_text(text)
    if stale:
        sys.exit(f'Run tests/vectors.py to update {", ".join(stale)}')


if __name__ == '__main__':
    main()
