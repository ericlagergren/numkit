"""Expected results for the C tests, independent of numkit.

Python's decimal module (libmpdec) computes the arithmetic and mpmath 1.3 the
elementary functions. This file encodes the BID words itself. Run it to
rewrite the vector files, or with --check to compare them.

Each line names a function, the rounding modes that share the result, the
operands, the result and the conditions. Words are hexadecimal with the most
significant digit first. A compare line ends with the order, the conditions
of the quiet and the signaling predicate and the total order.

A fixed-point operand is a coefficient in two's complement, a colon and the
scale. Its lines end with an error code and the result, or a dash.

Arbitrary-precision lines hold numbers as text after the precision.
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

from mpmath import mp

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
        return run(mode, f, prec=self.digits, Emin=1 - self.emax, Emax=self.emax, clamp=1)


def run(mode, f, **settings):
    if mode.startswith('half '):
        # The two directed ties agree with these modes on either side of zero,
        # and with each other on the sign of the result.
        up = run(ROUND_HALF_UP, f, **settings)
        away = up[0].is_signed() == (mode == 'half floor')
        return up if away else run(ROUND_HALF_DOWN, f, **settings)
    cx = Context(rounding=mode, capitals=1, traps=[], **settings)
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
    even = Context(prec=cx.prec, Emin=cx.Emin, Emax=cx.Emax, clamp=cx.clamp, traps=[])
    z = even.sqrt(x)
    if not even.flags[Inexact]:
        for signal in FLAGS:
            cx.flags[signal] = even.flags[signal]
        return z
    _, digits, exponent = x.as_tuple()
    extra = cx.prec + 16
    n = int(''.join(map(str, digits))) * 10**(2 * extra + exponent % 2)
    # A nonzero digit stands for the rest of an irrational root.
    root = isqrt(n) * 10 + (isqrt(n)**2 != n)
    root = tuple(map(int, str(root)))
    return cx.plus(Decimal((0, root, exponent // 2 - extra - 1)))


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




def exact(text):
    return lambda cx: cx.create_decimal(text)


def signals(text, signal):
    """A special result that raises one condition."""
    def f(cx):
        cx.flags[signal] = True
        return Decimal(text)
    return f


def irrational(f):
    """Round a value computed to 120 digits, none of which is a tie."""
    def g(cx):
        with mp.workdps(120):
            text = mp.nstr(f(), 80, min_fixed=1, max_fixed=0)
        x = Decimal(text)
        tail = x.as_tuple().digits[cx.prec:70]
        assert len(set(tail)) > 5, f'{text} is too close to a boundary'
        return cx.plus(x)
    return g


# The arguments suit all three formats.
FUNCTIONS = {
    'cbrt': (mp.cbrt, ['2', '1234.5E-30']),
    'exp': (mp.exp, ['1', '-12.5', '1E+5', '-1E+5']),
    'exp2': (lambda x: mp.power(2, x), ['0.5', '-3.25']),
    'expm1': (mp.expm1, ['0.001', '-2']),
    'log': (mp.log, ['2', '0.0123']),
    'log1p': (mp.log1p, ['0.001', '-0.5']),
    'log2': (lambda x: mp.log(x, 2), ['3', '0.7']),
    'log10': (mp.log10, ['2', '0.0123']),
    'log_base': (mp.log, ['2 3', '0.7 10']),
    'pow': (mp.power, ['2 0.5', '-1.7 77', '1.1 -3.3']),
    'powr': (mp.power, ['2 0.5', '1.1 -3.3']),
    'sin': (mp.sin, ['1', '-100', '1E+20']),
    'cos': (mp.cos, ['1', '-100', '1E+20']),
    'tan': (mp.tan, ['1', '-100', '1E+20']),
    'sinpi': (lambda x: mp.sin(mp.pi * x), ['0.1', '-7.3']),
    'cospi': (lambda x: mp.cos(mp.pi * x), ['0.1', '-7.3']),
    'asin': (mp.asin, ['0.3', '-1']),
    'acos': (mp.acos, ['0.3', '-1']),
    'atan': (mp.atan, ['0.3', '-1E+9']),
    'atan2': (mp.atan2, ['1 2', '-3 -4', '1 0']),
    'sinh': (mp.sinh, ['1', '-20']),
    'cosh': (mp.cosh, ['1', '-20']),
    'tanh': (mp.tanh, ['1', '-0.02']),
    'asinh': (mp.asinh, ['1', '-20']),
    'acosh': (mp.acosh, ['1.5', '20']),
    'atanh': (mp.atanh, ['0.3', '-0.9']),
}
# Exact results, domain errors and poles.
SPECIAL = [
    ('cbrt', '-0', exact('-0')), ('cbrt', '-Infinity', exact('-Infinity')),
    ('exp', '0', exact('1')), ('exp', '-Infinity', exact('0')), ('exp', 'NaN5', exact('NaN5')),
    ('expm1', '-0', exact('-0')), ('expm1', '-Infinity', exact('-1')),
    ('log', '1', exact('0')), ('log', '-1', signals('NaN', InvalidOperation)),
    ('log', '0', signals('-Infinity', DivisionByZero)),
    ('log', '-sNaN9', signals('-NaN9', InvalidOperation)),
    ('log1p', '-1', signals('-Infinity', DivisionByZero)), ('log10', '1000', exact('3')),
    ('log2', '8', exact('3')), ('log_base', '9 3', exact('2')),
    ('log_base', '9 1', signals('NaN', InvalidOperation)),
    ('pow', '-2 0.5', signals('NaN', InvalidOperation)), ('pow', '-3 3', exact('-27')),
    ('powr', '-2 2', signals('NaN', InvalidOperation)),
    ('sin', 'Infinity', signals('NaN', InvalidOperation)), ('sin', '-0', exact('-0')),
    ('cos', '0', exact('1')), ('sinpi', '0.5', exact('1')), ('cospi', '1', exact('-1')),
    ('asin', '1.1', signals('NaN', InvalidOperation)), ('acos', '1', exact('0')),
    ('atan2', '-0 1', exact('-0')), ('sinh', '-Infinity', exact('-Infinity')),
    ('cosh', '-Infinity', exact('Infinity')), ('tanh', 'Infinity', exact('1')),
    ('acosh', '0.5', signals('NaN', InvalidOperation)), ('acosh', '1', exact('0')),
    ('atanh', '-1', signals('-Infinity', DivisionByZero)),
]


def elementary():
    for form in FORMATS:
        cases = [(name, args, irrational(lambda f=f, args=args: f(*map(mp.mpf, args.split()))))
                 for name, (f, points) in FUNCTIONS.items() for args in points]
        for name, args, f in cases + SPECIAL:
            results = [form.run(mode, f) for mode in MODES]
            words = [form.word(Decimal(x)) for x in args.split()]
            yield from grouped(f'{form.name}_{name}', words, results, form.word)


def rounded(value, mode):
    """Round a fraction to an integer."""
    sign = -1 if value < 0 else 1
    n = abs(value.numerator) // value.denominator
    rest = abs(value) - n
    half = (rest > Fraction(1, 2)) - (rest < Fraction(1, 2))
    away = {
        ROUND_HALF_EVEN: half > 0 or (half == 0 and n % 2 == 1),
        ROUND_HALF_UP: half >= 0,
        ROUND_HALF_DOWN: half > 0,
        'half ceiling': half > 0 or (half == 0 and sign > 0),
        'half floor': half > 0 or (half == 0 and sign < 0),
        ROUND_DOWN: False,
        ROUND_UP: True,
        ROUND_CEILING: sign > 0,
        ROUND_FLOOR: sign < 0,
        ROUND_05UP: n % 5 == 0,
    }[mode]
    return sign * (n + (away and rest != 0))


NONE, RANGE, INEXACT, NON_FINITE, INVALID, DIVISION_BY_ZERO = range(6)


def fits(n):
    return -2**127 <= n < 2**127


def at(value, scale, mode=None):
    """Store a value at a given scale. Without a mode it must be exact."""
    n = value * Fraction(10)**scale
    if mode is None and n.denominator != 1:
        return INEXACT, None
    n = rounded(n, mode or ROUND_DOWN)
    return (NONE, (n, scale)) if fits(n) else (RANGE, None)


def fit(value, scale, mode=None):
    """Store a value at the finest scale that fits, but no finer than scale."""
    while not fits(rounded(value * Fraction(10)**scale, mode or ROUND_DOWN)):
        scale -= 1
    return at(value, scale, mode)


def quotient(a, b, mode=None):
    """Exact quotients prefer the difference of the scales. Others fill the
    coefficient."""
    (x, s), (y, t) = a, b
    if y == 0:
        return DIVISION_BY_ZERO, None
    value = Fraction(x, y) * Fraction(10)**(t - s)
    scale = s - t
    rest = value.denominator
    for prime in (2, 5):
        while rest % prime == 0:
            rest //= prime
    if rest != 1:
        return fit(value, 100, mode)
    while (value * Fraction(10)**scale).denominator != 1:
        scale += 1
    return fit(value, scale, mode)


def ratio(numerator, denominator, scale, mode):
    if denominator == 0:
        return DIVISION_BY_ZERO, None
    return at(numerator / denominator, scale, mode)


def decimal_value(x):
    return Fraction(x[0]) / Fraction(10)**x[1]


def remainder(a, b):
    x, y = decimal_value(a), decimal_value(b)
    if y == 0:
        return DIVISION_BY_ZERO, None
    return fit(x - rounded(x / y, ROUND_DOWN) * y, max(a[1], b[1]))


def scaled():
    rng = random.Random(128)
    top, bottom = 2**127 - 1, -2**127

    def text(x):
        return f'{x[0] % 2**128:032x}:{x[1]}'

    def line(name, args, extra, f, modes=True):
        results = [f(mode) for mode in (MODES if modes else [None])]
        groups = {}
        for i, z in enumerate(results):
            groups.setdefault(z, []).append(str(i) if modes else '-')
        for (error, z), group in groups.items():
            fields = [f'scaled128_{name}', ''.join(group), *map(text, args), *map(str, extra)]
            yield ' '.join(fields + [str(error), text(z) if z else '-'])

    def number():
        bits = rng.choice([4, 20, 63, 64, 90, 126])
        return rng.randint(-2**bits, 2**bits), rng.randint(-6, 20)

    pairs = [((150, 2), (25, 1)), ((0, 3), (-5, 1)), ((5, 1), (0, 2)), ((0, 0), (0, 0)),
             ((1, 0), (3, 0)), ((-2, 0), (3, 0)), ((1, 0), (8, 2)), ((1, 3), (8, 0)),
             ((top, 0), (1, 0)), ((top, 0), (1, 1)), ((bottom, 0), (1, 0)), ((bottom, 2), (-1, 0)),
             ((top, 5), (top, 7)), ((bottom, 0), (bottom, 0)), ((10**38, 1), (10**38, 0)),
             ((-25, 1), (1, 0)), ((7, 0), (-2, -3)), ((-75, 1), (2, 0)), ((top, 0), (10, 0))]
    pairs += [(number(), number()) for _ in range(12)]
    for a, b in pairs:
        x, y = decimal_value(a), decimal_value(b)
        fine, total = max(a[1], b[1]), a[1] + b[1]
        yield from line('add', (a, b), (), lambda _: fit(x + y, fine), False)
        yield from line('sub', (a, b), (), lambda _: fit(x - y, fine), False)
        yield from line('mul_exact', (a, b), (), lambda _: fit(x * y, total), False)
        yield from line('div_exact', (a, b), (), lambda _: quotient(a, b), False)
        yield from line('rem', (a, b), (), lambda _: remainder(a, b), False)
        yield from line('mul', (a, b), (), lambda mode: fit(x * y, total, mode))
        yield from line('div', (a, b), (), lambda mode: quotient(a, b, mode))
        scale = rng.randint(-2, 8)
        yield from line('div_to', (a, b), (scale,), lambda mode: ratio(x, y, scale, mode))
        c = rng.choice(pairs)[1]
        yield from line('mul_div_to', (a, b, c), (scale,),
                        lambda mode: ratio(x * y, decimal_value(c), scale, mode))
        scale = a[1] + rng.randint(-3, 1)
        yield from line('rescale', (a,), (scale,), lambda mode: at(x, scale, mode))
        yield from line('rescale_exact', (a,), (scale,), lambda _: at(x, scale), False)
        yield from line('neg', (a,), (), lambda _: at(-x, a[1]), False)
        yield f'scaled128_compare {text(a)} {text(b)} {(x > y) - (x < y)}'
        yield f'scaled128_compare {text(a)} {text(a)} 0'
        yield f'scaled128_compare {text((15, 1))} {text((150, 2))} 0'

    low, high = -2**31, 2**31 - 1
    for n, scale in [(0, 0), (0, 5), (-150, 2), (15, -3), (1, 6), (1, 7), (top, 0), (bottom, 1),
                     (bottom, 44), (bottom, 45), (bottom, low), (bottom, high), (-1, low), (1, high),
                     (0, low)] + [number() for _ in range(6)]:
        digits = tuple(map(int, str(abs(n))))
        yield f'scaled128_format {text((n, scale))} {Decimal((int(n < 0), digits, -scale))}'

    for word in TEXT[:10] + [str(top), str(top + 1), str(bottom), f'{top}5', f'{bottom}.5',
                             '12345678901234567890123456789012345678.95', '1' + '0' * 60]:
        x = Fraction(word)
        scale = -Decimal(word).as_tuple().exponent
        yield from line('parse', (), (word,), lambda mode: fit(x, scale, mode))
        yield from line('parse_exact', (), (word,), lambda _: fit(x, scale), False)
    special = [(word, NON_FINITE) for word in ['Infinity', '-inf', 'NaN', 'sNaN007']]
    for word, error in special + [(word, INVALID) for word in MALFORMED]:
        yield from line('parse', (), (word,), lambda _: (error, None))
        yield from line('parse_exact', (), (word,), lambda _: (error, None), False)


def arbitrary():
    rng = random.Random(1985)
    top = 10**18 - 1

    def number(size):
        n = rng.randrange(10**(size - 1), 10**size)
        return f'{rng.choice(["", "-"])}{n}E{rng.randint(-size, 3)}'

    special = [('add', '1.5 NaN'), ('mul', '-sNaN123456789012 2'), ('sub', 'Infinity Infinity'),
               ('add', '1.00 -1'), ('add', '-0 -0'), ('mul', '-0 3'), ('div', '1 0'),
               ('div', '-1 -Infinity'), ('sqrt', '-1'), ('sqrt', '-0'), ('sqrt', '2.25'),
               ('fma', '0 Infinity 1'), ('quantize', '1.25 1E-1'), ('quantize', '123456789 0.01'),
               ('round', 'sNaN5'), ('round', '1.250'), ('div', '1 3'), ('mul', '99999 99999'),
               ('mul', f'9E{top} 10'), ('div', f'1E-{top} 1E+40'), ('add', '1E+1000000 1')]
    for precision in [1, 9, 40, 200]:
        cases = list(special)
        for op in ['add', 'sub', 'mul', 'div', 'fma', 'sqrt', 'quantize', 'round']:
            count = {'fma': 3, 'sqrt': 1, 'round': 1}.get(op, 2)
            args = [number(rng.choice([1, precision, 2 * precision])) for _ in range(count)]
            cases.append((op, ' '.join(args).lstrip('-') if op == 'sqrt' else ' '.join(args)))
        for op, args in cases:
            xs = [Decimal(x) for x in args.split()]
            # Unlike plus, create_decimal keeps the sign of zero.
            quiet = any(x.is_nan() for x in xs)
            f = ARITHMETIC.get(op, Context.plus if quiet else Context.create_decimal)
            results = [run(mode, lambda cx: f(cx, *xs), prec=precision, Emin=-top, Emax=top, clamp=0)
                       for mode in MODES]
            yield from grouped(f'decimal_{op} {precision}', args.split(), results, str)

    cx = Context(prec=100, Emin=-top, Emax=top, clamp=0, traps=[])
    classes = {'sNaN': 0, 'NaN': 1, '-Infinity': 2, '-Normal': 3, '-Zero': 5, '+Zero': 6,
               '+Normal': 8, '+Infinity': 9}
    values = ['-sNaN9', 'sNaN', 'NaN', '-NaN123', '-Infinity', 'Infinity', '-0', '0', '0E+5', '1.5',
              '1.50', '-1.5', '1E+300', number(90), f'1E-{top}']
    for x in map(Decimal, values):
        yield f'decimal_class {x} {classes[cx.number_class(x)]} {int(x.is_signed())}'
        for y in map(Decimal, values):
            cx.clear_flags()
            order = cx.compare(x, y)
            order = 2 if order.is_nan() else int(order)
            quiet = 0x40 if cx.flags[InvalidOperation] else 0
            loud = 0x40 if order == 2 else 0
            yield (f'decimal_compare {x} {y} {order} {quiet:x} {loud:x} '
                   f'{int(cx.compare_total(x, y))}')
    for text in TEXT[:17] + [number(300), f'1E+{top}', f'0.{"0" * 80}1']:
        yield f'decimal_parse {text} {Decimal(text)} 0'
    for text in MALFORMED + ['1E+9999999999999999999']:
        yield f'decimal_parse {text} NaN {SYNTAX | FLAGS[InvalidOperation]:x}'


FILES = {'bid.txt': bid, 'decimal.txt': arbitrary, 'elementary.txt': elementary,
         'scaled.txt': scaled}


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
