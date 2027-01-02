"""Generate independent midpoint-grid Gaussian sampler test vectors.

Run python3 -B tools/sampling_normal.py > crates/numkit/tests/sampling/normal.txt.
Requires mpmath and libmpfr.so.6. Check inverse probes against directed
MPFR normal CDF bounds, then round both affine endpoints with libmpdec.
"""

from decimal import Context, Decimal, Inexact, ROUND_HALF_EVEN, localcontext
from fractions import Fraction
from functools import cache

import mpmath as mp

from certified_normal import bound
from transcendental import DOWN, UP


WORDS = (0x7B47F409A15C02B7, 0x83D2F293BA1D3330, 0xCBED606EBFA4784B,
         0x812FFF6DBFC6A3AD)
MODULUS = 1 << 64
MULTIPLIER = 6364136223846793005
DIGITS = 34


def score(word):
    probability = mp.mpf(2 * word + 1) / (1 << 65)
    return mp.sqrt(2) * mp.erfinv(2 * probability - 1)


def seed_for(word):
    """Pick two zero-rotation PCG states that emit this word's halves."""
    def state(half, parity):
        shifted = half << 27
        unmixed = shifted ^ (shifted >> 18) ^ (shifted >> 36) ^ (shifted >> 54)
        return (unmixed & ~1) | parity

    first, second = state(word & 0xFFFFFFFF, 0), state(word >> 32, 1)
    increment = (second - first * MULTIPLIER) % MODULUS
    seed = ((first - increment) * pow(MULTIPLIER, -1, MODULUS) - increment) % MODULUS
    return seed, increment // 2


def rational(value, max_denominator):
    """Choose a bounded rational near the exact score or affine sum."""
    return Fraction(mp.nstr(value, mp.mp.dps)).limit_denominator(max_denominator)


def order(value):
    return int(mp.floor(mp.log10(abs(value))))


@cache
def bracket(word):
    # mpmath supplies only the center. Prove the signs on both sides
    # of it by comparing the directed CDF with the exact midpoint.
    center = Decimal(mp.nstr(score(word), 285))
    radius = Decimal("1e-278")
    lo, hi = center - radius, center + radius
    probability = Decimal(2 * word + 1) / (1 << 65)
    if not (bound("cdf", lo, UP, places=305) < probability
            < bound("cdf", hi, DOWN, places=305)):
        raise ArithmeticError(f"unresolved word {word:#x}")
    return lo, hi


def projected(mean, factors, words, digits):
    with localcontext(prec=600) as exact:
        exact.traps[Inexact] = True
        lo = hi = Decimal(mean)
        for factor, word in zip(factors, words, strict=True):
            a, b = bracket(word)
            x, y = Decimal(factor) * a, Decimal(factor) * b
            lo += min(x, y)
            hi += max(x, y)
    rounded = Context(prec=digits, rounding=ROUND_HALF_EVEN)
    a, b = rounded.create_decimal(lo), rounded.create_decimal(hi)
    if a != b:
        raise ArithmeticError((lo, hi, digits))
    return a


def scalar(label, seed, stream, skip, word, digits, mean, scale):
    rounded = projected(mean, (scale,), (word,), digits)
    return f"scalar {label} {seed} {stream} {skip} {word:016x} {digits} {mean} {scale} {rounded}"


def scalar_cases(scores):
    # The orders are relative to the pre-cancellation product. Choose
    # denominators whose rational errors hit the desired orders exactly.
    for loss, index, maximum in (
        (23, 0, 27 * 10**10), (24, 0, 23 * 10**11), (25, 0, 65 * 10**11),
        (79, 0, 35 * 10**37), (80, 1, 49 * 10**39), (81, 0, 19 * 10**40),
        (159, 2, 15 * 10**77), (160, 0, 65 * 10**78), (161, 1, 10**81),
        (230, 0, 35 * 10**114),
    ):
        z = scores[index]
        approximation = rational(-z, maximum)
        mean, scale = approximation.numerator, approximation.denominator
        assert order(scale * z) - order(mean + scale * z) == loss
        yield scalar(f"cancellation-{loss}", 42, 54, 2 * index, WORDS[index],
                     DIGITS, mean, scale)

    # The two exact affine values straddle a nearest-even midpoint by
    # about 200 places, even though the outputs have magnitude near one.
    edge = Decimal("1.2345678901234565")
    approximation = rational(-scores[0], 40 * 10**97)
    places = len(str(approximation.denominator)) - 1
    offset = Decimal(approximation.numerator).scaleb(-places)
    scale = Decimal(approximation.denominator).scaleb(-places)
    delta = mp.mpf(str(offset)) + mp.mpf(str(scale)) * scores[0]
    assert 0 < delta < mp.mpf("1e-195")
    word = WORDS[0]
    complement = MODULUS - 1 - word
    yield scalar("above-midpoint", 42, 54, 0, word, 16, edge + offset, scale)
    yield scalar("below-midpoint", *seed_for(complement), 0, complement, 16,
                 edge - offset, scale)

    # The closest words to 0 and 1, and the closest on both sides of
    # one half, are accessible by choosing the initial stream states.
    for word in (0, (1 << 63) - 1):
        for mirror in (word, MODULUS - 1 - word):
            yield scalar("complement", *seed_for(mirror), 0, mirror, DIGITS, 0, 1)


def vector_cases(scores):
    # Independently cancel three affine rows with mixed-sign factors.
    # The last projection needs over 200 extra digits of score accuracy.
    for loss, base, decimal_places in (
        (0, (2,), None), (23, (-1, 3), 23), (80, (2, -3, 5), 79),
        (225, (2, -3, Decimal("0.5"), 1), None),
    ):
        value = mp.fsum(mp.mpf(str(x)) * z for x, z in zip(base, scores))
        if decimal_places is not None:
            mean = Decimal(int(mp.nint(-value * 10**decimal_places))).scaleb(-decimal_places)
            factors = base
            assert order(value) - order(mp.mpf(str(mean)) + value) == loss
        elif loss:
            approximation = rational(-value, 50 * 10**111)
            mean, scale = approximation.numerator, approximation.denominator
            factors = tuple(scale * x for x in base)
            assert order(scale * value) - order(mean + scale * value) == loss
        else:
            mean, factors = Decimal("1.5"), base
        rounded = projected(mean, factors, WORDS[:len(factors)], DIGITS)
        yield "row " + " ".join(map(str, (mean, rounded, *factors)))


def cases(dps):
    bracket.cache_clear()
    with mp.workdps(dps), localcontext(prec=300):
        scores = [score(word) for word in WORDS]
        return [*scalar_cases(scores), *vector_cases(scores)]


if __name__ == "__main__":
    lines = cases(430)
    assert lines == cases(600)
    print(*lines, sep="\n")
