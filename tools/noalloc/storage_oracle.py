"""Feed private storage examples independent integer and decimal expectations."""

import argparse
from decimal import Context, Decimal, ROUND_HALF_EVEN
from pathlib import Path
from random import Random
from subprocess import PIPE, run


def wide_rows():
    rng = Random(435)
    values = [0, -1, 2**255 - 1, -(2**255) - 1]
    for bit in range(512):
        values.extend((-(1 << bit), (1 << bit) - 1))
    values.extend(1 << bit for bit in range(511))
    for width in (256, 512):
        for _ in range(1024):
            values.append(int.from_bytes(rng.randbytes(width // 8), "little", signed=True))
    for value in values:
        data = value.to_bytes(64, "little", signed=True)
        limbs = [int.from_bytes(data[i : i + 8], "little") for i in range(0, 64, 8)]
        try:
            value.to_bytes(32, "little", signed=True)
            fits = "true"
        except OverflowError:
            fits = "false"
        for scale in (-(2**31), -1, 0, 2, 2**31 - 1):
            yield (*limbs, scale, fits)


def bid_rows(width, precision, emax, low_bits):
    ctx = Context(
        prec=precision, Emin=1 - emax, Emax=emax,
        rounding=ROUND_HALF_EVEN, clamp=1, traps=[],
    )
    sign = 2 ** (width - 1)
    combination = sign // 32
    high_bit = 2**low_bits
    steering = 24 * combination
    payloads = 2 ** (10 * ((precision - 1) // 3))

    # The top five bits after the sign select infinity, NaN, or a finite
    # layout. The two steering bits displace two exponent bits.
    def decode(word):
        negative, body = divmod(word, sign)
        prefix = body // combination
        if prefix == 30:
            return Decimal("-Infinity" if negative else "Infinity")
        if prefix == 31:
            payload = body % payloads
            if payload >= 10 ** (precision - 1):
                payload = 0
            exponent = "N" if body & (combination // 2) else "n"
            return Decimal((negative, tuple(map(int, str(payload))), exponent))
        if body >= steering:
            biased, coefficient = divmod(body - steering, high_bit // 4)
            coefficient += high_bit
        else:
            biased, coefficient = divmod(body, high_bit)
        if coefficient >= 10**precision:
            coefficient = 0
        return Decimal((negative, tuple(map(int, str(coefficient))), biased + ctx.Etiny()))

    def fields(value):
        negative, digits, exponent = value.as_tuple()
        coefficient = int("".join(map(str, digits)) or "0")
        kind = {"F": 1, "n": 2, "N": 3}.get(exponent, 0)
        return negative, kind, coefficient, 0 if kind else exponent

    def encode(value):
        negative, kind, coefficient, exponent = fields(value)
        base = negative * sign
        if kind == 1:
            return base + 30 * combination
        if kind:
            return base + (60 + kind) * (combination // 2) + coefficient
        biased = exponent - ctx.Etiny()
        if coefficient < high_bit:
            return base + biased * high_bit + coefficient
        return base + steering + biased * (high_bit // 4) + coefficient - high_bit

    rng = Random(width)
    samples = [rng.getrandbits(width) for _ in range(4096)]
    for head in range(64):
        for tail in (0, 1, combination // 2 - 1):
            samples.extend((head * combination // 2 + tail, sign + head * combination // 2 + tail))
    for exp in (ctx.Etiny(), -4, 0, ctx.Etop()):
        for coeff in (0, 1, 12300, 10**precision - 1):
            for negative in (0, 1):
                samples.append(encode(Decimal((negative, tuple(map(int, str(coeff))), exp))))
    # Include the last canonical and first redundant payload or coefficient.
    for negative in (0, 1):
        for head in (62, 63):
            for payload in (10 ** (precision - 1) - 1, 10 ** (precision - 1)):
                samples.append(negative * sign + head * combination // 2 + payload)
        for coeff in (10**precision - 1, 10**precision):
            samples.append(encode(Decimal((negative, tuple(map(int, str(coeff))), -2))))
    for word in samples:
        x = decode(word)
        negative, kind, coeff, exp = fields(x)
        for rhs in (Decimal(1), x):
            ctx.clear_flags()
            total = ctx.add(x, rhs)
            flags = ",".join(flag.__name__ for flag, raised in ctx.flags.items() if raised)
            yield (
                width, word, str(bool(negative)).lower(), kind, coeff, exp,
                encode(x), encode(rhs), encode(total), flags or "-",
            )


def check(executable, rows):
    data = "".join(" ".join(map(str, row)) + "\n" for row in rows)
    count = data.count("\n")
    result = run([executable, "--oracle"], input=data, text=True, check=True, stdout=PIPE)
    if not count or result.stdout.strip() != str(count):
        raise RuntimeError(f"{executable} did not check all {count} rows")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("examples", type=Path, help="directory containing both release examples")
    args = parser.parse_args()
    print("Wide rows checked", check(args.examples / "wide_storage", wide_rows()))
    for spec in [(32, 7, 96, 23), (64, 16, 384, 53), (128, 34, 6144, 113)]:
        count = check(args.examples / "decoded_storage", bid_rows(*spec))
        print(f"BID{spec[0]} rows checked", count)


if __name__ == "__main__":
    main()
