"""Regenerate the exact type 7 quantile references for integer samples."""
from fractions import Fraction
from math import ceil, floor
from pathlib import Path


def cases():
    limit = (1 << 64) - 1
    for sample in [[13], [5, -2], [-11, 6, 6], [27, -9, 2, -1],
                   [19 * i % 89 - 44 for i in range(63)]]:
        values = sorted(sample)
        for n, d in [(0, 1), (1, 1), (1, 2), (1, 4), (3, 4), (1, 3), (6, 9),
                     (1, limit), (limit // 2 + 1, limit), (limit - 1, limit)]:
            rank = Fraction(n, d) * (len(values) - 1)
            low = values[floor(rank)]
            high = values[ceil(rank)]
            result = low + (high - low) * (rank % 1)
            yield n, d, round(result), floor(result), ceil(result), *sample


if __name__ == "__main__":
    Path("crates/numkit/tests/quantiles.txt").write_text(
        "".join(" ".join(map(str, row)) + "\n" for row in cases())
    )
