"""Exact-arithmetic lemmas for reflected midpoint normal scores and their sums."""

import z3 as z


def prove(name, premises, conclusion, logic="QF_LRA", *, cases=()):
    solver = z.SolverFor(logic)
    solver.set(timeout=12000)
    solver.add(*premises)
    if solver.check() != z.sat:
        raise RuntimeError(f"{name}: false or undecided premises")
    for case in cases:
        if solver.check(case) != z.sat:
            raise RuntimeError(f"{name}: false or undecided case {case}")
    solver.add(z.Not(conclusion))
    verdict = solver.check()
    if verdict != z.unsat:
        detail = solver.model() if verdict == z.sat else solver.reason_unknown()
        raise RuntimeError(f"{name}: {detail}")
    print("PASS", name, flush=True)


def inside(lo, x, hi):
    return z.And(lo <= x, x <= hi)


def reflection():
    size = 2**64
    bits = z.BitVec("bits", 64)
    prove("word complement equals arithmetic reflection", [], ~bits == (size - 1) - bits, "QF_BV")

    word = z.Int("word")
    complement = size - 1 - word
    lower = z.If(word < complement, word, complement)
    numerator = 2 * word + 1
    reflected_numerator = 2 * complement + 1
    lower_numerator = 2 * lower + 1
    prove(
        "reflected midpoints are complementary",
        [0 <= word, word < size],
        z.And(
            0 < numerator,
            numerator < 2 * size,
            numerator + reflected_numerator == 2 * size,
            (numerator < size) == (word < complement),
            lower == z.If(complement < word, complement, word),
            0 < lower_numerator,
            lower_numerator < size,
        ),
        "QF_LIA",
        cases=(word == 0, word == size // 2 - 1, word == size // 2, word == size - 1),
    )
    num = z.Real("numerator")
    coefficient = num * (5**65)
    prove(
        "midpoint has an exact decimal at scale 65",
        [0 < num, num < 2**65],
        z.And(0 < coefficient, coefficient < 10**65, num / (2**65) == coefficient / (10**65)),
    )

    cdf = z.Function("cdf", z.RealSort(), z.RealSort())
    score, reflected, probability = z.Reals("score reflected probability")
    mirror = -score
    prove(
        "complementary normal scores are negatives",
        [
            0 < probability,
            probability < z.RealVal("0.5"),
            cdf(score) == probability,
            cdf(mirror) == 1 - cdf(score),
            cdf(reflected) == 1 - probability,
            cdf(0) == z.RealVal("0.5"),
            z.Implies(0 <= score, cdf(0) <= cdf(score)),
            z.Implies(reflected < mirror, cdf(reflected) < cdf(mirror)),
            z.Implies(mirror < reflected, cdf(mirror) < cdf(reflected)),
        ],
        z.And(score < 0, reflected == mirror, reflected > 0),
        "QF_UFLRA",
    )


def inverse_bracket():
    f = z.Function("forward", z.RealSort(), z.RealSort())
    lo, root, hi = z.Reals("lo root hi")
    target, lo_upper, hi_lower, lo_lower, hi_upper = z.Reals(
        "target lo_upper hi_lower lo_lower hi_upper"
    )
    prove(
        "increasing forward bounds bracket the inverse",
        [
            f(root) == target, f(lo) <= lo_upper, hi_lower <= f(hi),
            lo_upper < target, hi_lower > target,
            z.Implies(root <= lo, f(root) <= f(lo)),
            z.Implies(hi <= root, f(hi) <= f(root)),
        ],
        z.And(lo < root, root < hi),
        "QF_UFLRA",
    )
    prove(
        "decreasing forward bounds bracket the inverse",
        [
            f(root) == target, lo_lower <= f(lo), f(hi) <= hi_upper,
            lo_lower > target, hi_upper < target,
            z.Implies(root <= lo, f(root) >= f(lo)),
            z.Implies(hi <= root, f(hi) >= f(root)),
        ],
        z.And(lo < root, root < hi),
        "QF_UFLRA",
    )
    scale_lo, scale, scale_hi = z.Reals("scale_lo scale scale_hi")
    prove(
        "positive scale interval preserves the inverse enclosure",
        [0 <= lo, inside(lo, root, hi), 0 <= scale_lo, inside(scale_lo, scale, scale_hi)],
        inside(lo * scale_lo, root * scale, hi * scale_hi),
        "QF_NRA",
    )
    prove("negation reverses the inverse enclosure", [inside(lo, root, hi)], inside(-hi, -root, -lo))


def weighted_sum():
    score, group_weight, weight = z.Reals("score group_weight weight")
    reflected = z.Bool("reflected")
    signed_score = z.If(reflected, -score, score)
    signed_weight = z.If(reflected, -weight, weight)
    exact_sum = group_weight * score + weight * signed_score
    combined_weight = group_weight + signed_weight
    prove(
        "combine weights for the same reflected score",
        [],
        combined_weight * score == exact_sum,
        "QF_NRA",
    )
    prove(
        "zero combined weight cancels the exact score",
        [combined_weight == 0],
        exact_sum == 0,
        "QF_NRA",
        cases=(z.And(weight != 0, reflected), z.And(weight != 0, z.Not(reflected))),
    )

    lo, hi, sum_lo, total, sum_hi = z.Reals("lo hi sum_lo total sum_hi")
    term_lo = z.If(weight < 0, weight * hi, weight * lo)
    term_hi = z.If(weight < 0, weight * lo, weight * hi)
    prove(
        "signed weight and exact addition preserve the sum enclosure",
        [inside(lo, score, hi), inside(sum_lo, total, sum_hi)],
        inside(sum_lo + term_lo, total + weight * score, sum_hi + term_hi),
        "QF_NRA",
        cases=(weight < 0, weight == 0, weight > 0),
    )


def projection():
    lo, exact, hi = z.Reals("lo exact hi")
    rounded_lo, rounded_exact, rounded_hi = z.Reals("rounded_lo rounded_exact rounded_hi")
    prove(
        "agreement under monotone rounding certifies the exact value",
        [inside(lo, exact, hi), inside(rounded_lo, rounded_exact, rounded_hi), rounded_lo == rounded_hi],
        rounded_exact == rounded_lo,
    )

    previous, candidate, following = z.Reals("previous candidate following")
    take_left_tie, take_right_tie = z.Bools("take_left_tie take_right_tie")

    def rounding_cell(x):
        # The adjacent spacings can differ. Each midpoint's inclusion
        # depends on the tie rule at that boundary.
        left = previous + candidate
        right = candidate + following
        return z.And(
            z.If(take_left_tie, left <= 2 * x, left < 2 * x),
            z.If(take_right_tie, 2 * x <= right, 2 * x < right),
        )

    prove(
        "nearest rounding cell contains all values between agreeing endpoints",
        [
            previous < candidate,
            candidate < following,
            inside(lo, exact, hi),
            rounding_cell(lo),
            rounding_cell(hi),
        ],
        rounding_cell(exact),
        cases=(
            2 * lo == previous + candidate,
            2 * hi == candidate + following,
            z.And(z.Not(take_left_tie), z.Not(take_right_tie)),
        ),
    )


def refinement():
    precision, seed, limit, context_max = z.Ints("precision seed limit context_max")
    first = z.If(precision + 16 < limit, precision + 16, limit)
    next_seed = z.If(2 * seed + 48 < limit, 2 * seed + 48, limit)
    prove(
        "refinement starts within the seed limit and advances on a miss",
        [1 <= precision, precision <= seed, seed <= limit],
        z.And(
            precision <= first,
            first <= limit,
            z.Implies(seed < limit, z.And(seed < next_seed, next_seed <= limit)),
            2 * (next_seed + 48) == z.If(
                4 * (seed + 48) < 2 * (limit + 48), 4 * (seed + 48), 2 * (limit + 48)
            ),
        ),
        "QF_LIA",
        cases=(precision == limit, 2 * seed + 48 < limit, z.And(seed < limit, 2 * seed + 48 >= limit)),
    )
    prove(
        "forward verification stays within the context precision limit",
        [1 <= seed, seed <= limit, limit <= context_max / 2 - 48],
        2 * (seed + 48) <= context_max,
        "QF_LIA",
    )


if __name__ == "__main__":
    reflection()
    inverse_bracket()
    weighted_sum()
    projection()
    refinement()
