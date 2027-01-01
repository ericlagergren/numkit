# Binary roots and rational powers

The [binary context methods](../../crates/numkit/src/binary/float/math/roots/rational.rs)
and their default-context `Float` counterparts evaluate real rational
powers with one rounding. `nth_root(x, n)` and `recip_nth_root(x, n)`
are `pow_ratio(x, 1, n)` and `pow_ratio(x, -1, n)` respectively.

Reduce the fraction before testing parity. A negative nonzero operand
requires an odd reduced denominator. An odd reduced numerator retains
the operand sign, including for signed zeros. Negative powers exchange
zero and infinity, raising `DIVISION_BY_ZERO` at zero. A zero denominator,
zero to the zeroth power and negative nonzero inputs with even reduced
denominators signal `INVALID_OPERATION`. NaNs propagate as usual.

## Exact cases

Write |x| = S·2ᵉ with S a positive odd integer. Let m/n be the positive
reduced exponent magnitude and use the reciprocal for a negative power.
For a rational result, the exponent of every prime in |x| must be
divisible by n since gcd(m,n) = 1. Check e first and then test whether
S is an nth power. A reciprocal is dyadic only for S = 1. An exact
context rejects a nondyadic answer as invalid.

Compute me in i128 before division. In particular a power of two can
produce another power of two without expanding either exponent. If
S = yⁿ with y > 1, power y exactly when its lower bit-length bound
1 + m·floor(log₂ y) fits within four times the requested precision
and within `binary::Context::MAX_PRECISION`. Round this integer
with the remaining exponent, or divide one by the exact value for a
reciprocal. A larger power can still be rounded using comparisons.

## Integer radicand

Write me = nq + r, 0 ≤ r < n. For an irrational result, set
A = Sᵐ·2ʳ and b = ceil(bits(A)/n). The positive root of A lies
strictly between 2^(b−1) and 2^b. Let p denote the target bit count.

- For the positive exponent, let h = max(0, p+1−b). Take the integer
  nth root of A·2^(nh), with output exponent q−h.
- For the reciprocal, use h = p+b. Take the integer nth root of
  floor(2^(nh)/A), with output exponent −q−h. Flooring the radicand
  leaves the integer root unchanged because all trial powers are integers.

Both significands have at least p+1 bits. Irrationality guarantees a
nonzero tail, so the [binary finisher](../../crates/numkit/src/binary/float/context.rs)
can round precision and exponent together, including subnormals.
For integer roots whose degree exceeds the root bit count, compare
successive trial bits to avoid a long initial Newton descent.

Use this path when n ≤ p+1 and m·bits(S)+r+n(p+1) fits within
both 32(p+1) and `binary::Context::MAX_PRECISION`. This expression
bounds both scaled integers since nb ≤ bits(A)+n−1. The multipliers
4 and 32 select between algorithms to keep the integer workspace
proportional to p. Larger degrees or powers use directed comparisons,
which can continue refining up to the binary context capacity.

## Directed comparisons

Write |x| = a·2ᴱ, 1 ≤ a < 2. Split mE = nQ + R with 0 ≤ R < n.
The magnitude is 2^Q times the nth root of T = aᵐ·2ᴿ. For a reciprocal
use −Q and 1/T. Apply the shift R to the floating exponent. Repeated
squaring with positive operands in each rounding direction encloses
the power. Taking reciprocals reverses endpoints.

If floor(log₂ T) divided by n and rounded downward agrees on both ends,
it gives the leading exponent k of the root. Choose p further bits in
descending order by testing a candidate v with that leading exponent.
Raise v to n with directed rounding. If the upper power is below the
lower target, retain the bit. If the lower power is above the upper
target, discard it. Equal singleton intervals prove exact equality.
For any other overlap retry with more precision. The initial leading
bit alone cannot be the exact answer since the power-of-two case was
handled earlier. Thus strict comparisons through the guard bit also
prove a nonzero remaining tail.

The binary exponents of the working powers stay small compared with
`MAX_EXPONENT`. Before taking the root, |log₂ T| ≤ m+n. Trial powers
have absolute log below m+2n since their bases differ from the root
by less than a factor of two. The large shift Q is restored at the
end. Clamp the final exponent only beyond twice the global exponent
limit, where no stored significand can reverse overflow or underflow.

Working precision starts at p+32 bits and doubles up to
`binary::Context::MAX_PRECISION`. Unresolved comparisons or exhausted storage return
quiet NaN and signal `INSUFFICIENT_STORAGE`. There is no additional
fixed cap on the degree. The comparison method can be expensive at
high precision, taking O(p log n + log m) multiplications per pass.

## Checks

The [generator](../../tools/binary_roots.py) encloses rational powers
with Arb at 1,200 bits, then exports strict dyadic bounds with 550
significant bits. It checks 19 of the 43 [cases](../../crates/numkit/tests/binary_roots.txt)
against MPFR at 800 bits, including degree 2³²−1. For reciprocal roots
MPFR checks powers of two, where reciprocation before rooting is exact.

The [tests](../../crates/numkit/tests/binary_roots.rs) compare both
endpoints and flags at 8, 24, 53, 113 and 257 bits. Debug builds
check all ten modes at 8 and 53 bits and nearest-even elsewhere,
for 989 comparisons. Release builds check all 2,150 combinations.
At eight bits the midpoints 257/256 and 259/256 separate adjacent
representable values with opposite tie parity. Test their exact nth
powers and perturb each by ±2^(−8n−120). The derivative of the positive
nth power is at least one here, so the displacement in the root is
less than 2⁻¹¹ and cannot reach another boundary. Degrees 9, 10 and 11
exercise both paths for these perturbed inputs.

Reproduce with python-flint 0.9.0 and gmpy2 2.3.2 (MPFR 4.2.2).

```sh
python3 -B tools/binary_roots.py | diff -u crates/numkit/tests/binary_roots.txt -
cargo test --locked --features alloc --test binary_roots
cargo test --release --locked --features alloc --test binary_roots
```
