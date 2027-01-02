# Half-turn trigonometry and normalized sinc

With `apd`, these [`Context` methods](../../crates/numkit/src/math/trig/half_turn.rs)
accept decimal operands and return `Decimal`. One half-turn is π radians.
Each result uses the context rounding mode and exponent limits.

| Method | Definition | Exact cases before rounding |
| --- | --- | --- |
| `tan_pi(x)` | tan(πx) | Integers, half-integers and odd quarter-integers |
| `sinc_pi(x)` | sin(πx)/(πx) | One at either zero, +0 at every other integer |
| `asin_pi(x)` | asin(x)/π | Signed zero, ±½ at ±1 and ±1/6 at ±½ |
| `acos_pi(x)` | acos(x)/π | Zero at +1, ½ at either zero, one at −1, 1/3 at ½ and 2/3 at −½ |
| `atan_pi(x)` | atan(x)/π | Signed zero, ±¼ at ±1 and ±½ at ±∞ |
| `atan2_pi(y,x)` | atan2(y,x)/π | Axes, diagonals and infinite operands |

NaNs propagate, with signaling NaNs quieted and `INVALID_OPERATION`
raised. Infinite arguments to tangent and sinc are invalid. Both
inverse sine and inverse cosine require the closed domain [−1, 1].
An exact mathematical angle may still need rounding. At one digit,
for example, `atan_pi(1)` is 0.2 in half-even and 0.3 in half-up.
The repeating fractions use context division, which signals
`INVALID_OPERATION` in an exact context.

The [Cauchy distribution](cauchy.md) uses `atan2_pi` for both tails
and `tan_pi` for quantiles.

See [checked half-turns](fixed-turns.md) for signed fixed and runtime
scales, exact decimal reduction and the bounded rounding argument.

## Signs and poles

For tangent at an integer or half-integer, start with the sign of x
and reverse it when the integer part of |x| is odd. The result is
signed zero at an integer, signed infinity with `DIVISION_BY_ZERO` at
a half-integer. In particular, `tan_pi(1)` is −0 and `tan_pi(1.5)`
is −∞. The fractional part is extracted in decimal, before multiplying
by π. Folding it about ½ preserves the distance to each pole.

For the polar angle the sign is always that of y. On the horizontal
axis the magnitude is zero for nonnegative sign of x and one for
negative sign, including signed x zeros. On the vertical axis the
magnitude is ½. Equal nonzero magnitudes give ¼ or ¾ according to the
sign of x. A single infinite coordinate selects its axis. Two infinities
select a diagonal.

## Evaluation

The ordinary decimal methods use the directed half-turn kernels.
After special cases, they start at p+16 working places for a request of
p digits and double on an undecided pass. Half-turn sine and cosine
extract the fractional part and integer parity directly from the input
coefficient. Refinement stays within `Context::MAX_PRECISION` and available
storage. An unresolved result or an exact context without a direct exact
path gives a quiet NaN with `INSUFFICIENT_STORAGE`. Only the selected
result contributes rounding flags to the caller. See the bounds for
[forward](certified-trig.md) and [inverse](certified-atan.md) functions.

* Near a vertical or horizontal axis, a diagonal, or a tangent of
  magnitude one, the side of the exact angle determines directed
  rounding when the deviation is below half the smaller spacing.
  Near a zero of an odd function, retain the argument's decimal
  exponent separately and use the linear term if the cubic correction
  lies beyond the guard digits.
* Near an endpoint of the inverse sine or cosine domain, evaluate
  `acos(1−d) = 2 asin(sqrt(d/2))`. The exact difference d keeps
  the small angle available even when 1−d would round to one.
* Near zero, `0 < 1 − sinc_pi(x) < 2x²`. Near a positive integer k,
  write `|x| = k + d`. The magnitude relative to `|d|/k` is
  `sinc_pi(d)/(1 + d/k)`. If `k|d| < 0.1`, the term d/k dominates
  the quadratic correction. For a sufficiently tiny displacement with
  an exact short quotient this selects the side of the boundary.

## Interchange words

All ten BID and DPD words have `tan_pi_round`, `sinc_pi_round`, `asin_pi_round`,
`acos_pi_round`, `atan_pi_round` and `atan2_pi_round` without an
allocator. Each takes a `Rounding` and returns the word with its
`Status`. `DecimalTrigRound` has them for generic code. The short forms,
such as `x.atan_pi()`, round to nearest even and drop the flags. Exact
cases, signs and conditions are those above. A zero keeps its exponent
where the function preserves zero.

```rust
use numkit::{Bid64, Rounding, Status};

let one = Bid64::ONE;
assert_eq!((-one).atan2_pi(-one).to_string(), "-0.75");
let (z, flags) = "1.5".parse::<Bid64>()?.tan_pi_round(Rounding::Down);
assert_eq!((z, flags), (-Bid64::INFINITY, Status::DIVISION_BY_ZERO));
assert_eq!("0.5".parse::<Bid64>()?.asin_pi_round(Rounding::Up).0.to_string(), "0.1666666666666667");
# Ok::<(), numkit::ParseError>(())
```

A finite result is correctly rounded in every mode. An error interval
that leaves the rounding open gives quiet NaN with
`INSUFFICIENT_STORAGE`. For tangent and inverse functions the binary kernels run first. The
[decimal intervals](../../crates/numkit/src/interchange/transcendental/half_turn.rs)
then use these rules and bounds.

- By Niven's theorem, a rational multiple of π has a rational tangent
  only at quarter turns, which are resolved exactly. The same theorem
  limits rational results of the inverse functions at decimal arguments
  to the table's exact cases and to asin(±½)/π = ±1/6, acos(½)/π = 1/3
  and acos(−½)/π = 2/3. The last four repeat, so they are never
  midpoints. All other results are irrational.
- Below 10^−16 the odd functions multiply the significand of x by an
  even series on a scale of 10^−150 and by π or 1/π truncated at 150
  places. The relative error is below 10^−146 at any exponent. The same
  applies to `atan2_pi` when |y/x| < 10^−17 and x is positive.
- Within 10^−16 of ±1, acos(|x|) comes from the exact difference
  d = 1 − |x| on that scale. The other results subtract it from ½ or 1.
- Elsewhere an inverse function has an absolute error below 10^−119,
  largest near ±1 where the other leg is a small square root. The
  tangent is a quotient of sine and cosine whose relative error stays
  below 10^−100. The distance from the nearest axis is exact before
  multiplication by π.
- A result closer to ½ or 1 than half the smaller spacing is rounded
  from its side alone. This applies to `acos_pi` for |x| < 10^−(p+2), to
  `atan_pi` for |x| ≥ 10^(p+3) and to the polar angle at the same
  separations, so distant exponents are never aligned.

The [generator](../../tools/word_functions.py) uses directed MPFR at
2048 bits with outward decimal bounds, and takes inputs next to zeros,
poles, domain ends and the inverse images of midpoints. The
[tests](../../crates/numkit/tests/word_functions.rs) check exact cases,
signs and diagnostics separately and compare with `Context`.
[Another guide](stable-logs.md#interchange-words) has the commands.

### Normalized sinc on words

The [sinc kernel](../../crates/numkit/src/interchange/transcendental/sinc.rs)
is even. For a finite noninteger x, write |x| = n + f with n integral
and 0 < f < 1. Extract f by integer division before any multiplication
by π. With d = min(f, 1 − f),

```text
sinc_pi(x) = (−1)^n × sinc_pi(d) × d / |x|.
```

At precision p, if the adjusted exponent e satisfies 2e + 4 ≤ −p,
then 0 < 1 − sinc_pi(x) < 2x² < 0.02 × 10^−p. Round from below one.
Otherwise the smallest input exponent is at least −106, so d is exact
on the 150-place grid.

Enclose t = (πd)² and start the series at 1. Multiply each term's
magnitude by t / (2j(2j+1)) for j starting at one. The ratio is below
0.42. Successive partial sums with alternating signs therefore bracket
the limit. Round all operations outward and use the last two partial
sums when the term fits one grid unit or after 64 updates. Scale by
the exact significands of d and |x| and retain their exponent difference
separately. This keeps relative precision near integers. All products
stay below 10^302 and fit in 1,024 bits.

For nonintegral rational x, sin(πx) is nonzero algebraic by the
root-of-unity formula. Dividing by πx gives a transcendental result.
This establishes inexactness independently of the series remainder.
[Tests](../../crates/numkit/tests/word_sinc.rs) compare both encodings
against [directed MPFR and libmpdec](../../tools/word_sinc.py) around
integer zeros, half-integers and the small-argument threshold.

```sh
python3 -B tools/word_sinc.py | diff - crates/numkit/tests/word_sinc.txt
cargo test --locked -p numkit --no-default-features --test word_sinc
```

## Independent checks

The [generator](../../tools/half_turn.py) verifies exact input conversion
to 2048-bit MPFR and rounds the half-turn functions in both directions.
For sinc it encloses sin(π|x|) and π|x| separately, selecting denominator
bounds by the sign of the sine. Both endpoints must agree in libmpdec
for every rounding mode at 1, 7, 34 and 100 digits.
The [tests](../../crates/numkit/tests/half_turn.rs) also cover signed
zeros, poles, extreme exponent differences, narrow contexts and traps.

```sh
python3 -B tools/half_turn.py | diff - crates/numkit/tests/half_turn.txt
cargo test --locked --features apd --test half_turn
```

## Specifying the units of a full turn

The [unit-based functions](../../crates/numkit/src/math/trig/units.rs)
take an unsigned integer `u` giving the units per revolution. For degrees,
use 360. For example, `sin_u(30, 360)` gives 0.5 and `acos_u(0.5, 360)`
gives 60.

- `sin_u`, `cos_u` and `tan_u` evaluate the angle 2πx/u. They first
  reduce x modulo u exactly, then use guarded decimal division to convert
  to half-turns. The implementation recognizes the rational results ±½
  separately, since 1/6 of a half-turn has no finite decimal expansion.
  Zero units and infinite inputs are invalid.
- `asin_u`, `acos_u`, `atan_u` and `atan2_u` return the corresponding
  inverse angle multiplied by u/(2π). They recognize the inverse sine
  and cosine of ±½ before scaling. A zero scale gives signed zero for
  inputs in the domain.

These functions use 32 guard digits and approximate rounding. The forward
conversion adds the significant digits of the exact residue to the
destination precision before adding the guard digits. This leaves a
full result after cancellation near a zero or pole. The inverse conversion
starts at the destination precision. Working contexts must fit
[`Context::MAX_PRECISION`](../../crates/numkit/src/decimal/context.rs) and
coefficient storage. If the guarded precision or workspace cannot be
supplied, the result is a quiet NaN with `INSUFFICIENT_STORAGE`.

The [full-turn tests](../../crates/numkit/tests/trig_units.rs) include directed
[MPFR and libmpdec references](../../tools/trig_units.py) on both sides of a
tangent pole and directed rounding near inverse-function axes at 100,000
digits. Run the full-turn conversion benchmark with
`cargo bench --locked -p numkit --features apd --bench trig_units`.
