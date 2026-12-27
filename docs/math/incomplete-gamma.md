# Regularized incomplete gamma functions

With `alloc`, [`Context::gamma_p(a, x)` and `Context::gamma_q(a, x)`](../../crates/numkit/src/math/incomplete_gamma.rs)
return the lower and upper regularized incomplete gamma functions.
Their common density is `t^(a−1) exp(−t) / Γ(a)`. P integrates from
zero to x and Q from x to infinity. Each method rounds separately
in the caller's context. The two rounded answers can sum to a value
different from one.

The shape a must be finite and strictly positive. The argument x must
be nonnegative, with either sign of zero accepted. NaNs follow context
propagation rules. Invalid arguments raise `INVALID_OPERATION`.
The exact endpoint pairs are (0, 1) at zero and (1, 0) at +∞.
Both zero and one respect exponent clamping.

## Choosing a tail

Let `L = a ln x − ln Γ(a+1)`. The [gamma recurrence and Stirling correction](../../crates/numkit/src/math/gamma.rs)
provide the log term. Keep the exponent of each exponential separate
through the final multiplication. This allows a tiny tail to remain
available even when the other probability rounds to one.

* For a ≥ 1 and x < a+1, evaluate P directly as `exp(L−x)` times the
  sum starting at one with successive ratios `x/(a+k)` for k ≥ 1.
  The terms are positive and the ratios decrease. After k ≥ 2 the
  remaining tail is bounded by the last term times
  `x/(a+k+1−x)`, less than a million in the supported range.
* For a < 1 and x ≤ 1, integrate the alternating exponential series.
  Put `D = Σ (-1)^(k+1) x^k / (k! (a+k))` for k ≥ 1. Then
  `P = exp(L) (1−a D)`. If L < −1, use this formula directly.
  Otherwise compute `Q = (1−exp(L)) + exp(L) a D`, retaining extra
  places for the leading zeros in a. The alternating terms decrease
  and the next term bounds the omitted series.
* Otherwise compute `Q = exp(L−x) a h` with the continued fraction
  `h = 1 / (b₀ + c₁/(b₁ + c₂/(b₂ + …)))` where `bₖ = x+1−a+2k` and
  `cₖ = k(a−k)`. Ratios of successive numerators and denominators
  keep the convergents in range. A zero numerator terminates the
  fraction. Otherwise three consecutive steps must have the two ratios
  within the working tolerance. This is a convergence heuristic.

If a complement is needed, subtract before rounding. When the direct
tail has adjusted exponent below −(p+8), round a value just below one
so directed modes can still distinguish the side. For tiny x and a ≥ 1,
P is positive and at most x. At an integer shape k up to 64, the integral
lies strictly below `x^k/k!` by a relative amount less than x. Use this
direction when the leading coefficient fits exactly in p+4 digits, or
at k = 1 when x² is below the input quantum.

## Guard digits and resource limits

The methods return guarded approximations. The convergence tests and
guard digits do not establish correct rounding for every input.

* After exact endpoints, the methods require a finite precision
  p ≤ 512, a ≤ 1,000,000 and at most 65,536 terms or continued fraction
  steps per evaluation. If the result cannot be resolved within these
  limits the caller receives quiet NaN with `INSUFFICIENT_STORAGE`.
* Try n = p+40 significant digits, then 2p+80 when a rounding boundary
  remains close. Series and fraction tests use tolerance `10^(−n−8)`.
  Fixed-point work uses n+48 decimal places plus the number of decades
  by which a lies below one, capped at n+24 extra places.
* If a is still smaller, scale it up to an adjusted exponent of −n−24
  and undo that shift in Q. This uses the linear behavior
  `Q(a,x) = a E₁(x) + O(a²)` at fixed x > 0. Even the largest
  magnitude of ln x for a decimal input costs at most 19 digits.
* For x ≥ 10¹⁹, Markov's inequality applied to exp(t/2) gives
  `Q ≤ 2^a exp(−x/2)`, below every supported context's least subnormal.
  The range and rounding rules still determine whether Q becomes zero
  or a positive subnormal. Other finite non-endpoint results also
  report `INEXACT | ROUNDED` with the applicable range conditions.

## Verification

The [generator](../../tools/incomplete_gamma.py) uses exact dyadic
arguments at 2048 bits. It divides directed MPFR enclosures of the
upper incomplete gamma and gamma, then subtracts in the opposite
direction to enclose P. Python's libmpdec checks both ends against the
stored references at 7, 34 and 70 digits in all ten modes.
The [tests](../../crates/numkit/tests/incomplete_gamma.rs) include
transition points, tiny shapes, very small tails, exponent limits,
traps, work limits and clamped endpoints.

```sh
python3 -B tools/incomplete_gamma.py | diff - crates/numkit/tests/incomplete_gamma.txt
cargo test --locked --features alloc --test incomplete_gamma --test gamma
```
