# Signed real gamma on measured inputs

[`RealSet::gamma_real_at(p)`](../../crates/numkit/src/real/sets/digamma/signed.rs) encloses
Γ(x) for 1 through 80 significant digits on measurements with x ≥ −64.
The poles at zero and negative integers are excluded. The existing
[`gamma_at(p)`](COMPLETE_GAMMA.md) retains its positive-axis semantics.

| Input | Result |
| --- | --- |
| Empty | `Empty` |
| Singleton pole | `Undefined` |
| No poles | `Defined` with finite directed bounds |
| Pole and valid points of only one sign of Γ | `Partial` with one ray |
| Positive and negative values of Γ | `Partial` with two disjoint rays |

For example [−1, 0] gives an upper bound of −3.5446 at five digits,
with no lower bound. The interval [−1.1, −0.9] covers two branches
and gives (−∞, −10.57056] ∪ [9.714806, ∞) at seven digits.

## Finite values on negative strips

On the strip (−n, 1−n) for 1 ≤ n ≤ 64, the sign of Γ is (−1)ⁿ.
Choose k nearest to −x and form the displacement t = x + k
before rounding x. Then |t| ≤ 1/2. Repeated use of the gamma
recurrence gives

```text
|Γ(x)| = Γ(1+t) / ( |t| ∏_{j=1..k} (j−t) ).
```

Only |t| can approach zero. The numerator uses the positive-axis
method on the outward bounds for 1+t, in [1/2, 3/2]. Work at p+16
significant digits. Restore the sign of the strip and round outward.

## Minimum magnitude

The logarithm of |Γ| has derivative [ψ](DIGAMMA.md). This derivative
increases from −∞ to +∞ on each open negative strip, so its single
zero s locates the minimum magnitude. For each n the
[table](../../crates/numkit/src/real/sets/digamma/gamma_roots.txt) records a left endpoint L.
The unit test verifies ψ(L) < 0 < ψ(R) for R = L + h with h = 10⁻⁵⁰.
It checks the exact width and the inequalities −n + 0.1 ≤ L and
R ≤ 1−n − 0.1.

Throughout this bracket, ψ′(x) = Σ_{j≥0} (x+j)⁻², by shifting the
positive-axis sum back across finitely many terms. The nearest term
is at most 100. The remaining distances on either side of the
nearest integer are at least i−1/2 for i ≥ 1. Integral comparison
gives Σ_{i≥1} (i−1/2)⁻² ≤ 4 + 2 = 6. Thus ψ′ ≤ 112 < 128,
and |ψ| ≤ 128h. Integrating from L to s and using exp(−v) ≥ 1−v
for v ≥ 0 gives

```text
|Γ(s)| ≥ |Γ(L)| (1 − 128h²).
```

For a closed segment in the strip, the maximum magnitude occurs
at an endpoint. Take the hull of the endpoint values and, if the
segment intersects [L, R], include the lower magnitude bound above.

## Rays and multiple poles

Clip the measurement to each open strip. A segment approaching a
pole has unbounded magnitude. For a segment wholly to the left of
[L, R] the magnitude decreases, so the right endpoint supplies its
lower bound. For a segment wholly to the right the left endpoint
supplies it. These are finite endpoints even for the outermost
partial strips. If the segment meets the bracket use the stationary
bound. A lower magnitude bound m gives an upper bound −m for an odd
strip and a lower bound m for an even strip. Combine rays of the
same sign by keeping the smaller magnitude bound.

Visit intersected negative strips from left to right. Starting
with the fourth, the strip two places to the left is an interior
strip completely covered by the measurement. Every x on the later
strip has a witness x−2 on the earlier strip of the same sign, with

```text
|Γ(x−2)| = |Γ(x)| / ((1−x)(2−x)) < |Γ(x)|.
```

That earlier ray already contains Γ(x). Applying this argument
repeatedly proves that the first three negative strips suffice.
The positive half-axis is handled separately, including its own
minimum if present.

## Work limits and evidence

Use the original endpoints for intervals and singleton balls.
For other balls, project outward starting at p+32 digits. Check
projected endpoint poles against exact membership of the ball and
retry near an integer with up to 8192 digits. A spurious pole at
the cap gives `RealError::Unresolved`. Inputs below −64, unsupported
precision, a lost nonzero denominator, unrepresentable results or
failed certification give `RealError::Limit`. The bounds can widen.

The [Arb generator](../../tools/gamma_strips.py) uses integer
bisection on a decimal grid for every ψ zero. It separately brackets
each zero at 108 places and evaluates Γ over that bracket for the
[integration tests](../../crates/numkit/tests/real/gamma_strips.rs). These tests also check
MPFR points, signed rays on partial strips, pole offsets of 10⁻⁵⁰⁰⁰
and failure to resolve projected contact. From the root with
python-flint 0.9 installed, run

```sh
python3 tools/gamma_strips.py --roots | diff -u crates/numkit/src/real/sets/digamma/gamma_roots.txt -
python3 tools/gamma_strips.py | diff -u crates/numkit/tests/real/gamma_strips.txt -
cargo test --locked -p numkit --features real --lib stationary_bracket
cargo test --locked -p numkit --features real,solve --test real -- gamma_strips:: complete_gamma:: digamma::
```
