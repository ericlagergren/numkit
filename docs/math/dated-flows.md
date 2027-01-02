# Cash flows on irregular dates

Enable the `apd` feature of `numkit-finance` for
[`xnpv` and `xirr`](../../crates/finance/src/cash_flow/dated.rs), the dated
forms of [`npv` and `irr`](cash-flows.md). Import `ContextFinance` for
`cx.xnpv(...)` and `DecimalFinance` for `Decimal::xirr(...)`.
Pass date and amount pairs and an explicit [day count](day-counts.md).
The rate r > −1 is an effective annual rate, and

    NPV = c₀ + c₁ / (1 + r)^t₁ + … + cₙ / (1 + r)^tₙ,

where tᵢ is the exact year fraction from the first entry's date to date i.
The first entry sets the valuation date. The others can be in any order.
A payment before the first date has a negative time and grows to it.
Spreadsheet functions that use actual/365 correspond to `Actual365Fixed`.

Supply finite payments and a nonempty schedule whose dates are valid
under the day-count convention. Invalid inputs signal `INVALID_OPERATION`
and NaNs propagate. The exact growth factor 1 + r needs enough storage
to align the rate with one. If tᵢ = i for each entry starting at zero,
both `xnpv` and `npv` compute the same quotient. For skipped years, insert
zero payments in the periodic schedule before calling `npv`. A zero rate,
or payments all at time zero, give the undiscounted sum.

```rust
use numkit::{Context, Decimal};
use numkit_finance::{CivilDate, ContextFinance, DayCount};

let flows = [
    (CivilDate::new(2024, 1, 15)?, Decimal::from(-100)),
    (CivilDate::new(2024, 7, 15)?, Decimal::from(55)),
    (CivilDate::new(2025, 1, 15)?, Decimal::from(55)),
];
let mut cx = Context::new(8)?;
let pv = cx.xnpv(&Decimal::new(8, 2), &flows, DayCount::Thirty360);
assert_eq!(pv.to_string(), "3.8497006");
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Which sums are rational

Correct rounding needs to know when the sum is exact or on a midpoint.
Put q = 1 + r and write every time as kᵢ/D with a common denominator D.
Let e be the largest divisor of D such that q = sᵉ for a rational s, and
let m = D/e. Then q^(−kᵢ/D) = s^(−kᵢ/m).

The base s > 0 is not a pth power for any prime p dividing m. Otherwise
pe would also divide D and q would be a power of degree pe. Therefore
xᵐ − s is irreducible over the rationals, and the powers s^(−j/m) for
0 ≤ j < m are linearly independent. Group the payments by j = kᵢ mod m.
Each group is a rational multiple of s^(−j/m), so

- the sum is rational exactly when every group with j ≠ 0 cancels, and
- its value is then the group with j = 0.

q is a terminating decimal, so any rational root also terminates. Exact
root tests for the primes dividing D find s. Horner evaluation in powers of s
decides each group exactly. A rational sum needs one division in the
destination context. An exact context rejects an irrational sum, and allows
exact powers up to allocator and exponent limits.

## Rounding an irrational sum

Enclose q^(−t) = exp(−t ln q) using the directed bounds of
[`ln_certified`](certified-log.md) and [`exp_certified`](certified-exp.md).
Near q = 1 with small exponents, split off the undiscounted sum and enclose
`expm1(−t ln(1 + r))` with `ln_1p_certified` and `exp_m1_certified` to avoid
cancellation against the constant term. Multiply and add outwards. Round both
ends of the enclosure in copies of the destination context. Accept a result if
they agree on it and on the flags, including inexactness, and the result lies
outside the enclosure. Rounding is monotone, so the enclosed sum rounds to the
same result. The last condition proves that it is inexact.

Otherwise double the working precision, starting at the destination
precision plus 20 digits, capped by `Context::MAX_PRECISION` and allocator
capacity. An irrational sum is never exact or a midpoint, so refinement
decides once precision suffices. The initial exact test in a rounded
context gets at least 100,000 working digits, scaled by the destination
precision and the width of q. If it exhausts that budget, retry it with
a growing budget so exact values and midpoints still resolve. Unresolved
resource exhaustion returns a quiet NaN with `INSUFFICIENT_STORAGE`.
A successful result is correctly rounded once in the caller's rounding mode.

## Finding a return

`xirr` bisects a bracket of rates as `irr` does. For whole-year times it
first tries the exact numerator. For fractional times it first tries a
32-digit enclosure, then checks for a rational sum if the sign is
undecided. A logarithm that exhausts its precision budget cannot rule
out an exact root.
`RootStop::Exact` therefore certifies a return. Otherwise refine the
enclosure up to `Context::MAX_PRECISION` and allocator capacity, retrying
the exact test with a growing budget if it exceeded its initial soft
budget. If the sign remains unknown, stop with `RootStop::UncertainSign`
and keep the last valid bracket. An unknown sign at an endpoint returns
`ConversionError::Inexact`.

Several sign changes in the payments can give several returns. As with
`irr`, use separate brackets. A bracket does not prove that a return is
unique, and matching signs do not prove that there is none.

Each evaluation takes one logarithm and one exponential per distinct time,
at each end. Bisection adds about one digit to the growth factor per step.

## Tests

[Tests](../../crates/finance/tests/dated_flows.rs) compare every rounding
mode at 1, 7, 34 and 70 digits with
[mpmath references](../../crates/finance/tests/dated_flows.txt) computed at 400
digits. They cover rates near −1, leap days, unsorted schedules, spans of
9998 years and brackets around two returns. Whole-year schedules must match
`npv` and `irr`, including flags. Other cases check perfect powers,
midpoints, irrational terms that cancel, refinement beyond 10,000 digits
and exact powers beyond 100,000 digits.

```sh
python3 -B tools/dated_flows.py flows | diff - crates/finance/tests/dated_flows.txt
cargo test --locked -p numkit-finance --features apd --test dated_flows
```
