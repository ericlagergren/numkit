# Day counts

[`CivilDate` and `DayCount`](../../crates/finance/src/day_count.rs) are available
in `numkit-finance` with its default features and need only `core`.
A date is a year, month and day in the proleptic Gregorian calendar,
from 0001-01-01 through 9999-12-31. `days` counts from 1970-01-01, which
is day zero. Convert from a date library with either form.

`DayCount::year_fraction(start, end)` returns the time in years as an exact
`Rational64`. Equal dates give zero. If the end precedes the start, exchange
them, apply the rule and negate. The 30/360 rules treat their two dates
differently, so this is part of the definition.

```rust
use numkit::Rational64;
use numkit_finance::{CivilDate, DayCount};

let start = CivilDate::new(2024, 1, 1)?;
let end = CivilDate::new(2024, 7, 1)?;
let fraction = DayCount::Actual365Fixed.year_fraction(start, end)?;
assert_eq!(fraction, Rational64::new(182, 365)?);
# Ok::<(), numkit::ConversionError>(())
```

## Actual days

Count the start date and exclude the end date. Write n for the elapsed days.

| Variant | Year fraction | Definition |
| --- | --- | --- |
| `Actual360` | n / 360 | 2006 ISDA Definitions, section 4.16(e) |
| `Actual365Fixed` | n / 365, also in leap years | Section 4.16(d) |
| `ActualActualIsda` | Days in leap years / 366 + other days / 365 | Section 4.16(b) |
| `ActualActualIcma` | n / (length of the coupon period × periods per year) | ICMA Rule 251 |

The ICMA rule depends on a regular coupon period, supplied with the
variant. Both dates must lie in the closed period. A stub longer than one
period, or one next to a different period, needs notional periods from the
terms of the bond. Generating them depends on its end-of-month convention,
so the caller supplies each period and adds the fractions.

"Actual/actual" alone does not identify a rule. From 1 November 2003 to
1 May 2004 a semiannual ICMA coupon is exactly 1/2, but the ISDA rule gives
61/365 + 121/366. The AFB rule is a third method, which is not provided.

## Months of 30 days

With dates (Y₁, M₁, D₁) and (Y₂, M₂, D₂) in order, adjust the days below and
return (360 (Y₂ − Y₁) + 30 (M₂ − M₁) + (D₂ − D₁)) / 360.

| Variant | Change D₁ to 30 if | Change D₂ to 30 if |
| --- | --- | --- |
| `Thirty360`, bond basis, section 4.16(f) | D₁ is 31 | D₂ is 31 and D₁ was 30 or 31 |
| `Thirty360Us`, SIFMA with the end-of-month rule | D₁ is 31 or the first date ends February | Both dates end February, or D₂ is 31 and D₁ is now 30 |
| `Thirty360E`, Eurobond basis, section 4.16(g) | D₁ is 31 | D₂ is 31 |
| `Thirty360EIsda`, section 4.16(h) | D₁ is 31 or the first date ends February | D₂ is 31, or the second date ends February and is not the termination date |

"Ends February" means 28 February in a common year or 29 February in a
leap year. 28 February in a leap year is an ordinary date.

Published descriptions differ most at the end of February.

- Some sources give the February steps for every "30/360 US" calculation.
  Others apply them only if the security pays at the end of the month.
  Use `Thirty360Us` if that rule applies and `Thirty360` if not.
- `Thirty360` is also the rule in MSRB Rule G-33.
- The 2000 ISDA Definitions used the name 30E/360 for what the 2006 edition
  calls 30E/360 (ISDA).

From 28 February 2023 to 29 February 2024 the bond and Eurobond rules give
361 days. `Thirty360Us` gives 360. `Thirty360EIsda` gives 360, or 359 if the
later date is the termination date.

## Bounds and tests

The ISDA rule divides by at most 365 · 366. Its numerator stays below 2³¹
over all supported dates. An ICMA denominator is below 2³⁰.

[Tests](../../crates/finance/tests/day_count.rs) visit every supported date.
They compare the rules in both directions with
[references](../../crates/finance/tests/day_counts.txt) from Python's
`datetime` and `fractions`, including all pairs of 20 month ends, leap days
and century years. [The generator](../../tools/dated_flows.py) counts days in
each calendar year for the ISDA rule. Regular and short coupons check the ICMA rule.

For published descriptions of the rules and their section numbers, see
[OpenGamma Strata](https://strata.opengamma.io/day_counts/) and the
[30U/360 end-of-month adjustments](https://eclipsesoftware.biz/DayCountConventions.html#x3_01a).
[MSRB Rule G-33](https://www.msrb.org/Rules-and-Interpretations/MSRB-Rules/General/Rule-G-33)
gives the municipal bond adjustments.

```sh
python3 -B tools/dated_flows.py days | diff - crates/finance/tests/day_counts.txt
cargo test --locked -p numkit-finance --test day_count
```
