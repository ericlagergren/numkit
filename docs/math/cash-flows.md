# Equally spaced cash flows

Enable the `apd` feature of `numkit-finance` for
[`npv` and `irr`](../../crates/finance/src/cash_flow.rs) and the bond APIs
below. Import `numkit_finance::ContextFinance` for `cx.npv(...)` and
`numkit_finance::DecimalFinance` for `Decimal::irr(...)`.

Supply cash flows in time order. Receipts are positive and outlays
negative. The first amount is due immediately. Pass a decimal rate per
period, so 0.005 means half a percent. For payments on calendar dates,
use [dated flows](dated-flows.md). A zero rate gives the sum of all payments.

For flows c₀ through cₙ at rate r > −1, put q = 1 + r. Then

    NPV = (c₀ qⁿ + c₁ qⁿ⁻¹ + … + cₙ) / qⁿ.

A single receipt due now is independent of the rate. When exact
alignment and the denominator power fit the working budget, Horner
evaluation combines the signed terms exactly, then divides once in
the caller's context. This preserves small changes in the rate and
cancellations between large payments.

For a rounded context, larger alignments or period counts fall back to
outward-rounded reverse Horner evaluation in `1 / (1 + rate)`. The solver
increases working precision and retries exact evaluation as the budget
grows, until rounding and flags are decided. Runs of zero payments use
binary powering. The valuation assumes cash flows are posted at the
provided amounts. Use the [loan example](../../crates/numkit/examples/loan.rs)
for a schedule with intermediate amounts posted to cents.

At a nonzero rate, the exact path takes the denominator exponent from
the period count as a `u32`. An exact context requires the exact
denominator power and signals
`INVALID_OPERATION` for a nonterminating quotient. Exhausting working
precision, storage or exponent capacity raises `INSUFFICIENT_STORAGE`.

## Finding a return

Since qⁿ is positive, the numerator has the same sign as NPV.
`Decimal::irr` brackets a zero of the numerator in q, then subtracts
one from both endpoints exactly. The input and output brackets are
rates. A budget of zero still checks both endpoints. Inspect
`RootBracket::stop` to distinguish an exact answer from a bracket.

For example, [−100, 230, −132] has returns of 10% and 20%.
Use brackets [0, 0.15] and [0.15, 0.30] to find them separately.
The combined bracket [0, 0.30] has matching endpoint signs and is
rejected. A sign search can also miss even-multiplicity roots. Supply
at least two finite flows with at least one nonzero entry. Unrepresentable
exact intermediates return a range error.

[Tests](../../crates/finance/tests/cash_flows.rs) compare NPV against
individually discounted rational terms, check both roots against the
exact factorization −100(q − 1.1)(q − 1.2), and exercise fallback on
widely separated exponents and exact midpoints after long runs of zeros.

```rust
use numkit::{Context, Decimal, RootStop};
use numkit_finance::{irr, npv};

let flows = [-100, 110].map(Decimal::from);
let mut cx = Context::new(8)?;
let rate = Decimal::new(1, 1);
assert_eq!(npv(&mut cx, &rate, &flows), Decimal::ZERO);
let root = irr(&flows, Decimal::ZERO, Decimal::new(2, 1), 10)?;
assert_eq!(root.stop, RootStop::Exact);
assert_eq!(root.lower, rate);
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Fixed-coupon bonds on a coupon date

[`FixedCouponBond`](../../crates/finance/src/cash_flow/bond.rs) takes the face
amount, cash coupon per period and remaining period count. The next payment
is one full period away. Settlement is immediately after the previous
coupon, so accrued interest is zero and clean and dirty prices agree.
A zero coupon is valid. The price and yield use the same periodic units.

For example, a face amount of 1,000 at a 6% annual coupon paid semiannually
has a cash coupon of 30. With five years remaining, use 10 periods. An
effective yield of 3% per half-year gives a price of 1,000. A lower yield
raises the price. To recover a periodic yield from a positive quoted
price, pass a bracket above −1 to `yield_to_maturity`. The price is
strictly decreasing because redemption is positive and every other
payment is nonnegative. Check the bracket width and stopping reason.

Let q = 1 + yield and Cₜ be the cash due in period t, including principal
in period n. The three sums below have a common denominator qⁿ.

    A = Σ Cₜ qⁿ⁻ᵗ
    B = Σ t Cₜ qⁿ⁻ᵗ
    D = Σ t(t + 1) Cₜ qⁿ⁻ᵗ

The `measures` method evaluates them in `O(log n)` block-doubling steps
when they fit the direct exact budget (or in an exact context), and
otherwise refines outward-rounded discount-factor block sums until each
quotient's rounding and flags are decided. Price is A/qⁿ, Macaulay
duration is B/A, modified duration is B/(Aq) and convexity is D/(Aq²).
Each quotient rounds independently in the supplied context.
Duration uses periods and convexity uses squared periods. These formulas
assume fixed coupons, no embedded options and no irregular first or last
period.

## Settlement between coupon dates

For a regular schedule, supply the fraction f of the current period
already elapsed to
[`settlement_bounds`](../../crates/finance/src/cash_flow/bond/settlement.rs).
Compute f from the contract's day-count rule. For example, 30 elapsed
days in an actual 182-day coupon period give `Rational::new(30, 182)?`.
Count the next coupon among the remaining payments. On its payment
date, advance the schedule, remove that payment and reset f to zero.
The default assumes the buyer receives the next full coupon. Choose
the entitlement explicitly for ex-coupon settlement. For a single
irregular first period, use the first-coupon methods below.

Every future payment moves from time t to t − f. Thus the dirty price
is the coupon-date price multiplied by qᶠ, where q is one plus the
periodic yield. Linear accrued interest is f times the cash coupon.
The clean price subtracts accrued interest from the dirty price.
The three results are outward-rounded intervals. Increase the precision
when their endpoints disagree after rounding to the desired currency
scale. Round each result independently if the contract calls for it.
Subtracting rounded amounts can give a different answer.

For the five-year example above at 3% per period and f = 30/182,
the dirty price rounds half-even to 1,004.88, accrued interest to 4.95
and the clean price to 999.94. The [tests](../../crates/finance/tests/bond_settlement.rs)
compare the two prices against independent Arb bounds and 90 schedules
with rational discount factors.

Use `yield_from_clean_price` to bracket the periodic yield for a quoted
clean price. Cash amounts are nonnegative, redemption is positive and
every payment time remains strictly positive. Raising the yield therefore
lowers the clean price. The search retains both endpoints whenever
a midpoint price interval straddles or touches the quote without proving
equality. Increase the working precision after an uncertain sign.

## Ex-coupon settlement

Use [`CouponEntitlement`](../../crates/finance/src/cash_flow/bond/settlement.rs)
with `settlement_bounds_with` and `yield_from_clean_price_with`. Choose
the convention from the contract. Both methods accept the same elapsed
fraction f in [0, 1). Keep the schedule length unchanged when the seller
retains the next coupon. The methods do not infer an entitlement date.

| Convention | Next coupon C | Signed accrued interest |
| --- | --- | --- |
| `Cum` | Buyer receives C | C f |
| `Ex` | Seller retains C | C(f − 1) |

All later coupons and the principal go to the buyer. The ex-coupon
calculation removes the next coupon before discounting any cash flow.
When only one payment remains, only the face principal is retained. Apply the same fractional-period growth factor qᶠ
as in the cum-coupon calculation. Compute f − 1 as an exact rational
before enclosing it. At f = 0 the explicit ex-coupon convention gives
accrual −C. A zero cash coupon makes the two conventions identical.

As a check, the difference in clean prices is C(1 − q^(f−1)). At
zero yield both conventions have the same clean price. For example,
with principal 100, coupon 3, one payment left, elapsed fraction 1/2
and yield 21%, the ex-coupon dirty price is 1000/11. Subtracting
accrual −3/2 gives a clean price of 2033/22.

For a clean-price yield search, pass the same entitlement and an
inclusive range of periodic rates. Every finite yield above −1 gives
a positive dirty price. An ex-coupon clean quote must therefore be
strictly above C(1−f). Bisection uses the same endpoint checks and
uncertain-sign behavior as `yield_from_clean_price`. The original
settlement and yield methods always select `Cum`.

The [ex-coupon tests](../../crates/finance/tests/bond_ex_coupon.rs)
compare with 135 independently discounted rational schedules, check
the clean-price difference, and cover principal-only redemption,
near-complete accrual periods and yield inversion.

## Short and long first coupons

[`FirstCouponPeriod`](../../crates/finance/src/cash_flow/bond/settlement/first.rs)
describes the current period when its length differs from a regular
coupon period. The caller supplies three values.

- L is the total length in regular periods, with 0 < L ≤ 2.
- f is the fraction of that first period already elapsed, with 0 ≤ f < 1.
- `CouponEntitlement` assigns the first coupon to the buyer or seller.

The bond's period count includes the upcoming payment exactly once.
The first coupon is a single cash payment of C·L, prorated linearly
from the regular amount C. A long period does not insert a payment
at an intermediate date. Later coupons are C at one-period intervals.
Principal stays at the last payment even when it is also the first.
The model does not generate dates, infer a day-count convention, or
prorate additional coupons.

Call `first_coupon_bounds` with the effective yield per regular period.
There are T = L(1−f) periods until the first payment. Value the remaining
schedule at that payment date with any principal due then included.
Add C·L there for cum-coupon settlement only. Dividing by qᵀ gives
the dirty price. Subtract signed accrual C·L·f for `Cum` or −C·T for
`Ex` to obtain the clean price.

For example, with one payment left, principal 121, coupon 6, a half-length
period just beginning and ex-coupon settlement, the first coupon of 3
goes to the seller. At 21% per regular period the dirty price is
121/√1.21 = 110, the accrual is −3 and the clean price is 113.
Recover the periodic yield from a bracket with
`yield_from_first_coupon_clean_price`. A very short remaining time can
make endpoint signs difficult to distinguish. An ambiguous endpoint
returns `Inexact`. Retry at higher precision or with a wider bracket.

Reduced input fractions are formed directly before decimal conversion
with no fixed bit cap on their numerators or denominators.
Pricing and yield search with L = 1 delegate to the regular settlement
methods after validation. The [tests](../../crates/finance/tests/bond_first_coupon.rs)
include 360 directly discounted rational schedules, exact yield
recovery and boundary cases for the elapsed fraction and yield.

## Irregular final coupon

Use [`schedule_bounds` and `yield_from_schedule_clean_price`](../../crates/finance/src/cash_flow/bond/settlement/first/schedule.rs)
with a `FirstCouponPeriod` and the final period length H in regular
periods. Both ends may be irregular. H must be in (0, 2] with no fixed
bit cap on its reduced components. A final length of one selects
the regular final payment when at least two dates remain.

**With only one date left the two lengths must match.** That date
pays principal plus at most one coupon. The elapsed fraction refers
to this last period and the entitlement selects who receives that
single coupon. The calculation uses `first_coupon_bounds` directly.

With N ≥ 2 dates, let T = L(1−f) be the time until the first payment.
The current period determines signed accrual and entitlement to the
upcoming coupon. Every intermediate payment is a full cash coupon C.
The final date pays principal F plus one coupon C·H. From the first
payment date, the value of all later payments is

```text
Σ(k = 1..N−2) C / q^k + (F + C·H) / (q^(N−2) q^H).
```

The sum is empty for N = 2. Compute the NPV of the regular intermediate
coupons and enclose the two terminal discount factors separately.
Add the upcoming coupon C·L for `Cum` only, then divide by qᵀ. This
gives the dirty price. Subtract the signed accrual from the current
period to obtain the clean price. The final period length never changes
the current accrual when at least two dates remain.

For example, take two half-length periods, f = 0, principal 118,
regular coupon 6 and ex-coupon settlement. The upcoming coupon
of 3 stays with the seller. The buyer receives 121 one regular period
from now. At a 21% yield the dirty price is 100, accrual is −3 and
the clean price is 103. The [schedule tests](../../crates/finance/tests/bond_schedule.rs)
check this yield and 432 directly discounted rational schedules.
