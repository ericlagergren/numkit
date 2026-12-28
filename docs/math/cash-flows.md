# Equally spaced cash flows

With `alloc`, [`Context::npv` and `Decimal::irr`](../../crates/numkit/src/cash_flow.rs)
accept cash flows in time order. Receipts are positive and outlays
negative. The first amount is due immediately. Pass a decimal rate per
period, so 0.005 means half a percent. The caller chooses the period
and handles dates. A zero rate gives the sum of all payments.

For flows c₀ through cₙ at rate r > −1, put q = 1 + r. Then

    NPV = (c₀ qⁿ + c₁ qⁿ⁻¹ + … + cₙ) / qⁿ.

Horner evaluation combines the signed terms exactly before division.
This preserves small changes in the rate and cancellations between large
payments. Only the final division rounds in the caller's context.
Unlike the [loan example](../../crates/numkit/examples/loan.rs), this
calculation assumes no intermediate posting to cents.

A single receipt due now is independent of the rate. Otherwise,
aligning a nonzero rate with one requires at most 100,000 places,
including the ones position. For NPV, the period count times the
reduced digit count of q must also fit 100,000 digits. The final exact
polynomial must fit the library's exact arithmetic limits. On exhaustion
NPV raises `INSUFFICIENT_STORAGE`. An exact context signals invalid
operation for a nonterminating quotient.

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

[Tests](../../crates/numkit/tests/cash_flows.rs) compare NPV against
individually discounted rational terms and check both roots against
the exact factorization −100(q − 1.1)(q − 1.2).

## Fixed-coupon bonds on a coupon date

[`FixedCouponBond`](../../crates/numkit/src/cash_flow/bond.rs) takes the face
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

The `measures` method evaluates them with exact Horner steps. Price is
A/qⁿ, Macaulay duration is B/A, modified duration is B/(Aq) and convexity
is D/(Aq²). Each quotient rounds independently in the supplied context.
Duration uses periods and convexity uses squared periods. These formulas
assume fixed coupons, no embedded options and no irregular first or last
period.

## Settlement between coupon dates

For a regular schedule, supply the fraction f of the current period
already elapsed to
[`settlement_bounds`](../../crates/numkit/src/cash_flow/bond/settlement.rs).
Compute f from the contract's day-count rule. For example, 30 elapsed
days in an actual 182-day coupon period give `Rational::new(30, 182)?`.
Count the next coupon among the remaining payments. On its payment
date, advance the schedule, remove that payment and reset f to zero.
The default assumes the buyer receives the next full coupon. Choose
the entitlement explicitly for ex-coupon settlement. This model covers
regular coupons of a fixed cash amount without stubs.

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
and the clean price to 999.94. The [tests](../../crates/numkit/tests/bond_settlement.rs)
compare the two prices against independent Arb bounds and 90 schedules
with rational discount factors.

Use `yield_from_clean_price` to bracket the periodic yield for a quoted
clean price. Cash amounts are nonnegative, redemption is positive and
every payment time remains strictly positive. Raising the yield therefore
lowers the clean price. The search retains both endpoints whenever
a midpoint price interval straddles or touches the quote without proving
equality. Increase the working precision after an uncertain sign.

## Ex-coupon settlement

Use [`CouponEntitlement`](../../crates/numkit/src/cash_flow/bond/settlement.rs)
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
When only one payment remains, recover the exact principal from the
redemption amount. Apply the same fractional-period growth factor qᶠ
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

The [ex-coupon tests](../../crates/numkit/tests/bond_ex_coupon.rs)
compare with 135 independently discounted rational schedules, check
the clean-price difference, and cover principal-only redemption,
near-complete accrual periods and yield inversion.
