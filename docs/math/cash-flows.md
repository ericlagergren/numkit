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
