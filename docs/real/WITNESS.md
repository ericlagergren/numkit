# Rounding witnesses

A rounding witness is a small versioned record that lets a reader
verify one rounding decision of `numkit::real` with integer arithmetic
alone, without running numkit or trusting its interval endpoints. The
initial set covers the two fixtures named in [#435] and [#1273]: the
balance `100 × exp(1/20)` and the exact radical tie
`sqrt(2) × sqrt(2) × 249/400 = 249/200`.

## Commands

Produce the records and check them:

```sh
NUMKIT_WITNESS=1 cargo run --locked --features alloc --example witness > witness.txt
python3 tools/witness_check.py \
  --expect '100*exp(1/20)' 2 half-even 10513 \
  --expect 'sqrt(2)*sqrt(2)*249/400' 2 half-even 124 \
  --expect 'sqrt(2)*sqrt(2)*249/400' 2 half-up 125 \
  witness.txt
```

The example prints the same decisions with emission on and off. Emission
adds the record block delimited by `witness-begin` and `witness-end`.
The example uses `refine_with` to obtain the balance enclosure `[104, 107]`
at three working digits, then resumes at 128 digits. `try_round_to` leaves
the first enclosure undecided and certifies 105.13 from the second. The
radical fixture uses one evaluator to check both rounding modes.

Each `--expect` supplies an expression, scale, mode and coefficient
independently of the input file. When expectations are supplied, the
checker requires the set of proved decisions to match them exactly.
Without expectations, it checks each record's arithmetic and format.
`tools/test_witness_check.py` runs both modes, accepts the emitted
records through the standalone checker and rejects every mutation of
them.

## Format, version 1

Records are blank-line-separated `key value` lines. Fractions are
`numerator/denominator` with a positive denominator and a nonnegative
numerator. Supported modes are `half-even` and `half-up`, and the
supported expressions are `100*exp(1/20)` and `sqrt(a)*sqrt(a)*p/q`
with equal radicands.

| Kind | Status | Extra keys |
|---|---|---|
| `series` | `decided` | `result`, `taylor-order`, `partial-sum`, `tail`, `lower`, `upper` |
| `series` | `undecided` | `lower`, `upper` |
| `radical` | `decided` | `result`, `value` |

Every record also carries `version`, `expression`, `kind`, `scale`,
`mode` and `status`.

## What the checker proves

- **Series.** It recomputes the partial sum
  `Σ 100/(20^k k!)` for the stated Taylor order and compares it with
  the record. The tail after that order is bounded by the geometric
  series over the first omitted term, since each later term is at most
  `1/(20*(order+2))` of its predecessor. The recorded tail must be at
  least that bound, and the recorded endpoints must contain the proven
  interval `partial-sum ± tail`. Both endpoints must round to the
  claimed coefficient at the stated scale and mode.
- **Radical.** The nonnegative square root is the unique nonnegative
  solution of `r*r = a`, so `sqrt(a)*sqrt(a)*p/q` is exactly `a*p/q`.
  The checker re-derives that product, requires the recorded value to
  match, and rounds it independently. At the tie `249/200 = 1.245` the
  integer quotient and remainder prove the value lies halfway between
  1.24 and 1.25: half-even selects the even 1.24 and half-up selects
  1.25.
- **Undecided.** The two endpoints must round to different coefficients
  in the stated mode and scale. An undecided record cannot satisfy an
  expected decision.

## Trust assumptions

The checker trusts Python's integer arithmetic, the record format and
the producer's claim that the expression names the fixture under
discussion. It re-derives every bound, value and decision itself. An
`undecided` record certifies only that the stated enclosure cannot
decide the rounding; containment of the true value inside that
enclosure is asserted by the producer. The checker links nothing from
numkit, performs no floating-point computation and adds no dependency
to the library.

[#435]: https://github.com/ericlagergren/numkit/issues/435
[#1273]: https://github.com/ericlagergren/numkit/issues/1273
