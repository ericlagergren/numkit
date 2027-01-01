# Decimal tanh-sinh quadrature

Use [`Decimal::tanh_sinh`](../../crates/numkit/src/math/tanh_sinh.rs)
for a finite interval whose integrand is smooth inside but may have
integrable singularities at either endpoint. Reversing the limits
negates the estimate. Equal limits return zero without a callback.

The method estimates quadrature error heuristically. Narrow peaks,
oscillation, internal singularities and slowly decaying tails can all
defeat the stopping tests. Split at known interior trouble spots.
For a certified result on a bounded integrand use
[`integrate_range`](../../crates/numkit/src/adaptive.rs) with a valid
enclosure over each panel.

## Transformation and sampling

For ordered limits a < b, set L = b − a. Apply the trapezoidal rule
with spacing h to the transformed integral on the real line using
x(t) = a + L (1 + tanh(π sinh(t)/2))/2. The midpoint has weight Lπ/4.
For t > 0 set q = exp(−π sinh(t)). Then the two nodes and common weight are

- x(−t) = a + L q/(1 + q)
- x(+t) = b − L q/(1 + q)
- w(t) = L π cosh(t) q/(1 + q)².

Compute each node from its nearest endpoint. For a right singularity
subtract the supplied node from the upper endpoint directly, before
rounding the node to the callback precision. For example, on [0, 1]
the following callback evaluates 1/√(x(1 − x)).

```rust
use numkit::{Decimal, TanhSinhStop};

let r = Decimal::tanh_sinh(
    Decimal::ZERO, Decimal::ONE, 36, &Decimal::new(1, 26), 9, 5000,
    |cx, x| {
        let right = cx.sub(&Decimal::ONE, x);
        let product = cx.mul(x, &right);
        let root = cx.sqrt(&product);
        Ok(cx.div(&Decimal::ONE, &root))
    },
)?;
assert_eq!(r.stop, TanhSinhStop::Converged);
# Ok::<(), numkit::ConversionError>(())
```

Each evaluation gets a fresh context with p significant digits and
nearest-even rounding. The callback is responsible for checking arithmetic
conditions and returning a finite result. The transformation uses p + 12
digits, adding the negated adjusted exponent of q for the final endpoint
addition or subtraction. A node reaching an endpoint stops the calculation
before that callback. Set p between 1 and `Context::MAX_PRECISION - 44`
to leave 12 working digits and 32 elementary-function guard digits.
The endpoint calculation can need additional digits. Arithmetic,
storage and exponent limits also apply.

## Grid and diagnostics

Start with h = 1 and cut off both tails at the first positive integer T
where q < 10⁻⁽²ᵖ⁺⁸⁾. Halve h for each refinement, adding only odd multiples
of the new step. After r complete refinements the sample count is
1 + 2 T · 2ʳ. Two streaming decimal dot products accumulate the computed
weights times the signed and absolute callback values. All earlier
samples remain in these sums. Scale by h only when finishing a grid.

Check `stop` and `estimate` together. A budget stop retains the last
complete estimate, if any. A refinement starts only if the remaining
evaluation budget can cover every new point. The report includes

- `change`, the absolute difference between consecutive estimates before
  final rounding to p digits,
- `tail`, the sum of w(T) times each absolute outer sample, and
- `roundoff`, the weighted absolute sum scaled by h and 10¹⁻ᵖ.

`Tail` signals that the outer contributions exceeded the positive
absolute tolerance. After two consecutive small changes, `Converged`
also requires the roundoff indicator to fit the tolerance. Otherwise
the stop is `Resolution`. The indicators cannot detect all cancellation
or callback errors. The tail samples alone cannot bound the omitted area.

## Analytic checks

Run `cargo test --locked -p numkit --features special --test tanh_sinh -- --nocapture`
to reproduce these [checks](../../crates/numkit/tests/tanh_sinh.rs).
The table gives evaluations and observed absolute error on [0, 1]. A
zero means that the returned decimal agrees exactly with the reference.
For the two-sided singularity the reference is π truncated to 60 places,
computed with Arb at 384 bits.

| Integrand | Integral | p = 20, tolerance 10⁻¹² | p = 36, tolerance 10⁻²⁶ |
| --- | --- | --- | --- |
| x⁴ | 1/5 | 321, 0 | 641, 0 |
| 1/√x | 2 | 161, 0 | 321, 0 |
| 1/√(1 − x) | 2 | 161, 0 | 321, 0 |
| 1/√(x(1 − x)) | π | 161, 3.74 × 10⁻²⁰ | 321, 4.20 × 10⁻³⁶ |
| ln(x) | −1 | 161, 0 | 321, 0 |
