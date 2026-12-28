//! Reference integrals from alternating rational partial sums.

#[path = "../../examples/taylor_gaussian/panels.rs"]
mod panels;

use numkit::{Context, ConversionError, Decimal, Rational};

// Sum through k = n inclusive. The ratio between successive factorial
// coefficients is −1/k. Integrating x^(2k) on [0,1] contributes 1/(2k+1).
fn partial(n: i128) -> Result<Rational, ConversionError> {
    let mut coefficient = Rational::ONE;
    let mut sum = Rational::ONE;
    for k in 1..=n {
        coefficient = (-coefficient).checked_div(&Rational::from_integer(k))?;
        sum += coefficient.checked_div(&Rational::from_integer(2 * k + 1))?;
    }
    Ok(sum)
}

#[test]
fn gaussian_integral_and_width_comparison() -> Result<(), Box<dyn std::error::Error>> {
    // Odd partial sums bound the integral below and even ones above.
    let lower = partial(49)?;
    let upper = partial(48)?;
    assert!(lower < upper);

    let bounds = panels::integrate()?;
    for enclosure in [&bounds.global, &bounds.restricted, &bounds.local] {
        let (a, b) = enclosure.as_bounds();
        assert!(a.to_rational()? <= lower && b.to_rational()? >= upper);
    }
    let (lo, hi) = bounds.local.as_bounds();
    let (a, b) = bounds.reverse.as_bounds();
    assert_eq!(a, &-hi);
    assert_eq!(b, &-lo);

    let mut cx = Context::new(panels::PRECISION)?;
    for enclosure in [&bounds.global, &bounds.restricted] {
        let width = enclosure.width_with(&mut cx)?;
        assert!(width > Decimal::new(1, 11) && width < Decimal::new(1, 10));
    }
    let width = bounds.local.width_with(&mut cx)?;
    assert!(width > Decimal::ZERO && width < Decimal::new(1, 24));
    Ok(())
}
