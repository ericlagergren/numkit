//! Catch a recurrence that settles on the wrong limit at any fixed precision.
use std::error::Error;

use numkit::{Context, ConversionError, Decimal, Interval, Rational, dec};

type Bounds = Interval<Decimal>;

// Muller's recurrence starts from x₀ = 4 and x₁ = 17/4 and continues with
// xₙ₊₁ = 108 − (815 − 1500/xₙ₋₁)/xₙ. The limit is 5. Any perturbation adds
// a multiple of 100ⁿ, which soon dominates and leads to 100 instead.

fn binary(x: [f64; 2]) -> f64 {
    108.0 - (815.0 - 1500.0 / x[0]) / x[1]
}

fn decimal(x: &[Decimal; 2], cx: &mut Context) -> Decimal {
    let inner = cx.div(&dec!(1500), &x[0]);
    let inner = cx.sub(&dec!(815), &inner);
    let outer = cx.div(&inner, &x[1]);
    cx.sub(&dec!(108), &outer)
}

/// Round every bound outward. Fail once a divisor could be zero.
fn interval(x: &[Bounds; 2], cx: &mut Context) -> Result<Bounds, ConversionError> {
    let inner = Bounds::singleton(dec!(1500))?.div_with(&x[0], cx)?;
    let inner = Bounds::singleton(dec!(815))?.sub_with(&inner, cx)?;
    let outer = inner.div_with(&x[1], cx)?;
    Bounds::singleton(dec!(108))?.sub_with(&outer, cx)
}

fn rational(x: &[Rational; 2]) -> Rational {
    let n = Rational::from_integer;
    n(108) - (n(815) - n(1500) / &x[0]) / &x[1]
}

/// The exact solution, xₙ = (3ⁿ⁺¹ + 5ⁿ⁺¹)/(3ⁿ + 5ⁿ).
fn solution(n: i32) -> Result<Rational, ConversionError> {
    let sum = |k| -> Result<Rational, ConversionError> {
        let three = Rational::from_integer(3).checked_powi(k)?;
        Ok(three + Rational::from_integer(5).checked_powi(k)?)
    };
    Ok(sum(n + 1)? / sum(n)?)
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut cx = Context::new(50)?;
    let mut short = Context::new(6)?;
    let mut f = [4.0, 4.25];
    let mut d = [dec!(4), dec!(4.25)];
    let mut r = [Rational::from_integer(4), Rational::new(17, 4)?];
    let mut bounds: Result<_, ConversionError> =
        Ok([Bounds::singleton(dec!(4))?, Bounds::singleton(dec!(4.25))?]);
    let mut stopped = None;

    println!("n\tf64\t50 digits\tinterval\texact");
    for n in 2..=80 {
        f = [f[1], binary(f)];
        let next = decimal(&d, &mut cx);
        let [_, last] = d;
        d = [last, next];
        let next = rational(&r);
        let [_, last] = r;
        r = [last, next];
        // Rational arithmetic reproduces the closed form at every step.
        assert_eq!(r[1], solution(n)?);

        bounds = bounds.and_then(|x| {
            let next = interval(&x, &mut cx)?;
            let [_, last] = x;
            Ok([last, next])
        });
        let shown = match &bounds {
            Ok([_, x]) => {
                // The bounds hold the true value for as long as they exist.
                let (lo, hi) = x.as_bounds();
                assert!(lo.to_rational()? <= r[1] && r[1] <= hi.to_rational()?);
                x.round_with(&mut short)?.to_string()
            }
            Err(e) => {
                stopped.get_or_insert((n, *e));
                e.to_string()
            }
        };
        if n % 10 == 0 {
            let decimal = short.round(&d[1]);
            let exact = r[1].to_decimal(&mut short);
            println!("{n}\t{:.5}\t{decimal}\t{shown}\t{exact}", f[1]);
        }
    }

    // Both rounded sequences converge with full confidence to 100.
    assert_eq!(f[1], 100.0);
    assert_eq!(short.round(&d[1]), dec!(100));
    assert_eq!(r[1].to_decimal(&mut short), dec!(5));
    // The enclosure reports that it lost the answer instead.
    assert!(matches!(
        stopped,
        Some((_, ConversionError::DivisionByZero))
    ));
    Ok(())
}
