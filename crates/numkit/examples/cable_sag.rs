//! Find how far a hanging cable sags and prove that the shape is unique.
use numkit::{Dual, Fixed64, Interval, Rounding, d128, dec};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type Bounds = Interval<d128>;

// A cable of length L between level supports a distance S apart follows
// y = a cosh(x/a). With u = S/2a the length condition is sinh(u) = u·L/S.
// The sag is a(cosh(u) − 1).

/// Newton's method with the derivative from a dual number. It gives a good
/// guess without any guarantee.
fn guess(ratio: d128) -> Result<d128> {
    // Start above the root, where the convex function approaches steadily.
    let six = dec!(6 as d128);
    let mut u = (six * (ratio - d128::ONE)).try_sqrt()?;
    for _ in 0..200 {
        let x = Dual::variable(u);
        let f = x.try_sinh()? - Dual::constant(ratio) * x;
        let next = u - f.value / f.derivative;
        if next == u {
            break;
        }
        u = next;
    }
    Ok(u)
}

/// One interval Newton step on [guess − ε, guess + ε]. If the image lies
/// strictly inside, the box holds exactly one root and so does the image.
/// The ratio is an interval too, since L/S may not fit in 34 digits.
fn certify(ratio: Bounds, guess: d128) -> Result<Bounds> {
    let margin = guess * dec!(1e-20 as d128);
    let search = Interval::new(guess - margin, guess + margin)?;
    let center = Bounds::singleton(guess)?;
    let value = center.try_sinh()?.try_sub(ratio.try_mul(center)?)?;
    let slope = search.try_cosh()?.try_sub(ratio)?;
    let image = center.try_sub(value.try_div(slope)?)?;
    if !image.is_interior(&search) {
        return Err("the search box does not certify a root".into());
    }
    Ok(image)
}

/// Enclose the sag for a span and cable length in the same unit.
fn sag(span: d128, length: d128) -> Result<Bounds> {
    if !(span.is_finite() && length.is_finite() && d128::ZERO < span && span < length) {
        return Err("the cable must be longer than a positive span".into());
    }
    let ratio = Bounds::singleton(length)?.try_div(Bounds::singleton(span)?)?;
    let u = certify(ratio, guess(length / span)?)?;
    let two = Bounds::singleton(dec!(2 as d128))?;
    let a = Bounds::singleton(span)?.try_div(two.try_mul(u)?)?;
    let one = Bounds::singleton(d128::ONE)?;
    Ok(a.try_mul(u.try_cosh()?.try_sub(one)?)?)
}

/// Round to micrometers for lengths in meters. Both bounds must agree.
fn report(span: d128, length: d128) -> Result<Fixed64<6>> {
    let rounded = sag(span, length)?.try_round_to(Rounding::HalfEven)?;
    Ok(rounded.ok_or("the bounds straddle a rounding boundary")?)
}

fn main() -> Result<()> {
    let span = dec!(100 as d128);
    println!("cable_m\tsag_m");
    for length in [
        dec!(100.1 as d128),
        dec!(101 as d128),
        dec!(104 as d128),
        dec!(120 as d128),
    ] {
        println!("{length}\t{}", report(span, length)?);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{Bounds, Result, certify, d128, dec, guess, report, sag};

    #[test]
    fn matches_independent_roots() -> Result<()> {
        // References from mpmath at 60 digits.
        for (length, expected) in [
            ("100.1", "1.937169"),
            ("101", "6.145116"),
            ("104", "12.417607"),
            ("120", "29.234380"),
            ("200", "79.638836"),
        ] {
            assert_eq!(
                report(dec!(100 as d128), length.parse()?)?,
                expected.parse()?
            );
        }
        Ok(())
    }

    #[test]
    fn bounds_stay_tight_when_the_ratio_repeats() -> Result<()> {
        // 100/30 has no finite decimal form.
        let bounds = sag(dec!(30 as d128), dec!(100 as d128))?;
        let (lo, hi) = bounds.bounds();
        assert!(lo < hi);
        assert!(hi - lo < dec!(1e-28 as d128));
        Ok(())
    }

    #[test]
    fn a_wrong_guess_is_not_certified() -> Result<()> {
        let ratio = dec!(1.04 as d128);
        let bounds = Bounds::singleton(ratio)?;
        let u = guess(ratio)?;
        assert!(certify(bounds, u)?.contains(u));
        assert!(certify(bounds, u + dec!(1e-10 as d128)).is_err());
        Ok(())
    }

    #[test]
    fn rejects_impossible_cables() {
        let span = dec!(100 as d128);
        for length in [
            dec!(100 as d128),
            dec!(99 as d128),
            d128::INFINITY,
            d128::NAN,
        ] {
            assert!(sag(span, length).is_err());
        }
        assert!(sag(d128::ZERO, span).is_err());
    }
}
