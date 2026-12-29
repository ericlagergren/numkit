//! Binary64 examples from ITF1788 and related decimal split and signed-zero cases.
//! See docs/interval-trig.md for sources and regeneration.
#![cfg(test)]
#![cfg(feature = "alloc")]

use core::f64::consts::{FRAC_PI_2, PI};

use numkit::{
    Context, ConversionError, Decimal as D, Decoration,
    Decoration::{Com, Dac, Def, Trv},
    ExtendedInterval, Rounding,
};

type E = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;
type Point = (&'static str, f64);

fn interval(lo: f64, hi: f64) -> E {
    E::new(Some(D::from(lo)), Some(D::from(hi)))
}

// A projection alone could hide an inward error at decimal precision.
fn check_edge(value: &D, point: Point, direction: Rounding) -> Test {
    for line in include_str!("interval_decimal_conformance.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, x, lo, down, hi, up] = [(); 6].map(|_| fields.next().unwrap_or_default());
        if op != point.0 || x.parse::<f64>()?.to_bits() != point.1.to_bits() {
            continue;
        }
        let projected = match direction {
            Rounding::Floor => {
                assert!(value <= &lo.parse::<D>()?, "{value} {line}");
                down
            }
            Rounding::Ceiling => {
                assert!(value >= &hi.parse::<D>()?, "{value} {line}");
                up
            }
            _ => unreachable!(),
        };
        let actual = value.to_f64_round(direction).0;
        assert_eq!(
            actual.to_bits(),
            projected.parse::<f64>()?.to_bits(),
            "{line}"
        );
        return Ok(());
    }
    Err(format!("missing MPFR point {point:?}").into())
}

fn check(image: &E, decoration: Decoration, lower: Point, upper: Point) -> Test {
    assert_eq!(image.decoration(), decoration);
    let (Some(lo), Some(hi)) = image.as_bounds().ok_or(ConversionError::Invalid)? else {
        return Err("expected a bounded image".into());
    };
    check_edge(lo, lower, Rounding::Floor)?;
    check_edge(hi, upper, Rounding::Ceiling)
}

#[test]
fn tangent_at_neighbors_of_a_pole_and_a_zero() -> Test {
    let mut cx = Context::new(50)?;
    for (x, dec) in [
        (FRAC_PI_2, Com),
        (FRAC_PI_2.next_up(), Def),
        (PI, Trv),
        (PI.next_up(), Com),
    ] {
        let input = interval(x, x).weaken(dec);
        let image = input.tan_with(&mut cx)?;
        check(&image, dec, ("tan", x), ("tan", x))?;
        assert_eq!(input.tan_split_with(&mut cx)?, (image, None));
    }
    Ok(())
}

#[test]
fn entire_tangent_hulls_with_and_without_a_gap() -> Test {
    let mut cx = Context::new(50)?;
    let entire = E::entire().weaken(Trv);
    let eps = f64::EPSILON;
    for (a, b, dec) in [
        (FRAC_PI_2, FRAC_PI_2.next_up(), Dac),
        (2.0 * eps, PI.next_up(), Com),
    ] {
        let x = interval(a, b).weaken(dec);
        assert_eq!(x.tan_with(&mut cx)?, entire);
        let (left, right) = x.tan_split_with(&mut cx)?;
        let right = right.ok_or(ConversionError::Invalid)?;
        assert_eq!((left.decoration(), right.decoration()), (Trv, Trv));
        let (None, Some(u)) = left.as_bounds().ok_or(ConversionError::Invalid)? else {
            return Err("expected a left ray".into());
        };
        let (Some(l), None) = right.as_bounds().ok_or(ConversionError::Invalid)? else {
            return Err("expected a right ray".into());
        };
        assert!(u < l);
        check_edge(u, ("tan", b), Rounding::Ceiling)?;
        check_edge(l, ("tan", a), Rounding::Floor)?;
    }

    // The first interval spans more than a period. The second crosses two poles.
    for x in [
        interval(eps, PI.next_up()).weaken(Def),
        interval(-FRAC_PI_2.next_up(), FRAC_PI_2.next_up()).weaken(Dac),
    ] {
        assert_eq!(x.tan_with(&mut cx)?, entire);
        assert_eq!(x.tan_split_with(&mut cx)?, (entire.clone(), None));
    }
    Ok(())
}

#[test]
fn extrema_between_adjacent_binary64_points() -> Test {
    let mut cx = Context::new(50)?;
    let (a, b) = (FRAC_PI_2, FRAC_PI_2.next_up());
    for x in [a, b] {
        let s = interval(x, x).sin_with(&mut cx)?;
        check(&s, Com, ("sin", x), ("sin", x))?;
        assert!(
            s.as_bounds()
                .is_some_and(|(_, hi)| hi.is_some_and(|v| v < &D::ONE))
        );
    }
    let (s, c) = interval(a, b).sin_cos_with(&mut cx)?;
    assert_eq!(s.decoration(), Com);
    let (lo, hi) = s.into_bounds().ok_or(ConversionError::Invalid)?;
    assert_eq!(hi, Some(D::ONE));
    check_edge(
        &lo.ok_or(ConversionError::Invalid)?,
        ("sin", b),
        Rounding::Floor,
    )?;
    check(&c, Com, ("cos", b), ("cos", a))?;

    let (a, b) = (PI, PI.next_up());
    for x in [a, b] {
        let c = interval(x, x).cos_with(&mut cx)?;
        check(&c, Com, ("cos", x), ("cos", x))?;
        assert!(
            c.as_bounds()
                .is_some_and(|(lo, _)| lo.is_some_and(|v| v > &-D::ONE))
        );
    }
    let (s, c) = interval(a, b).sin_cos_with(&mut cx)?;
    check(&s, Com, ("sin", b), ("sin", a))?;
    assert_eq!(c.decoration(), Com);
    let (lo, hi) = c.into_bounds().ok_or(ConversionError::Invalid)?;
    assert_eq!(lo, Some(-D::ONE));
    check_edge(
        &hi.ok_or(ConversionError::Invalid)?,
        ("cos", b),
        Rounding::Ceiling,
    )
}

#[test]
fn atan2_signed_contact_at_the_smallest_normal_magnitude() -> Test {
    let mut cx = Context::new(50)?;
    let t = f64::MIN_POSITIVE;
    let x = interval(-t, -t);
    let lower = ("atan2/-1", -0.0);
    let upper = ("atan2/-1", 0.0);
    for y in [interval(-t, 0.0), interval(-t, t)] {
        check(&y.atan2_with(&x, &mut cx)?, Def, lower, upper)?;
        check(
            &y.atan2_with(&interval(-t, 0.0), &mut cx)?,
            Trv,
            lower,
            upper,
        )?;
    }
    // In numkit a negative zero endpoint selects the lower lip of the cut.
    let below = interval(-t, -0.0).atan2_with(&x, &mut cx)?;
    check(&below, Dac, lower, ("atan2/-1", -1.0))?;
    let above = interval(0.0, t).atan2_with(&x, &mut cx)?;
    check(&above, Dac, ("atan2/-1", 1.0), upper)
}

#[test]
fn inverse_domains_one_binary64_step_inside_and_outside() -> Test {
    let mut cx = Context::new(50)?;
    let inside = 1.0_f64.next_down();
    let outside = 1.0_f64.next_up();
    for (r, edge, dec) in [(inside, inside, Com), (1.0, 1.0, Com), (outside, 1.0, Trv)] {
        let x = interval(-r, r);
        check(&x.asin_with(&mut cx)?, dec, ("asin", -edge), ("asin", edge))?;
        check(&x.acos_with(&mut cx)?, dec, ("acos", edge), ("acos", -edge))?;
    }
    for x in [
        E::new(None, Some(D::from(-outside))),
        E::new(Some(D::from(outside)), None),
    ] {
        assert_eq!(x.asin_with(&mut cx)?, E::empty());
        assert_eq!(x.acos_with(&mut cx)?, E::empty());
    }
    Ok(())
}
