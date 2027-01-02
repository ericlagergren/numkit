//! Adaptive Simpson and Boole enclosures with exact and independent Arb witnesses.
#![cfg(feature = "solve")]

use numkit::{Context, ConversionError as Error, Decimal as D, IntegralStop, Interval, Rational};

type Bounds = Interval<D>;
type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(n: i32) -> core::result::Result<Bounds, Error> {
    Bounds::singleton(D::from(n))
}

fn reference(name: &str) -> Result<Bounds> {
    for line in include_str!("verified_integral.txt").lines() {
        let mut fields = line.split_whitespace();
        if fields.next() == Some(name) {
            return Ok(Bounds::new(
                fields.next().ok_or("lower")?.parse()?,
                fields.next().ok_or("upper")?.parse()?,
            )?);
        }
    }
    Err(name.to_string().into())
}

#[test]
fn polynomial_cancellation_and_orientation() -> Result {
    // The odd term cancels across 200 digits. The signed fourth
    // derivative correction then recovers the exact quartic integral.
    for sign in [-1, 1] {
        for direction in [-1, 1] {
            let r = D::integrate_simpson(
                D::from(-direction),
                D::from(direction),
                2,
                &D::ZERO,
                0,
                |cx, x| {
                    assert_eq!(cx.precision(), 2);
                    assert!(x.is_singleton());
                    *cx = Context::UNLIMITED;
                    let square = x.square_with(cx)?;
                    let cubic = square
                        .mul_with(x, cx)?
                        .mul_with(&Bounds::singleton(D::new(1, -200))?, cx)?;
                    square
                        .square_with(cx)?
                        .mul_with(&point(sign)?, cx)?
                        .add_with(&cubic, cx)?
                        .add_with(&point(2)?, cx)
                },
                |_, _| point(24 * sign),
            )?;
            assert_eq!(r.stop, IntegralStop::Tolerance);
            assert_eq!(r.splits, 0);
            assert_eq!(
                r.enclosure,
                Bounds::singleton(D::new(i128::from(direction * (40 + sign * 4)), 1))?
            );
        }
    }
    Ok(())
}

#[test]
fn agreement_of_samples_does_not_prove_a_small_error() -> Result {
    // f(x) = product_{k=0..4} (x - k/4)^2. Every sample on the first
    // two grids is zero, but the integral is 5/1419264. Differentiating
    // four of the ten linear factors leaves at most 10*9*8*7 unit terms.
    let mut nodes = Vec::new();
    let mut panels = Vec::new();
    let r = D::integrate_simpson(
        D::ZERO,
        D::ONE,
        20,
        &D::new(1, 8),
        1,
        |cx, x| {
            nodes.push(x.clone());
            let mut f = point(1)?;
            for k in 0..=4 {
                let d = x.sub_with(&Bounds::singleton(D::new(25 * k, 2))?, cx)?;
                f = f.mul_with(&d.square_with(cx)?, cx)?;
            }
            assert_eq!(f, point(0)?);
            Ok(f)
        },
        |_, x| {
            panels.push(x.clone());
            Bounds::new(D::from(-5040), D::from(5040))
        },
    )?;
    assert_eq!(r.stop, IntegralStop::Limit);
    assert_eq!(r.splits, 1);
    assert_eq!(nodes.len(), 5);
    assert_eq!(panels.len(), 3);
    let exact = Rational::new(5, 1_419_264)?;
    let (lo, hi) = r.enclosure.into_bounds();
    assert!(lo.to_rational()? <= exact && exact <= hi.to_rational()?);
    Ok(())
}

#[test]
fn cancellation_at_low_precision_retains_previous_bounds() -> Result {
    let mut previous = None::<Bounds>;
    let exact = Rational::new(1, 3)?;
    for budget in [0, 1, 2, 5, 10] {
        let mut nodes = 0;
        let mut panels = 0;
        let r = D::integrate_simpson(
            D::ZERO,
            D::ONE,
            1,
            &D::ZERO,
            budget,
            |cx, x| {
                nodes += 1;
                x.square_with(cx)
            },
            |_, _| {
                panels += 1;
                point(0)
            },
        )?;
        assert_eq!(r.stop, IntegralStop::Limit);
        assert_eq!(r.splits, budget);
        assert_eq!(nodes, 3 + 2 * budget);
        assert_eq!(panels, 1 + 2 * budget);
        let (lo, hi) = r.enclosure.as_bounds();
        assert!(lo.to_rational()? <= exact && exact <= hi.to_rational()?);
        if let Some(outer) = previous {
            assert!(outer.encloses(r.enclosure.clone()));
        }
        previous = Some(r.enclosure);
    }
    Ok(())
}

#[test]
fn quarter_pi_and_narrow_peak() -> Result {
    // For u=kx+c, (1/(1+u²))'''' = 24k⁴(1 - 10u² + 5u⁴)/(1+u²)^5.
    for (name, k, c) in [("quarter_pi", 1, 0), ("peak", 32, -16)] {
        let u2 = |cx: &mut Context, x: &Bounds| {
            x.mul_with(&point(k)?, cx)?
                .add_with(&point(c)?, cx)?
                .square_with(cx)
        };
        let tolerance = D::new(1, 8);
        let r = D::integrate_simpson(
            D::ZERO,
            D::ONE,
            24,
            &tolerance,
            512,
            |cx, x| point(1)?.div_with(&point(1)?.add_with(&u2(cx, x)?, cx)?, cx),
            |cx, x| {
                let u = u2(cx, x)?;
                let d = point(1)?.add_with(&u, cx)?;
                let d5 = d.square_with(cx)?.square_with(cx)?.mul_with(&d, cx)?;
                let numerator = point(5)?
                    .mul_with(&u, cx)?
                    .sub_with(&point(10)?, cx)?
                    .mul_with(&u, cx)?
                    .add_with(&point(1)?, cx)?;
                numerator
                    .mul_with(&point(24 * k.pow(4))?, cx)?
                    .div_with(&d5, cx)
            },
        )?;
        assert_eq!(r.stop, IntegralStop::Tolerance);
        assert!(r.enclosure.encloses(reference(name)?));
        assert!(r.enclosure.width_with(&mut { Context::UNLIMITED })? <= tolerance);
        eprintln!("{name}: {} splits, {}", r.splits, r.enclosure);
    }
    Ok(())
}

#[test]
fn closest_pole_refines_first_and_reverse_flips_bounds() -> Result {
    let tolerance = D::new(1, 7);
    let mut previous = None;
    for direction in [1, -1] {
        let (a, b) = if direction == 1 {
            (D::ZERO, D::ONE)
        } else {
            (D::ONE, D::ZERO)
        };
        let mut panels = Vec::new();
        let r = D::integrate_simpson(
            a,
            b,
            24,
            &tolerance,
            512,
            |cx, x| point(1)?.div_with(&x.add_with(&Bounds::singleton(D::new(1, 3))?, cx)?, cx),
            |cx, x| {
                panels.push(x.clone());
                let d = x.add_with(&Bounds::singleton(D::new(1, 3))?, cx)?;
                let d5 = d.square_with(cx)?.square_with(cx)?.mul_with(&d, cx)?;
                point(24)?.div_with(&d5, cx)
            },
        )?;
        assert_eq!(r.stop, IntegralStop::Tolerance);
        assert_eq!(panels.get(3), Some(&Bounds::new(D::ZERO, D::new(25, 2))?));
        if direction == 1 {
            assert!(r.enclosure.encloses(reference("near_pole")?));
            eprintln!("near_pole: {} splits, {}", r.splits, r.enclosure);
            previous = Some(r.enclosure);
        } else {
            assert_eq!(previous, Some(r.enclosure.try_neg()?));
        }
    }
    Ok(())
}

#[test]
fn invalid_inputs_domain_and_callbacks() -> Result {
    let reject = |_: &mut Context, _: &Bounds| Err(Error::Invalid);
    let integrate = |a, b, p, t| D::integrate_simpson(a, b, p, &t, 1, reject, reject);
    assert_eq!(integrate(D::ONE, D::ONE, 12, D::ZERO)?.enclosure, point(0)?);
    assert_eq!(
        integrate(D::NAN, D::ONE, 12, D::ZERO),
        Err(Error::NonFinite)
    );
    assert_eq!(
        integrate(D::ONE, D::INFINITY, 12, D::ZERO),
        Err(Error::NonFinite)
    );
    assert_eq!(integrate(D::ONE, D::ONE, 0, D::ZERO), Err(Error::Range));
    assert_eq!(integrate(D::ONE, D::ONE, 12, -D::ONE), Err(Error::Invalid));
    assert_eq!(integrate(D::ONE, D::ONE, 12, D::NAN), Err(Error::NonFinite));
    let pole = D::integrate_simpson(
        -D::ONE,
        D::ONE,
        12,
        &D::ZERO,
        4,
        |cx, x| point(1)?.div_with(x, cx),
        |cx, x| point(24)?.div_with(&x.square_with(cx)?.square_with(cx)?.mul_with(x, cx)?, cx),
    );
    assert_eq!(pole, Err(Error::DivisionByZero));
    let inconsistent = D::integrate_simpson(
        D::ZERO,
        D::ONE,
        12,
        &D::ZERO,
        1,
        |_, _| point(0),
        |_, x| {
            if x.as_bounds() == (&D::ZERO, &D::ONE) {
                Bounds::new(D::ZERO, D::ONE)
            } else {
                point(-2)
            }
        },
    );
    assert_eq!(inconsistent, Err(Error::Invalid));
    // Inconsistent value enclosures can also contradict the previous
    // complete integral even when the supplied derivative is unchanged.
    let impossible = D::integrate_simpson(
        D::ZERO,
        D::ONE,
        1,
        &D::ZERO,
        1,
        |cx, x| {
            if x.contains(D::new(25, 2)) || x.contains(D::new(75, 2)) {
                point(10)
            } else {
                x.square_with(cx)
            }
        },
        |_, _| point(0),
    );
    assert_eq!(impossible, Err(Error::Invalid));
    Ok(())
}

#[path = "verified_integral/boole.rs"]
mod boole;
