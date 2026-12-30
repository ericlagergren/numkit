//! Exact B-splines against independent rational Cox–de Boor basis values.
#![cfg(feature = "alloc")]

#[path = "bspline/tensor.rs"]
mod tensor;

use numkit::{
    BSpline, Context,
    ConversionError::{Inexact, Invalid, Range},
    Decimal, Rational as Q, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

/// Independently construct all basis functions from characteristic
/// functions, then use the lower-degree basis to differentiate.
fn reference(p: usize, knots: &[Q], controls: &[Q], x: &Q) -> (Q, Q) {
    let end = x == &knots[controls.len()];
    let mut basis: Vec<_> = knots
        .windows(2)
        .map(|t| {
            let active = if end {
                t[0] < *x && *x <= t[1]
            } else {
                t[0] <= *x && *x < t[1]
            };
            if active { Q::ONE } else { Q::ZERO }
        })
        .collect();
    let mut derivative = Q::ZERO;
    for k in 1..=p {
        let mut next = Vec::new();
        for i in 0..basis.len() - 1 {
            let term = |j: usize| {
                let width = &knots[j + k] - &knots[j];
                if width == Q::ZERO {
                    Q::ZERO
                } else {
                    &basis[j] / width
                }
            };
            let left = term(i);
            let right = term(i + 1);
            let value = (&left * (x - &knots[i])) + (&right * (&knots[i + k + 1] - x));
            next.push(value);
            if k == p {
                derivative += &controls[i] * Q::from_integer(k as i128) * (left - right);
            }
        }
        basis = next;
    }
    let mut sum = Q::ZERO;
    let mut value = Q::ZERO;
    for (weight, c) in basis.iter().zip(controls) {
        assert!(weight >= &Q::ZERO);
        sum += weight;
        value += weight * c;
    }
    assert_eq!(sum, Q::ONE);
    (value, derivative)
}

#[test]
fn nonuniform_and_repeated_knots() -> Test {
    let mut count = 0;
    for degree in 0..=6 {
        for repeats in 1..=degree + 1 {
            let knots: Vec<_> = core::iter::repeat_n(-4, degree + 1)
                .chain([-3, -1])
                .chain(core::iter::repeat_n(0, repeats))
                .chain([1, 3])
                .chain(core::iter::repeat_n(5, degree + 1))
                .map(|n| Q::new(n, 3))
                .collect::<Result<_, _>>()?;
            let controls: Vec<_> = (0..knots.len() - degree - 1)
                .map(|i| Q::new(((13 * i + 7) % 17) as i128 - 8, (i % 5 + 1) as u128))
                .collect::<Result<_, _>>()?;
            let curve = BSpline::new(degree, &knots, &controls)?;
            assert_eq!(curve.degree(), degree);
            assert_eq!(curve.domain(), (&Q::new(-4, 3)?, &Q::new(5, 3)?));
            for k in -8..=10 {
                let x = Q::new(k, 6)?;
                let expected = reference(degree, &knots, &controls, &x);
                assert_eq!(curve.at(&x)?, expected.0);
                assert_eq!(curve.at_with_derivative(&x)?, expected);
                count += 1;
            }
        }
    }
    assert_eq!(count, 532);
    Ok(())
}

#[test]
fn jumps_and_last_nonempty_span() -> Test {
    let knots = [0, 0, 1, 1, 2, 2].map(Q::from_integer);
    let controls = [0, 1, 5, 3].map(Q::from_integer);
    let line = BSpline::new(1, &knots, &controls)?;
    assert_eq!(line.at_with_derivative(&Q::ZERO)?, (Q::ZERO, Q::ONE));
    assert_eq!(
        line.at_with_derivative(&Q::ONE)?,
        (Q::from_integer(5), Q::from_integer(-2))
    );
    assert_eq!(
        line.at_with_derivative(&Q::from_integer(2))?,
        (Q::from_integer(3), Q::from_integer(-2))
    );
    let knots = [-1, 0, 0, 1, 2, 2, 3, 4].map(Q::from_integer);
    let controls = [8, 3, -4, 9, -7].map(Q::from_integer);
    let curve = BSpline::new(2, &knots, &controls)?;
    for n in 0..=4 {
        let x = Q::new(n, 2)?;
        assert_eq!(
            curve.at_with_derivative(&x)?,
            reference(2, &knots, &controls, &x)
        );
    }
    for n in [-1, 3] {
        assert_eq!(curve.at(&Q::from_integer(n)), Err(Range));
    }
    Ok(())
}

#[test]
fn bernstein_and_decimal_rounding() -> Test {
    let knots = [0, 0, 0, 0, 1, 1, 1, 1].map(Q::from_integer);
    let controls = [0, 0, 0, 1].map(Q::from_integer);
    let cube = BSpline::new(3, &knots, &controls)?;
    for k in 0..=9 {
        let x = Q::new(k, 9)?;
        assert_eq!(
            cube.at_with_derivative(&x)?,
            (&x * &x * &x, Q::from_integer(3) * &x * &x)
        );
    }
    let x = Q::new(1, 3)?;
    for (rounding, m) in [(Rounding::Floor, 37037), (Rounding::Ceiling, 37038)] {
        let mut cx = Context::new(5)?.with_rounding(rounding);
        assert_eq!(cube.at_decimal(&x, &mut cx)?, Decimal::new(m, 6));
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
        assert_eq!(cube.at_decimal(&-Q::ONE, &mut cx), Err(Range));
        assert!(cx.status().is_empty());
    }
    let mut exact = Context::UNLIMITED;
    assert_eq!(cube.at_decimal(&x, &mut exact), Err(Inexact));
    assert_eq!(
        cube.at_decimal(&Q::new(1, 2)?, &mut exact)?,
        Decimal::new(125, 3)
    );
    Ok(())
}

#[test]
fn reject_bad_dimensions_order_and_active_domain() {
    let two = [Q::ZERO, Q::ONE];
    assert!(matches!(BSpline::new(usize::MAX, &[], &[]), Err(Range)));
    assert!(matches!(BSpline::new(0, &[], &[]), Err(Invalid)));
    assert!(matches!(BSpline::new(2, &[Q::ZERO; 5], &two), Err(Invalid)));
    assert!(matches!(BSpline::new(1, &[Q::ZERO; 3], &two), Err(Invalid)));
    assert!(matches!(BSpline::new(1, &[Q::ZERO; 5], &two), Err(Invalid)));
    let descending = [0, 2, 1, 3].map(Q::from_integer);
    assert!(matches!(BSpline::new(1, &descending, &two), Err(Invalid)));
    let excessive = [0, 0, 0, 2].map(Q::from_integer);
    assert!(matches!(BSpline::new(1, &excessive, &two), Err(Invalid)));
    let flat = [0, 1, 1, 2].map(Q::from_integer);
    assert!(matches!(BSpline::new(1, &flat, &two), Err(Invalid)));
}

#[test]
fn limits_on_active_row_and_reduced_components() -> Test {
    let count = BSpline::MAX_DEGREE + 2;
    let mut knots = vec![Q::ZERO; count];
    knots.extend(core::iter::repeat_n(Q::ONE, count));
    let values = vec![Q::ONE; count];
    let constant = BSpline::new(count - 1, &knots, &values)?;
    assert_eq!(
        constant.at_with_derivative(&Q::new(1, 2)?)?,
        (Q::ONE, Q::ZERO)
    );
    let bits = BSpline::MAX_COMPONENT_BITS as i32;
    let tiny = Q::from_integer(2).checked_powi(-bits)?;
    let knots = [Q::ZERO, Q::ONE];
    let s0 = BSpline::new(0, &knots, core::slice::from_ref(&tiny))?;
    assert_eq!(
        s0.at_with_derivative(&Q::new(1, 2)?)?,
        (tiny.clone(), Q::ZERO)
    );
    let s1_knots = [Q::ZERO, tiny.clone()];
    let s1_controls = [Q::ONE];
    let s1 = BSpline::new(0, &s1_knots, &s1_controls)?;
    assert_eq!(s1.at(&Q::ZERO)?, Q::ONE);
    let w = Q::from_integer(2).checked_powi(1 - bits)?;
    let huge = Q::from_integer(2).checked_powi(bits - 1)?;
    let knots = [Q::ZERO, Q::ZERO, w.clone(), w.clone()];
    let values = [Q::ZERO, huge.clone()];
    let line = BSpline::new(1, &knots, &values)?;
    assert_eq!(line.at(&-tiny), Err(Range));
    assert_eq!(line.at_with_derivative(&Q::ZERO)?, (Q::ZERO, huge / w));
    Ok(())
}

#[test]
fn degree_above_five_hundred_eleven_and_wide_rationals() -> Test {
    // Degree 520 Bernstein polynomial x^520 on [0, 1].
    let degree = 520usize;
    let mut knots = vec![Q::ZERO; degree + 1];
    knots.extend(core::iter::repeat_n(Q::ONE, degree + 1));
    let mut controls = vec![Q::ZERO; degree + 1];
    controls[degree] = Q::ONE;
    let curve = BSpline::new(degree, &knots, &controls)?;
    let half = Q::new(1, 2)?;
    assert_eq!(
        curve.at_with_derivative(&half)?,
        (
            Q::from_integer(2).checked_powi(-520)?,
            Q::from_integer(520) * Q::from_integer(2).checked_powi(-519)?
        )
    );
    assert_eq!(curve.at_with_derivative(&Q::ZERO)?, (Q::ZERO, Q::ZERO));
    assert_eq!(
        curve.at_with_derivative(&Q::ONE)?,
        (Q::ONE, Q::from_integer(520))
    );

    // Knots, controls, and queries beyond 65,536 bits.
    let wide = Q::from_integer(2).checked_powi(70_000)?;
    let tiny = Q::from_integer(2).checked_powi(-70_000)?;
    let wide_knots = [Q::ZERO, Q::ZERO, tiny.clone(), tiny.clone()];
    let wide_controls = [Q::ONE, &wide + Q::ONE];
    let linear = BSpline::new(1, &wide_knots, &wide_controls)?;
    let x = &tiny / Q::from_integer(4);
    assert_eq!(
        linear.at_with_derivative(&x)?,
        (Q::ONE + &wide / Q::from_integer(4), &wide / &tiny)
    );
    Ok(())
}
