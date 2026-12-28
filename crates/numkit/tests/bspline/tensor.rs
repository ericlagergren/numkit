//! Compare exact contractions with independent tensor basis sums and multilinear tables.

use numkit::{
    BSpline, Context,
    ConversionError::{Inexact, Invalid, Range},
    Decimal, MultilinearTable, Rational as Q, Rounding, Status, TensorBSpline,
};

use super::{Test, reference};

/// Evaluate each basis polynomial and its derivative by the global
/// Cox–de Boor recurrence in the univariate tests.
fn basis(p: usize, knots: &[Q], x: &Q) -> Vec<(Q, Q)> {
    let n = knots.len() - p - 1;
    let mut column = vec![Q::ZERO; n];
    (0..n)
        .map(|i| {
            column[i] = Q::ONE;
            let pair = reference(p, knots, &column, x);
            column[i] = Q::ZERO;
            pair
        })
        .collect()
}

#[test]
fn mixed_degrees_against_full_basis() -> Test {
    let x = [0, 0, 0, 1, 2, 2, 2].map(Q::from_integer);
    let y = [-2, -2, -2, -2, -1, 1, 1, 2, 2, 2, 2].map(Q::from_integer);
    let z = [0, 0, 2, 2, 3, 3].map(Q::from_integer);
    let controls: Vec<_> = (0..4 * 7 * 4)
        .map(|i| Q::new((17 * i + 23) % 31 - 15, (i % 7 + 1) as u128))
        .collect::<Result<_, _>>()?;
    let table = TensorBSpline::new(&[2, 3, 1], &[&x, &y, &z], &controls)?;
    assert_eq!(table.shape().collect::<Vec<_>>(), [4, 7, 4]);
    assert_eq!(
        table.domain().collect::<Vec<_>>(),
        [(&x[2], &x[4]), (&y[3], &y[7]), (&z[1], &z[4])]
    );
    let mut count = 0;
    for i in 0..=4 {
        let a = Q::new(i, 2)?;
        let xs = basis(2, &x, &a);
        for j in -4..=4 {
            let b = Q::new(j, 2)?;
            let ys = basis(3, &y, &b);
            for k in 0..=6 {
                let c = Q::new(k, 2)?;
                let zs = basis(1, &z, &c);
                let mut expected = Q::ZERO;
                let mut gradient = vec![Q::ZERO; 3];
                let mut data = controls.iter();
                for (u, du) in &xs {
                    for (v, dv) in &ys {
                        for (w, dw) in &zs {
                            let h = data.next().ok_or(Invalid)?;
                            expected += u * v * w * h;
                            gradient[0] += du * v * w * h;
                            gradient[1] += u * dv * w * h;
                            gradient[2] += u * v * dw * h;
                        }
                    }
                }
                assert!(data.next().is_none());
                let point = [a.clone(), b.clone(), c];
                assert_eq!(table.at(&point)?, expected);
                assert_eq!(table.at_with_gradient(&point)?, (expected, gradient));
                count += 1;
            }
        }
    }
    assert_eq!(count, 315);
    Ok(())
}

#[test]
fn degree_one_matches_multilinear_in_four_dimensions() -> Test {
    let x = [-1, 0, 2].map(Q::from_integer);
    let y = [-3, 1].map(Q::from_integer);
    let z = [1, 3, 6, 7].map(Q::from_integer);
    let w = [0, 2].map(Q::from_integer);
    let axes = [x.as_slice(), &y, &z, &w];
    let controls: Vec<_> = (0..48)
        .map(|i| Q::from_integer((i * i + 2 * i) % 47 - 19))
        .collect();
    let linear = MultilinearTable::new(&axes, &controls)?;
    let clamped = axes.map(|v| [&v[..1], v, &v[v.len() - 1..]].concat());
    let table = TensorBSpline::new(&[1; 4], &clamped.each_ref().map(Vec::as_slice), &controls)?;
    for i in -1..=2 {
        for j in -3..=1 {
            for k in 1..=7 {
                for l in 0..=2 {
                    let point = [i, j, k, l].map(Q::from_integer);
                    assert_eq!(
                        table.at_with_gradient(&point)?,
                        linear.at_with_gradient(&point)?
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn jumps_and_decimal_projection() -> Test {
    let x = [0, 1, 2].map(Q::from_integer);
    let y = [0, 0, 1, 1].map(Q::from_integer);
    let controls = [1, 3, 0, 1].map(Q::from_integer);
    let step = TensorBSpline::new(&[0, 1], &[&x, &y], &controls)?;
    let third = Q::new(1, 3)?;
    assert_eq!(
        step.at_with_gradient(&[Q::ZERO, third.clone()])?,
        (Q::new(5, 3)?, vec![Q::ZERO, Q::from_integer(2)])
    );
    let point = [Q::ONE, third.clone()];
    assert_eq!(
        step.at_with_gradient(&point)?,
        (third, vec![Q::ZERO, Q::ONE])
    );
    assert_eq!(
        step.at_with_gradient(&[Q::from_integer(2), Q::ONE])?,
        (Q::ONE, vec![Q::ZERO, Q::ONE])
    );
    let mut cx = Context::new(3)?.with_rounding(Rounding::Ceiling);
    assert_eq!(step.at_decimal(&point, &mut cx)?, Decimal::new(334, 3));
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    let mut exact = Context::UNLIMITED;
    assert_eq!(step.at_decimal(&point, &mut exact), Err(Inexact));
    assert_eq!(step.at_decimal(&[Q::ZERO, -Q::ONE], &mut cx), Err(Range));
    assert!(cx.status().is_empty());
    assert_eq!(step.at(&[Q::ZERO]), Err(Invalid));
    assert_eq!(step.at_with_gradient(&[Q::ONE; 3]), Err(Invalid));
    Ok(())
}

#[test]
fn dimensions_and_work_budget() -> Test {
    let pair = [Q::ZERO, Q::ONE];
    let one = [Q::ONE];
    assert!(matches!(TensorBSpline::new(&[], &[], &[]), Err(Invalid)));
    assert!(matches!(TensorBSpline::new(&[0], &[], &one), Err(Invalid)));
    assert!(matches!(
        TensorBSpline::new(&[0], &[&pair], &pair),
        Err(Invalid)
    ));
    assert!(matches!(
        TensorBSpline::new(&[0], &[&[]], &[]),
        Err(Invalid)
    ));
    assert!(matches!(
        TensorBSpline::new(&[usize::MAX], &[&pair], &one),
        Err(Range)
    ));
    let reversed = [Q::ONE, Q::ZERO];
    assert!(matches!(
        TensorBSpline::new(&[0, 0], &[&pair, &reversed], &one),
        Err(Invalid)
    ));
    let many = [pair.as_slice(); 17];
    assert!(matches!(
        TensorBSpline::new(&[0; 17], &many, &one),
        Err(Range)
    ));
    // Shape product is 16^16 even though only one control is active.
    let knots: Vec<_> = (0..=16).map(Q::from_integer).collect();
    assert!(matches!(
        TensorBSpline::new(&[0; 16], &[knots.as_slice(); 16], &[]),
        Err(Range)
    ));
    let high = BSpline::MAX_DEGREE;
    let mut full = vec![Q::ZERO; high + 1];
    full.extend(core::iter::repeat_n(Q::ONE, high + 1));
    let controls = vec![Q::ONE; high + 1];
    let mut axes = [pair.as_slice(); 16];
    axes[0] = &full;
    let mut degrees = [0; 16];
    degrees[0] = high;
    let table = TensorBSpline::new(&degrees, &axes, &controls)?;
    assert_eq!(
        table.at_with_gradient(&[Q::ZERO; 16])?,
        (Q::ONE, vec![Q::ZERO; 16])
    );
    let line = [Q::ZERO, Q::ZERO, Q::ONE, Q::ONE];
    assert!(matches!(
        TensorBSpline::new(&[high, 1], &[&full, &line], &vec![Q::ONE; 2 * (high + 1)]),
        Err(Range)
    ));
    Ok(())
}

#[test]
fn one_axis_and_intermediate_limits() -> Test {
    let knots = [-1, 0, 0, 1, 2, 2, 3, 4].map(Q::from_integer);
    let controls = [8, 3, -4, 9, -7].map(Q::from_integer);
    let scalar = BSpline::new(2, &knots, &controls)?;
    let tensor = TensorBSpline::new(&[2], &[&knots], &controls)?;
    for n in 0..=6 {
        let x = Q::new(n, 3)?;
        let (value, slope) = scalar.at_with_derivative(&x)?;
        assert_eq!(tensor.at_with_gradient(&[x])?, (value, vec![slope]));
    }
    let bits = BSpline::MAX_COMPONENT_BITS as i32;
    let pair = [Q::ZERO, Q::ONE];
    let tiny = Q::from_integer(2).checked_powi(-bits)?;
    assert!(matches!(
        TensorBSpline::new(&[0], &[&pair], core::slice::from_ref(&tiny)),
        Err(Range)
    ));
    let w = Q::from_integer(2).checked_powi(1 - bits)?;
    let knots = [Q::ZERO, Q::ZERO, w.clone(), w];
    let controls = [Q::ZERO, Q::from_integer(2).checked_powi(bits - 1)?];
    let table = TensorBSpline::new(&[0, 1], &[&pair, &knots], &controls)?;
    assert_eq!(table.at(&[tiny, Q::ZERO]), Err(Range));
    assert_eq!(table.at(&[Q::ZERO, Q::ZERO])?, Q::ZERO);
    assert_eq!(table.at_with_gradient(&[Q::ZERO, Q::ZERO]), Err(Range));
    Ok(())
}
