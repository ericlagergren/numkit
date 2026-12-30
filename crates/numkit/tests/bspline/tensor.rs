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
    let table_17 = TensorBSpline::new(&[0; 17], &many, &one)?;
    assert_eq!(
        table_17.at_with_gradient(&[Q::ZERO; 17])?,
        (Q::ONE, vec![Q::ZERO; 17])
    );
    // Shape product overflows usize even though each axis is small.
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
    let over_blend_controls = vec![Q::ONE; 2 * (high + 1)];
    let over_blend = TensorBSpline::new(&[high, 1], &[&full, &line], &over_blend_controls)?;
    assert_eq!(
        over_blend.at_with_gradient(&[Q::new(1, 2)?, Q::new(1, 3)?])?,
        (Q::ONE, vec![Q::ZERO, Q::ZERO])
    );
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
    let t0 = TensorBSpline::new(&[0], &[&pair], core::slice::from_ref(&tiny))?;
    assert_eq!(t0.at(&[Q::ZERO])?, tiny);
    let w = Q::from_integer(2).checked_powi(1 - bits)?;
    let knots = [Q::ZERO, Q::ZERO, w.clone(), w.clone()];
    let huge = Q::from_integer(2).checked_powi(bits - 1)?;
    let controls = [Q::ZERO, huge.clone()];
    let table = TensorBSpline::new(&[0, 1], &[&pair, &knots], &controls)?;
    assert_eq!(table.at(&[-tiny, Q::ZERO]), Err(Range));
    assert_eq!(
        table.at_with_gradient(&[Q::ZERO, Q::ZERO])?,
        (Q::ZERO, vec![Q::ZERO, huge / w])
    );
    Ok(())
}

#[test]
fn twenty_dimensions_high_degree_and_wide_rationals() -> Test {
    // 20D tensor B-spline: 10 linear axes + 10 constant axes representing
    // f(x) = sum_{k=0..10} (k + 1) * x_k.
    let linear_knots = [Q::ZERO, Q::ZERO, Q::ONE, Q::ONE];
    let const_knots = [Q::ZERO, Q::ONE];
    let mut degrees = [0usize; 20];
    let mut axes = [const_knots.as_slice(); 20];
    for i in 0..10 {
        degrees[i] = 1;
        axes[i] = &linear_knots;
    }
    let mut controls = Vec::with_capacity(1 << 10);
    for mask in 0..(1usize << 10) {
        let mut sum = 0i128;
        for k in 0..10 {
            if (mask >> (9 - k)) & 1 == 1 {
                sum += (k + 1) as i128;
            }
        }
        controls.push(Q::from_integer(sum));
    }
    let table20 = TensorBSpline::new(&degrees, &axes, &controls)?;
    let point: Vec<Q> = (0..20)
        .map(|i| Q::new(1, (i + 2) as u128))
        .collect::<Result<_, _>>()?;
    let mut expected_val = Q::ZERO;
    let mut expected_grad = vec![Q::ZERO; 20];
    for k in 0..10 {
        expected_val += Q::from_integer((k + 1) as i128) * &point[k];
        expected_grad[k] = Q::from_integer((k + 1) as i128);
    }
    assert_eq!(
        table20.at_with_gradient(&point)?,
        (expected_val, expected_grad)
    );

    // Degree 520 x Degree 1 tensor B-spline: f(x, y) = x^520 * (1 + 2y).
    let degree = 520usize;
    let mut x_knots = vec![Q::ZERO; degree + 1];
    x_knots.extend(core::iter::repeat_n(Q::ONE, degree + 1));
    let y_knots = [Q::ZERO, Q::ZERO, Q::ONE, Q::ONE];
    let mut deg520_controls = vec![Q::ZERO; 2 * (degree + 1)];
    deg520_controls[2 * degree] = Q::ONE;
    deg520_controls[2 * degree + 1] = Q::from_integer(3);
    let surface = TensorBSpline::new(&[degree, 1], &[&x_knots, &y_knots], &deg520_controls)?;
    let x = Q::new(1, 2)?;
    let y = Q::new(1, 3)?;
    let x_520 = Q::from_integer(2).checked_powi(-520)?;
    let x_519 = Q::from_integer(2).checked_powi(-519)?;
    let one_plus_2y = Q::new(5, 3)?;
    assert_eq!(
        surface.at_with_gradient(&[x, y])?,
        (
            &x_520 * &one_plus_2y,
            vec![
                Q::from_integer(520) * &x_519 * &one_plus_2y,
                Q::from_integer(2) * &x_520
            ]
        )
    );

    // > 65,536-bit knots and control points.
    let wide = Q::from_integer(2).checked_powi(70_000)?;
    let tiny = Q::from_integer(2).checked_powi(-70_000)?;
    let w_knots = [Q::ZERO, Q::ZERO, tiny.clone(), tiny.clone()];
    let w_controls = [Q::ZERO, wide.clone()];
    let wide_table = TensorBSpline::new(&[0, 1], &[&const_knots, &w_knots], &w_controls)?;
    assert_eq!(
        wide_table.at_with_gradient(&[Q::new(1, 2)?, &tiny / Q::from_integer(2)])?,
        (&wide / Q::from_integer(2), vec![Q::ZERO, &wide / &tiny])
    );

    // High-dimensional constant spline (d = 5_000) evaluates without overflowing the call stack.
    let d = 5_000usize;
    let high_degrees = vec![0usize; d];
    let high_knots = vec![const_knots.as_slice(); d];
    let high_controls = [Q::new(7, 11)?];
    let high_table = TensorBSpline::new(&high_degrees, &high_knots, &high_controls)?;
    let high_point = vec![Q::new(1, 3)?; d];
    assert_eq!(high_table.at(&high_point)?, high_controls[0]);
    assert_eq!(
        high_table.at_with_gradient(&high_point)?,
        (high_controls[0].clone(), vec![Q::ZERO; d])
    );
    Ok(())
}
