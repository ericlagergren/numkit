//! Tensor-product values, one-sided derivatives and strict grid validation.
#![cfg(feature = "alloc")]

use numkit::{
    Context,
    ConversionError::{Inexact, Invalid, Range},
    Decimal, MultilinearTable as Grid, Rational as Q, Rounding, Status,
};
type Test = Result<(), Box<dyn std::error::Error>>;

fn q(n: i128) -> Q {
    Q::from_integer(n)
}

#[test]
fn mixed_axis_directions_and_all_knots() -> Test {
    // A polynomial affine in each variable separately must be reproduced
    // exactly at every point, including extrapolation.
    let f = |a: &Q, b: &Q, c: &Q| (a + q(2)) * (b - q(1)) * (c + q(5)) + a * b;
    let x = [-3, -1, 2, 10].map(q);
    let y = [6, 2, 0].map(q);
    let z = [-4, 9].map(q);
    let axes = [x.as_slice(), y.as_slice(), z.as_slice()];
    let mut data = Vec::new();
    for a in &x {
        for b in &y {
            for c in &z {
                data.push(f(a, b, c));
            }
        }
    }
    let table = Grid::new(&axes, &data)?;
    for a in &x {
        for b in &y {
            for c in &z {
                let point = [a.clone(), b.clone(), c.clone()];
                assert_eq!(table.at(&point)?, f(a, b, c));
            }
        }
    }
    for a in [Q::new(-1, 2)?, q(2), q(7), q(10)] {
        for b in [q(0), q(2), Q::new(8, 3)?] {
            for c in [q(-4), Q::new(25, 7)?, q(9)] {
                let point = [a.clone(), b.clone(), c.clone()];
                let (value, grad) = table.at_with_gradient(&point)?;
                assert_eq!(value, f(&a, &b, &c));
                assert_eq!(
                    grad,
                    [
                        (&b - q(1)) * (&c + q(5)) + &b,
                        (&a + q(2)) * (&c + q(5)) + &a,
                        (&a + q(2)) * (&b - q(1))
                    ]
                );
                assert_eq!(table.at(&point)?, value);
            }
        }
    }
    let p = [q(-4), q(9), q(-8)];
    assert_eq!(table.at(&p), Err(Range));
    assert_eq!(table.at_with_gradient(&p), Err(Range));
    assert_eq!(table.extrapolate(&p)?, f(&q(-4), &q(9), &q(-8)));
    Ok(())
}

#[test]
fn gradients_use_increasing_side_at_interior_knots() -> Test {
    for (x, y) in [([0, 1, 4], [0, 1, 16]), ([4, 1, 0], [16, 1, 0])] {
        let x = x.map(q);
        let y = y.map(q);
        let axes = [x.as_slice()];
        let table = Grid::new(&axes, &y)?;
        for (argument, expected, slope) in [(0, 0, 1), (1, 1, 5), (2, 6, 5), (4, 16, 5)] {
            assert_eq!(
                table.at_with_gradient(&[q(argument)])?,
                (q(expected), vec![q(slope)])
            );
        }
        assert_eq!(table.extrapolate(&[q(-1)])?, q(-1));
        assert_eq!(table.extrapolate(&[q(5)])?, q(21));
    }
    Ok(())
}

#[test]
fn higher_dimensional_cell_average_and_gradient() -> Test {
    // Values alternate between -1 and +1 by parity of corner index bits.
    let x = [q(-1), q(1)];
    let axes = [x.as_slice(); 8];
    let values = (0_u32..256)
        .map(|i| if i.count_ones() % 2 == 0 { q(1) } else { q(-1) })
        .collect::<Vec<_>>();
    let grid = Grid::new(&axes, &values)?;
    let center = vec![Q::ZERO; 8];
    assert_eq!(grid.at_with_gradient(&center)?, (Q::ZERO, center));
    let p = vec![Q::new(1, 2)?; 8];
    assert_eq!(
        grid.at_with_gradient(&p)?,
        (Q::new(1, 256)?, vec![Q::new(1, 128)?; 8])
    );
    Ok(())
}

#[test]
fn round_only_the_final_value() -> Test {
    let knots = [q(0), q(3)];
    let axes = [knots.as_slice(); 2];
    let data = [q(0), q(0), q(1), q(1)];
    let grid = Grid::new(&axes, &data)?;
    let point = [q(1), q(2)];
    for (mode, m) in [(Rounding::Floor, 33333), (Rounding::Ceiling, 33334)] {
        let mut cx = Context::new(5)?.with_rounding(mode);
        assert_eq!(grid.at_decimal(&point, &mut cx)?, Decimal::new(m, 5));
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        assert_eq!(grid.at_decimal(&[q(0), q(1)], &mut cx)?, Decimal::ZERO);
        assert!(cx.status().is_empty());
    }
    let mut cx = Context::UNLIMITED;
    assert_eq!(grid.at_decimal(&point, &mut cx), Err(Inexact));
    let huge = q(10).checked_powi(500)?;
    let cancel = [huge.clone(), -huge.clone(), q(3) - &huge, huge + q(3)];
    let table = Grid::new(&axes, &cancel)?;
    assert_eq!(
        table.at_decimal(&[q(1), Q::new(3, 2)?], &mut cx)?,
        Decimal::ONE
    );
    Ok(())
}

#[test]
fn malformed_grids_and_queries() -> Test {
    let unit = [q(0), q(1)];
    assert!(matches!(Grid::new(&[], &[]), Err(Invalid)));
    for bad in [
        vec![],
        vec![q(1)],
        vec![q(2), q(2)],
        vec![q(2), q(-3), q(1)],
    ] {
        assert!(matches!(Grid::new(&[&bad], &bad), Err(Invalid)));
    }
    assert!(matches!(Grid::new(&[&unit, &unit], &unit), Err(Invalid)));
    let overflow = [unit.as_slice(); usize::BITS as usize];
    assert!(matches!(Grid::new(&overflow, &[]), Err(Range)));
    let axes = [unit.as_slice()];
    let table = Grid::new(&axes, &unit)?;
    assert_eq!(table.at(&[]), Err(Invalid));
    assert_eq!(table.extrapolate(&[q(1), q(2)]), Err(Invalid));
    assert_eq!(table.at_with_gradient(&[]), Err(Invalid));
    assert_eq!(table.at(&[q(2)]), Err(Range));
    Ok(())
}
