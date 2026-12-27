//! Exact interpolation against independent polynomial and derivative values.
#![cfg(feature = "alloc")]

use numkit::{
    BarycentricTable, Context,
    ConversionError::{Inexact, Invalid, Range},
    Decimal, Rational as R, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn nonuniform_symbolic_reference() -> Test {
    let mut points = [
        (R::new(-3, 2)?, R::new(4, 3)?),
        (R::new(2, 7)?, R::new(-5, 6)?),
        (R::new(5, 4)?, R::new(9, 7)?),
        (R::new(-1, 3)?, R::new(-2, 11)?),
        (R::new(11, 5)?, R::new(3, 2)?),
    ];
    // SymPy 1.14 interpolate(points, z) with Rational inputs, followed
    // by symbolic diff(p, z). Each row gives x, p(x), p'(x) as ratios.
    let cases = [
        (-3, 2, 4, 3, 2255727304669, 763799236200),
        (-1, 1, 30446090471, 21216645450, -673927170019, 381899618100),
        (-1, 3, -2, 11, -7671400095199, 3437096562900),
        (0, 1, -426782144, 578635785, -4979479919, 4959735300),
        (2, 7, -5, 6, 135103144097, 381899618100),
        (3, 4, -8986635199, 52225588800, 661248368603, 277745176800),
        (5, 4, 9, 7, 9376114486201, 3055196944800),
        (7, 4, 4984612667, 2089023552, 302299301191, 436456706400),
        (11, 5, 3, 2, -4641965666369, 867953677500),
    ];
    for _ in 0..points.len() {
        points.rotate_left(1);
        let table = BarycentricTable::new(&points)?;
        for (a, b, c, d, e, f) in cases {
            let x = R::new(a, b)?;
            let value = R::new(c, d)?;
            let slope = R::new(e, f)?;
            assert_eq!(table.at(&x)?, value);
            assert_eq!(table.at_with_derivative(&x)?, (value, slope));
        }
    }
    Ok(())
}

#[test]
fn chebyshev_grid_reproduces_every_monomial() -> Test {
    // Five Chebyshev–Lobatto abscissas, with ±sqrt(2)/2 supplied as
    // rational approximations. No closed-form weights are assumed.
    let c = R::new(7_071_067_811_865_475_244, 10_000_000_000_000_000_000)?;
    let grid = [R::ONE, c.clone(), R::ZERO, -c, -R::ONE];
    for k in 0..=4 {
        let mut points = Vec::new();
        for x in &grid {
            points.push((x.clone(), x.checked_powi(k)?));
        }
        let table = BarycentricTable::new(&points)?;
        for n in -8..=8 {
            let x = R::new(n, 8)?;
            let derivative = if k == 0 {
                R::ZERO
            } else {
                R::from_integer(k.into()) * x.checked_powi(k - 1)?
            };
            assert_eq!(
                table.at_with_derivative(&x)?,
                (x.checked_powi(k)?, derivative)
            );
        }
        for (x, y) in &points {
            assert_eq!(table.at(x)?, *y);
        }
    }
    Ok(())
}

#[test]
fn close_coordinates_and_sorted_weights() -> Test {
    let delta = R::from_integer(2).checked_powi(-400)?;
    let points = [
        (R::ONE + &delta + &delta, R::from_integer(4)),
        (R::ONE, R::ZERO),
        (R::ONE + &delta, R::ONE),
    ];
    let table = BarycentricTable::new(&points)?;
    let scaled = R::from_integer(2).checked_powi(799)?;
    assert_eq!(
        table.weights(),
        [scaled.clone(), -(&scaled + &scaled), scaled]
    );
    let x = R::ONE + &delta / R::from_integer(2);
    assert_eq!(
        table.at_with_derivative(&x)?,
        (R::new(1, 4)?, R::ONE / delta)
    );
    Ok(())
}

#[test]
fn context_rounds_only_the_final_fraction() -> Test {
    let points = [(R::from_integer(3), R::ONE), (R::ZERO, R::ZERO)];
    let table = BarycentricTable::new(&points)?;
    assert_eq!(
        table.at_with_derivative(&R::ONE)?,
        (R::new(1, 3)?, R::new(1, 3)?)
    );
    for (mode, value) in [(Rounding::Floor, 333333), (Rounding::Ceiling, 333334)] {
        let mut cx = Context::new(6)?.with_rounding(mode);
        assert_eq!(table.at_decimal(&R::ONE, &mut cx)?, Decimal::new(value, 6));
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
        assert_eq!(
            table.at_decimal(&R::new(3, 4)?, &mut cx)?,
            Decimal::new(25, 2)
        );
        assert!(cx.status().is_empty());
    }
    let mut cx = Context::UNLIMITED;
    assert_eq!(table.at_decimal(&R::ONE, &mut cx), Err(Inexact));
    assert_eq!(
        table.at_decimal(&R::new(3, 2)?, &mut cx)?,
        Decimal::new(5, 1)
    );
    Ok(())
}

#[test]
fn knots_domain_and_duplicate_policy() -> Test {
    assert!(matches!(BarycentricTable::new(&[]), Err(Invalid)));
    let duplicate = [
        (R::new(1, 2)?, R::ONE),
        (R::ZERO, R::ONE),
        (R::new(2, 4)?, R::ZERO),
    ];
    assert!(matches!(BarycentricTable::new(&duplicate), Err(Invalid)));
    let singleton = [(R::ONE, R::new(1, 3)?)];
    let table = BarycentricTable::new(&singleton)?;
    assert_eq!(table.at_with_derivative(&R::ONE)?, (R::new(1, 3)?, R::ZERO));
    assert_eq!(table.at(&R::ZERO), Err(Range));
    let mut cx = Context::new(2)?;
    assert_eq!(table.at_decimal(&R::ONE, &mut cx)?, Decimal::new(33, 2));
    assert!(cx.clear_status().contains(Status::INEXACT));
    let points = [(R::ONE, R::ONE), (-R::ONE, R::ONE), (R::ZERO, R::ZERO)];
    let table = BarycentricTable::new(&points)?;
    for x in [R::new(-101, 100)?, R::new(101, 100)?] {
        assert_eq!(table.at(&x), Err(Range));
        assert_eq!(table.at_with_derivative(&x), Err(Range));
        assert_eq!(table.at_decimal(&x, &mut cx), Err(Range));
        assert!(cx.status().is_empty());
    }
    Ok(())
}

#[test]
fn bound_nodes_and_intermediate_growth() -> Test {
    let many = (0..=BarycentricTable::MAX_NODES)
        .map(|i| (R::from_integer(i as i128), R::ONE))
        .collect::<Vec<_>>();
    assert!(matches!(BarycentricTable::new(&many), Err(Range)));
    let bits = BarycentricTable::MAX_COMPONENT_BITS as i32;
    let too_small = R::from_integer(2).checked_powi(-bits)?;
    let large_denominator = [(R::ZERO, too_small.clone())];
    assert!(matches!(
        BarycentricTable::new(&large_denominator),
        Err(Range)
    ));
    let step = R::from_integer(2).checked_powi(-(bits / 2 + 1))?;
    let close = [
        (R::ZERO, R::ZERO),
        (step.clone(), R::ONE),
        (&step + &step, R::ONE),
    ];
    // Each input fits. A product of two spacings exceeds the bound.
    assert!(matches!(BarycentricTable::new(&close), Err(Range)));
    let midpoint = R::from_integer(2).checked_powi(-(bits / 3 + 2))?;
    let right = &midpoint + &midpoint;
    let points = [(R::ZERO, R::ZERO), (right.clone(), right)];
    let table = BarycentricTable::new(&points)?;
    assert_eq!(table.at(&too_small), Err(Range));
    // The value fits but the derivative uses a squared inverse distance.
    assert_eq!(table.at(&midpoint)?, midpoint);
    assert_eq!(table.at_with_derivative(&midpoint), Err(Range));
    Ok(())
}
