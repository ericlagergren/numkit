//! Quantization, exact totals and stream replay for Dirichlet sampling.

use numkit::{Context, ConversionError::NonFinite, Decimal as D};

use super::{Invalid, Pcg32, Range, Test};

#[test]
fn simplex_reference_and_quantum() -> Test {
    // PCG(42,54). Independent bisections of the regularized gamma
    // integrals at 150 and 210 decimal digits. Round to places + 24
    // digits then normalize and apportion with Python Fraction.
    let shapes = [D::new(5, 1), D::ONE, D::new(25, 1), D::from(4)];
    let mut raw = Pcg32::new(42, 54)?;
    let mut count = 0;
    for row in include_str!("dirichlet.txt").lines() {
        let mut fields = row.split('|');
        let places = fields.next().ok_or("missing precision")?.parse::<usize>()?;
        let expected = fields.map(str::parse).collect::<Result<Vec<D>, _>>()?;
        let mut g = raw.clone();
        let sample = g.dirichlet(&shapes, places)?;
        assert_eq!(sample, expected);
        assert!(sample.iter().all(|x| x.exponent() == -(places as i64)));
        assert_eq!(sample.iter().sum::<D>(), D::ONE);
        let mut replay = raw.clone();
        replay.advance(8);
        assert_eq!(g, replay);
        if places == 72 {
            raw = replay;
        }
        count += 1;
    }
    assert_eq!(count, 6);
    Ok(())
}

#[test]
fn largest_dimension_and_one_unit_bound() -> Test {
    let shapes = vec![D::ONE; 64];
    let mut g = Pcg32::new(10, 123)?;
    g.advance(u64::MAX - 9);
    let mut replay = g.clone();
    let values = g.dirichlet(&shapes, 1)?;
    let weights = shapes
        .iter()
        .map(|a| replay.gamma(a, &D::ONE, 25))
        .collect::<Result<Vec<_>, _>>()?;
    assert_eq!(g, replay);
    assert_eq!(values.len(), 64);
    assert_eq!(values.iter().sum::<D>(), D::ONE);
    // All weights are positive. At most ten shares can get tenths.
    assert!(weights.iter().all(|x| x > &D::ZERO));
    assert!(values.iter().filter(|v| v.is_zero()).count() >= 54);
    let total = weights.iter().sum::<D>();
    let mut exact = Context::UNLIMITED;
    let bound = exact.mul(&D::new(1, 1), &total);
    for (x, w) in values.iter().zip(weights) {
        assert!(x >= &D::ZERO && x <= &D::ONE);
        assert_eq!(x.exponent(), -1);
        let scaled = exact.mul(x, &total);
        let err = exact.sub(&scaled, &w);
        assert!(err > -&bound && err < bound);
    }
    Ok(())
}

#[test]
fn invalid_shapes_and_unalignable_draws_restore_the_stream() -> Test {
    let original = Pcg32::new(42, 54)?;
    let mut g = original.clone();
    assert_eq!(g.dirichlet(&[], 3), Err(Invalid));
    assert_eq!(g.dirichlet(&[D::ONE], 3), Err(Invalid));
    assert_eq!(g.dirichlet(&vec![D::ONE; 65], 3), Err(Range));
    for p in [0, 73, usize::MAX] {
        assert_eq!(g.dirichlet(&[D::ONE, D::ONE], p), Err(Range));
    }
    for (x, error) in [
        (D::NAN, NonFinite),
        (D::INFINITY, NonFinite),
        (-D::ZERO, Invalid),
        (-D::ONE, Invalid),
        (D::new(1, 17), Range),
        (D::from(1_000_001), Range),
        (format!("1.{}", "0".repeat(128)).parse()?, Range),
    ] {
        assert_eq!(g.dirichlet(&[D::ONE, x], 3), Err(error));
    }
    assert_eq!(g, original);
    let shapes = [D::ONE, D::new(1, 5)];
    let mut replay = original.clone();
    // Both scalar draws succeed. The disparity appears only after
    // the last draw, when the coefficients would have to be aligned.
    let a = replay.gamma(&shapes[0], &D::ONE, 27)?;
    let b = replay.gamma(&shapes[1], &D::ONE, 27)?;
    assert!(a.exponent().abs_diff(b.exponent()) > 4096);
    assert_eq!(g.dirichlet(&shapes, 3), Err(Range));
    assert_eq!(g, original);
    let concentrated = g.dirichlet(&[D::ONE, D::new(1, 3)], 3)?;
    assert_eq!(concentrated, [D::ONE, D::ZERO]);
    assert_eq!(g, replay);
    Ok(())
}
