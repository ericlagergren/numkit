//! Round trips and independent checks for three exact polynomial bases.
#![cfg(all(feature = "poly", feature = "solve"))]

use numkit::{ConversionError, Rational as R, RationalPolynomial as P, orthogonal::chebyshev_t};

type Test = Result<(), ConversionError>;

#[test]
fn symbolic_quartic() -> Test {
    // Solved by matching power coefficients with SymPy using chebyshevt
    // and the explicit products of linear factors in the given node order.
    let p = P::new([
        R::new(-2, 3)?,
        R::ZERO,
        R::new(3, 5)?,
        R::ONE,
        R::new(-7, 4)?,
    ]);
    let nodes = [
        R::new(2, 3)?,
        -R::ONE,
        R::new(-3, 5)?,
        R::ZERO,
        R::new(7, 6)?,
    ];
    let values = [
        R::new(-4609, 4860)?,
        R::new(-169, 60)?,
        R::new(-5551, 2500)?,
        R::new(-7, 4)?,
        R::new(-9737, 9720)?,
    ];
    let newton = [
        R::new(-2, 3)?,
        R::new(28, 45)?,
        R::new(-197, 675)?,
        R::new(454, 405)?,
        R::new(-4609, 4860)?,
    ];
    let chebyshev = [
        R::new(-1, 12)?,
        R::ZERO,
        R::new(-1, 30)?,
        R::ONE,
        R::new(-17, 10)?,
    ];
    assert_eq!(p.to_lagrange(&nodes)?, values);
    assert_eq!(P::from_lagrange(&nodes, &values)?, p);
    assert_eq!(p.to_newton(&nodes)?, newton);
    assert_eq!(P::from_newton(&nodes, &newton)?, p);
    assert_eq!(p.to_chebyshev(), chebyshev);
    assert_eq!(P::from_chebyshev(&chebyshev), p);
    Ok(())
}

#[test]
fn empty_zero_and_padding() -> Test {
    assert_eq!(P::from_lagrange(&[], &[])?, P::ZERO);
    assert_eq!(P::from_newton(&[], &[])?, P::ZERO);
    assert_eq!(P::from_chebyshev(&[]), P::ZERO);
    assert!(P::ZERO.to_lagrange(&[])?.is_empty());
    assert!(P::ZERO.to_newton(&[])?.is_empty());
    assert!(P::ZERO.to_chebyshev().is_empty());
    let nodes = [R::ONE, R::ZERO, -R::ONE];
    for c in [R::ZERO, R::ONE, R::new(-17, 37)?] {
        let constant = P::new([c.clone()]);
        let padded = [R::ZERO, R::ZERO, c.clone()];
        let values = vec![c.clone(); 3];
        assert_eq!(constant.to_newton(&nodes)?, padded);
        assert_eq!(P::from_newton(&nodes, &padded)?, constant);
        assert_eq!(constant.to_lagrange(&nodes)?, values);
        assert_eq!(P::from_lagrange(&nodes, &values)?, constant);
        assert_eq!(P::from_chebyshev(&padded), constant);
        assert_eq!(constant.to_chebyshev(), constant.coefficients());
        assert_eq!(
            P::from_newton(&[R::ZERO], core::slice::from_ref(&c))?,
            constant
        );
        assert_eq!(P::from_lagrange(&[R::ZERO], &[c])?, constant);
    }
    Ok(())
}

#[test]
fn reject_ambiguous_grids_and_incompatible_lengths() -> Test {
    let nodes = [R::new(1, 3)?, R::ONE, R::new(2, 6)?];
    let p = P::new([R::ONE, R::ZERO]);
    assert_eq!(p.to_newton(&nodes), Err(ConversionError::Invalid));
    assert_eq!(p.to_lagrange(&nodes), Err(ConversionError::Invalid));
    for short in [&nodes[..1], &nodes[..0]] {
        assert_eq!(p.to_newton(short), Err(ConversionError::Invalid));
        assert_eq!(p.to_lagrange(short), Err(ConversionError::Invalid));
    }
    for (x, c) in [
        (nodes.as_slice(), nodes.as_slice()),
        (&nodes[..1], &nodes[..2]),
        (&nodes[..2], &nodes[..1]),
    ] {
        assert_eq!(P::from_newton(x, c), Err(ConversionError::Invalid));
        assert_eq!(P::from_lagrange(x, c), Err(ConversionError::Invalid));
    }
    Ok(())
}

#[test]
fn node_basis_vectors_and_permutations() -> Test {
    let mut nodes = [R::new(-2, 5)?, R::ONE, R::ZERO, R::new(3, 7)?, -R::ONE];
    let x = R::new(7, 4)?;
    for _ in 0..nodes.len() {
        nodes.rotate_left(1);
        let mut product = P::new([R::ONE]);
        for (i, a) in nodes.iter().enumerate() {
            let mut unit = vec![R::ZERO; nodes.len()];
            unit[nodes.len() - i - 1] = R::ONE;
            assert_eq!(P::from_newton(&nodes, &unit)?, product);
            assert_eq!(product.to_newton(&nodes)?, unit);
            product *= P::new([R::ONE, -a]);
            unit.reverse();
            let cardinal = P::from_lagrange(&nodes, &unit)?;
            assert_eq!(cardinal.to_lagrange(&nodes)?, unit);
            let mut expected = R::ONE;
            for b in nodes.iter().filter(|b| *b != a) {
                expected *= (&x - b) / (a - b);
            }
            assert_eq!(cardinal.evaluate(&x), expected);
        }
    }
    Ok(())
}

#[test]
fn chebyshev_matches_scalar_recurrence() -> Test {
    for n in 0..=19 {
        let mut unit = vec![R::ZERO; n + 1];
        unit[0] = R::ONE;
        let t = P::from_chebyshev(&unit);
        assert_eq!(t.to_chebyshev(), unit);
        for x in [-R::ONE, R::new(3, 7)?, R::ZERO, R::ONE, R::new(-4, 3)?] {
            assert_eq!(t.evaluate(&x), chebyshev_t(n as u32, &x)?);
        }
    }
    Ok(())
}

#[test]
fn dense_round_trips_with_spare_nodes_and_large_components() -> Test {
    let large = R::from_integer(i128::MAX);
    let mut coefficients = vec![&large * &large];
    let mut nodes = vec![R::ZERO, R::ONE];
    for k in 1..=14 {
        coefficients.push(R::new(3 * k - 22, k as u128 + 1)?);
        nodes.push(R::new(-k, k as u128 + 1)?);
        nodes.rotate_right(1);
        let p = P::new(coefficients.clone());
        let newton = p.to_newton(&nodes)?;
        assert_eq!(newton[0], R::ZERO);
        assert_eq!(P::from_newton(&nodes, &newton)?, p);
        assert_eq!(P::from_lagrange(&nodes, &p.to_lagrange(&nodes)?)?, p);
        assert_eq!(P::from_chebyshev(&p.to_chebyshev()), p);
    }
    Ok(())
}
