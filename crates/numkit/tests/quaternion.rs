//! Exact Hamilton products and inverses.
#![cfg(feature = "alloc")]

use numkit::{Complex, ConversionError, Quaternion as H, Rational as Q};

type Test = Result<(), ConversionError>;
type Matrix = [[Complex<Q>; 2]; 2];

#[test]
fn basis_table() {
    let basis = [H::ONE, H::I, H::J, H::K];
    let table = [
        basis.clone(),
        [H::I, -H::ONE, H::K, -H::J],
        [H::J, -H::K, -H::ONE, H::I],
        [H::K, H::J, -H::I, -H::ONE],
    ];
    for (x, row) in basis.iter().zip(table) {
        for (y, expected) in basis.iter().zip(row) {
            assert_eq!(x * y, expected);
            let mut assigned = x.clone();
            assigned *= y;
            assert_eq!(assigned, expected);
        }
    }
}

#[test]
fn reductions_preserve_order() {
    let units = [H::I, H::J, H::K];
    assert_eq!(units.iter().product::<H>(), -H::ONE);
    assert_eq!(units.clone().into_iter().rev().product::<H>(), H::ONE);
    assert_eq!(units.iter().sum::<H>(), H::I + H::J + H::K);
    assert_eq!(units.into_iter().sum::<H>(), H::I + H::J + H::K);
    assert_eq!(core::iter::empty::<H>().sum::<H>(), H::ZERO);
    assert_eq!(core::iter::empty::<&H>().product::<H>(), H::ONE);
}

// Represent z + w j by the complex matrix [[z, w], [−conj(w), conj(z)]].
fn matrix(q: &H) -> Matrix {
    let z = Complex::new(q.re.clone(), q.i.clone());
    let w = Complex::new(q.j.clone(), q.k.clone());
    [[z.clone(), w.clone()], [-w.conj(), z.conj()]]
}

fn multiply([[a, b], [c, d]]: Matrix, [[e, f], [g, h]]: Matrix) -> Matrix {
    [
        [&a * &e + &b * &g, a * &f + b * &h],
        [&c * e + &d * g, c * f + d * h],
    ]
}

#[test]
fn complex_matrix_products() -> Test {
    let huge = Q::from_integer(2).checked_powi(1025)?;
    let small = huge.checked_recip()?;
    let mut values = vec![H::new(huge, small, Q::new(-4, 9)?, Q::new(3, 7)?)];
    for a in -1..=1 {
        for b in -1..=1 {
            for c in -1..=1 {
                for d in -1..=1 {
                    values.push(H::new(
                        Q::new(a, 2)?,
                        Q::new(b, 3)?,
                        Q::new(c, 5)?,
                        Q::new(d, 7)?,
                    ));
                }
            }
        }
    }
    for x in &values {
        let norm = H::from(x.norm_sqr());
        assert_eq!(x * x.conj(), norm);
        assert_eq!(x.conj() * x, norm);
        assert_eq!(x.conj().conj(), *x);
        if x != &H::ZERO {
            let inverse = x.checked_recip()?;
            assert_eq!(x * &inverse, H::ONE);
            assert_eq!(inverse * x, H::ONE);
        }
        for y in &values {
            assert_eq!(matrix(&(x * y)), multiply(matrix(x), matrix(y)));
        }
    }
    assert_eq!(
        H::ZERO.checked_recip(),
        Err(ConversionError::DivisionByZero)
    );
    Ok(())
}

#[test]
fn rational_identities() -> Test {
    let values = [
        H::ZERO,
        H::I,
        H::J,
        H::K,
        H::from(Q::new(-2, 3)?),
        H::new(Q::new(1, 2)?, Q::new(-2, 3)?, Q::new(4, 5)?, Q::new(-6, 7)?),
    ];
    for x in &values {
        for y in &values {
            let mut sum = x.clone();
            sum += y;
            assert_eq!(&sum - y, *x);
            sum -= x;
            assert_eq!(sum, *y);
            assert_eq!((x * y).conj(), y.conj() * x.conj());
            assert_eq!((x * y).norm_sqr(), x.norm_sqr() * y.norm_sqr());
            for z in &values {
                assert_eq!(x * (y * z), (x * y) * z);
                assert_eq!(x * (y + z), x * y + x * z);
                assert_eq!((x + y) * z, x * z + y * z);
            }
        }
    }
    Ok(())
}

#[test]
fn quarter_turn_about_k() -> Test {
    let q = H::ONE + H::K;
    let v = H::new(Q::ZERO, Q::new(1, 3)?, Q::new(-2, 7)?, Q::from_integer(4));
    let inverse = q.checked_recip()?;
    // Rotation about the third axis through +90° sends (x,y,z) to (−y,x,z).
    let rotated = &q * &v * &inverse;
    assert_eq!(rotated, H::new(Q::ZERO, -&v.j, v.i.clone(), v.k.clone()));
    assert_eq!(inverse * rotated * q, v);
    Ok(())
}
