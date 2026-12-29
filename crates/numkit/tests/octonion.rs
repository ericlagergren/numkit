//! Independent Fano table and exact identities in the rational octonions.
#![cfg(feature = "alloc")]

use numkit::{ConversionError, Octonion as O, Quaternion as H, Rational as Q};

type Test = Result<(), ConversionError>;

#[test]
fn oriented_fano_table() {
    for unit in [O::I, O::J, O::K, O::L, O::IL, O::JL, O::KL] {
        assert_eq!(O::ONE * &unit, unit);
        assert_eq!(&unit * O::ONE, unit);
        assert_eq!(&unit * &unit, -O::ONE);
        assert_eq!(unit.conj(), -unit);
    }
    for [a, b, c] in [
        [O::I, O::J, O::K],
        [O::I, O::L, O::IL],
        [O::J, O::L, O::JL],
        [O::K, O::L, O::KL],
        [O::I, O::KL, O::JL],
        [O::J, O::IL, O::KL],
        [O::K, O::JL, O::IL],
    ] {
        for (x, y, z) in [(&a, &b, &c), (&b, &c, &a), (&c, &a, &b)] {
            assert_eq!(x * y, *z);
            assert_eq!(y * x, -z);
        }
    }
    assert_eq!(O::ONE * O::ONE, O::ONE);
}

#[test]
fn grouping_changes_the_result() {
    assert_eq!((O::I * O::J) * O::L, O::KL);
    assert_eq!(O::I * (O::J * O::L), -O::KL);
    let mut left = O::I;
    left *= O::J;
    left *= &O::L;
    assert_eq!(left, O::KL);
    let terms = [O::I, O::J, O::KL];
    assert_eq!(terms.iter().sum::<O>(), O::I + O::J + O::KL);
    assert_eq!(terms.into_iter().sum::<O>(), O::I + O::J + O::KL);
    assert_eq!(core::iter::empty::<O>().sum::<O>(), O::ZERO);
}

fn values() -> Result<[O; 6], ConversionError> {
    let a = H::new(Q::new(2, 3)?, Q::new(-5, 7)?, Q::new(4, 5)?, Q::new(7, 8)?);
    let b = H::new(Q::new(-1, 9)?, Q::new(2, 5)?, Q::new(3, 4)?, Q::new(1, 2)?);
    Ok([
        O::ZERO,
        O::I,
        O::J,
        O::L,
        O::new(a.clone(), b.clone()),
        O::new(b, -a),
    ])
}

#[test]
fn alternative_and_moufang_laws() -> Test {
    let cases = values()?;
    for x in &cases {
        for y in &cases {
            assert_eq!((x * x) * y, x * (x * y));
            assert_eq!((y * x) * x, y * (x * x));
            assert_eq!((x * y) * x, x * (y * x));
            for z in &cases {
                assert_eq!((x * y) * (z * x), x * ((y * z) * x));
                assert_eq!(x * (y * (x * z)), ((x * y) * x) * z);
                assert_eq!(((z * x) * y) * x, z * (x * (y * x)));
                assert_eq!(x * (y + z), (x * y) + (x * z));
                assert_eq!((x + y) * z, (x * z) + (y * z));
            }
        }
    }
    Ok(())
}

#[test]
fn norm_conjugation_and_inverse() -> Test {
    assert_eq!(
        O::ZERO.checked_recip(),
        Err(ConversionError::DivisionByZero)
    );
    let mut cases = values()?.to_vec();
    let huge = Q::from_integer(2).checked_powi(1025)?;
    cases.push(O::new(H::from(huge.checked_recip()?), H::from(huge)));
    for x in &cases {
        let norm = x.norm_sqr();
        assert_eq!(norm == Q::ZERO, *x == O::ZERO);
        assert_eq!(x.conj().conj(), *x);
        assert_eq!(x * x.conj(), O::from(norm.clone()));
        assert_eq!(x.conj() * x, O::from(norm.clone()));
        for y in &cases {
            assert_eq!((x * y).norm_sqr(), &norm * y.norm_sqr());
            assert_eq!((x * y).conj(), y.conj() * x.conj());
            assert_eq!((x + y) - y, *x);
        }
        if x != &O::ZERO {
            let inv = x.checked_recip()?;
            assert_eq!(x * &inv, O::ONE);
            assert_eq!(&inv * x, O::ONE);
            for y in &cases {
                assert_eq!(&inv * (x * y), *y);
                assert_eq!((y * x) * &inv, *y);
            }
        }
    }
    Ok(())
}

#[test]
fn embedded_quaternion_products() -> Test {
    let cases = values()?;
    for x in &cases {
        for y in &cases {
            let a = O::from(x.a.clone());
            let b = O::from(y.b.clone());
            assert_eq!(a * b, O::from(&x.a * &y.b));
        }
    }
    Ok(())
}
