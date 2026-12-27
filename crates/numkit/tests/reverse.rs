//! Reverse scalar gradients, repeated sweeps and tape isolation.
#![cfg(feature = "alloc")]

use numkit::{Bid64, ConversionError, Dual, Rational, dec, reverse::Tape};

type Test = Result<(), ConversionError>;

#[test]
fn rational_sweep_and_dual_agree() -> Test {
    // f = ((xy)^2 + xy) / (x - y), sharing xy and both inputs.
    for a in -5..=5 {
        for b in -5..=5 {
            if a == b {
                continue;
            }
            let mut t = Tape::new(7);
            let x = Rational::new(a, 3)?;
            let y = Rational::new(b, 3)?;
            let lhs = t.input(x.clone())?;
            let rhs = t.input(y.clone())?;
            let product = t.mul(&lhs, &rhs)?;
            let square = t.mul(&product, &product)?;
            let sum = t.add(&square, &product)?;
            let difference = t.sub(&lhs, &rhs)?;
            let output = t.div(&sum, &difference)?;
            let forward = |x: Dual<Rational>, y: Dual<Rational>| {
                let p = &x * &y;
                (&p * &p + p) / (x - y)
            };
            let dx = forward(Dual::variable(x.clone()), Dual::constant(y.clone()));
            let dy = forward(Dual::constant(x.clone()), Dual::variable(y.clone()));
            assert_eq!(t.value(&output)?, &dx.value);
            assert_eq!(
                t.gradient(&output, &[&lhs, &rhs])?,
                [dx.derivative.clone(), dy.derivative.clone()]
            );
            assert_eq!(
                t.gradient(&output, &[&rhs, &lhs, &rhs])?,
                [dy.derivative.clone(), dx.derivative, dy.derivative]
            );
            assert_eq!(
                t.gradient(&product, &[&lhs, &rhs, &output])?,
                [y, x, Rational::ZERO]
            );
        }
    }
    Ok(())
}

#[test]
fn reset_capacity_and_foreign_handles() -> Test {
    let mut a = Tape::new(2);
    let mut b = Tape::new(1);
    assert!(a.is_empty());
    let x = a.input(Rational::ONE)?;
    let y = b.input(Rational::ONE)?;
    assert!(matches!(a.add(&x, &y), Err(ConversionError::Invalid)));
    assert_eq!(a.len(), 1);
    let z = a.input(Rational::ZERO)?;
    assert!(matches!(
        a.input(Rational::ONE),
        Err(ConversionError::Range)
    ));
    assert!(matches!(
        a.div(&x, &z),
        Err(ConversionError::DivisionByZero)
    ));
    assert_eq!(a.gradient(&x, &[&y]), Err(ConversionError::Invalid));
    assert_eq!(a.gradient(&x, &[&z, &x])?, [Rational::ZERO, Rational::ONE]);
    let old = x.clone();
    a.reset();
    let new = a.input(Rational::from_integer(7))?;
    assert_eq!(a.value(&x), Err(ConversionError::Invalid));
    assert_eq!(a.gradient(&old, &[&new]), Err(ConversionError::Invalid));
    assert_eq!(a.gradient(&new, &[&x]), Err(ConversionError::Invalid));
    assert_eq!(a.gradient(&new, &[&new])?, [Rational::ONE]);
    assert!(matches!(
        Tape::new(0).input(Rational::ZERO),
        Err(ConversionError::Range)
    ));
    Ok(())
}

#[test]
fn unrelated_nonfinite_nodes_are_skipped() -> Test {
    let mut t = Tape::new(5);
    let x = t.input(Bid64::ONE)?;
    let y = t.input(Bid64::INFINITY)?;
    let _unused = t.mul(&x, &y)?;
    let output = t.mul(&x, &x)?;
    assert_eq!(
        t.gradient(&output, &[&x, &y])?,
        [dec!(2 as Bid64), Bid64::ZERO]
    );
    assert_eq!(t.gradient(&output, &[&output])?, [Bid64::ONE]);
    Ok(())
}

#[test]
fn elementary_functions() -> Test {
    let mut t = Tape::new(8);
    let a = dec!(0.25 as Bid64);
    let x = t.input(a)?;
    let d = Dual::variable(a);
    let e = t.exp(&x)?;
    let log = t.ln(&x)?;
    let s = t.sin(&x)?;
    let c = t.cos(&x)?;
    for (y, reference) in [
        (e, d.try_exp()?),
        (log, d.try_ln()?),
        (s, d.try_sin()?),
        (c, d.try_cos()?),
    ] {
        assert_eq!(*t.value(&y)?, reference.value);
        assert_eq!(t.gradient(&y, &[&x])?, [reference.derivative]);
    }
    let z = t.input(Bid64::ZERO)?;
    assert!(matches!(t.ln(&z), Err(ConversionError::Invalid)));
    assert_eq!(t.len(), 6);
    Ok(())
}
