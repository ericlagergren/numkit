//! Principal inverse functions, branch sides, poles and large and tiny arguments.

use numkit::{
    Complex, ConversionError, DecimalFloat, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, d32, d64, d96,
    d128, d256, dec,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[track_caller]
fn close<T: DecimalFloat + core::fmt::Debug>(actual: T, reference: T, case: &str) {
    let mut l = reference.next_down();
    let mut h = reference.next_up();
    for _ in 1..12 {
        l = l.next_down();
        h = h.next_up();
    }
    assert!(
        actual >= l && actual <= h,
        "{case} got {actual:?} expected {reference:?}"
    );
}

#[test]
fn mpmath_cartesian_components() -> Test {
    macro_rules! cases {
        ($ty:ty) => {
            for row in include_str!("complex_inverse.txt").lines() {
                let mut fields = row.split_whitespace();
                let mut take = || fields.next().unwrap().parse::<$ty>().unwrap();
                let z = Complex::new(take(), take());
                for (name, w) in [
                    ("asin", z.try_asin()?),
                    ("acos", z.try_acos()?),
                    ("atan", z.try_atan()?),
                    ("asinh", z.try_asinh()?),
                    ("acosh", z.try_acosh()?),
                    ("atanh", z.try_atanh()?),
                ] {
                    let case = format!("{name}({z:?})");
                    close(w.re, take(), &case);
                    close(w.im, take(), &case);
                }
            }
        };
    }
    cases!(d32);
    cases!(Dpd32);
    cases!(d64);
    cases!(Dpd64);
    cases!(d96);
    cases!(Dpd96);
    cases!(d128);
    cases!(Dpd128);
    cases!(d256);
    cases!(Dpd256);
    Ok(())
}

#[test]
fn signed_cuts_and_poles() -> Test {
    for zero in [d64::ZERO, -d64::ZERO] {
        let sign = zero.is_sign_negative();
        for x in [dec!(2 as d64), dec!(-2 as d64)] {
            let z = Complex::new(x, zero);
            let a = z.try_asin()?;
            let c = z.try_acos()?;
            let h = z.try_acosh()?;
            let t = z.try_atanh()?;
            assert_eq!(a.im.is_sign_negative(), sign);
            assert_ne!(c.im.is_sign_negative(), sign);
            assert_eq!(h.im.is_sign_negative(), sign);
            assert_eq!(t.im.is_sign_negative(), sign);
            assert!(!h.re.is_sign_negative());
            assert_eq!(c.re.is_zero(), !x.is_sign_negative());
            let rotated = Complex::new(zero, x);
            assert_eq!(rotated.try_atan()?.re.is_sign_negative(), sign);
            assert_eq!(rotated.try_asinh()?.re.is_sign_negative(), sign);
        }
        let p = Complex::new(d64::ONE, zero).try_atanh()?;
        assert!(p.re.is_infinite() && p.im.is_zero());
        assert_eq!(p.im.is_sign_negative(), sign);
        let q = Complex::new(zero, -d64::ONE).try_atan()?;
        assert!(q.im.is_infinite() && q.im.is_sign_negative() && q.re.is_zero());
        assert_eq!(q.re.is_sign_negative(), sign);
    }
    Ok(())
}

#[test]
fn extremes_and_nonfinite_inputs() -> Test {
    let large = Complex::new(d32::MAX, d32::MAX);
    for w in [
        large.try_asin()?,
        large.try_atanh()?,
        large.try_acosh()?,
        large.try_atan()?,
    ] {
        assert!(w.re.is_finite() && w.im.is_finite());
    }
    let near = Complex::new(d32::ONE, d32::ZERO.next_up());
    assert!(near.try_atanh()?.re.is_finite());
    let a = near.try_asin()?;
    assert!(a.im > d32::ZERO);
    for x in [d32::INFINITY, d32::NAN] {
        let z = Complex::new(d32::ONE, x);
        for r in [
            z.try_asin(),
            z.try_acos(),
            z.try_atan(),
            z.try_asinh(),
            z.try_acosh(),
            z.try_atanh(),
        ] {
            assert_eq!(r, Err(ConversionError::NonFinite));
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn decimal_default_precision() -> Test {
    use numkit::{Context, Decimal};
    let mut fields = include_str!("complex_inverse.txt").split_whitespace();
    let mut take = || fields.next().unwrap().parse::<Decimal>().unwrap();
    let z = Complex::new(take(), take());
    let mut cx = Context::DECIMAL128;
    for v in [
        z.try_asin()?,
        z.try_acos()?,
        z.try_atan()?,
        z.try_asinh()?,
        z.try_acosh()?,
        z.try_atanh()?,
    ] {
        close(v.re, cx.round(&take()), "Decimal real");
        close(v.im, cx.round(&take()), "Decimal imaginary");
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn distant_decimal_components_keep_the_reciprocal() -> Test {
    use numkit::Decimal;
    let large: Decimal = "1e600000000000000000".parse()?;
    let tiny: Decimal = "1e-600000000000000000".parse()?;
    for (x, expected) in [(large.clone(), tiny.clone()), (-large, -tiny)] {
        let h = Complex::new(x.clone(), Decimal::ONE).try_atanh()?;
        assert_eq!(h.re, expected);
        assert!(h.im.is_finite());
        let t = Complex::new(Decimal::ONE, x).try_atan()?;
        assert_eq!(t.im, expected);
        assert!(t.re.is_finite());
    }
    Ok(())
}
