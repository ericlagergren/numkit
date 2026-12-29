//! Reference values generated independently with mpmath at 120 digits.

use numkit::{
    Context, Decimal,
    real::{DecimalReal as Real, RealError},
};

#[test]
fn elementary_enclosures() -> Result<(), Box<dyn std::error::Error>> {
    for (x, reference) in [
        (
            Real::pi(),
            "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148",
        ),
        (
            Real::e(),
            "2.718281828459045235360287471352662497757247093699959574966967627724076630353547594571382178525166427427466",
        ),
        (
            Real::from(2).ln(),
            "0.693147180559945309417232121458176568075500134360255254120680009493393621969694715605863326996418687542001",
        ),
        (
            Real::from(1).sin(),
            "0.841470984807896506652502321630298999622563060798371065672751709991910404391239668948639743543052695854349",
        ),
        (
            Real::from(1).cos(),
            "0.540302305868139717400936607442976603732310420617922227670097255381100394774471764517951856087183089343571",
        ),
        (
            Real::from(-15).exp(),
            "0.000000305902320501825788371479497702289639370820780818559116559261827397858431374011158158454028625705730",
        ),
    ] {
        let y = x.enclose(100)?;
        let (lo, hi) = y.as_bounds();
        assert!(hi - lo <= Decimal::new(1, 100));
        assert!(y.contains(reference.parse()?), "{y} vs {reference}");
    }
    Ok(())
}

#[test]
fn identities() -> Result<(), RealError> {
    let pi = Real::pi();
    for (x, n) in [
        (pi.clone().sin(), 0),
        (pi.clone().cos(), -1),
        ((pi / Real::from(2)).sin(), 1),
        (Real::from(0).cos(), 1),
        (Real::from(1).ln(), 0),
        (Real::from(-23).exp().ln(), -23),
        (Real::from(256).ln().exp(), 256),
    ] {
        let y = x.enclose(30)?;
        assert!(y.contains(Decimal::from(n)), "{y} vs {n}");
    }
    Ok(())
}

#[test]
fn limits_and_domains() -> Result<(), Box<dyn std::error::Error>> {
    for n in [0, -1] {
        assert_eq!(Real::from(n).ln().enclose(8), Err(RealError::Domain));
    }
    let edge = -Real::from(i32::MIN);
    let y = edge.clone().sin().enclose(20)?;
    assert!(y.contains("-0.97131017579293924282514516".parse()?));
    let large = edge + Real::from(1);
    assert!(
        large
            .clone()
            .cos()
            .enclose(8)?
            .contains("0.945821965".parse()?)
    );
    // Test relative precision here. Absolute precision would demand
    // almost a billion digits before the decimal point.
    assert!(large.exp().bounds_with(&Context::new(40)?)?.as_bounds().0 > &Decimal::ONE);
    Ok(())
}

#[test]
fn refine_before_rejecting_a_broad_argument() -> Result<(), Box<dyn std::error::Error>> {
    let huge = Real::try_from(Decimal::new(1, -50))?;
    let one = (huge.clone() + Real::from(1)) - huge;
    assert!(one.clone().ln().enclose(8)?.contains(Decimal::ZERO));
    assert!(
        one.sin()
            .enclose(8)?
            .contains("0.8414709848078965".parse()?)
    );
    Ok(())
}

#[test]
fn odd_remainders_cover_directed_witnesses_in_both_radices()
-> Result<(), Box<dyn std::error::Error>> {
    use numkit::{
        binary::Float,
        real::{Bounds, RealEndpoint, RealSet, SetImage},
    };

    fn check<T: RealEndpoint + core::fmt::Debug>(
        p: usize,
        exact: impl Fn(T) -> Result<Decimal, numkit::ConversionError>,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let mut count = 0;
        for row in include_str!("odd_tail.txt").lines() {
            let mut fields = row.split_whitespace();
            let n: usize = fields.next().ok_or("stopping term")?.parse()?;
            assert_eq!(n, count / 4 + 2);
            let k: u32 = fields.next().ok_or("exponent")?.parse()?;
            let op = match fields.next() {
                Some("sin") => RealSet::<T>::sin_at,
                Some("sinh") => RealSet::sinh_at,
                Some("tan") => RealSet::tan_at,
                Some("tanh") => RealSet::tanh_at,
                _ => return Err("unknown operation".into()),
            };
            let lo: Decimal = fields.next().ok_or("lower")?.parse()?;
            let hi: Decimal = fields.next().ok_or("upper")?.parse()?;
            assert!(fields.next().is_none() && lo < hi);
            let x = T::from(1.0 / f64::from(1_u32 << k));
            assert_eq!(exact(x.clone())?, Decimal::new(5_i128.pow(k), k as i32));
            let tolerance = Decimal::new(5_i128.pow(k), k as i32 + 14);
            for sign in [-1, 0, 1] {
                let input = match sign {
                    -1 => Bounds::singleton(-x.clone())?,
                    1 => Bounds::singleton(x.clone())?,
                    _ => Bounds::new(-x.clone(), x.clone())?,
                };
                let SetImage::Defined(y) = op(&RealSet::from(input), p)? else {
                    return Err(row.into());
                };
                let (a, b) = y.into_bounds();
                let (a, b) = (exact(a)?, exact(b)?);
                if sign >= 0 {
                    assert!(a <= lo && hi <= b, "{row} at {p}");
                }
                if sign <= 0 {
                    assert!(a <= -hi.clone() && -lo.clone() <= b, "{row} at {p}");
                }
                if sign != 0 {
                    assert!(&b - &a <= tolerance, "{row} at {p}: [{a}, {b}]");
                }
            }
            count += 1;
        }
        assert_eq!(count, 16);
        Ok(())
    }
    check::<Decimal>(16, Ok)?;
    check::<Float>(53, |x| x.to_decimal_exact())
}
