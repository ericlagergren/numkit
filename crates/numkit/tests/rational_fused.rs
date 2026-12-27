//! Exact product combinations and single-budget arithmetic.
use core::cmp::Ordering;

use numkit::{
    ConversionError::{self, DivisionByZero, Range},
    Fixed256, Rational32, Rational64, Rational128, Rational256, RationalContext, RationalRounding,
    Status,
};

#[test]
fn cancellation_before_storage() -> Result<(), ConversionError> {
    macro_rules! check {
        ($ty:ty,$min:expr,$max:expr) => {{
            let x = <$ty>::from_integer($max);
            let y = <$ty>::from_integer($min);
            let two = <$ty>::from(Rational32::from_integer(2));
            let neg = <$ty>::from(Rational32::from_integer(-1));
            let zero = <$ty>::ZERO;
            assert_eq!(x.checked_mul(two), Err(Range));
            assert_eq!(x.checked_mul_sub(two, x)?, x);
            assert_eq!(x.checked_mul_add(two, y)?, x.checked_sub(<$ty>::ONE)?);
            assert_eq!(y.checked_mul_sub(two, y)?, y);
            assert_eq!(x.checked_mul_div(two, two)?, x);
            assert_eq!(y.checked_mul_div(y, y)?, y);
            assert_eq!(x.checked_mul_div(zero, zero), Err(DivisionByZero));
            assert_eq!(x.checked_mul_sub_mul(y, y, x)?, zero);
            assert_eq!(x.checked_mul_add_mul(two, x, neg)?, x);
            assert_eq!(y.checked_mul_add_mul(y, y, y), Err(Range));
            assert_eq!(x.cmp_products(y, y, x), Ordering::Equal);
            assert_eq!(y.cmp_products(y, x, x), Ordering::Greater);
            assert_eq!(x.cmp_products(y, y, y), Ordering::Less);
            assert_eq!(y.cmp_products(zero, x, zero), Ordering::Equal);
        }};
    }
    check!(Rational32, i32::MIN, i32::MAX);
    check!(Rational64, i64::MIN, i64::MAX);
    check!(Rational128, i128::MIN, i128::MAX);
    check!(Rational256, Fixed256::MIN, Fixed256::MAX);
    Ok(())
}

#[test]
fn fraction_vectors() -> Result<(), ConversionError> {
    // Python fractions.Fraction with shared denominators and cross-cancellation.
    for ([a, b, c, d], answers) in [
        (
            ["-22/7", "5/12", "-13/12", "7/11"],
            ["-67/28", "-19/84", "110/91", "-1847/924", "-191/308"],
        ),
        (
            ["8/45", "225/4", "25/6", "-12/5"],
            ["85/6", "35/6", "12/5", "0", "20"],
        ),
        (
            [
                "-1000000007/1234567891",
                "4000000000/1000000007",
                "17/1234567891",
                "10000000/17",
            ],
            [
                "-3999999983/1234567891",
                "-4000000017/1234567891",
                "-4000000000/17",
                "-3990000000/1234567891",
                "-4010000000/1234567891",
            ],
        ),
    ] {
        let a = a.parse::<Rational64>()?;
        let (b, c, d) = (b.parse()?, c.parse()?, d.parse()?);
        let actual = [
            a.checked_mul_add(b, c)?,
            a.checked_mul_sub(b, c)?,
            a.checked_mul_div(b, c)?,
            a.checked_mul_add_mul(b, c, d)?,
            a.checked_mul_sub_mul(b, c, d)?,
        ];
        assert_eq!(actual.map(|x| x.to_string()), answers);
    }
    Ok(())
}

#[test]
fn budget_once() -> Result<(), ConversionError> {
    let cx = RationalContext::new(2, 2, RationalRounding::Nearest)?;
    let [x, y, z] = [10, 2, 19].map(Rational32::from_integer);
    assert_eq!(x.mul_round(y, cx)?.0, Rational32::from_integer(3));
    assert_eq!(x.mul_sub_round(y, z, cx)?, (Rational32::ONE, Status::EMPTY));
    assert_eq!(
        x.mul_div_round(y, Rational32::ZERO, cx),
        Err(DivisionByZero)
    );
    let min = Rational32::from_integer(i32::MIN);
    let max = Rational32::from_integer(i32::MAX);
    let floor = RationalContext::new(32, 32, RationalRounding::Floor)?;
    let ceil = RationalContext::new(32, 32, RationalRounding::Ceiling)?;
    assert_eq!(min.mul_sub_round(y, min, floor)?, (min, Status::EMPTY));
    assert_eq!(min.mul_sub_round(y, Rational32::ZERO, floor), Err(Range));
    assert_eq!(max.mul_add_round(y, Rational32::ZERO, ceil), Err(Range));
    assert_eq!(
        max.mul_add_round(y, Rational32::ZERO, floor)?,
        (max, Status::INEXACT | Status::ROUNDED)
    );
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn all_budgets_against_exact_reference() -> Result<(), ConversionError> {
    use numkit::Rational;
    let mut state = 71331u64;
    let mut word = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        state
    };
    let mut ratio = || {
        Rational256::new(
            Fixed256::from_raw([word(), word(), word(), word()]),
            [word(), word(), word(), word()],
        )
    };
    let edge = Rational256::new(Fixed256::MIN, [u64::MAX; 4])?;
    for i in 0..20 {
        let [a, b, c, d] = match i {
            0 => [edge; 4],
            1 => [edge, Rational256::ZERO, edge, edge],
            2 => [edge, edge, Rational256::ZERO, edge],
            _ => [ratio()?, ratio()?, ratio()?, ratio()?],
        };
        let [p, q, r, s] = [a, b, c, d].map(Rational::from);
        assert_eq!(a.cmp_products(b, c, d), p.cmp_products(&q, &r, &s));
        assert_eq!(
            a.checked_mul_add_mul(b, c, d),
            Rational256::try_from(p.mul_add_mul(&q, &r, &s))
        );
        assert_eq!(
            a.checked_mul_sub_mul(b, c, d),
            Rational256::try_from(p.mul_sub_mul(&q, &r, &s))
        );
        for mode in [
            RationalRounding::Nearest,
            RationalRounding::Floor,
            RationalRounding::Ceiling,
        ] {
            let cx = RationalContext::new(161, 159, mode)?;
            let narrow = |(x, flags): (Rational, Status)| Ok((Rational256::try_from(x)?, flags));
            assert_eq!(
                a.mul_add_round(b, c, cx),
                cx.mul_add(&p, &q, &r).and_then(narrow)
            );
            assert_eq!(
                a.mul_sub_round(b, c, cx),
                cx.mul_sub(&p, &q, &r).and_then(narrow)
            );
            assert_eq!(
                a.mul_div_round(b, c, cx),
                cx.mul_div(&p, &q, &r).and_then(narrow)
            );
            assert_eq!(
                a.mul_add_mul_round(b, c, d, cx),
                cx.mul_add_mul(&p, &q, &r, &s).and_then(narrow)
            );
            assert_eq!(
                a.mul_sub_mul_round(b, c, d, cx),
                cx.mul_sub_mul(&p, &q, &r, &s).and_then(narrow)
            );
        }
    }
    Ok(())
}
