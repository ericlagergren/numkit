//! Generic arithmetic agrees with the operators of the same type.
#![cfg(test)]

#[path = "num_traits_ops/constants.rs"]
mod constants;
#[path = "num_traits_ops/order.rs"]
mod order;

use core::{
    fmt::Debug,
    ops::{Div, Neg, Rem},
};
use std::panic::{AssertUnwindSafe, catch_unwind};

use num_traits::{
    Bounded, CheckedAdd, CheckedDiv, CheckedEuclid, CheckedMul, CheckedNeg, CheckedRem, CheckedSub,
    ConstOne, ConstZero, Euclid, Inv, Num, One, Pow, Signed, Zero,
};
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Rounding,
    Scaled96, Scaled128, Scaled256,
};

fn parse<T: core::str::FromStr<Err: Debug>>(s: &str) -> T {
    s.parse().unwrap()
}

/// A checked method gives None exactly where the operator panics. Debug
/// output also covers the scale and the sign of zero.
fn agree<T: Debug>(checked: Option<T>, operator: impl FnOnce() -> T) {
    let plain = catch_unwind(AssertUnwindSafe(operator)).ok();
    assert_eq!(format!("{checked:?}"), format!("{plain:?}"));
}

fn checked<T>(values: &[T])
where
    T: CheckedAdd
        + CheckedSub
        + CheckedMul
        + CheckedDiv
        + CheckedRem
        + CheckedNeg
        + Neg<Output = T>
        + Copy
        + Debug,
{
    for &x in values {
        agree(x.checked_neg(), || -x);
        for y in values {
            agree(x.checked_add(y), || x + *y);
            agree(x.checked_sub(y), || x - *y);
            agree(x.checked_mul(y), || x * *y);
            agree(x.checked_div(y), || x / *y);
            agree(x.checked_rem(y), || x % *y);
        }
    }
}

/// Bounds, zero, and ordinary values with ties after division by two.
fn edges<T>()
where
    T: CheckedAdd
        + CheckedSub
        + CheckedMul
        + CheckedDiv
        + CheckedRem
        + CheckedNeg
        + CheckedEuclid
        + Bounded
        + Zero
        + Neg<Output = T>
        + core::str::FromStr<Err: Debug>
        + PartialOrd
        + Copy
        + Debug,
{
    let mut values = vec![T::min_value(), T::max_value(), T::zero()];
    values.extend(["1000", "-1000", "2000", "-3000", "5000", "7000"].map(parse::<T>));
    checked(&values);
    euclid(&values);
}

/// The infallible quotient panics exactly where the checked one gives None.
fn euclid<T: CheckedEuclid + Zero + Neg<Output = T> + PartialOrd + Copy + Debug>(values: &[T]) {
    for &x in values {
        for y in values {
            agree(x.checked_div_euclid(y), || x.div_euclid(y));
            agree(x.checked_rem_euclid(y), || x.rem_euclid(y));
            agree(x.checked_div_rem_euclid(y), || x.div_rem_euclid(y));
            let Some(r) = x.checked_rem_euclid(y) else {
                continue;
            };
            assert!(r >= T::zero());
            assert!(if *y < T::zero() { -r > *y } else { r < *y });
            assert!(
                x.checked_div_rem_euclid(y)
                    .is_none_or(|(q, s)| { Some(q) == x.checked_div_euclid(y) && s == r })
            );
        }
    }
}

#[test]
fn checked_fixed_point() {
    edges::<Fixed32<2>>();
    edges::<Fixed64<4>>();
    edges::<Fixed64<-3>>();
    edges::<Fixed96<6>>();
    edges::<Fixed128<0>>();
    edges::<Fixed256<20>>();
    edges::<Numeric<9, 2>>();
    edges::<Numeric<30, 6>>();
    edges::<Numeric<76, 6>>();
    edges::<Scaled96>();
    edges::<Scaled128>();
    edges::<Scaled256>();
    edges::<Compact64>();
    edges::<DotNetDecimal>();
}

/// Products and quotients round once, to nearest with ties to even.
fn ties<T>()
where
    T: CheckedMul + CheckedDiv + core::str::FromStr<Err: Debug> + PartialEq + Debug,
{
    let n = parse::<T>;
    for (x, y, z) in [
        ("0.05", "0.1", "0"),
        ("0.15", "0.1", "0.02"),
        ("-0.25", "0.1", "-0.02"),
    ] {
        assert_eq!(n(x).checked_mul(&n(y)), Some(n(z)));
        assert_eq!(n(x).checked_div(&n("10")), Some(n(z)));
    }
    assert_eq!(n("1").checked_div(&n("0")), None);
}

#[test]
fn rounding() {
    ties::<Fixed32<2>>();
    ties::<Fixed64<2>>();
    ties::<Fixed96<2>>();
    ties::<Fixed128<2>>();
    ties::<Fixed256<2>>();
    ties::<Numeric<9, 2>>();
    ties::<Numeric<50, 2>>();
}

#[test]
fn signed_minima() {
    fn minimum<T: Bounded + CheckedNeg + CheckedSub + CheckedAdd + PartialEq + Debug>() {
        assert_eq!(T::min_value().checked_neg(), None);
        let sum = T::min_value().checked_add(&T::max_value()).unwrap();
        assert_eq!(sum.checked_add(&T::max_value()).unwrap().checked_neg(), {
            let one = sum.checked_neg().unwrap();
            one.checked_sub(&T::max_value())
        });
    }
    minimum::<Fixed32<2>>();
    minimum::<Fixed64<2>>();
    minimum::<Fixed96<2>>();
    minimum::<Fixed128<2>>();
    minimum::<Fixed256<2>>();
    // The remainder of the minimum fits although its quotient does not.
    let (x, y) = (Fixed64::<0>::MIN, Fixed64::<0>::from_raw(-1));
    assert_eq!(CheckedDiv::checked_div(&x, &y), None);
    assert_eq!(CheckedRem::checked_rem(&x, &y), Some(Fixed64::ZERO));
    assert_eq!(CheckedEuclid::checked_div_euclid(&x, &y), None);
    assert_eq!(
        CheckedEuclid::checked_rem_euclid(&x, &y),
        Some(Fixed64::ZERO)
    );
    // The symmetric formats negate every value.
    assert_eq!(
        CheckedNeg::checked_neg(&DotNetDecimal::MIN),
        Some(DotNetDecimal::MAX)
    );
    assert_eq!(
        CheckedNeg::checked_neg(&Numeric::<9, 2>::MIN),
        Some(Numeric::MAX)
    );
}

#[test]
fn inherent_methods_win() -> Result<(), ConversionError> {
    // Both signatures stay available with every trait in scope.
    let x = Fixed64::<2>::from_raw(15);
    let y = Fixed64::<2>::from_raw(10);
    assert_eq!(x.checked_mul(y, Rounding::Down)?.raw(), 1);
    assert_eq!(x.checked_div(y, Rounding::Up)?.raw(), 150);
    assert_eq!(x.checked_add(y)?.raw(), 25);
    assert_eq!(x.checked_neg()?.raw(), -15);
    assert_eq!(x.checked_rem_euclid(y)?.raw(), 5);
    assert!(Fixed64::<2>::ZERO.is_zero() && !x.is_zero());
    assert_eq!(CheckedMul::checked_mul(&x, &y).map(Fixed64::raw), Some(2));
    Ok(())
}

/// Adding zero and multiplying by one change neither value nor scale.
fn identities<T>(values: &[&str])
where
    T: Zero + ConstZero + One + ConstOne + PartialEq + core::str::FromStr<Err: Debug>,
    T: Debug + Copy,
{
    assert!(T::zero().is_zero() && !T::one().is_zero());
    assert!(T::one().is_one() && !T::zero().is_one());
    assert_eq!((T::zero(), T::one()), (T::ZERO, T::ONE));
    assert_eq!((T::zero(), T::one()), (parse("0"), parse("1")));
    for s in values {
        let x: T = parse(s);
        for y in [x + T::ZERO, T::ZERO + x, x * T::ONE, T::ONE * x] {
            assert_eq!(format!("{y:?}"), format!("{x:?}"));
        }
    }
}

#[test]
fn runtime_scales_have_identities() {
    let values = ["1.50", "-7", "0.000", "123456789.0123"];
    identities::<Compact64>(&values);
    identities::<Scaled96>(&values);
    identities::<Scaled128>(&values);
    identities::<Scaled256>(&values);
    identities::<DotNetDecimal>(&values);
}

#[test]
fn every_scale_has_a_zero() {
    fn zero<T: Zero + ConstZero + Bounded + PartialEq + Debug + Copy>() {
        assert_eq!(T::zero(), T::ZERO);
        assert!(T::ZERO.is_zero() && !T::max_value().is_zero());
        assert_eq!(T::min_value() + T::ZERO, T::min_value());
    }
    zero::<Fixed32<2>>();
    zero::<Fixed32<{ i16::MAX }>>();
    zero::<Fixed64<{ i16::MIN }>>();
    zero::<Fixed96<40>>();
    zero::<Fixed128<-3>>();
    zero::<Fixed256<77>>();
    zero::<Numeric<3, 9>>();
    zero::<Numeric<76, -4>>();
}

fn powers<T>()
where
    T: Num
        + Signed
        + Inv<Output = T>
        + Pow<i32, Output = T>
        + for<'a> Pow<&'a i32, Output = T>
        + Clone
        + ToString
        + Debug,
    T::FromStrRadixErr: Debug,
    for<'a> &'a T: Inv<Output = T> + Pow<i32, Output = T> + Pow<&'a i32, Output = T>,
{
    let n = |s| T::from_str_radix(s, 10).unwrap();
    for (x, k, z) in [
        ("3", 4, "81"),
        ("-2", 3, "-8"),
        ("-2", 2, "4"),
        ("2", -2, "0.25"),
        ("-0.5", -3, "-8"),
        ("1.5", 0, "1"),
        ("1", i32::MIN, "1"),
        ("-1", i32::MAX, "-1"),
        ("-0", 3, "0"),
        ("0", -1, "Infinity"),
        ("-0", -1, "-Infinity"),
        ("Infinity", -1, "0"),
        ("-Infinity", 3, "-Infinity"),
    ] {
        assert_eq!(n(x).pow(k), n(z), "{x}^{k}");
        assert_eq!((&n(x)).pow(&k), n(z));
        assert_eq!((&n(x)).pow(k), n(z));
        assert_eq!(n(x).pow(&k), n(z));
        assert_eq!(
            n(x).pow(k).is_negative(),
            z.starts_with('-') || (x, k) == ("-0", 3)
        );
    }
    for (x, k) in [("NaN", 2), ("sNaN", 1), ("0", 0)] {
        assert_eq!(n(x).pow(k).to_string(), "NaN");
    }
    for (x, z) in [
        ("4", "0.25"),
        ("-0.5", "-2"),
        ("0", "Infinity"),
        ("-0", "-Infinity"),
        ("Infinity", "0"),
        ("-Infinity", "-0"),
    ] {
        assert_eq!(n(x).inv(), n(z));
        assert_eq!((&n(x)).inv().is_negative(), z.starts_with('-'));
        assert_eq!(n(x).inv().to_string(), (T::one() / n(x)).to_string());
    }
    assert_eq!(n("NaN").inv().to_string(), "NaN");
    assert_eq!(n("3").inv(), T::one() / n("3"));
}

#[test]
fn floating_powers() {
    powers::<Bid32>();
    powers::<Bid64>();
    powers::<Bid96>();
    powers::<Bid128>();
    powers::<Bid256>();
    powers::<Dpd32>();
    powers::<Dpd64>();
    powers::<Dpd96>();
    powers::<Dpd128>();
    powers::<Dpd256>();
    #[cfg(feature = "alloc")]
    powers::<numkit::Decimal>();
    // Overflow and underflow are IEEE results.
    assert_eq!(Bid32::MAX.pow(2), Bid32::INFINITY);
    assert_eq!(Dpd64::MIN.pow(3), Dpd64::NEG_INFINITY);
    assert!(Bid64::MAX.pow(-2).is_zero());
    assert_eq!(Bid64::MIN_POSITIVE_SUBNORMAL.inv(), Bid64::INFINITY);
}

/// Finite inputs match the exact quotient. The rest follow `f64`.
fn floating_euclid<T>()
where
    T: CheckedEuclid + Num + Signed + Clone + PartialOrd + ToString + Debug,
    T::FromStrRadixErr: Debug,
{
    let n = |s: &str| T::from_str_radix(s, 10).unwrap();
    let same = |x: T, y: f64, op: &str| {
        assert_eq!(x.partial_cmp(&x).is_none(), y.is_nan(), "{op}");
        if !y.is_nan() {
            assert_eq!(x, n(&y.to_string().replace("inf", "Infinity")), "{op}");
        }
    };
    let values = [
        "7",
        "-7",
        "2",
        "-2",
        "0.5",
        "-0.5",
        "0",
        "-0",
        "Infinity",
        "-Infinity",
        "NaN",
    ];
    for a in values {
        for b in values {
            let (x, y) = (n(a), n(b));
            let f = |s: &str| s.parse::<f64>().unwrap();
            let op = format!("{a} by {b}");
            same(x.div_euclid(&y), f64::div_euclid(f(a), f(b)), &op);
            same(x.rem_euclid(&y), f64::rem_euclid(f(a), f(b)), &op);
            let finite = f(a).is_finite() && f(b).is_finite() && f(b) != 0.0;
            assert_eq!(x.checked_div_euclid(&y).is_some(), finite, "{op}");
            assert_eq!(x.checked_rem_euclid(&y).is_some(), finite, "{op}");
            let (q, r) = x.div_rem_euclid(&y);
            assert_eq!(q.to_string(), x.div_euclid(&y).to_string());
            assert_eq!(r.to_string(), x.rem_euclid(&y).to_string());
            if let Some((c, s)) = x.checked_div_rem_euclid(&y) {
                assert_eq!((c, s), (q, r));
            } else {
                assert!(!finite);
            }
        }
    }
}

#[test]
fn euclid_floats() {
    floating_euclid::<Bid32>();
    floating_euclid::<Bid64>();
    floating_euclid::<Bid96>();
    floating_euclid::<Bid128>();
    floating_euclid::<Bid256>();
    floating_euclid::<Dpd32>();
    floating_euclid::<Dpd64>();
    floating_euclid::<Dpd96>();
    floating_euclid::<Dpd128>();
    floating_euclid::<Dpd256>();
    #[cfg(feature = "alloc")]
    floating_euclid::<numkit::Decimal>();
}

#[test]
fn euclid_rounds_only_outside_the_precision() {
    fn quotient<T: CheckedEuclid + Div<Output = T> + Rem<Output = T>>(x: &T, y: &T) -> [bool; 2] {
        [
            x.checked_div_euclid(y).is_some(),
            x.checked_rem_euclid(y).is_some(),
        ]
    }
    // The quotient has too many digits, but the remainder is exact.
    let (x, y): (Bid64, Bid64) = (parse("1E+20"), parse("3"));
    assert_eq!(quotient(&x, &y), [false, true]);
    assert_eq!(x.div_euclid(&y), x / y);
    assert_eq!(x.rem_euclid(&y), parse("1"));
    // The divisor minus a tiny dividend rounds, as it does for f64.
    let (x, y): (Bid64, Bid64) = (parse("-1E-30"), parse("3"));
    assert_eq!(quotient(&x, &y), [true, false]);
    assert_eq!(x.div_euclid(&y), parse("-1"));
    assert_eq!(x.rem_euclid(&y), y);
}

#[cfg(feature = "alloc")]
#[test]
fn euclid_rounds_across_a_wide_decimal_gap() {
    use numkit::Decimal;

    // No allocator holds the digits of the exact positive remainder.
    let x = parse::<Decimal>("-1e-999999999999999");
    for y in [Decimal::from(3), Decimal::from(-3)] {
        assert_eq!(CheckedEuclid::checked_rem_euclid(&x, &y), None);
        assert_eq!(x.rem_euclid(&y), Decimal::from(3));
    }
}
