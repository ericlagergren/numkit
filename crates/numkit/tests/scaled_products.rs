//! Products with a power of ten outside the interchange exponent bounds.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Rounding, Status,
};

macro_rules! formats {
    ($check:ident) => {
        $check!(
            Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
        );
    };
}

#[test]
fn extremes() {
    const LARGE: (Bid32, i64) = Bid32::MAX.scaled_prod(Bid32::MAX);
    const CANCEL: (Dpd64, i64) = Dpd64::MAX.scaled_prod_diff(Dpd64::MAX, Dpd64::MAX, Dpd64::MAX);
    assert_eq!(LARGE, ("9.999998".parse().unwrap(), 193));
    assert_eq!(CANCEL, (Dpd64::ZERO, 0));
    macro_rules! check {
        ($($ty:ident),+) => {$({
            let max = $ty::MAX;
            let min = $ty::MIN_POSITIVE_SUBNORMAL;
            let one = $ty::ONE;
            let zero = $ty::ZERO;
            let low = $ty::EMIN - $ty::DIGITS as i64 + 1;
            let top: $ty = format!("1e{}", $ty::EMAX).parse().unwrap();
            let neighbor = top.next_up();
            let expected = (one, 2 * $ty::EMAX + 1 - $ty::DIGITS as i64);
            assert_eq!(neighbor.scaled_prod_diff(top, top, top), expected);
            assert_eq!(top.scaled_prod_sum(neighbor, -top, top), expected);
            assert_eq!((-min).scaled_prod(min), (-one, 2 * low));
            assert_eq!(min.scaled_prod_sum(min, max, zero), (one, 2 * low));
            assert_eq!(zero.scaled_prod_diff(max, min, min), (-one, 2 * low));
            let ((v,e),flags) = max.scaled_prod_round(max, Rounding::Ceiling);
            assert!(v >= one && v < "10".parse().unwrap());
            assert_eq!(e, 2 * $ty::EMAX + 1);
            assert!(flags.contains(Status::INEXACT));
            assert!(!flags.intersects(Status::OVERFLOW | Status::UNDERFLOW));
            let ((v,e),flags) = max.scaled_prod_diff_round(max, max, max, Rounding::Floor);
            assert!(v.is_zero() && v.is_sign_negative() && e == 0);
            assert!(!flags.contains(Status::INEXACT));
            let ((v,e),flags) = $ty::INFINITY.scaled_prod_round(zero, Rounding::Down);
            assert!(v.is_nan() && e == 0 && flags.contains(Status::INVALID_OPERATION));
            let ((v,e),flags) = one.scaled_prod_sum_round(one, $ty::SNAN, one, Rounding::Up);
            assert!(v.is_nan() && e == 0 && flags.contains(Status::INVALID_OPERATION));
            assert_eq!((-one).scaled_prod($ty::INFINITY), ($ty::NEG_INFINITY, 0));
            let (v,e) = (-zero).scaled_prod(one);
            assert!(v.is_sign_negative() && v.is_zero() && e == 0);
        })+};
    }
    formats!(check);
}

#[cfg(feature = "alloc")]
#[test]
fn context_reference() {
    use numkit::{Context, Decimal};
    macro_rules! check {
        ($($ty:ident),+) => {$({
            let hi = $ty::MAX;
            let lo = $ty::MIN_POSITIVE_SUBNORMAL;
            let one = $ty::ONE;
            let next = one.next_up();
            let below = one.next_down();
            let a: $ty = "1.234567".parse().unwrap();
            let b: $ty = "-3.456789".parse().unwrap();
            let half: $ty = "0.5".parse().unwrap();
            for (x,y,z,t) in [
                (hi,hi,lo,lo), (lo,-lo,hi,hi), (lo,lo,lo,lo), (hi,hi,hi,hi.next_down()),
                (a,b,next,below), (a,hi,b,hi), (-hi,next,lo,one), (lo,half,lo,a),
                (next,below,one,one), (below,one,one,one), (hi,lo,a,b),
                (one,one,$ty::EPSILON,half), (below,one,$ty::EPSILON,"0.05".parse().unwrap()),
                (hi,hi,one,$ty::ZERO), (lo,lo,hi,$ty::ZERO), ($ty::ZERO,lo,lo,lo)
            ] {
                for mode in [Rounding::Up, Rounding::Down, Rounding::Ceiling, Rounding::Floor,
                    Rounding::HalfEven, Rounding::HalfUp, Rounding::HalfDown, Rounding::HalfFloor,
                    Rounding::HalfCeiling, Rounding::ZeroFiveUp] {
                    let mut cx = Context::new($ty::DIGITS).unwrap().with_rounding(mode);
                    for (((s,e), flags), expected, reference) in [
                        (x.scaled_prod_round(y, mode), cx.mul(&x, &y), cx.clear_status()),
                        (x.scaled_prod_sum_round(y,z,t,mode), cx.mul_add_mul(&x,&y,&z,&t), cx.clear_status()),
                        (x.scaled_prod_diff_round(y,z,t,mode), cx.mul_sub_mul(&x,&y,&z,&t), cx.clear_status()),
                    ] {
                        assert!(!flags.intersects(Status::OVERFLOW | Status::UNDERFLOW));
                        assert_eq!(flags.contains(Status::INEXACT), reference.contains(Status::INEXACT));
                        let result = Decimal::from(s) * Decimal::new(1, -e as i32);
                        assert_eq!(result, expected, "{x} {y} {z} {t} {mode:?}");
                        assert_eq!(s.is_sign_negative(), expected.is_sign_negative());
                        if s.is_zero() {
                            assert_eq!(e, 0);
                        } else {
                            assert!(s.abs() >= one && s.abs() < "10".parse().unwrap());
                        }
                    }
                }
            }
        })+};
    }
    formats!(check);
}
