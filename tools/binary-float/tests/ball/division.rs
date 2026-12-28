//! Whole-ball quotient and reciprocal checks with exact rational endpoints.

use super::{
    Ball, BigInt, Context, Error, MAX_EXPONENT, MAX_MAG_EXPONENT, MODES, Mag, Round, contains,
    endpoints, input,
};

fn check_quotient(x: &Ball, y: &Ball, cx: Context) -> Ball {
    let out = x.div(y, cx).unwrap();
    for u in endpoints(x) {
        for v in endpoints(y) {
            contains(&out, u.checked_div(&v).unwrap());
        }
    }
    out
}

#[test]
fn exact_corners_for_either_sign() {
    let one = input(1, 0, Mag::ZERO);
    let numerators = [
        input(0, 0, Mag::ZERO),
        input(0, 0, Mag::from_parts(13, -6).unwrap()),
        input(-3, -4, Mag::from_parts(1, -2).unwrap()),
        input(7, 0, Mag::from_parts(1, -4).unwrap()),
    ];
    for mode in MODES {
        for bits in [1, 2, 7, 29, 30, 31, 53, 128, 256, 8192] {
            let cx = Context::new(bits, mode).unwrap();
            for y in [
                input(3, -1, Mag::ZERO),
                input(-5, -2, Mag::from_parts(9, -3).unwrap()),
                input(4, 0, Mag::from_parts(3, 0).unwrap()),
                input(-1, 0, Mag::from_parts(1, -120).unwrap()),
            ] {
                assert_eq!(y.recip(cx).unwrap(), check_quotient(&one, &y, cx));
                for x in &numerators {
                    check_quotient(x, &y, cx);
                }
            }
        }
    }
    // For 7 / (4 ± 3), rounding 7/4 down to one bit gives 1.
    // Using just that rounded magnitude in the variation term would
    // give radius 4, excluding the exact upper endpoint 7.
    let cx = Context::new(1, Round::Down).unwrap();
    let y = input(4, 0, Mag::from_parts(3, 0).unwrap());
    let q = check_quotient(&input(7, 0, Mag::ZERO), &y, cx);
    assert_eq!(q.midpoint, one.midpoint);
}

#[test]
fn distinguish_contact_from_hidden_gaps() {
    let unit = BigInt::from(1) << 8191u32;
    let one = input(1, 0, Mag::ZERO);
    let zero = input(0, 0, Mag::ZERO);
    let r = Mag::from_parts(1, 0).unwrap();
    let crossing = input(0, 0, r);
    for sign in [-1i32, 1] {
        let inside = input((&unit - 1) * sign, -8191, r);
        let contact = input(sign, 0, r);
        let outside = input((&unit + 1) * sign, -8191, r);
        // The gap is half a unit on the truncated midpoint grid.
        let adjacent = input(sign, 0, Mag::from_parts((1 << 30) - 1, -30).unwrap());
        for mode in MODES {
            let cx = Context::new(53, mode).unwrap();
            for y in [&inside, &contact, &crossing, &zero] {
                assert_eq!(y.recip(cx), Err(Error::DivisionByZero));
                assert_eq!(zero.div(y, cx), Err(Error::DivisionByZero));
            }
            for (y, bits) in [(&outside, 8191), (&adjacent, 30)] {
                assert_eq!(y.recip(cx).unwrap(), check_quotient(&one, y, cx));
                assert_eq!(zero.div(y, cx).unwrap(), zero);
                let expected = Mag::from_parts(1, bits).unwrap();
                assert_eq!(crossing.div(y, cx).unwrap().radius, expected);
            }
        }
    }
}

#[test]
fn denominator_gaps_below_the_midpoint_range() {
    let min = Mag::from_parts(1, -MAX_MAG_EXPONENT).unwrap();
    let x = input(0, 0, min);
    let one = input(1, 0, Mag::ZERO);
    let m = (BigInt::from(1) << 8191u32) + 1;
    let r = Mag::from_parts(1, -MAX_EXPONENT).unwrap();
    let exponent = -MAX_EXPONENT - 8191;
    let expected = Mag::from_parts(1, -MAX_MAG_EXPONENT - exponent).unwrap();
    for sign in [-1i32, 1] {
        let y = input(&m * sign, exponent, r);
        for mode in MODES {
            let cx = Context::new(53, mode).unwrap();
            assert_eq!(check_quotient(&x, &y, cx).radius, expected);
            assert_eq!(y.recip(cx).unwrap(), check_quotient(&one, &y, cx));
        }
    }
}

#[test]
fn scale_before_testing_radius_range() {
    let min = Mag::from_parts(1, -MAX_MAG_EXPONENT).unwrap();
    let max = Mag::from_parts((1 << 30) - 1, MAX_MAG_EXPONENT - 29).unwrap();
    let high = input(1, MAX_EXPONENT, Mag::ZERO);
    let low = input(1, -MAX_EXPONENT, Mag::ZERO);
    let tiny = input(0, 0, min);
    let huge = input(0, 0, max);
    let x = input(1, MAX_EXPONENT, max);
    let y = input(
        1,
        MAX_EXPONENT,
        Mag::from_parts(1, MAX_EXPONENT - 1).unwrap(),
    );
    for mode in MODES {
        let cx = Context::new(53, mode).unwrap();
        assert_eq!(high.div(&low, cx), Err(Error::Range));
        assert_eq!(low.div(&high, cx), Err(Error::Range));
        assert_eq!(huge.div(&low, cx), Err(Error::Range));
        assert_eq!(check_quotient(&tiny, &high, cx).radius, min);
        // Adding the variations before dividing would overflow Mag.
        let out = check_quotient(&x, &y, cx);
        assert_eq!(out.radius, Mag::from_parts(1, MAX_EXPONENT + 2).unwrap());
    }
}
