//! Endpoint and budget checks for compact exp and ln enclosures.

use binary_float_lab::MAX_WORK_BITS;

use super::{
    BigInt, Context, Error, MAX_EXPONENT, MAX_MAG_EXPONENT, MODES, Mag, Rational, Round, dyadic,
    input, magnitude,
};

#[test]
fn exact_centers_and_budget_limits() {
    let zero = input(0, 0, Mag::ZERO);
    let one = input(1, 0, Mag::ZERO);
    let two = input(2, 0, Mag::ZERO);
    let half = Mag::from_parts(1, -1).unwrap();
    let wide = input(0, 0, Mag::from_parts(1, 0).unwrap());
    let cx = Context::new(53, Round::NearestEven).unwrap();
    assert_eq!(zero.exp(cx, 1), Ok(Some(one.clone())));
    assert_eq!(one.ln(cx, 1), Ok(Some(zero.clone())));
    for invalid in [0, MAX_WORK_BITS + 1] {
        assert_eq!(zero.exp(cx, invalid), Err(Error::Precision));
        assert_eq!(one.ln(cx, invalid), Err(Error::Precision));
    }
    assert_eq!(one.exp(cx, 8), Ok(None));
    assert_eq!(two.ln(cx, 8), Ok(None));
    // The center 0 is exact, but the wide-radius bound needs exp(1/2).
    assert_eq!(wide.exp(cx, 1), Ok(None));
    assert!(wide.exp(cx, 128).unwrap().is_some());
    assert!(input(0, 0, half).exp(cx, 1).unwrap().is_some());
}

#[test]
fn strict_log_domain_before_refinement() {
    let m = BigInt::from(3) << 8190u32;
    let r = Mag::from_parts(3, -1).unwrap();
    let positive = input(&m + 1, -8191, r);
    for mode in MODES {
        let cx = Context::new(53, mode).unwrap();
        for invalid in [
            input(-1, 0, Mag::ZERO),
            input(0, 0, Mag::ZERO),
            input(3, -1, r),
            input(&m - 1, -8191, r),
        ] {
            assert_eq!(invalid.ln(cx, 1), Err(Error::Domain));
        }
        assert_eq!(positive.ln(cx, 1), Ok(None));
        let out = positive.ln(cx, 256).unwrap().unwrap();
        // The lower endpoint is 2^-8191. The bound should be on a
        // logarithmic scale even when the compact gap vanished.
        let bound = magnitude(out.radius);
        assert!(dyadic(5000, 0) < bound && bound < dyadic(6000, 0));
    }
}

#[test]
fn asymmetric_tails_and_exponent_limits() {
    let min = Mag::from_parts(1, -MAX_MAG_EXPONENT).unwrap();
    for mode in MODES {
        let cx = Context::new(53, mode).unwrap();
        for e in [-1, -2, -30, -500] {
            let r = Mag::from_parts(1, e).unwrap();
            let exp = input(0, 0, r).exp(cx, 1).unwrap().unwrap();
            let log = input(1, 0, r).ln(cx, 1).unwrap().unwrap();
            // Both exp(r)-1 and -ln(1-r) exceed r + r²/2.
            let lower = dyadic(1, e) + dyadic(1, 2 * e - 1);
            assert!(magnitude(exp.radius) > lower);
            assert!(magnitude(log.radius) > lower);
        }
        let large = input(0, 0, Mag::from_parts(30000, 0).unwrap());
        let out = large.exp(cx, 256).unwrap().unwrap();
        assert!(out.radius.exponent() + 29 > MAX_EXPONENT);
        for r in [45500, 1 << 17] {
            let wide = input(0, 0, Mag::from_parts(r, 0).unwrap());
            assert_eq!(wide.exp(cx, 256), Err(Error::Range));
        }
        for n in [-22715, 22715] {
            assert_eq!(input(n, 0, min).exp(cx, 256), Err(Error::Range));
        }
        // A variation below the radius range still contributes the
        // minimum upper bound to the local midpoint error.
        let exp = |r| input(-22712, 0, r).exp(cx, 256).unwrap().unwrap().radius;
        let log = |r| {
            input(1, MAX_EXPONENT, r)
                .ln(cx, 256)
                .unwrap()
                .unwrap()
                .radius
        };
        assert_eq!(exp(min), exp(Mag::ZERO).checked_add(min).unwrap());
        assert_eq!(log(min), log(Mag::ZERO).checked_add(min).unwrap());
    }
}

#[cfg(feature = "compare")]
#[test]
fn directed_mpfr_endpoint_intervals() {
    use num_bigint::BigUint;
    use rug::{Float, Integer, float::Round as M, integer::Order};

    use super::{Ball, endpoints};

    // Transfer both endpoints as exact dyadics, including small gaps
    // invisible at the output precision. Round only the MPFR function.
    fn exact(ball: &Ball) -> [Float; 2] {
        endpoints(ball).map(|x| {
            let d = x.denominator();
            let k = d.bits() - 1;
            assert_eq!(d, BigUint::from(1u8) << k);
            let n = x.numerator();
            let a = Integer::from_digits(&n.magnitude().to_u64_digits(), Order::Lsf);
            let signed = if x.is_sign_negative() { -a } else { a };
            let bits = (n.bits() as u32).max(2);
            let (f, dir) = Float::with_val_round(bits, signed, M::Nearest);
            assert!(dir.is_eq());
            f >> k as u32
        })
    }

    let r = |n, e| Mag::from_parts(n, e).unwrap();
    let min = r(1, -MAX_MAG_EXPONENT);
    let cases = [
        (true, input(0, 0, r(1, -256))),
        (true, input(0, 0, r(1, -1))),
        (true, input(0, 0, r((1 << 29) + 1, -30))),
        (true, input(-3, -2, r(3, -2))),
        (
            true,
            input((-BigInt::from(3) << 8189u32) - 1, -8191, r(3, -2)),
        ),
        (true, input(-12, 0, r(47, -2))),
        (true, input(3, -1, r(1, -3))),
        (true, input(-22000, 0, r(1, 16))),
        (true, input(-22712, 0, min)),
        (true, input(0, 0, r(30000, 0))),
        (false, input(1, 0, min)),
        (false, input(3, -1, r(1, -3))),
        (
            false,
            input((BigInt::from(3) << 8190u32) + 1, -8191, r(3, -1)),
        ),
        (
            false,
            input(
                (BigInt::from(1) << 8191u32) + 1,
                -MAX_EXPONENT - 8191,
                r(1, -MAX_EXPONENT),
            ),
        ),
        (false, input(1, MAX_EXPONENT, min)),
        (false, input(1, 0, r(1, -1))),
        (false, input(1, 0, r(3, -2))),
        (false, input(1, 0, r(7, -3))),
        (false, input(2, 0, r(1, -2))),
    ];
    for (exp, x) in cases {
        let eval = |t: Float, mode| {
            if exp {
                Float::with_val_round(1024, t.exp_ref(), mode).0
            } else {
                Float::with_val_round(1024, t.ln_ref(), mode).0
            }
        };
        let [lo, hi] = exact(&x);
        let lower = eval(lo, M::Down);
        let upper = eval(hi, M::Up);
        for bits in [1, 17, 53, 128] {
            for mode in MODES {
                let cx = Context::new(bits, mode).unwrap();
                let out = if exp { x.exp(cx, 512) } else { x.ln(cx, 512) };
                let [a, b] = exact(&out.unwrap().unwrap());
                assert!(a <= lower && upper <= b, "{exp} {bits} {mode:?}");
            }
        }
    }
}

// For |t| <= 1/2 the terms from degree three on in either Taylor
// series have absolute sum <= |t|^3 / (1-|t|) <= 2 |t|^3.
fn bracket(t: Rational, exp: bool) -> [Rational; 2] {
    let half = dyadic(1, -1);
    let a = if t < Rational::ZERO { -&t } else { t.clone() };
    assert!(a <= half);
    let square = &t * &t;
    let tail = &square * &a;
    let error = &tail + &tail;
    let center = if exp {
        Rational::ONE + t + square * half
    } else {
        t - square * half
    };
    [&center - &error, center + error]
}

#[test]
fn endpoint_brackets_at_maximum_precision() {
    use binary_float_lab::MAX_PRECISION;

    use super::endpoints;
    let k = MAX_PRECISION - 1;
    let radius = Mag::from_parts(1, -(2 * k as i32 + 8)).unwrap();
    for n in [-3, -1, 1, 3] {
        // exp(t) and ln(1+t) with a narrow nonzero radius.
        let exp_input = input(n, -(k as i32), radius);
        let log_input = input((BigInt::from(1) << k) + n, -(k as i32), radius);
        for (exp, x) in [(true, &exp_input), (false, &log_input)] {
            let [lo, hi] = endpoints(x).map(|v| {
                let t = if exp { v } else { v - Rational::ONE };
                bracket(t, exp)
            });
            for mode in MODES {
                let cx = Context::new(MAX_PRECISION, mode).unwrap();
                let eval = |limit| {
                    if exp {
                        x.exp(cx, limit)
                    } else {
                        x.ln(cx, limit)
                    }
                };
                assert_eq!(eval(MAX_PRECISION), Ok(None));
                let full = eval(MAX_WORK_BITS).unwrap();
                // The cubic term breaks a tie at n = -1 or moves
                // just above a grid point at n = 1. These three log
                // roundings remain unresolved at the maximum budget.
                if !exp
                    && matches!(
                        (n, mode),
                        (-1, Round::NearestEven) | (1, Round::Up | Round::Away)
                    )
                {
                    assert_eq!(full, None);
                    continue;
                }
                let y = full.unwrap();
                let [a, b] = endpoints(&y);
                assert!(a <= lo[0] && b >= hi[1], "{exp} {n} {mode:?}");
            }
        }
    }
}
