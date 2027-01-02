//! Exact interval and radius checks for roots and fused multiply-add.

use super::{
    Ball, BigInt, ComplexBox, Context, Error, MAX_EXPONENT, MAX_MAG_EXPONENT, MODES, Mag, Rational,
    Round, contains, dyadic, endpoints, input, magnitude,
};

fn contains_root(ball: &Ball, square: &Rational) {
    let [lo, hi] = endpoints(ball);
    assert!(hi >= Rational::ZERO && &hi * &hi >= *square);
    assert!(lo <= Rational::ZERO || &lo * &lo <= *square);
}

fn squares(ball: &Ball) -> [Rational; 2] {
    let [lo, hi] = endpoints(ball);
    let crosses = lo <= Rational::ZERO && hi >= Rational::ZERO;
    let (a, b) = (&lo * &lo, &hi * &hi);
    let min = if crosses {
        Rational::ZERO
    } else {
        a.clone().min(b.clone())
    };
    [min, a.max(b)]
}

#[test]
fn endpoint_extrema_and_fused_corners() {
    let a = input(3, -1, Mag::from_parts(7, -3).unwrap());
    let b = input(-17, -3, Mag::from_parts(1, -5).unwrap());
    let c = input(51, -4, Mag::from_parts(1, -7).unwrap());
    let d = input(1, -4, Mag::from_parts(1, -1).unwrap());
    let e = input(-1, -9, Mag::from_parts(1, -3).unwrap());
    for mode in MODES {
        for bits in [1, 2, 7, 29, 30, 31, 53, 128, 256, 8192] {
            let cx = Context::new(bits, mode).unwrap();
            for x in [&a, &c] {
                let out = x.sqrt(cx).unwrap();
                for u in endpoints(x) {
                    contains_root(&out, &u);
                }
            }
            for (x, y, z) in [(&a, &b, &c), (&c, &d, &a), (&d, &e, &e)] {
                let fused = x.mul_add(y, z, cx).unwrap();
                for u in endpoints(x) {
                    for v in endpoints(y) {
                        for w in endpoints(z) {
                            contains(&fused, &u * &v + w);
                        }
                    }
                }
                let norm = x.hypot(y, cx).unwrap();
                let rect = ComplexBox {
                    re: x.clone(),
                    im: y.clone(),
                };
                assert_eq!(norm, rect.abs(cx).unwrap());
                assert_eq!(norm, y.hypot(x, cx).unwrap());
                // The closest point can be on an edge or in the interior.
                let [xl, xh] = squares(x);
                let [yl, yh] = squares(y);
                contains_root(&norm, &(xl + yl));
                contains_root(&norm, &(xh + yh));
            }
        }
    }
}

#[test]
fn exact_root_domain_and_radius() {
    let one = Mag::from_parts(1, 0).unwrap();
    let zero = input(0, 0, Mag::ZERO);
    let touching = input(1, 0, one);
    let exact = input(25, 0, Mag::from_parts(9, 0).unwrap());
    let tiny = input(1, 0, Mag::from_parts(1, -100).unwrap());
    let unit = BigInt::from(1) << 8191u32;
    let above = input(&unit + 1, -8191, one);
    let below = input(&unit - 1, -8191, one);
    assert_eq!(Mag::from_abs(&below.midpoint), one);
    let invalid = [
        below,
        input(-1, 0, Mag::ZERO),
        input(0, 0, Mag::from_parts(1, -MAX_MAG_EXPONENT).unwrap()),
        input(1, 0, Mag::from_parts((1 << 29) + 1, -29).unwrap()),
    ];
    for mode in MODES {
        let cx = Context::new(53, mode).unwrap();
        assert_eq!(zero.sqrt(cx).unwrap(), zero);
        assert_eq!(touching.sqrt(cx).unwrap(), touching);
        assert_eq!(exact.sqrt(cx).unwrap(), input(5, 0, one));
        for x in &invalid {
            assert_eq!(x.sqrt(cx), Err(Error::Domain));
        }
        for x in [&above, &tiny] {
            let out = x.sqrt(cx).unwrap();
            for endpoint in endpoints(x) {
                contains_root(&out, &endpoint);
            }
        }
        // The denominator is close to two, even when the radius is
        // much smaller than a unit of the 30-bit midpoint bound.
        let r = magnitude(tiny.sqrt(cx).unwrap().radius);
        assert!(dyadic(1, -101) < r && r <= dyadic((1 << 29) + 2, -130));
    }
}

#[test]
fn exact_domain_at_adjacent_radius_values() {
    let mut state = 15u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        state
    };
    for e in -64..64 {
        // The true midpoint is strictly between two adjacent Mag values.
        let m = (1 << 29) | (next() >> 35);
        let n = (BigInt::from(m) << 64u32) + (next() | 1);
        let mut x = input(n, e - 64, Mag::ZERO);
        let smaller = next() % m;
        for mode in MODES {
            let cx = Context::new(53, mode).unwrap();
            x.radius = Mag::from_parts(m + 1, e).unwrap();
            assert_eq!(x.sqrt(cx), Err(Error::Domain));
            for r in [m, smaller] {
                x.radius = Mag::from_parts(r, e).unwrap();
                let out = x.sqrt(cx).unwrap();
                for u in endpoints(&x) {
                    contains_root(&out, &u);
                }
            }
        }
    }
}

#[test]
fn upward_norm_is_tight() {
    let cx = Context::new(1, Round::NearestEven).unwrap();
    let mut radii = vec![Mag::ZERO];
    for e in [-301, -31, -30, -29, -1, 0, 1, 300] {
        for m in [1 << 29, (1 << 29) + 1, 3 << 28, (1 << 30) - 1] {
            radii.push(Mag::from_parts(m, e).unwrap());
        }
    }
    for &r in &radii {
        for &s in &radii {
            let ball = input(0, 0, r).hypot(&input(0, 0, s), cx).unwrap();
            let (x, y) = (magnitude(r), magnitude(s));
            let square = &x * &x + &y * &y;
            contains_root(&ball, &square);
            let n = ball.radius.significand();
            let e = ball.radius.exponent();
            if square == Rational::ZERO {
                assert_eq!(n, 0);
                continue;
            }
            let previous = if n == 1 << 29 {
                dyadic((1 << 30) - 1, e - 1)
            } else {
                dyadic(u64::from(n - 1), e)
            };
            assert!(&previous * &previous < square);
        }
    }
}

#[test]
fn extremes_and_cancellation() {
    let min = Mag::from_parts(1, -MAX_MAG_EXPONENT).unwrap();
    let max = Mag::from_parts((1 << 30) - 1, MAX_MAG_EXPONENT - 29).unwrap();
    let high = input(1, MAX_EXPONENT, Mag::ZERO);
    let low = input(1, -MAX_EXPONENT, Mag::ZERO);
    let two = input(2, 0, Mag::ZERO);
    let minus = input(-1, MAX_EXPONENT, min);
    let tiny = input(0, 0, min);
    let huge = input(0, 0, max);
    let zero = input(0, 0, Mag::ZERO);
    let touch = input(1, -MAX_EXPONENT, Mag::from_parts(1, -MAX_EXPONENT).unwrap());
    for mode in MODES {
        let cx = Context::new(53, mode).unwrap();
        assert_eq!(high.mul(&two, cx), Err(Error::Range));
        let recovered = high.mul_add(&two, &minus, cx).unwrap();
        assert_eq!(recovered, input(1, MAX_EXPONENT, min));
        assert_eq!(high.mul_add(&two, &zero, cx), Err(Error::Range));
        assert_eq!(huge.mul_add(&huge, &zero, cx), Err(Error::Range));
        assert_eq!(huge.hypot(&tiny, cx), Err(Error::Range));
        assert_eq!(huge.hypot(&zero, cx).unwrap(), huge);
        let root = input(1, MAX_EXPONENT, min).sqrt(cx).unwrap();
        assert_eq!(root, input(1, MAX_EXPONENT / 2, min));
        let out = touch.sqrt(cx).unwrap();
        assert_eq!(out.radius, Mag::from_parts(1, -MAX_EXPONENT / 2).unwrap());
        let norm = high.hypot(&low, cx).unwrap();
        contains_root(
            &norm,
            &(dyadic(1, 2 * MAX_EXPONENT) + dyadic(1, -2 * MAX_EXPONENT)),
        );
    }
}

#[test]
fn narrow_cancellation_and_rectangles_near_zero() {
    let one = Mag::from_parts(1, 0).unwrap();
    for k in [29, 30, 31, 96, 256] {
        // Fuse (1+t)(1-t) + (-1 + 2^-3k), t = 3 * 2^-k.
        // A separately rounded product can lose the entire -t^2 term.
        let unit = BigInt::from(1) << k as u32;
        let r = Mag::from_parts(1, -3 * k).unwrap();
        let mut x = input(&unit + 3, -k, r);
        let mut y = input(&unit - 3, -k, r);
        let z = input(1 - (BigInt::from(1) << (3 * k) as u32), -3 * k, r);
        for mode in MODES {
            let cx = Context::new(30, mode).unwrap();
            let out = x.mul_add(&y, &z, cx).unwrap();
            for u in endpoints(&x) {
                for v in endpoints(&y) {
                    for w in endpoints(&z) {
                        contains(&out, &u * &v + w);
                    }
                }
            }
            assert!(endpoints(&out)[1] < Rational::ZERO);
        }

        // The x interval stops just short of zero and y straddles it.
        // The shortest vector therefore ends in the interior of an edge.
        x.radius = one;
        y.radius = one;
        let rect = ComplexBox { re: x, im: y };
        let [a, b] = endpoints(&rect.re);
        let [d, c] = endpoints(&rect.im);
        assert!(a > Rational::ZERO && d < Rational::ZERO && c > -d);
        for mode in MODES {
            let cx = Context::new(30, mode).unwrap();
            let root = rect.re.sqrt(cx).unwrap();
            contains_root(&root, &a);
            contains_root(&root, &b);
            assert_eq!(rect.im.sqrt(cx), Err(Error::Domain));
            let norm = rect.abs(cx).unwrap();
            assert_eq!(norm, rect.re.hypot(&rect.im, cx).unwrap());
            contains_root(&norm, &(&a * &a));
            contains_root(&norm, &(&b * &b + &c * &c));
        }
    }
}
