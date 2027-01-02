//! Context arithmetic compared with exact integers rounded here.

#![allow(clippy::unwrap_used, reason = "literals in this file are valid")]

use std::cmp::Ordering;

use numkit::{BigUint, Context, Decimal, MAX_EXPONENT, Rounding, Status};

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

/// A sign, a magnitude and an exponent.
type Exact = (bool, BigUint, i64);

fn ten(n: i64) -> BigUint {
    BigUint::from(10u8).pow(n.try_into().unwrap())
}

/// Round the quotient n / d × 10^e to p digits, from the definitions of the
/// modes.
fn rounded((neg, n, e): Exact, d: &BigUint, p: usize, mode: Rounding) -> (Decimal, Status) {
    let digits = |q: &BigUint| q.to_string().len();
    let (mut n, mut e, mut d) = (n, e, d.clone());
    if &n % &d != BigUint::ZERO {
        // Append zeros until the quotient has a digit to spare. An exact
        // quotient keeps none of them.
        let places = (p + 2 + digits(&d)).saturating_sub(digits(&n));
        n *= ten(places as i64);
        e -= places as i64;
        if &n % &d == BigUint::ZERO {
            n /= &d;
            d = BigUint::from(1u8);
            for _ in 0..places {
                if &n % 10u8 != BigUint::ZERO {
                    break;
                }
                n /= 10u8;
                e += 1;
            }
        }
    }
    let cut = digits(&(&n / &d)).saturating_sub(p) as i64;
    d *= ten(cut);
    e += cut;
    let (mut q, r) = (&n / &d, &n % &d);
    if r == BigUint::ZERO {
        let status = if cut > 0 {
            Status::ROUNDED
        } else {
            Status::EMPTY
        };
        return (Decimal::from_parts(neg, q, e).unwrap(), status);
    }
    let half = (&r * 2u8).cmp(&d);
    let odd = &q % 2u8 == BigUint::from(1u8);
    let up = match mode {
        Rounding::HalfEven => half == Ordering::Greater || (half == Ordering::Equal && odd),
        Rounding::HalfUp => half != Ordering::Less,
        Rounding::HalfDown => half == Ordering::Greater,
        Rounding::HalfCeiling => half == Ordering::Greater || (half == Ordering::Equal && !neg),
        Rounding::HalfFloor => half == Ordering::Greater || (half == Ordering::Equal && neg),
        Rounding::Up => true,
        Rounding::Down => false,
        Rounding::Floor => neg,
        Rounding::Ceiling => !neg,
        Rounding::ZeroFiveUp => &q % 5u8 == BigUint::ZERO,
    };
    if up {
        q += 1u8;
        if digits(&q) > p {
            q /= 10u8;
            e += 1;
        }
    }
    let z = Decimal::from_parts(neg, q, e).unwrap();
    (z, Status::ROUNDED | Status::INEXACT)
}

#[test]
fn quotient_columns_guard_carry_and_midpoints() {
    let check = |n: &BigUint, d: &BigUint, p: usize| {
        let y = Decimal::from(d.clone());
        for neg in [false, true] {
            let x = Decimal::from_parts(neg, n.clone(), 0).unwrap();
            for mode in MODES {
                let mut c = Context::new(p).unwrap().with_rounding(mode);
                let (want, flags) = rounded((neg, n.clone(), 0), d, p, mode);
                let got = c.div(&x, &y);
                assert_eq!(got.total_cmp(&want), Ordering::Equal, "{p} {mode:?}");
                assert_eq!(c.status(), flags, "{p} {mode:?}");
            }
        }
    };
    // A factor of 125 moves the normalized residual across a word
    // boundary. At twice the input precision even a unit perturbation
    // can change several units of the result's last place.
    for n in [57, 114, 209] {
        let g = ten(n - 1) * 3u8 + 407u16;
        let q = ten(n - 1) * 7u8 + 127u8;
        let product = &g * &q;
        for d in [g.clone(), &g * 125u8] {
            for p in [2 * n - 1, 2 * n, 2 * n + 1] {
                check(&(&product + 1u8), &d, p as usize);
                check(&(&product - 1u8), &d, p as usize);
            }
        }
    }
    for p in [39, 57, 58, 114, 128, 500] {
        for leading in [1u8, 2, 7, 9] {
            let d = ten(p - 1) * leading + 123456789u32;
            for delta in [1u64, 7, 250, 123456789, 9_999_999_999_000_000_000] {
                check(&(&d - delta), &d, p as usize);
                check(&(&d + delta), &d, p as usize);
            }
            for t in [13u64, 9_999_999_999_999_999_999] {
                let exact = &d * t;
                check(&exact, &d, p as usize);
                check(&(&exact + 1u8), &d, p as usize);
                check(&(&exact - 1u8), &d, p as usize);
            }
        }
    }
    // The near-one case caused a speculative increment past the most
    // significant word in an earlier quotient-only implementation.
    for p in [38, 39, 56, 57, 58, 75, 76, 77, 95, 96, 128, 300] {
        let a = ten(p as i64) * 4u8;
        let y = &a + 1u8;
        check(&(&a - 1u8), &y, p);
        check(&y, &(&a - 1u8), p);
        let d = ten(p as i64) * 7u8 + 77u8;
        let mid = (ten(p as i64) * 2u8 + 15u8) * &d;
        check(&mid, &d, p);
        check(&(&mid - 1u8), &d, p);
        check(&(&mid + 1u8), &d, p);
        check(&(&d * 13u8), &d, p);
        check(&(&a + 37u8), &d, p);
    }
}
#[test]
fn columns_wider_than_the_divisor() {
    use numkit::Scratch;

    let mut scratch = Scratch::new();
    let mut out = Decimal::ZERO;
    for (width, p) in [
        (20, 100),
        (39, 113),
        (39, 1520),
        (129, 4000),
        (57, 114),
        (4096, 8192),
        (9723, 19456),
    ] {
        let d = ten(width) * 3u8 + ten(width / 2) * 7u8 + 31u8;
        let y = Decimal::from(d.clone());
        for n in [&d / 3u8, &d * 13u8, &d + 1u8, &d * 2u8] {
            let x = Decimal::from_parts(true, n.clone(), -3).unwrap();
            for mode in [Rounding::HalfEven, Rounding::Floor] {
                let (want, flags) = rounded((true, n.clone(), -3), &d, p, mode);
                let mut c = Context::new(p).unwrap().with_rounding(mode);
                assert_eq!(
                    c.div(&x, &y).total_cmp(&want),
                    Ordering::Equal,
                    "{width} {p} {mode:?}"
                );
                assert_eq!(c.clear_status(), flags, "{width} {p} {mode:?}");
                c.div_into_with_scratch(&mut out, &x, &y, &mut scratch);
                assert_eq!(
                    out.total_cmp(&want),
                    Ordering::Equal,
                    "{width} {p} {mode:?}"
                );
                assert_eq!(c.status(), flags, "{width} {p} {mode:?}");
            }
        }
    }

    // The coefficient ratio terminates with a preferred exponent.
    let g = ten(300) + 77u8;
    let x = Decimal::from(g.clone());
    let y = Decimal::from(g * 125u8);
    let mut c = Context::new(600).unwrap();
    c.div_into_with_scratch(&mut out, &x, &y, &mut scratch);
    assert_eq!(out.total_cmp(&"0.008".parse().unwrap()), Ordering::Equal);
    assert_eq!(c.status(), Status::EMPTY);
}

#[test]
fn column_exact_candidates_preserve_exponents() {
    use numkit::Scratch;

    let mut scratch = Scratch::new();
    let mut out = Decimal::ZERO;
    let factor = ten(142) + ten(62) * 19u8 + 177u8;
    let whole: BigUint = "628519842761590438724619371684293857164900"
        .parse()
        .unwrap();
    let fractional: BigUint = "165793124295891576176341571062137548615258151732894543676"
        .parse()
        .unwrap();
    let wide_factor = ten(19_456) + ten(9_385) * 19u8 + 177u8;
    let wide: BigUint = format!("629784{}00", "2546281376849207931".repeat(598))
        .parse()
        .unwrap();

    let cases = [
        (114, &whole * &factor, factor.clone(), whole.clone(), -11),
        (
            114,
            &fractional * &factor,
            &factor * 125u8,
            &fractional * 8u8,
            -14,
        ),
        (
            19_456,
            &whole * &wide_factor,
            wide_factor.clone(),
            whole,
            -11,
        ),
        (19_456, &wide * &wide_factor, wide_factor, wide, -11),
    ];
    for (precision, n, d, coefficient, exponent) in cases {
        let y = Decimal::from_parts(false, d.clone(), 4).unwrap();
        let exact = Decimal::from_parts(true, coefficient, exponent).unwrap();
        for (n, expected) in [
            (n.clone(), (exact, Status::EMPTY)),
            (
                &n + 1u8,
                rounded((true, &n + 1u8, -11), &d, precision, Rounding::Down),
            ),
        ] {
            let x = Decimal::from_parts(true, n, -7).unwrap();
            let mut c = Context::new(precision)
                .unwrap()
                .with_rounding(Rounding::Down);
            assert_eq!(c.div(&x, &y).total_cmp(&expected.0), Ordering::Equal);
            assert_eq!(c.clear_status(), expected.1);
            c.div_into_with_scratch(&mut out, &x, &y, &mut scratch);
            assert_eq!(out.total_cmp(&expected.0), Ordering::Equal);
            assert_eq!(c.status(), expected.1);
        }
    }

    // The value still fits exactly after removing two digits from its
    // preferred coefficient. Decimal must report that it rounded.
    let y = Decimal::from(factor.clone());
    let q = ten(113) + 119u8;
    let x = Decimal::from(&q * 100u8 * factor);
    let want = Decimal::from_parts(false, q, 2).unwrap();
    let mut c = Context::new(114).unwrap();
    c.div_into_with_scratch(&mut out, &x, &y, &mut scratch);
    assert_eq!(out.total_cmp(&want), Ordering::Equal);
    assert_eq!(c.status(), Status::ROUNDED);
}

#[test]
fn column_windows_at_transform_edges() {
    use numkit::Scratch;
    let mut scratch = Scratch::new();
    let mut out = Decimal::ZERO;
    for k in [
        1023usize, 1024, 1025, 1040, 1041, 2048, 2049, 4096, 4097, 1024,
    ] {
        let p = 19 * k;
        let mut state = 0x13496f0b81u64;
        let mut number = || {
            let words: Vec<_> = (0..k + 1)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    1_000_000_000_000_000_000 + state % 9_000_000_000_000_000_000
                })
                .collect();
            Decimal::from_decimal_limbs(false, &words, 0).unwrap()
        };
        let x = number();
        let y = number();
        let n = x.coefficient();
        let d = y.coefficient();
        let shift = p - usize::from(n >= d);
        let scaled = n * ten(shift as i64);
        assert_ne!(&scaled % &d, BigUint::ZERO);
        let want = Decimal::from_parts(false, scaled / &d, -(shift as i64)).unwrap();
        let mut c = Context::new(p).unwrap().with_rounding(Rounding::Down);
        c.div_into_with_scratch(&mut out, &x, &y, &mut scratch);
        assert_eq!(out.total_cmp(&want), Ordering::Equal, "{k}");
        assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    }
}

/// Exact sum with the preferred exponent.
fn sum(x: &Exact, y: &Exact, mode: Rounding) -> Exact {
    let e = x.2.min(y.2);
    let (a, b) = (&x.1 * ten(x.2 - e), &y.1 * ten(y.2 - e));
    if x.0 == y.0 {
        return (x.0, a + b, e);
    }
    match a.cmp(&b) {
        Ordering::Less => (y.0, b - a, e),
        Ordering::Equal => (mode == Rounding::Floor, BigUint::ZERO, e),
        Ordering::Greater => (x.0, a - b, e),
    }
}

fn product(x: &Exact, y: &Exact) -> Exact {
    (x.0 != y.0, &x.1 * &y.1, x.2 + y.2)
}

#[test]
fn products_cut_to_inline_precision() {
    let one = BigUint::from(1u8);
    let mut out = Decimal::ZERO;
    let mut scratch = numkit::Scratch::new();
    let mut check = |a: u128, b: u128, p| {
        let (a, b) = (BigUint::from(a), BigUint::from(b));
        let n = &a * &b;
        let y = Decimal::from_parts(false, b, -7).unwrap();
        for neg in [false, true] {
            let x = Decimal::from_parts(neg, a.clone(), 4).unwrap();
            for mode in MODES {
                let mut cx = Context::new(p).unwrap().with_rounding(mode);
                let (want, flags) = rounded((neg, n.clone(), -3), &one, p, mode);
                let got = cx.mul(&x, &y);
                assert!(got.total_cmp(&want).is_eq(), "{x} * {y}, p={p}, {mode:?}");
                assert_eq!(cx.clear_status(), flags, "{x} * {y}, p={p}, {mode:?}");
                cx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
                assert!(out.total_cmp(&want).is_eq(), "{x} * {y}, p={p}, {mode:?}");
                assert_eq!(cx.status(), flags, "{x} * {y}, p={p}, {mode:?}");
            }
        }
    };
    for p in 34..=38 {
        let limit = 10u128.pow(p as u32);
        for k in 1..=38 {
            let d = 10u128.pow(k);
            // Discarding exact zeros changes the quantum and raises ROUNDED.
            // At p=38 and k=16, the reciprocal estimate is two low.
            check(limit - 1, d, p);
            if k < p as u32 {
                // The base is a multiple of d, so these products put the
                // remainder at d/2 - 1, d/2, and d/2 + 1.
                let base = 4 * (limit / 10);
                check(base - 1, d / 2 + 1, p);
                check(base + 1, d / 2, p);
                check(base + 3, d / 2, p);
                check(base + 11, d / 2, p);
                check(base + 1, d / 2 + 1, p);
            }
        }
        // The product is 10^(2p) - 1. Rounding up advances the decade.
        check(limit - 1, limit + 1, p);
        // Maximum inline operands also exercise cuts of 39 or more places.
        check(u128::MAX, 10u128.pow(38) - 1, p);
        check(u128::MAX, u128::MAX, p);
    }
}

#[test]
fn products_near_exponent_limits() {
    let limit = 10u128.pow(38);
    let a = BigUint::from(limit - 1);
    let b = BigUint::from(limit + 1);
    let n = &a * &b;
    let y = Decimal::from(b);
    for exp in [-157, -156, -155, 4, 5, 6] {
        for neg in [false, true] {
            let x = Decimal::from_parts(neg, a.clone(), exp).unwrap();
            let exact = Decimal::from_parts(neg, n.clone(), exp).unwrap();
            for mode in MODES {
                let mut cx = Context::new(38)
                    .unwrap()
                    .with_exponents(-80, 80)
                    .unwrap()
                    .with_clamp(true)
                    .with_rounding(mode);
                let want = cx.round(&exact);
                let flags = cx.clear_status();
                let got = cx.mul(&x, &y);
                assert!(got.total_cmp(&want).is_eq(), "{x} * {y}, {mode:?}");
                assert_eq!(cx.status(), flags, "{x} * {y}, {mode:?}");
            }
        }
    }
}

#[test]
fn decimal128_fused_rounding_matches_exact_integer_sum() {
    use numkit::Scratch;

    let n = ten(33);
    let below = &n - 1u8;
    let above = &n + 1u8;
    let largest = ten(34) - 1u8;
    let midpoint_factor = &n * 15u8 / 10u8;
    let one = BigUint::from(1u8);
    let mut scratch = Scratch::new();
    let mut out = Decimal::ZERO;
    let term = |coefficient: &BigUint, exp| (false, coefficient.clone(), exp);
    let decimal = |(neg, n, exp): &Exact| Decimal::from_parts(*neg, n.clone(), *exp).unwrap();

    for (a, b, c, d) in [
        // Severe cancellation and exact results that discard only zeros.
        (term(&above, 0), term(&below, 0), term(&n, 33), None),
        (
            term(&above, 0),
            term(&below, 0),
            term(&n, 0),
            Some(term(&n, 0)),
        ),
        (term(&n, 0), term(&n, 0), term(&n, 0), Some(term(&n, 0))),
        // A 70-digit sum needs the largest available cut.
        (
            term(&largest, 1),
            term(&largest, 0),
            term(&largest, 0),
            Some(term(&largest, 0)),
        ),
        // Perturb an exact midpoint with a tail below the accumulator.
        (
            term(&above, 0),
            term(&midpoint_factor, 0),
            term(&one, -100),
            None,
        ),
        (
            term(&above, 0),
            term(&midpoint_factor, 0),
            term(&n, -100),
            Some(term(&n, 0)),
        ),
        (term(&largest, -100), term(&largest, 0), term(&n, 0), None),
    ] {
        let (x, y, z) = (decimal(&a), decimal(&b), decimal(&c));
        let w = d.as_ref().map(decimal);
        for mode in MODES {
            let mut cx = Context::new(34).unwrap().with_rounding(mode);
            for subtract in [false, true] {
                let mut other = d.as_ref().map_or_else(|| c.clone(), |d| product(&c, d));
                other.0 = subtract;
                let exact = sum(&product(&a, &b), &other, mode);
                let (want, flags) = rounded(exact, &one, 34, mode);
                let got = if let Some(w) = &w {
                    if subtract {
                        cx.mul_sub_mul(&x, &y, &z, w)
                    } else {
                        cx.mul_add_mul(&x, &y, &z, w)
                    }
                } else {
                    let z = z.clone().with_sign(subtract);
                    let got = cx.fma(&x, &y, &z);
                    assert_eq!(cx.clear_status(), flags);
                    cx.fma_into_with_scratch(&mut out, &x, &y, &z, &mut scratch);
                    assert_eq!(out.total_cmp(&got), Ordering::Equal);
                    got
                };
                assert_eq!(
                    got.total_cmp(&want),
                    Ordering::Equal,
                    "{got} vs {want}, {mode:?}"
                );
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
}

#[test]
fn decimal128_fused_handles_huge_exponent_gaps() {
    let n = ten(33);
    let x = Decimal::from(n.clone());
    let tiny = Decimal::from_parts(false, n, -MAX_EXPONENT).unwrap();
    let predecessor = Decimal::from_parts(false, ten(34) - 1u8, 32).unwrap();
    let mut cx = Context::new(34).unwrap().with_rounding(Rounding::Floor);
    let fma = cx.fma(&x, &x, &tiny.clone().with_sign(true));
    assert_eq!(fma.total_cmp(&predecessor), Ordering::Equal);
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    let difference = cx.mul_sub_mul(&x, &x, &x, &tiny);
    assert_eq!(difference.total_cmp(&predecessor), Ordering::Equal);
    assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
}

#[test]
fn long_pairs_round_like_exact_products() {
    let base = ten(103);
    let a = &base * 3u8 + &base / 78u8;
    let b = &base * 5u8 + &base / 67u8;
    let c = &base * 7u8 + &base / 56u8;
    let d = &base * 2u8 + &base / 45u8;
    let one = BigUint::from(1u8);
    let padding = ten(100);
    let tie = 25u8 * &padding;
    let perturbation = ten(60);
    let left_tie = 125u8 * padding;
    let cases = [
        (&a, &b, &c, &d, [0, 0, 0, 0]),
        (&a, &b, &c, &d, [0, 0, -19, -38]),
        (&a, &b, &c, &d, [0, 0, -19, -100]),
        (&a, &b, &a, &(&b + ten(97)), [0, 0, 0, 0]),
        (&a, &b, &a, &(&b - ten(85)), [0, 0, 0, 0]),
        (&a, &b, &b, &a, [0, 0, 0, 0]),
        (&left_tie, &one, &(&tie - &perturbation), &one, [0, 0, 0, 0]),
        (&left_tie, &one, &tie, &one, [0, 0, 0, 0]),
        (&left_tie, &one, &(&tie + &perturbation), &one, [0, 0, 0, 0]),
    ];
    for (i, (a, b, c, d, exps)) in cases.into_iter().enumerate() {
        for adjusted in [-4, -2, 0, 2, 4] {
            let power = |n: &BigUint| 1 - n.to_string().len() as i64;
            for neg in [false, true] {
                let exact = [
                    (neg, a.clone(), power(a) + adjusted + exps[0]),
                    (false, b.clone(), power(b) + exps[1]),
                    (neg, c.clone(), power(a) + adjusted + exps[2]),
                    (false, d.clone(), power(b) + exps[3]),
                ];
                let [x, y, z, w] = exact
                    .each_ref()
                    .map(|(neg, n, e)| Decimal::from_parts(*neg, n.clone(), *e).unwrap());
                for p in [1, 16, 34, 35] {
                    for mode in MODES {
                        for subtract in [false, true] {
                            let mut cx = Context::new(p)
                                .unwrap()
                                .with_exponents(-2, 2)
                                .unwrap()
                                .with_clamp(true)
                                .with_rounding(mode);
                            let lhs = product(&exact[0], &exact[1]);
                            let mut rhs = product(&exact[2], &exact[3]);
                            rhs.0 ^= subtract;
                            let (sign, coeff, exp) = sum(&lhs, &rhs, mode);
                            let value = Decimal::from_parts(sign, coeff, exp).unwrap();
                            let want = cx.round(&value);
                            let flags = cx.clear_status();
                            let got = if subtract {
                                cx.mul_sub_mul(&x, &y, &z, &w)
                            } else {
                                cx.mul_add_mul(&x, &y, &z, &w)
                            };
                            assert_eq!(got.total_cmp(&want), Ordering::Equal, "{i} {p} {mode:?}");
                            assert_eq!(cx.status(), flags, "{i} {p} {mode:?}");
                        }
                    }
                }
            }
        }
    }
}

/// Square root with at least p + 2 digits. A final digit of one stands for
/// the rest of an irrational root, and an exact root has the preferred exponent.
fn root(x: &Exact, p: usize) -> Exact {
    let places = 2 * (p as i64 + 2) + x.2.rem_euclid(2);
    let (n, e) = (&x.1 * ten(places), (x.2 - places) / 2);
    let mut q = n.sqrt();
    if &q * &q != n {
        return (false, q * 10u8 + 1u8, e - 1);
    }
    let zeros = (e..x.2.div_euclid(2))
        .take_while(|_| {
            let exact = &q % 10u8 == BigUint::ZERO;
            if exact {
                q /= 10u8;
            }
            exact
        })
        .count();
    (false, q, e + zeros as i64)
}

fn check_root(cx: Context, n: BigUint, e: i64) {
    let x = Decimal::from_parts(false, n.clone(), e).unwrap();
    let (_, q, e) = root(&(false, n, e), cx.precision());
    let approximation = Decimal::from_parts(false, q, e).unwrap();
    for mode in MODES {
        let mut reference = cx.with_rounding(mode);
        let want = reference.round(&approximation);
        let mut actual = cx.with_rounding(Rounding::Floor);
        actual.raise(Status::DIVISION_BY_ZERO);
        let got = if mode == Rounding::HalfEven {
            actual.sqrt(&x)
        } else {
            actual.sqrt_round(&x, mode)
        };
        assert!(
            got.total_cmp(&want).is_eq(),
            "sqrt({x}) p={} {mode:?}: {got} vs {want}",
            cx.precision()
        );
        assert_eq!(
            actual.status(),
            reference.status() | Status::DIVISION_BY_ZERO,
            "sqrt({x}) p={} {mode:?}",
            cx.precision()
        );
        assert_eq!(actual.rounding, Rounding::Floor);
    }
}

#[test]
fn roots_round_around_squares_and_midpoints() {
    for p in [1, 7, 16, 18, 19, 20, 21, 34, 37, 38, 39] {
        let cx = Context::new(p).unwrap();
        let decade = ten(p as i64 - 1);
        for q in [&decade + 1u8, &decade * 5u8, &decade * 10u8 - 1u8] {
            let square = &q * &q;
            let boundary = &square + &q;
            for (n, e) in [
                (&square - 1u8, 0),
                (square.clone(), 0),
                (&square + 1u8, 0),
                (boundary.clone(), 0),
                (&boundary + 1u8, 0),
                (&square * 100u8, -2),
                (&square * 100u8 + 1u8, -2),
                (&square * ten(100), -100),
            ] {
                check_root(cx, n, e);
            }
            // Leave a fraction below, exactly at and above 1/4 after
            // cutting the radicand. Include an odd exponent and a sticky
            // digit far below the leading coefficient limbs.
            for places in [2, 3, 100] {
                let midpoint = &boundary * ten(places) + ten(places - 2) * 25u8;
                check_root(cx, &midpoint - 1u8, -places);
                check_root(cx, midpoint.clone(), -places);
                check_root(cx, midpoint + 1u8, -places);
            }
        }
    }
    for p in [16, 34, 38] {
        // Exercise the highest power indices for either exponent parity,
        // and preserve the preferred exponent of short exact squares.
        for n in [1u8, 2u8, 9u8, 250u8] {
            for e in [-3, -2, 2, 3] {
                check_root(Context::new(p).unwrap(), n.into(), e);
            }
        }
    }
}

#[test]
fn roots_cross_binary_word_limits() {
    for (p, bits) in [(10, 64u32), (19, 126), (20, 128), (38, 250), (38, 252)] {
        let boundary = BigUint::from(1u8) << bits;
        for e in [-3, -2] {
            for n in [&boundary - 1u8, boundary.clone(), &boundary + 1u8] {
                check_root(Context::new(p).unwrap(), n, e);
            }
        }
    }
}

#[test]
fn roots_near_exponent_limits() {
    for p in [1, 16, 34, 38] {
        let top = 20 - p as i64 + 1;
        let cx = Context::new(p)
            .unwrap()
            .with_exponents(-20, 20)
            .unwrap()
            .with_clamp(true);
        for e in [2 * top - 1, 2 * top, 2 * top + 1, 2 * top + 2] {
            check_root(cx, 4u8.into(), e);
            check_root(cx, 2u8.into(), e);
        }
        let decade = ten(2 * p as i64);
        // Either side of minimum normal and maximum finite, with a
        // possible carry into the next decade.
        for e in [-40 - 2 * p as i64, 40 - 2 * p as i64, 42 - 2 * p as i64] {
            check_root(cx, &decade - 1u8, e);
            check_root(cx, decade.clone(), e);
            check_root(cx, &decade + 1u8, e);
        }
    }
}

/// Coefficients around the limits of one, two and four limbs, decades,
/// ties and long runs of equal digits.
fn coefficients(next: &mut impl FnMut(u64) -> u64) -> BigUint {
    let len = match next(6) {
        0 => 38 + next(3),
        1 => 69 + next(2),
        2 => 1 + next(20),
        _ => 1 + next(70),
    };
    let mut digits: Vec<u8> = (0..len).map(|_| b'0' + next(10) as u8).collect();
    for _ in 0..next(3) {
        let from = next(len) as usize;
        let to = (from + 1 + next(len) as usize).min(len as usize);
        let fill = b"095"[next(3) as usize];
        digits.get_mut(from..to).unwrap().fill(fill);
    }
    let n = String::from_utf8(digits).unwrap().parse().unwrap();
    if n == BigUint::ZERO {
        BigUint::from(1u8)
    } else {
        n
    }
}

#[test]
fn short_quotients_from_long_coefficients() {
    let one = BigUint::from(1u8);
    let tail = ten(20);
    let near = ten(1023) + 123u8;
    let near_above = &near + &one;
    let short = BigUint::from(7u8);
    for p in [16, 17, 18, 34] {
        let width = if p <= 17 { 20 } else { 38 };
        let scale = 10u128.pow(p as u32 + 1);
        // The guarded quotient is on a midpoint until the residual breaks
        // the tie. These heads reach both inclusive limits of the proof.
        let q = scale + 50;
        let factor = 2 * 10u128.pow(width - 1) / scale;
        let midpoint = BigUint::from(factor * q) * &tail;
        let divisor = BigUint::from(factor * scale) * &tail;
        let lower_bound = &divisor - &tail + &one;
        let upper_bound = BigUint::from(factor * (q + 1) - 1) * &tail + &one;
        let above_tie = &midpoint + &one;
        let below_tie = &midpoint - &one;
        let padded = &near * 10u8;
        let inputs = [
            (&above_tie, &lower_bound),
            (&upper_bound, &divisor),
            (&above_tie, &divisor),
            (&midpoint, &divisor),
            (&below_tie, &divisor),
            (&near, &near_above),
            (&near_above, &near),
            (&near, &near),
            (&padded, &near),
            (&near, &short),
            (&short, &near),
        ];
        for (n, d) in inputs {
            for neg in [false, true] {
                let x = Decimal::from_parts(neg, n.clone(), -3).unwrap();
                let y = Decimal::from_parts(false, d.clone(), -5).unwrap();
                for mode in MODES {
                    let mut cx = Context::new(p).unwrap().with_rounding(mode);
                    let z = cx.div(&x, &y);
                    let (want, flags) = rounded((neg, n.clone(), 2), d, p, mode);
                    assert!(
                        z.total_cmp(&want).is_eq(),
                        "{x} / {y} p={p} {mode:?}: {z} vs {want}"
                    );
                    assert_eq!(cx.status(), flags, "{x} / {y} p={p} {mode:?}");
                }
            }
        }
    }
}

#[test]
fn nearly_equal_coefficients_at_minimum_normal() {
    let denominator = ten(1023) + 123u8;
    let y = Decimal::from_parts(false, denominator.clone(), 0).unwrap();
    let x = Decimal::from_parts(false, &denominator - 1u8, -20).unwrap();
    let above = Decimal::from_parts(false, denominator + 1u8, -20).unwrap();
    let mut cx = Context::new(16).unwrap().with_exponents(-20, 20).unwrap();
    let minimum_normal = "1.000000000000000E-20".parse::<Decimal>().unwrap();
    assert!(cx.div(&x, &y).total_cmp(&minimum_normal).is_eq());
    assert_eq!(
        cx.clear_status(),
        Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED
    );
    assert!(cx.div(&above, &y).total_cmp(&minimum_normal).is_eq());
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
}

#[test]
fn rounds_exact_intermediates_once() {
    let mut seen = [false; MODES.len()];
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 8) % n
    };
    let one = BigUint::from(1u8);
    let rounds = if cfg!(debug_assertions) {
        4_000
    } else {
        100_000
    };
    for i in 0..rounds {
        let spread = [1, 12, 90, 200][next(4) as usize];
        let mut x: [Exact; 3] = core::array::from_fn(|_| {
            let n = coefficients(&mut next);
            (next(2) == 0, n, next(2 * spread) as i64 - spread as i64)
        });
        if i % 8 == 0 {
            // Cancel all or most digits.
            x[1] = (!x[0].0, &x[0].1 + next(2), x[0].2);
        }
        let p = if next(3) == 0 { 70 } else { 1 + next(70) } as usize;
        let index = next(MODES.len() as u64) as usize;
        seen[index] = true;
        let mode = MODES[index];
        let [a, b, c] = &x;
        let [u, v, w] = &x
            .clone()
            .map(|(s, n, e)| Decimal::from_parts(s, n, e).unwrap());
        let mut cx = Context::new(p).unwrap().with_rounding(mode);
        let check = |name: &str, z: Decimal, status: Status, exact: Exact, d: &BigUint| {
            let (want, flags) = rounded(exact, d, p, mode);
            let same = z.same_quantum(&want) && z.total_cmp(&want) == Ordering::Equal;
            assert!(same, "{name} {u} {v} {w} p={p} {mode:?}: {z}, not {want}");
            assert_eq!(status, flags, "{name} {u} {v} {w} p={p} {mode:?}");
        };
        let z = cx.add(u, v);
        check("add", z, cx.clear_status(), sum(a, b, mode), &one);
        let z = cx.mul(u, v);
        check("mul", z, cx.clear_status(), product(a, b), &one);
        let z = cx.div(u, v);
        let quotient = (a.0 != b.0, a.1.clone(), a.2 - b.2);
        check("div", z, cx.clear_status(), quotient, &b.1);
        let z = cx.sqrt_round(&u.abs(), mode);
        check("sqrt", z, cx.clear_status(), root(a, p), &one);
        // Most squares are exact, unless the root is longer than p.
        let square = (false, &b.1 * &b.1, 2 * b.2 + next(2) as i64);
        let y = Decimal::from_parts(false, square.1.clone(), square.2).unwrap();
        let z = cx.sqrt_round(&y, mode);
        check(
            "sqrt of a square",
            z,
            cx.clear_status(),
            root(&square, p),
            &one,
        );
        let z = cx.fma(u, v, w);
        let exact = sum(&product(a, b), c, mode);
        check("fma", z, cx.clear_status(), exact, &one);
        let z = cx.mul_add_mul(u, v, v, w);
        let exact = sum(&product(a, b), &product(b, c), mode);
        check("ab+cd", z, cx.clear_status(), exact, &one);
    }
    for (mode, sampled) in MODES.into_iter().zip(seen) {
        assert!(sampled, "missing {mode:?}");
    }
}

#[test]
fn inline_products_round_with_exact_remainders() {
    let mut out = Decimal::ZERO;
    let mut scratch = numkit::Scratch::new();
    let one = BigUint::from(1u8);
    let mut check = |a: u128, b: u128, p| {
        let n = BigUint::from(a.checked_mul(b).unwrap());
        let y = Decimal::from_parts(false, b.into(), -6).unwrap();
        for neg in [false, true] {
            let x = Decimal::from_parts(neg, a.into(), 3).unwrap();
            for mode in MODES {
                let mut cx = Context::new(p).unwrap().with_rounding(mode);
                let (want, flags) = rounded((neg, n.clone(), -3), &one, p, mode);
                let got = cx.mul(&x, &y);
                assert_eq!(
                    got.total_cmp(&want),
                    Ordering::Equal,
                    "{x} * {y} p={p} {mode:?}"
                );
                assert_eq!(cx.clear_status(), flags, "{x} * {y} p={p} {mode:?}");
                cx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
                assert_eq!(
                    out.total_cmp(&want),
                    Ordering::Equal,
                    "{x} * {y} p={p} {mode:?}"
                );
                assert_eq!(cx.status(), flags, "{x} * {y} p={p} {mode:?}");
            }
        }
    };
    check(1_234_567_890_123_456, 9_876_543_210_987_654, 16);
    check(u128::MAX, 1, 16);
    check(u128::MAX, 1, 39);
    check(0, 7, 16);
    // Cross the narrow and wide reciprocal bounds and the largest cut.
    for (p, cut) in [
        (16, 1),
        (16, 16),
        (16, 18),
        (16, 19),
        (17, 18),
        (34, 4),
        (4, 34),
        (3, 35),
    ] {
        let scale = 10u128.pow(cut);
        let even = 10u128.pow(p - 1);
        for q in [even, even + 5, even * 10 - 1] {
            let midpoint = q * scale + scale / 2;
            for n in [q * scale, midpoint - 1, midpoint, midpoint + 1] {
                // Factors of two give both a genuine multiply and exact ties.
                let b = if n.is_multiple_of(2) { 2 } else { 1 };
                check(n / b, b, p as usize);
            }
        }
    }
}

#[test]
fn inline_product_exponent_edges_match_the_finalizer() {
    let p = 16;
    let midpoint = 10u128.pow(32) - 5 * 10u128.pow(15);
    let y = Decimal::from(2u8);
    for exponent in [-125, -112, -81, -80, 48, 49, 65, 80] {
        for neg in [false, true] {
            let x = Decimal::from_parts(neg, (midpoint / 2).into(), exponent).unwrap();
            for mode in MODES {
                for clamp in [false, true] {
                    let mut cx = Context::new(p)
                        .unwrap()
                        .with_exponents(-80, 80)
                        .unwrap()
                        .with_rounding(mode)
                        .with_clamp(clamp);
                    let _ = cx.signal_invalid();
                    let mut reference = cx;
                    let want = reference.finish_coefficient(
                        neg,
                        BigUint::from(midpoint).into(),
                        exponent,
                        false,
                    );
                    let got = cx.mul(&x, &y);
                    assert_eq!(
                        got.total_cmp(&want),
                        Ordering::Equal,
                        "{x} * {y} {mode:?} {clamp}"
                    );
                    assert_eq!(
                        cx.status(),
                        reference.status(),
                        "{x} * {y} {mode:?} {clamp}"
                    );
                }
            }
        }
    }
}

#[test]
fn inline_division_preserves_quantum_and_status() {
    let word_boundary = 1u128 << 64;
    let scale = 10u128.pow(33);
    let cases = [
        (1, 5, 0),
        (1, 8, 0),
        (1, 25, 0),
        (1, 125, 0),
        (5, 25, -4),
        (15, 10, 4),
        (13, 625, -2),
        (u128::from(u64::MAX) - 1, 5, 0),
        (1, 10u128.pow(19), 0),
        (1, word_boundary - 1, 0),
        (1, word_boundary, 0),
        (1, 10u128.pow(38) - 1, 0),
        (10u128.pow(19) - 1, 1, 0),
        (3, 6, 0),
        (800, 2, -2),
        (120, 30, 0),
        (100_000, 100, 0),
        (u128::MAX, u128::MAX, -4),
        (scale + 1, word_boundary - 1, 4),
        (scale + 1, word_boundary, -4),
        (scale + 1, word_boundary + 1, 0),
        (u128::MAX, word_boundary + 1, 0),
        (u128::MAX - 1, word_boundary + 1, 0),
        (u128::MAX, 3, 0),
        (u128::MAX - 1, 3, 0),
        (3, 10u128.pow(38) - 1, 0),
        (3, u128::MAX, 0),
        (6 * (word_boundary + 1), 40 * (word_boundary + 1), -2),
        (2 * scale + 1, 2 * scale, 0),
        (2 * scale + 10u128.pow(18) - 1, 2 * scale - 1, 0),
        (2 * scale + 10u128.pow(18), 2 * scale, 0),
        (2 * scale + 10u128.pow(18) - 1, 2 * scale + 1, 0),
    ];
    for (a, b, e) in cases {
        let d = BigUint::from(b);
        let y = Decimal::from(b);
        for neg in [false, true] {
            let x = Decimal::from_parts(neg, BigUint::from(a), e).unwrap();
            for p in [1, 16, 17, 18, 19, 20, 34, 36, 37] {
                for mode in MODES {
                    let exact = (neg, BigUint::from(a), e);
                    let (want, flags) = rounded(exact, &d, p, mode);
                    let mut cx = Context::new(p).unwrap().with_rounding(mode);
                    let z = cx.div(&x, &y);
                    assert_eq!(
                        z.total_cmp(&want),
                        Ordering::Equal,
                        "{x} / {y} p={p} {mode:?}"
                    );
                    assert_eq!(cx.status(), flags, "{x} / {y} p={p} {mode:?}");
                }
            }
        }
    }
}

#[test]
fn inline_division_rounds_once_at_etiny() {
    // Each exact quotient is near half a subnormal unit. Rounding to
    // the context precision first would turn both into the same tie.
    let scale = 10u128.pow(33);
    let y = Decimal::from(2 * scale);
    let mut cx = Context::new(3).unwrap().with_exponents(-2, 2).unwrap();
    let tiny = Status::SUBNORMAL | Status::UNDERFLOW | Status::ROUNDED | Status::INEXACT;
    for (a, want, flags) in [
        (scale - 1, "0.0000", tiny | Status::CLAMPED),
        (scale + 1, "0.0001", tiny),
    ] {
        let x = Decimal::from_parts(false, BigUint::from(a), -4).unwrap();
        let z = cx.div(&x, &y);
        assert_eq!(z.total_cmp(&want.parse().unwrap()), Ordering::Equal);
        assert_eq!(cx.clear_status(), flags);
    }
}

#[test]
fn distant_operands_break_ties() {
    // A tie at 40 digits, moved by an operand far below the last one.
    let tie = format!("2{}5", "0".repeat(39)).parse::<Decimal>().unwrap();
    let even: Decimal = format!("2{}E1", "0".repeat(39)).parse().unwrap();
    let odd: Decimal = format!("2{}1E1", "0".repeat(38)).parse().unwrap();
    let mut cx = Context::new(40).unwrap();
    for exponent in [-30, -31, -45, -80, -900_000] {
        let tail: Decimal = format!("1E{exponent}").parse().unwrap();
        assert_eq!(cx.add(&tie, &tail), odd, "{exponent}");
        assert_eq!(cx.sub(&tie, &tail), even, "{exponent}");
    }
    assert_eq!(cx.add(&tie, &Decimal::ZERO), even);
}

#[test]
fn exponent_limits_use_the_general_path() {
    let nines = "9".repeat(70);
    let d = |s: &str| s.parse::<Decimal>().unwrap();
    let mut cx = Context::new(70).unwrap().with_exponents(-100, 100).unwrap();
    let x: Decimal = format!("{nines}E31").parse().unwrap();
    // The carry leaves the range.
    assert!(cx.add(&x, &d("5E30")).is_infinite());
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let even = d(&format!("{}8E31", "9".repeat(69)));
    assert_eq!(cx.sub(&x, &d("5E30")), even);
    // One step below the normal range, 69 digits round up into it.
    let z = cx.mul(&d(&format!("{nines}E-170")), &Decimal::ONE);
    let normal = d(&format!("1{}E-169", "0".repeat(69)));
    assert!(z == normal && z.same_quantum(&normal), "{z}");
    assert!(
        cx.clear_status()
            .contains(Status::SUBNORMAL | Status::UNDERFLOW)
    );
    // Two steps below, all 68 remaining digits carry.
    let z = cx.mul(&d(&format!("{nines}E-170")), &d("0.1"));
    let least = d(&format!("1{}E-169", "0".repeat(68)));
    assert!(z == least && z.same_quantum(&least), "{z}");
    assert!(cx.status().contains(Status::SUBNORMAL | Status::UNDERFLOW));
    // Clamping pads a short coefficient until its exponent fits.
    let mut cx = cx.with_clamp(true);
    cx.clear_status();
    let x = d(&format!("1{}1E17", "0".repeat(20)));
    let z = cx.mul(&x, &x);
    assert_eq!((z.exponent(), z.precision()), (31, 46));
    assert_eq!(z, Context::UNLIMITED.clone().mul(&x, &x));
    assert_eq!(cx.status(), Status::CLAMPED);
}

/// Cross a decimal word boundary in both directions, including an exact
/// shift, ties, a borrow through zeros and a carry through nines.
#[test]
fn shifted_addition_rounds_once() {
    let one = BigUint::from(1u8);
    for p in [16, 34, 39, 57, 76, 100, 257] {
        let power = ten(p);
        let leading = &power / 10u8;
        for gap in 1..=19.min(p - 1) {
            let unit = ten(gap);
            let half = &unit / 2u8;
            for (a, b) in [
                (&power - 1u8, &leading + &half),
                (&leading * 3u8, &leading + &half - 1u8),
                (&leading * 5u8, &leading + &half + 1u8),
                (&leading * 8u8, leading.clone()),
                (leading.clone(), &power - 1u8),
                (&power - &leading / &unit - 1u8, &leading + &half),
            ] {
                let x = Decimal::from_parts(false, a.clone(), 0).unwrap();
                let y = Decimal::from_parts(false, b.clone(), -gap).unwrap();
                for mode in MODES {
                    let mut cx = Context::new(p as usize).unwrap().with_rounding(mode);
                    for neg in [false, true] {
                        let z = if neg { cx.sub(&y, &x) } else { cx.add(&y, &x) };
                        let exact = sum(&(neg, a.clone(), 0), &(false, b.clone(), -gap), mode);
                        let (want, flags) = rounded(exact, &one, p as usize, mode);
                        assert_eq!(z.total_cmp(&want), Ordering::Equal, "{x} {y} {mode:?}");
                        assert_eq!(cx.clear_status(), flags, "{x} {y} {mode:?}");
                    }
                }
            }
        }
    }
}

/// Discard whole radix words, including shifts that leave no whole digits.
#[test]
fn shifted_addition_with_omitted_words() {
    let one = BigUint::from(1u8);
    let mut out = Decimal::ZERO;
    for p in [39, 57, 100, 257] {
        let power = ten(p);
        let leading = &power / 10u8;
        for gap in [20, 37, 38, 39, 57, 58, p - 1, p, p + 20] {
            let mut pairs = vec![
                (&leading * 5u8, BigUint::ZERO),
                (&leading * 3u8, one.clone()),
                (leading.clone(), &power - 1u8),
                (&power - 1u8, &power - 1u8),
            ];
            if gap <= p {
                let unit = ten(gap);
                let half = &unit / 2u8;
                for tail in [&half - 1u8, half.clone(), &half + 1u8] {
                    pairs.push((&leading * 2u8, tail.clone()));
                    if gap < p {
                        pairs.push((&leading * 2u8, &unit + tail));
                    }
                }
                if gap < p {
                    pairs.push((&power - 1u8, unit.clone()));
                    pairs.push((&power - 1u8, &unit + 1u8));
                    pairs.push((&power - 2u8, &unit + half));
                }
            }
            for (a, b) in pairs {
                let x = Decimal::from_parts(false, a.clone(), 0).unwrap();
                let y = Decimal::from_parts(false, b.clone(), -gap).unwrap();
                let (nx, ny) = (-&x, -&y);
                for mode in MODES {
                    let mut cx = Context::new(p as usize).unwrap().with_rounding(mode);
                    for (sx, sy) in [(false, false), (false, true), (true, false), (true, true)] {
                        let exact = sum(&(sx, a.clone(), 0), &(sy, b.clone(), -gap), mode);
                        let (want, flags) = rounded(exact, &one, p as usize, mode);
                        cx.raise(Status::LOST_DIGITS);
                        match (sx, sy) {
                            (false, false) => cx.add_into(&mut out, &x, &y),
                            (false, true) => cx.sub_into(&mut out, &x, &y),
                            (true, false) => cx.sub_into(&mut out, &y, &x),
                            (true, true) => cx.add_into(&mut out, &ny, &nx),
                        };
                        assert_eq!(
                            out.total_cmp(&want),
                            Ordering::Equal,
                            "{sx} {x} {sy} {y} p={p} {mode:?}"
                        );
                        assert_eq!(cx.clear_status(), flags | Status::LOST_DIGITS);
                    }
                }
            }
        }
    }
}

#[test]
fn shifted_addition_loses_width_at_etiny() {
    let mut cx = Context::new(39).unwrap().with_exponents(-50, 50).unwrap();
    let leading = ten(38);
    let x = Decimal::from_parts(false, leading.clone(), cx.etiny()).unwrap();
    let predecessor = Decimal::from_parts(false, leading - 1u8, cx.etiny()).unwrap();
    let half = ten(20) / 2u8;
    let flags = Status::SUBNORMAL | Status::UNDERFLOW | Status::ROUNDED | Status::INEXACT;
    for (tail, want) in [
        (&half - 1u8, &x),
        (half.clone(), &x),
        (half + 1u8, &predecessor),
    ] {
        let y = Decimal::from_parts(false, tail, cx.etiny() - 20).unwrap();
        assert_eq!(cx.sub(&x, &y).total_cmp(want), Ordering::Equal);
        assert_eq!(cx.clear_status(), flags);
    }
}

#[test]
fn shifted_rounding_promotes_inline_coefficient() {
    let mut cx = Context::new(39).unwrap();
    let x = Decimal::from(u128::MAX);
    let y = Decimal::new(5, 1);
    let z = cx.add(&x, &y);
    assert_eq!(z.coefficient(), BigUint::from(u128::MAX) + 1u8);
    assert_eq!(z.exponent(), 0);
    assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
}

/// Alignment can require three words even when either input or the
/// rounded result fits inline. Check the full quantum and flags.
#[test]
fn three_word_alignment() {
    let one = BigUint::from(1u8);
    let max = BigUint::from(u128::MAX);
    let a = ten(33) * 5u8;
    for (gap, left, right) in [
        (5, a.clone(), ten(33) + 7u8),
        (5, a.clone(), ten(38) * 4u8 + 49_999u32),
        (5, a.clone(), ten(38) * 4u8 + 50_000u32),
        (5, a.clone(), ten(38) * 4u8 + 50_001u32),
        (5, a.clone(), ten(38) * 5u8),
        (5, a.clone(), ten(38) * 5u8 + 1u8),
        (5, a, ten(38) * 5u8 - 1u8),
        (1, &max / 10u8, &max % 10u8),
        (1, &max / 10u8, &max % 10u8 + 1u8),
        (19, ten(38) - 1u8, ten(19) - 1u8),
        (19, ten(38) - 1u8, ten(19)),
    ] {
        let x = Decimal::from_parts(false, left.clone(), 0).unwrap();
        let y = Decimal::from_parts(false, right.clone(), -gap).unwrap();
        for mode in MODES {
            for p in [34, 37, 38, 40, 57] {
                let mut cx = Context::new(p).unwrap().with_rounding(mode);
                for (sx, sy) in [(false, false), (false, true), (true, false)] {
                    let exact = sum(&(sx, left.clone(), 0), &(sy, right.clone(), -gap), mode);
                    let (want, flags) = rounded(exact, &one, p, mode);
                    let z = if sx {
                        cx.sub(&y, &x)
                    } else if sy {
                        cx.sub(&x, &y)
                    } else {
                        cx.add(&x, &y)
                    };
                    assert_eq!(z.total_cmp(&want), Ordering::Equal, "{x} {y} {mode:?} {p}");
                    assert_eq!(cx.clear_status(), flags, "{x} {y} {mode:?} {p}");
                }
            }
        }
    }
}

#[test]
fn long_sum_prefix_at_rounding_boundaries() {
    let one = BigUint::from(1u8);
    let decade = ten(37);
    let (left_scale, right_scale) = (ten(39), ten(40));
    for p in [1, 34, 37] {
        let half = ten(38 - p as i64) / 2u8;
        for (subtract, boundary) in [
            (false, &decade * 3u8),
            (false, &decade * 3u8 + &half),
            (false, &decade * 10u8),
            (true, decade.clone()),
            (true, &decade * 3u8 + &half),
            (true, BigUint::from(2u8)),
        ] {
            // Place the two truncated heads beside an exact point or midpoint.
            // Their tails can preserve a boundary or cross it in either direction.
            for (offset, a_tail, b_tail) in [
                (-2i32, 9u8, 9u8),
                (-1, 4, 4),
                (-1, 5, 5),
                (-1, 6, 6),
                (0, 0, 0),
                (0, 2, 1),
                (0, 1, 2),
                (1, 1, 9),
            ] {
                let h = if offset < 0 {
                    &boundary - offset.unsigned_abs()
                } else {
                    &boundary + offset as u32
                };
                let a = if subtract { &h + &decade } else { &h - &decade };
                let a = a * &left_scale + &left_scale / 10u8 * a_tail;
                let b = &decade * &right_scale + &right_scale / 10u8 * b_tail;
                for neg in [false, true] {
                    let x = Decimal::from_parts(neg, a.clone(), -39).unwrap();
                    let y = Decimal::from_parts(neg, b.clone(), -40).unwrap();
                    for swapped in [false, true] {
                        let (lhs, rhs) = if swapped { (&y, &x) } else { (&x, &y) };
                        let a = (neg ^ (subtract && swapped), a.clone(), -39);
                        let b = (neg ^ (subtract && !swapped), b.clone(), -40);
                        for mode in MODES {
                            let (want, flags) = rounded(sum(&a, &b, mode), &one, p, mode);
                            let mut c = Context::new(p).unwrap().with_rounding(mode);
                            let got = if subtract {
                                c.sub(lhs, rhs)
                            } else {
                                c.add(lhs, rhs)
                            };
                            assert_eq!(
                                got.total_cmp(&want),
                                Ordering::Equal,
                                "{lhs} {rhs} {mode:?} {p}"
                            );
                            assert_eq!(c.clear_status(), flags, "{lhs} {rhs} {mode:?} {p}");

                            let mut out = x.clone();
                            c.raise(Status::DIVISION_BY_ZERO);
                            if subtract {
                                c.sub_into(&mut out, lhs, rhs);
                            } else {
                                c.add_into(&mut out, lhs, rhs);
                            }
                            assert_eq!(
                                out.total_cmp(&want),
                                Ordering::Equal,
                                "{lhs} {rhs} {mode:?} {p}"
                            );
                            assert_eq!(c.status(), flags | Status::DIVISION_BY_ZERO);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn long_sum_prefix_refines_within_three_words() {
    let one = BigUint::from(1u8);
    let decade = ten(37);
    let midpoint = &decade * 3u8 + 5u8;
    let before_midpoint = &midpoint - 1u8;
    let half = 5 * 10u64.pow(18);
    let b_head = ten(19);

    // The smaller operand is 18 digits below the larger one. The larger
    // operand has one or 18 digits left in the boundary word. The smaller
    // operand has 19. Tails are expressed in units of 10^-19.
    for (subtract, p, head, places, a_tail, b_tail) in [
        (false, 37, &midpoint, 39, 0, half),
        (false, 37, &midpoint, 56, 0, 10),
        (false, 37, &midpoint, 56, 0, 1),
        // A carry can leave the sum on either side of the midpoint or at it.
        (false, 37, &before_midpoint, 56, half - 1, half - 1),
        (false, 37, &before_midpoint, 56, half + 10, half),
        (false, 37, &before_midpoint, 56, half - 1, half + 1),
        (false, 37, &before_midpoint, 56, half - 1, half + 2),
        (false, 37, &before_midpoint, 56, half, half),
        (false, 37, &before_midpoint, 56, half, half + 1),
        // The difference can depend on the last visible or first unseen digit.
        (true, 37, &midpoint, 56, half, half - 10),
        (true, 37, &midpoint, 56, half, half + 10),
        (true, 37, &midpoint, 56, half, half + 1),
        // Borrowing across this decade leaves a guard at p=36 only.
        (true, 36, &decade, 56, 1, 10),
        (true, 37, &decade, 56, 1, 10),
        (true, 37, &decade, 56, 10, 10),
    ] {
        let a_head = if subtract {
            head + &b_head
        } else {
            head - &b_head
        };
        let a = a_head * ten(places) + ten(places - 19) * a_tail;
        let b = &b_head * ten(57) + ten(38) * b_tail;
        for neg in [false, true] {
            let x = Decimal::from_parts(neg, a.clone(), -places).unwrap();
            let y = Decimal::from_parts(neg, b.clone(), -57).unwrap();
            for mode in MODES {
                let exact = sum(
                    &(neg, b.clone(), -57),
                    &(neg ^ subtract, a.clone(), -places),
                    mode,
                );
                let (want, flags) = rounded(exact, &one, p, mode);
                let mut c = Context::new(p).unwrap().with_rounding(mode);
                let got = if subtract {
                    c.sub(&y, &x)
                } else {
                    c.add(&y, &x)
                };
                assert_eq!(
                    got.total_cmp(&want),
                    Ordering::Equal,
                    "{x} {y} {subtract} {p} {mode:?}"
                );
                assert_eq!(c.status(), flags, "{x} {y} {subtract} {p} {mode:?}");
            }
        }
    }
}

#[test]
fn long_sum_prefix_at_exponent_limits() {
    let nines = ten(38) - 3u8;
    let twice_rounds_differently = ten(31) * 1_234_951u32 + 7u8;
    let right = ten(77) + 1u8;
    for limit in [50, MAX_EXPONENT] {
        for (p, adjusted, head) in [
            (4, -limit - 1, &twice_rounds_differently),
            (37, -limit - 38, &nines),
            (37, -limit - 1, &nines),
            (37, limit - 1, &nines),
            (37, limit, &nines),
        ] {
            let left = head * ten(39) + 1u8;
            for gap in [1, 37, 38, 39] {
                let (e, f) = (adjusted - 76, adjusted - 77 - gap);
                for neg in [false, true] {
                    let x = Decimal::from_parts(neg, left.clone(), e).unwrap();
                    let y = Decimal::from_parts(neg, right.clone(), f).unwrap();
                    // Align the exact integers before giving the result to the finalizer.
                    let exact = Decimal::from_parts(neg, &left * ten(e - f) + &right, f).unwrap();
                    for mode in MODES {
                        for clamp in [false, true] {
                            let mut c = Context::new(p)
                                .unwrap()
                                .with_exponents(-limit, limit)
                                .unwrap()
                                .with_rounding(mode)
                                .with_clamp(clamp);
                            let mut reference = c;
                            let want = reference.round(&exact);
                            let got = c.add(&x, &y);
                            assert_eq!(
                                got.total_cmp(&want),
                                Ordering::Equal,
                                "{x} {y} {mode:?} {p}"
                            );
                            assert_eq!(c.status(), reference.status(), "{x} {y} {mode:?} {p}");
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn rounds_long_dividends_with_discarded_words() {
    let mut out = Decimal::ZERO;
    let mut scratch = numkit::Scratch::new();
    for (p, divisor) in [(16, 1_234_567_890_123_456u64.into()), (128, ten(40) + 7u8)] {
        let y = Decimal::from_parts(false, divisor.clone(), -2).unwrap();
        let even = ten(p as i64 + 1) * 2u8;
        for places in [1, 18, 19, 20, 76, 4096] {
            let scale = ten(places);
            let midpoint = (&even + 50u8) * &divisor * &scale;
            // A nonzero low digit can move an apparent tie above the midpoint.
            for n in [
                &even * &divisor * &scale,
                &midpoint - 1u8,
                midpoint.clone(),
                &midpoint + 1u8,
                &midpoint + &scale,
            ] {
                for neg in [false, true] {
                    let x = Decimal::from_parts(neg, n.clone(), -5).unwrap();
                    for mode in MODES {
                        let mut cx = Context::new(p).unwrap().with_rounding(mode);
                        let (want, flags) = rounded((neg, n.clone(), -3), &divisor, p, mode);
                        assert_eq!(
                            cx.div_into_with_scratch(&mut out, &x, &y, &mut scratch)
                                .total_cmp(&want),
                            Ordering::Equal,
                            "p={p}, places={places}, {mode:?}, {out} vs {want}"
                        );
                        assert_eq!(cx.status(), flags);
                    }
                }
            }
        }
    }
}

#[test]
fn rounds_long_integer_quotients_at_exponent_limits() {
    let p = 128;
    let divisor = ten(40) + 7u8;
    let y = Decimal::from_parts(false, divisor.clone(), 0).unwrap();
    let even = ten(p as i64 + 1) * 2u8;
    let midpoint = (&even + 50u8) * ten(40);
    for n in [&even * ten(40), midpoint.clone(), midpoint + 1u8] {
        for adjusted in [-179, -178, -177, -51, -50, 50, 51] {
            let exponent = adjusted - (p as i64 + 41);
            let exact = Decimal::from_parts(false, n.clone(), exponent).unwrap();
            let x = Decimal::from_parts(false, &n * &divisor, exponent).unwrap();
            for mode in MODES {
                let mut cx = Context::new(p)
                    .unwrap()
                    .with_exponents(-50, 50)
                    .unwrap()
                    .with_clamp(true)
                    .with_rounding(mode);
                let mut reference = cx;
                assert_eq!(
                    cx.div(&x, &y).total_cmp(&reference.round(&exact)),
                    Ordering::Equal
                );
                assert_eq!(cx.status(), reference.status());
            }
            for mut cx in [
                Context::new(Context::MAX_PRECISION).unwrap(),
                Context::UNLIMITED,
            ] {
                assert_eq!(cx.div(&x, &y).total_cmp(&exact), Ordering::Equal);
                assert_eq!(cx.status(), Status::EMPTY);
            }
        }
    }
}

/// Each pair of lengths picks its own scale, and an edge of either length
/// moves the last place. The long dividends scale the divisor instead.
#[test]
fn inline_quotients_round_once() {
    for p in [1, 7, 16, 19, 33, 34, 35, 38] {
        for da in 1..=38 {
            for db in 1..=38 {
                let (x, y) = (ten(da - 1), ten(db - 1));
                for a in [x.clone(), &x + 1u8, &x * 7u8 - 1u8, &x * 10u8 - 1u8] {
                    for b in [y.clone(), &y + 1u8, &y * 3u8, &y * 10u8 - 1u8] {
                        let mode = MODES[(da * 7 + db) as usize % MODES.len()];
                        let mut ctx = Context::new(p).unwrap().with_rounding(mode);
                        let d = Decimal::from(b.clone());
                        for neg in [false, true] {
                            let n = Decimal::from(a.clone()).with_sign(neg);
                            let z = ctx.div(&n, &d);
                            let (want, status) = rounded((neg, a.clone(), 0), &b, p, mode);
                            assert!(z.same_quantum(&want), "{n}/{d} {p} {mode:?}");
                            assert_eq!(
                                (z, ctx.clear_status()),
                                (want, status),
                                "{n}/{d} {p} {mode:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn leading_products_round_like_exact_integers() {
    let one = BigUint::from(1u8);
    let boundary = ten(19 * 139);
    let mut out = Decimal::ZERO;
    let mut scratch = numkit::Scratch::new();
    for p in [1, 16, 18, 19, 34, 37, 38, 39, 760, 1216, 1217, 1536] {
        let scale = ten(if p > 1216 { 2800 } else { 280 });
        let factor = &scale * 10u8;
        let tie = (ten(p as i64) * 2u8 + 5u8) * &scale;
        let dense = &factor - 1u8;
        let complementary = if p > 1216 { 10_000 } else { 1200 };
        for (a, b) in [
            (&tie - 1u8, factor.clone()),
            (tie.clone(), factor.clone()),
            (&tie + 1u8, factor.clone()),
            (dense.clone(), dense.clone()),
            // Exercise the refined guards with partial top words and a
            // rectangular product, then a carry that still needs the full path.
            (ten(19 * 139 + 6) - 1u8, ten(19 * 26 + 1) - 1u8),
            (&boundary * 2u8 - 1u8, &boundary * 5u8 + 3u8),
            (&dense + 43u8, &tie + 79u8),
            (&tie + 1u8, BigUint::from(7u8)),
            (
                BigUint::from(2u8).pow(complementary),
                BigUint::from(5u8).pow(complementary),
            ),
        ] {
            for neg in [false, true] {
                let x = Decimal::from_parts(neg, a.clone(), -4).unwrap();
                let y = Decimal::from_parts(false, b.clone(), 7).unwrap();
                let exact = (neg, &a * &b, 3);
                for mode in MODES {
                    let (want, flags) = rounded(exact.clone(), &one, p, mode);
                    let mut cx = Context::new(p).unwrap().with_rounding(mode);
                    cx.raise(Status::DIVISION_BY_ZERO);
                    let want_status = flags | Status::DIVISION_BY_ZERO;
                    let result = cx.mul(&x, &y);
                    assert_eq!(result.total_cmp(&want), Ordering::Equal, "p={p} {mode:?}");
                    assert_eq!(cx.status(), want_status);

                    cx.clear_status();
                    cx.raise(Status::DIVISION_BY_ZERO);
                    cx.mul_into_with_scratch(&mut out, &y, &x, &mut scratch);
                    assert_eq!(out.total_cmp(&want), Ordering::Equal, "p={p} {mode:?}");
                    assert_eq!(cx.status(), want_status);
                }
            }
        }
    }
}

#[test]
fn leading_squares_round_like_exact_integers() {
    let one = BigUint::from(1u8);
    let midpoint = ten(280) * 25u8;
    let wide = ten(1300) + ten(677) * 1205u32 + 593u32;
    #[cfg(not(has_allocator_api))]
    let (mut out, mut scratch) = (Decimal::ZERO, numkit::Scratch::new());
    #[cfg(has_allocator_api)]
    let allocator = std::alloc::System;
    #[cfg(has_allocator_api)]
    let (mut out, mut scratch) = (
        Decimal::zero_in(&allocator),
        numkit::Scratch::new_in(&allocator),
    );
    let cases = [
        (&midpoint - 1u8, 2),
        (midpoint.clone(), 2),
        (&midpoint + 1u8, 2),
        (midpoint, 3),
        (ten(10_000) - 1u8, 16),
        (wide.clone(), 37),
        (wide.clone(), 38),
        (wide.clone(), 209),
        (wide.clone(), 210),
        (wide, 1216),
    ];
    for (a, p) in cases {
        let x = Decimal::from_parts(true, a.clone(), -4).unwrap();
        let exact = (false, &a * &a, -8);
        for mode in MODES {
            let (want, flags) = rounded(exact.clone(), &one, p, mode);
            let mut cx = Context::new(p).unwrap().with_rounding(mode);
            let result = cx.mul(&x, &x);
            assert_eq!(result.total_cmp(&want), Ordering::Equal, "p={p} {mode:?}");
            assert_eq!(cx.clear_status(), flags);

            cx.mul_into_with_scratch(&mut out, &x, &x, &mut scratch);
            assert_eq!(out.total_cmp(&want), Ordering::Equal, "p={p} {mode:?}");
            assert_eq!(cx.status(), flags);
        }
    }
}

#[test]
fn leading_products_at_exponent_limits() {
    let mut scratch = numkit::Scratch::new();
    let mut out = Decimal::ZERO;
    let scale = ten(300);
    let b = ten(290);
    let y = Decimal::from(b.clone());
    for p in [2, 34] {
        // Straddle the midpoint between the largest subnormal and the
        // smallest normal, then check deeper underflow and overflow.
        let exp = -610 - p as i64;
        let midpoint = &scale * (ten(p as i64) - 5u8);
        let cases = [
            (&midpoint - 1u8, exp),
            (midpoint.clone(), exp),
            (&midpoint + 1u8, exp),
            (midpoint.clone(), exp - 5),
            (&scale * (ten(p as i64 + 1) - 5u8), exp + 40),
            (midpoint, exp + 42),
        ];
        for (a, exp) in cases {
            for neg in [false, true] {
                let x = Decimal::from_parts(neg, a.clone(), exp).unwrap();
                let exact = Decimal::from_parts(neg, &a * &b, exp).unwrap();
                for mode in MODES {
                    let mut reference = Context::new(p)
                        .unwrap()
                        .with_exponents(-20, 20)
                        .unwrap()
                        .with_traps(Status::INEXACT | Status::OVERFLOW | Status::UNDERFLOW)
                        .with_clamp(true)
                        .with_rounding(mode);
                    let mut cx = reference;
                    let want = reference.round(&exact);
                    cx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
                    assert_eq!(
                        out.total_cmp(&want),
                        Ordering::Equal,
                        "{p} {exp} {neg} {mode:?}"
                    );
                    assert_eq!(cx.status(), reference.status());
                    assert_eq!(cx.check(), reference.check());
                }
            }
        }
    }
}

#[test]
fn leading_fma_rounds_signed_integer_intermediates() {
    let one = BigUint::from(1u8);
    let mut out = Decimal::ZERO;
    let mut scratch = numkit::Scratch::new();
    #[cfg(has_allocator_api)]
    let mut custom = Decimal::zero_in(&std::alloc::System);
    #[cfg(has_allocator_api)]
    let mut work = numkit::Scratch::new_in(&std::alloc::System);
    for p in [2usize, 34, 35, 37, 38, 39, 512, 1216, 1217] {
        let n = if p > 1216 {
            140
        } else {
            p.div_ceil(19).max(12) + 8
        };
        let a = "1704956487362032519".repeat(n).parse::<BigUint>().unwrap();
        let b = "8162499310062817407".repeat(n).parse::<BigUint>().unwrap();
        let y = (false, b, 9);
        let v = Decimal::from_parts(y.0, y.1.clone(), y.2).unwrap();
        for neg in [false, true] {
            let x = (neg, a.clone(), -16);
            let u = Decimal::from_parts(x.0, x.1.clone(), x.2).unwrap();
            let exact = product(&x, &y);
            let places = exact.1.to_string().len() as i64 - p as i64 - 2;
            let prefix = &exact.1 / ten(places);
            let exp = exact.2 + places;
            for z in [
                (neg, prefix.clone(), exp),
                (neg, &prefix * ten(41) + 1u8, exp - 41),
                (!neg, &prefix * ten(41), exp - 41),
                (!neg, &prefix * ten(41) + 1u8, exp - 41),
                (!neg, &prefix * 2u8, exp),
                (!neg, exact.1.clone(), exact.2),
                (!neg, &exact.1 + 1u8, exact.2),
                (!neg, BigUint::ZERO, exact.2 - 30),
            ] {
                let w = Decimal::from_parts(z.0, z.1.clone(), z.2).unwrap();
                for mode in MODES {
                    let (want, flags) = rounded(sum(&exact, &z, mode), &one, p, mode);
                    let mut cx = Context::new(p).unwrap().with_rounding(mode);
                    cx.fma_into_with_scratch(&mut out, &u, &v, &w, &mut scratch);
                    assert_eq!(out.total_cmp(&want), Ordering::Equal, "p={p} {mode:?}");
                    assert_eq!(cx.status(), flags, "p={p} {mode:?}");
                    #[cfg(has_allocator_api)]
                    {
                        cx.clear_status();
                        cx.fma_into_with_scratch(&mut custom, &u, &v, &w, &mut work);
                        assert_eq!(custom.total_cmp(&want), Ordering::Equal);
                        assert_eq!(cx.status(), flags);
                    }
                }
            }
        }
    }
}

#[test]
fn wide_fma_compares_more_than_the_matching_end_words() {
    // At p=1217 the product uses the recursive prefix branch. The
    // leading digits and low word can match while the middle differs.
    let x = (false, ten(2800) / 7u8, -9);
    let y = (false, ten(2800) / 3u8, 12);
    let u = Decimal::from_parts(false, x.1.clone(), x.2).unwrap();
    let v = Decimal::from_parts(false, y.1.clone(), y.2).unwrap();
    let exact = product(&x, &y);
    let middle = ten(5000) + ten(19);
    let one = BigUint::from(1u8);
    let mut scratch = numkit::Scratch::new();
    let mut out = Decimal::ZERO;
    for coefficient in [
        exact.1.clone(),
        &exact.1 - &middle,
        &exact.1 + &middle,
        &exact.1 + 1u8,
        &exact.1 - ten(5596),
    ] {
        let z = (true, coefficient, exact.2);
        let w = Decimal::from_parts(z.0, z.1.clone(), z.2).unwrap();
        for mode in MODES {
            let (want, flags) = rounded(sum(&exact, &z, mode), &one, 1217, mode);
            let mut cx = Context::new(1217).unwrap().with_rounding(mode);
            cx.fma_into_with_scratch(&mut out, &u, &v, &w, &mut scratch);
            assert_eq!(out.total_cmp(&want), Ordering::Equal, "{mode:?}");
            assert_eq!(cx.status(), flags, "{mode:?}");
        }
    }
}

#[test]
fn leading_fma_midpoints_at_exponent_limits() {
    let mut scratch = numkit::Scratch::new();
    let mut out = Decimal::ZERO;
    let y = (false, ten(290), 0);
    let v = Decimal::from(y.1.clone());
    for (head, exp) in [
        (995u16, -573),
        (995, -572),
        (100, -612),
        (95, -612),
        (5, -612),
    ] {
        for neg in [false, true] {
            let x = (neg, ten(300) * head, exp);
            let u = Decimal::from_parts(neg, x.1.clone(), exp).unwrap();
            let exact = product(&x, &y);
            // A distant addend breaks a tie or crosses the normal boundary.
            // A larger opposing addend can pull the product out of overflow.
            for (sign, coefficient, shift) in [
                (neg, 1u8, -200),
                (!neg, 0, -200),
                (!neg, 1, -200),
                (!neg, 5, 590),
            ] {
                let z = (sign, BigUint::from(coefficient), exp + shift);
                let w = Decimal::from_parts(z.0, z.1.clone(), z.2).unwrap();
                for mode in MODES {
                    let mut reference = Context::new(2)
                        .unwrap()
                        .with_exponents(-20, 20)
                        .unwrap()
                        .with_traps(Status::INEXACT | Status::OVERFLOW | Status::UNDERFLOW)
                        .with_clamp(true)
                        .with_rounding(mode);
                    let mut cx = reference;
                    let (sign, coeff, exponent) = sum(&exact, &z, mode);
                    let value = Decimal::from_parts(sign, coeff, exponent).unwrap();
                    let want = reference.round(&value);
                    cx.fma_into_with_scratch(&mut out, &u, &v, &w, &mut scratch);
                    assert_eq!(
                        out.total_cmp(&want),
                        Ordering::Equal,
                        "{head}E{exp} {mode:?}"
                    );
                    assert_eq!(cx.status(), reference.status());
                    assert_eq!(cx.check(), reference.check());
                }
            }
        }
    }
}

#[cfg(has_allocator_api)]
#[test]
fn leading_fma_retries_when_staging_storage_is_unavailable() {
    use std::{
        alloc::{AllocError, Allocator, Layout},
        ptr::NonNull,
    };

    struct Reject;

    // SAFETY: This allocator never returns a block, so it has no valid
    // nonempty allocations to track or deallocate.
    #[allow(unsafe_code, reason = "test allocator always rejects allocation")]
    unsafe impl Allocator for Reject {
        fn allocate(&self, _: Layout) -> Result<NonNull<[u8]>, AllocError> {
            Err(AllocError)
        }

        unsafe fn deallocate(&self, _: NonNull<u8>, _: Layout) {}
    }

    // A certified attempt at this precision needs staging storage, but
    // schoolbook fallback multiplication can write directly to out.
    let a = ten(300) + 77u8;
    let b = ten(290) + 3u8;
    let x = Decimal::from(a.clone());
    let y = Decimal::from(b.clone());
    let mut scratch = numkit::Scratch::new_in(&Reject);
    let mut out = Decimal::from(ten(620));
    for mode in MODES {
        let mut reference = Context::new(38).unwrap().with_rounding(mode);
        let mut cx = reference;
        let expected = reference.round(&Decimal::from(&a * &b + 1u8));
        cx.fma_into_with_scratch(&mut out, &x, &y, &Decimal::ONE, &mut scratch);
        assert_eq!(out.total_cmp(&expected), Ordering::Equal);
        assert_eq!(cx.status(), reference.status());
    }
}

#[test]
fn long_exact_and_fused_products_keep_the_low_words() {
    let a = ten(480) + 29u8;
    let b = ten(320) - 53u8;
    let product = &a * &b;
    let x = Decimal::from(a);
    let y = Decimal::from(b);
    let exact = Decimal::from(product.clone());
    let z = Decimal::from_parts(true, product - 1u8, 0).unwrap();
    let mut unlimited = Context::UNLIMITED;
    assert_eq!(unlimited.mul(&x, &y).total_cmp(&exact), Ordering::Equal);
    assert_eq!(unlimited.status(), Status::EMPTY);
    let mut cx = Context::new(16).unwrap();
    assert_eq!(cx.fma(&x, &y, &z).total_cmp(&Decimal::ONE), Ordering::Equal);
    assert_eq!(cx.status(), Status::EMPTY);
}

#[test]
fn balanced_rounded_products_and_squares_match_integer_rounding() {
    let p = 4096;
    let a = ten(4095) * 9u8 + ten(3085) * 7u8 + ten(1056) * 71u8 + 83u8;
    let b = ten(4095) * 3u8 + ten(3915) * 2u8 + ten(1367) * 13u8 + 67u8;
    let partial = ten(4085) * 3u8 + ten(3085) * 2u8 + ten(1016) * 84u8 + 57u8;
    let tie = (ten(2048) * 3u8 + 5u8) * ten(2050);
    let dense = ten(4096) - 1u8;
    let one = BigUint::from(1u8);
    let mut out = Decimal::ZERO;
    let mut scratch = numkit::Scratch::new();
    for (a, b, p) in [
        (a.clone(), Some(b.clone()), p),
        (a, Some(b), 4600),
        (partial, None, 4086),
        (ten(4095) * 8u8, None, p),
        (dense.clone(), Some(&dense - 412u32), p),
        (dense, None, p),
        (&tie - 1u8, None, p),
        (tie.clone(), None, p),
        (&tie + 1u8, None, p),
    ] {
        let product = &a * b.as_ref().unwrap_or(&a);
        let b = b.map(|b| Decimal::from_parts(false, b, 7).unwrap());
        for neg in [false, true] {
            let x = Decimal::from_parts(neg, a.clone(), -4).unwrap();
            let y = b.as_ref().unwrap_or(&x);
            let exp = if b.is_some() { 3 } else { -8 };
            let exact = (b.is_some() && neg, product.clone(), exp);
            for mode in MODES {
                let (want, flags) = rounded(exact.clone(), &one, p, mode);
                let mut cx = Context::new(p).unwrap().with_rounding(mode);
                cx.raise(Status::DIVISION_BY_ZERO);
                assert_eq!(
                    cx.mul(&x, y).total_cmp(&want),
                    Ordering::Equal,
                    "{p} {mode:?}"
                );
                assert_eq!(cx.clear_status(), flags | Status::DIVISION_BY_ZERO);
                cx.mul_into_with_scratch(&mut out, y, &x, &mut scratch);
                assert_eq!(out.total_cmp(&want), Ordering::Equal, "{p} {mode:?}");
                assert_eq!(cx.status(), flags);
            }
        }
    }
}

#[test]
fn balanced_rounded_products_at_exponent_limits() {
    let a = ten(4095) * 7u8 + ten(3262) * 29u8 + 53u8;
    let b = ten(4095) * 3u8 + ten(1107) * 41u8 + 71u8;
    let product = &a * &b;
    let digits = product.to_string().len() as i64;
    let y = Decimal::from(b);
    let mut scratch = numkit::Scratch::new();
    let mut out = Decimal::ZERO;
    for adjusted in [-4121, -22, -21, -20, 19, 20, 21] {
        let exp = adjusted - digits + 1;
        for neg in [false, true] {
            let x = Decimal::from_parts(neg, a.clone(), exp).unwrap();
            let exact = Decimal::from_parts(neg, product.clone(), exp).unwrap();
            for mode in MODES {
                let mut reference = Context::new(4096)
                    .unwrap()
                    .with_exponents(-20, 20)
                    .unwrap()
                    .with_traps(Status::INEXACT | Status::OVERFLOW | Status::UNDERFLOW)
                    .with_clamp(true)
                    .with_rounding(mode);
                let mut cx = reference;
                let want = reference.round(&exact);
                cx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
                assert_eq!(
                    out.total_cmp(&want),
                    Ordering::Equal,
                    "{adjusted} {neg} {mode:?}"
                );
                assert_eq!(cx.status(), reference.status());
                assert_eq!(cx.check(), reference.check());
            }
        }
    }

    let x = Decimal::from(a);
    let z = Decimal::from_parts(true, product - 1u8, 0).unwrap();
    let mut cx = Context::new(4096).unwrap();
    cx.fma_into_with_scratch(&mut out, &x, &y, &z, &mut scratch);
    assert_eq!(out.total_cmp(&Decimal::ONE), Ordering::Equal);
    assert_eq!(cx.status(), Status::EMPTY);
}
