//! Check exact cases, direction, work limits and optional MPFR agreement.

use core::cmp::Ordering;

use binary_float_lab::{Binary, Context, Error, MAX_PRECISION, MAX_WORK_BITS, Round};
use num_bigint::BigInt;

fn value(n: i64, shift: i32) -> Binary {
    Context::new(64, Round::NearestEven)
        .unwrap()
        .from_parts(&n.into(), shift)
        .unwrap()
        .value
}

#[test]
fn exact_domain_and_budget() {
    let c = Context::new(65, Round::NearestEven).unwrap();
    let zero = value(0, 0);
    let one = value(1, 0);
    let e = c.exp(&zero, 1).unwrap().unwrap();
    assert_eq!(e.relation, Ordering::Equal);
    assert_eq!(e.value, one);
    let log = c.ln(&one, 1).unwrap().unwrap();
    assert_eq!(log.relation, Ordering::Equal);
    assert_eq!(log.value, zero);
    for x in [zero, value(-1, 0)] {
        assert_eq!(c.ln(&x, 512), Err(Error::Domain));
    }
    for invalid in [0, MAX_WORK_BITS + 1] {
        assert_eq!(c.exp(&one, invalid), Err(Error::Precision));
        assert_eq!(c.ln(&one, invalid), Err(Error::Precision));
    }
    for x in [
        value(1, 15),
        value(-1, 15),
        value(22715, 0),
        value(-22715, 0),
    ] {
        assert_eq!(c.exp(&x, 256), Err(Error::Range));
    }
    assert_eq!(c.exp(&one, 8), Ok(None));
    assert_eq!(c.ln(&value(2, 0), 8), Ok(None));
    let near = value((1i64 << 52) + 1, -52);
    assert_eq!(c.ln(&near, 80), Ok(None));
    assert!(c.ln(&near, 192).unwrap().is_some());
}

#[test]
fn exponent_limits_apply_after_rounding() {
    // At one bit, 22713.625 / ln(2) lies between 32768 and 32769.
    // Rounding up crosses the exponent limit. For -22713.25 the
    // adjacent powers are instead 2^-32769 and 2^-32768.
    let up = Context::new(1, Round::Up).unwrap();
    let down = Context::new(1, Round::Down).unwrap();
    let large = value(181709, -3);
    let small = value(-90853, -2);
    assert_eq!(up.exp(&large, 128), Err(Error::Range));
    assert_eq!(
        down.exp(&large, 128).unwrap().unwrap().value,
        value(1, 32768)
    );
    assert_eq!(down.exp(&small, 128), Err(Error::Range));
    assert_eq!(
        up.exp(&small, 128).unwrap().unwrap().value,
        value(1, -32768)
    );
}

#[test]
fn full_width_cancellation_and_strict_lower_bound() {
    let cx = Context::new(MAX_PRECISION, Round::NearestEven).unwrap();
    let power = |k| BigInt::from(1u32) << k;
    // ln(1 - δ) is just below -δ with δ = 2^-p. Its leading
    // correction δ²/2 is one quarter of the spacing below -δ.
    let below = cx
        .from_parts(&(power(MAX_PRECISION) - 1), -(MAX_PRECISION as i32))
        .unwrap()
        .value;
    assert_eq!(cx.ln(&below, MAX_PRECISION), Ok(None));
    let log = cx.ln(&below, MAX_WORK_BITS).unwrap().unwrap();
    assert_eq!(log.value, value(-1, -(MAX_PRECISION as i32)));
    assert_eq!(log.relation, Ordering::Greater);

    // With δ = 2^(1-p), δ - δ²/2 is representable and the next
    // correction δ³/3 is below this laboratory's finest grid.
    // The exact answer strictly exceeds the rounded lower endpoint,
    // so the direction is still established by the positive tail.
    let above = cx
        .from_parts(&(power(MAX_PRECISION - 1) + 1), 1 - MAX_PRECISION as i32)
        .unwrap()
        .value;
    let log = cx.ln(&above, MAX_WORK_BITS).unwrap().unwrap();
    let expected = cx
        .from_parts(&(power(MAX_PRECISION) - 1), 1 - 2 * MAX_PRECISION as i32)
        .unwrap()
        .value;
    assert_eq!(log.value, expected);
    assert_eq!(log.relation, Ordering::Less);
}

#[test]
fn known_neighbors_and_tiny_perturbations() {
    let c = Context::new(4, Round::NearestEven).unwrap();
    let e = c.exp(&value(1, 0), 128).unwrap().unwrap();
    assert_eq!(e.value, value(11, -2));
    assert_eq!(e.relation, Ordering::Greater);
    let log = c.ln(&value(2, 0), 128).unwrap().unwrap();
    assert_eq!(log.value, value(11, -4));
    assert_eq!(log.relation, Ordering::Less);
    for (mode, lower, upper) in [
        (Round::NearestEven, value(1, 0), value(1, 0)),
        (Round::Down, value(15, -4), value(1, 0)),
        (Round::Zero, value(15, -4), value(1, 0)),
        (Round::Up, value(1, 0), value(9, -3)),
        (Round::Away, value(1, 0), value(9, -3)),
    ] {
        let c = Context::new(4, mode).unwrap();
        for (sign, expected) in [(-1, lower), (1, upper)] {
            let got = c.exp(&value(sign, -32768), 1).unwrap().unwrap();
            assert_eq!(got.value, expected);
            let above = if sign < 0 {
                expected == value(1, 0)
            } else {
                expected != value(1, 0)
            };
            assert_eq!(
                got.relation,
                if above {
                    Ordering::Greater
                } else {
                    Ordering::Less
                }
            );
        }
    }
}

#[cfg(feature = "compare")]
#[test]
fn mpfr_values_and_directions() {
    use binary_float_lab::Rounded;
    use rug::{Float, float::Round as M};
    fn matches(got: Rounded, reference: (Float, Ordering)) {
        let (n, e) = reference.0.to_integer_exp().unwrap();
        let n: BigInt = n.to_string().parse().unwrap();
        let (a, b) = got.value.to_ratio();
        assert_eq!(
            a << (-e).max(0) as u32,
            (n * BigInt::from(b)) << e.max(0) as u32
        );
        assert_eq!(got.relation, reference.1);
    }
    let mut count = 0;
    for bits in [
        1, 2, 3, 11, 24, 53, 63, 64, 65, 127, 128, 129, 256, 512, 1024,
    ] {
        for (mode, mp) in [
            (Round::NearestEven, M::Nearest),
            (Round::Down, M::Down),
            (Round::Up, M::Up),
            (Round::Away, M::AwayZero),
            (Round::Zero, M::Zero),
        ] {
            let c = Context::new(bits, mode).unwrap();
            for (a, e) in [
                (1i64, 0i32),
                (2, 0),
                (1, -1),
                (3, -2),
                (7, -2),
                (9, -3),
                (1, -32768),
                (1, -1024),
                (1, -69),
                (1, -17),
                (22713, 0),
                (1, 12),
                (12345, -9),
                ((1i64 << 52) - 1, -52),
                ((1i64 << 52) + 1, -52),
            ] {
                let positive = Float::with_val(64, a) << e;
                let logarithm = Float::with_val_round(bits, positive.ln_ref(), mp);
                matches(
                    c.ln(&value(a, e), MAX_WORK_BITS).unwrap().unwrap(),
                    logarithm,
                );
                count += 1;
                for sign in [-1, 1] {
                    let f = Float::with_val(64, a * sign) << e;
                    matches(
                        c.exp(&value(a * sign, e), MAX_WORK_BITS).unwrap().unwrap(),
                        Float::with_val_round(bits, f.exp_ref(), mp),
                    );
                    count += 1;
                }
            }
            // Logarithms exercise the complete input exponent range.
            matches(
                c.ln(&value(1, 32768), MAX_WORK_BITS).unwrap().unwrap(),
                Float::with_val_round(bits, (Float::with_val(64, 1) << 32768i32).ln_ref(), mp),
            );
            count += 1;
        }
    }
    assert_eq!(count, 3450);
}

#[test]
fn a_short_budget_never_changes_a_decision() {
    let mut unresolved = 0;
    let mut resolved = 0;
    for bits in [1, 2, 7] {
        for mode in [
            Round::NearestEven,
            Round::Down,
            Round::Up,
            Round::Zero,
            Round::Away,
        ] {
            let c = Context::new(bits, mode).unwrap();
            for n in 1..=16 {
                let x = value(n, -3);
                let negative = value(-n, -3);
                for (op, input) in [
                    (Context::exp as fn(_, &_, _) -> _, &x),
                    (Context::exp, &negative),
                    (Context::ln, &x),
                ] {
                    let reference = op(c, input, 128).unwrap().unwrap();
                    for limit in [1, 2, 4, 8, 16] {
                        match op(c, input, limit).unwrap() {
                            Some(result) => {
                                assert_eq!(result, reference);
                                resolved += 1;
                            }
                            None => unresolved += 1,
                        }
                    }
                }
            }
        }
    }
    assert!(unresolved > 0 && resolved > 0);
}
