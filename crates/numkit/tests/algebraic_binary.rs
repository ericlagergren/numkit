//! Direct algebraic conversions against exact rationals and known irrational cuts.
#![cfg(feature = "alloc")]

use core::cmp::Ordering::{Equal, Greater, Less};

use numkit::{
    AlgebraicReal as A, Conversion, ConversionError, HalfFormat, Rational as Q,
    RationalPolynomial as P, Rounding,
};

type Test = Result<(), ConversionError>;

const MODES: [Rounding; 10] = [
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfFloor,
    Rounding::HalfCeiling,
];

fn two(k: i32) -> Result<Q, ConversionError> {
    Q::from_integer(2).checked_powi(k)
}

// Conceal q inside a cubic with two nonreal roots and an isolator
// straddling zero, so neither endpoint rounds to the expected value.
fn hidden(q: &Q) -> Result<A, ConversionError> {
    let poly = P::new([Q::ONE, -q, Q::ONE, -q]);
    let bound = Q::ONE + if *q < Q::ZERO { -q } else { q.clone() };
    A::new(poly, -&bound..=bound)
}

fn check64(x: &A, exact: &Q) {
    let nearest = x.to_f64();
    assert_eq!(nearest.is_exact(), exact.to_f64().is_exact());
    assert_eq!(nearest.value().to_bits(), exact.to_f64().value().to_bits());
    for mode in MODES {
        let (actual, direction) = x.to_f64_round(mode);
        let (expected, order) = exact.to_f64_round(mode);
        assert_eq!(
            (actual.to_bits(), direction),
            (expected.to_bits(), order),
            "{mode:?}"
        );
    }
}

fn check32(x: &A, exact: &Q) {
    let nearest = x.to_f32();
    assert_eq!(nearest.is_exact(), exact.to_f32().is_exact());
    assert_eq!(nearest.value().to_bits(), exact.to_f32().value().to_bits());
    for mode in MODES {
        let (actual, direction) = x.to_f32_round(mode);
        let (expected, order) = exact.to_f32_round(mode);
        assert_eq!(
            (actual.to_bits(), direction),
            (expected.to_bits(), order),
            "{mode:?}"
        );
    }
}

#[test]
fn zero_and_exact_values() -> Test {
    let zero = hidden(&Q::ZERO)?;
    let point = A::try_from(Q::from_f64(-0.0)?)?;
    for x in [&point, &zero] {
        assert_eq!(x.to_f64().value().to_bits(), 0);
        assert_eq!(x.to_f32().value().to_bits(), 0);
        for mode in MODES {
            assert_eq!(x.to_f64_round(mode).0.to_bits(), 0);
            assert_eq!(x.to_f32_round(mode).0.to_bits(), 0);
            for layout in [HalfFormat::Binary16, HalfFormat::BFloat16] {
                assert_eq!(x.to_half_bits_round(layout, mode), (0, Equal));
            }
        }
    }
    for q in [Q::ZERO, Q::ONE, Q::new(-7, 8)?, two(-149)?, two(230)?] {
        let x = hidden(&q)?;
        check64(&x, &q);
        check32(&x, &q);
    }
    Ok(())
}

#[test]
fn hidden_midpoints_and_signed_underflow() -> Test {
    for (base, spacing) in [
        (Q::ZERO, -149),
        (Q::from_f32(f32::MIN_POSITIVE)? - two(-149)?, -149),
        (Q::from_f32(f32::MAX)?, 104),
        (Q::ONE, -23),
        (Q::ONE + two(-23)?, -23),
        (Q::ONE, -52),
        (Q::ONE + two(-52)?, -52),
        (two(255)?, 203),
        (two(256)?, 204),
    ] {
        let midpoint = base + two(spacing - 1)?;
        for q in [
            &midpoint - two(spacing - 95)?,
            midpoint.clone(),
            &midpoint + two(spacing - 95)?,
        ] {
            for signed in [q.clone(), -q] {
                let x = hidden(&signed)?;
                let before = x.clone();
                check32(&x, &signed);
                check64(&x, &signed);
                assert_eq!(x.bounds(), before.bounds());
            }
        }
    }
    let negative = hidden(&-two(-150)?)?;
    let (zero, order) = negative.to_f32_round(Rounding::HalfEven);
    assert_eq!((zero.to_bits(), order), ((-0.0f32).to_bits(), Greater));
    assert_eq!(
        negative.to_f32_round(Rounding::Floor),
        (-f32::from_bits(1), Less)
    );
    let overflow = hidden(&(two(128)? - two(103)?))?;
    assert_eq!(overflow.to_f32_round(Rounding::HalfDown), (f32::MAX, Less));
    assert_eq!(
        overflow.to_f32_round(Rounding::HalfEven),
        (f32::INFINITY, Greater)
    );
    Ok(())
}

#[test]
fn nonmonic_binary64_limits() -> Test {
    // Write a·d as the zero of x/d − a. Each component fits 512 bits,
    // although a·d and its reciprocal need many more.
    let d = two(512)? - Q::ONE;
    let a = two(512)? - two(458)?;
    let edge = two(1024)?;
    // (2^512−2^458)·2^512 is exactly the overflow midpoint.
    for (coefficient, nearest) in [(a.clone(), f64::MAX), (a + Q::ONE, f64::INFINITY)] {
        for c in [coefficient.clone(), -coefficient] {
            let x = A::new(P::new([d.checked_recip()?, -&c]), -&edge..=edge.clone())?;
            assert_eq!(x.to_f64().value().abs(), nearest);
            check64(&x, &(&d * &c));
        }
    }
    let d = two(511)?;
    let a = &d + two(458)?;
    // The boundary below the smallest normal is 2⁻¹⁰²²(1−2⁻⁵³).
    // With u = 2⁻⁵³, 1+u < 1/(1−u) < 1+u+2u².
    for (coefficient, nearest) in [
        (d.clone(), f64::MIN_POSITIVE),
        (a.clone(), f64::MIN_POSITIVE),
        (a + two(406)?, f64::MIN_POSITIVE.next_down()),
    ] {
        for c in [coefficient.clone(), -coefficient] {
            let x = A::new(P::new([c.clone(), -d.checked_recip()?]), -Q::ONE..=Q::ONE)?;
            assert_eq!(x.to_f64().value().abs(), nearest);
            check64(&x, &(&d * &c).checked_recip()?);
        }
    }
    Ok(())
}

#[test]
fn irrational_roots_near_halfway() -> Test {
    let sqrt_two = A::new(P::new([1, 0, -2].map(Q::from_integer)), Q::ONE..=two(1)?)?;
    let high = f64::from_bits(0x3ff6_a09e_667f_3bcd);
    assert_eq!(sqrt_two.to_f64(), Conversion::Inexact(high));
    assert_eq!(
        sqrt_two.to_f64_round(Rounding::Floor),
        (high.next_down(), Less)
    );
    assert_eq!(sqrt_two.to_f64_round(Rounding::Ceiling), (high, Greater));

    // √(m² + 2⁻²⁴⁰) is strictly above the midpoint m but so close
    // that rounding via the next wider binary format loses the offset.
    for width in [7, 10, 23, 52] {
        let m = Q::ONE + two(-width - 1)?;
        let square = &m * &m;
        for above in [false, true] {
            let q = if above {
                &square + two(-240)?
            } else {
                &square - two(-240)?
            };
            let p = P::new([Q::ONE, Q::ZERO, -q]);
            let pos = A::new(p.clone(), Q::ONE..=two(1)?)?;
            let neg = A::new(p, -two(1)?..=-Q::ONE)?;
            let step = u64::from(above);
            match width {
                52 => {
                    assert_eq!(pos.to_f64().value().to_bits(), 1f64.to_bits() + step);
                    assert_eq!(neg.to_f64().value(), -pos.to_f64().value());
                }
                23 => {
                    assert_eq!(pos.to_f64().value() as f32, 1.0);
                    assert_eq!(pos.to_f32().value().to_bits(), 1f32.to_bits() + step as u32);
                    assert_eq!(neg.to_f32().value(), -pos.to_f32().value());
                }
                _ => {
                    let (layout, one) = if width == 7 {
                        (HalfFormat::BFloat16, 0x3f80)
                    } else {
                        (HalfFormat::Binary16, 0x3c00)
                    };
                    assert_eq!(pos.to_f32().value(), m.to_f32().value());
                    let result = one + step as u16;
                    assert_eq!(pos.to_half_bits(layout), Conversion::Inexact(result));
                    assert_eq!(
                        neg.to_half_bits(layout),
                        Conversion::Inexact(0x8000 | result)
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn half_ties_all_exponents_and_both_parities() -> Test {
    for (format, width, fields, max_exp) in [
        (HalfFormat::Binary16, 10, 31, 16),
        (HalfFormat::BFloat16, 7, 255, 128),
    ] {
        let inf = fields << width;
        let unit = 1 << width;
        for field in 0..fields {
            for fraction in [0, 1, unit - 2, unit - 1] {
                let bits = (field << width) | fraction;
                let lo = Q::from_half_bits(bits, format)?;
                let hi = if bits + 1 == inf {
                    two(max_exp)?
                } else {
                    Q::from_half_bits(bits + 1, format)?
                };
                let mid = (&lo + hi) * Q::new(1, 2)?;
                let x = A::try_from(lo.clone())?;
                assert_eq!(x.to_half_bits(format), Conversion::Exact(bits));
                let tie = A::try_from(mid.clone())?;
                assert_eq!(
                    tie.to_half_bits(format),
                    Conversion::Inexact(bits + (bits & 1))
                );
                if matches!(field, 0 | 1) || field == fields - 1 {
                    for q in [mid.clone(), -mid] {
                        let hidden = hidden(&q)?;
                        for mode in MODES {
                            assert_eq!(
                                hidden.to_half_bits_round(format, mode),
                                q.to_half_bits_round(format, mode)
                            );
                        }
                    }
                }
            }
        }
    }
    Ok(())
}
