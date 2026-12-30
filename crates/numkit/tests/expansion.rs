//! Exact reconstruction and rounding boundaries of binary64 expansions.

use numkit::{
    ConversionError::{self, Inexact, NonFinite, Range},
    DoubleDouble, QuadDouble,
};

const U: f64 = f64::from_bits(1);
const HALF: f64 = f64::EPSILON / 2.0;

fn parts(x: DoubleDouble) -> (f64, f64) {
    (x.hi(), x.lo())
}

#[test]
fn sums_and_cancellation() {
    const TIE: Result<DoubleDouble, ConversionError> = DoubleDouble::two_sum(1.0, HALF);
    assert_eq!(TIE.map(parts), Ok((1.0, HALF)));
    assert_eq!(DoubleDouble::two_sum(HALF, 1.0), TIE);
    assert_eq!(
        DoubleDouble::two_sum(1.0f64.next_up(), HALF).map(parts),
        Ok((1.0 + 2.0 * f64::EPSILON, -HALF))
    );
    let wide = DoubleDouble::two_sum(U, f64::MAX).unwrap();
    assert_eq!(parts(wide), (f64::MAX, U));
    let large = DoubleDouble::from_f64(f64::MAX).unwrap();
    assert_eq!(wide.try_sub(large).map(parts), Ok((U, 0.0)));
    assert_eq!(large.try_sub(wide).map(parts), Ok((-U, 0.0)));
    assert_eq!(wide.try_sub(wide).map(parts), Ok((0.0, 0.0)));
    // Adding the tails to the positive leading component first would overflow.
    let tail = f64::from_bits((1023 + 969) << 52);
    let plus = DoubleDouble::two_sum(f64::MAX, tail).unwrap();
    let minus = DoubleDouble::two_sum(-f64::MAX, tail).unwrap();
    assert_eq!(plus.try_add(minus).map(parts), Ok((2.0 * tail, 0.0)));
    assert_eq!(minus.try_add(plus), plus.try_add(minus));
    let almost = DoubleDouble::two_sum(-f64::MAX, -f64::MIN_POSITIVE).unwrap();
    assert_eq!(
        wide.try_add(almost).map(parts),
        Ok((U - f64::MIN_POSITIVE, 0.0))
    );
}

#[test]
fn exact_and_lost_subnormal_bits() {
    // The least bit of x is 2^-537. Its square is the smallest subnormal.
    const X: f64 = f64::from_bits(((1023 - 485) << 52) | 1);
    const SQUARE: Result<DoubleDouble, ConversionError> = DoubleDouble::two_prod(X, X);
    assert_eq!(SQUARE.map(parts), Ok((X * X, U)));
    assert_eq!(DoubleDouble::two_prod(-X, X).map(parts), Ok((-X * X, -U)));
    assert!((X * (X / 2.0)).is_normal());
    assert_eq!(DoubleDouble::two_prod(X, X / 2.0), Err(Inexact));
    assert_eq!(DoubleDouble::two_prod(U, 0.5), Err(Inexact));
    assert_eq!(DoubleDouble::two_prod(U, 1.5), Err(Inexact));
    assert_eq!(
        DoubleDouble::two_prod(2.0 * U, 0.5).map(parts),
        Ok((U, 0.0))
    );
    assert_eq!(
        DoubleDouble::two_prod(f64::MAX, U).map(parts),
        Ok((f64::MAX * U, 0.0))
    );
    let tail = DoubleDouble::two_sum(1.0, U).unwrap();
    assert_eq!(tail.try_mul(tail), Err(Inexact));
}

#[test]
fn exceptional_inputs_and_signs() {
    for x in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY] {
        assert_eq!(DoubleDouble::from_f64(x), Err(NonFinite));
        for (a, b) in [(x, 0.0), (-1.0, x), (x, x)] {
            assert_eq!(DoubleDouble::two_sum(a, b), Err(NonFinite));
            assert_eq!(DoubleDouble::two_prod(a, b), Err(NonFinite));
        }
    }
    assert_eq!(DoubleDouble::two_sum(f64::MAX, f64::MAX), Err(Range));
    assert_eq!(
        DoubleDouble::two_prod(-f64::MAX, 1.0f64.next_up()),
        Err(Range)
    );
    let wide = DoubleDouble::two_sum(f64::MAX, U).unwrap();
    assert_eq!(wide.try_add(wide), Err(Range));
    assert_eq!(wide.try_mul(wide), Err(Range));
    for zero in [
        DoubleDouble::from_f64(-0.0),
        DoubleDouble::two_sum(-0.0, -0.0),
        DoubleDouble::two_prod(-1.0, 0.0),
        wide.try_mul(DoubleDouble::from_f64(-0.0).unwrap()),
    ] {
        let x = zero.unwrap();
        assert_eq!(x.hi().to_bits(), (-0.0f64).to_bits());
        assert_eq!(x.lo().to_bits(), 0);
    }
}

#[test]
fn midpoint_with_a_third_term() {
    let a = DoubleDouble::two_sum(1.0, HALF).unwrap();
    let tiny = HALF * HALF;
    let b = DoubleDouble::from_f64(tiny).unwrap();
    assert_eq!(
        a.try_add(b).map(parts),
        Ok((1.0f64.next_up(), -HALF + tiny))
    );
    assert_eq!(a.try_sub(b).map(parts), Ok((1.0, HALF - tiny)));
    let smaller = DoubleDouble::from_f64(tiny / 2.0).unwrap();
    assert_eq!(a.try_add(smaller), Err(Inexact));
    assert_eq!(a.try_sub(smaller), Err(Inexact));
    let x = DoubleDouble::two_sum(1.0, tiny).unwrap();
    let y = DoubleDouble::two_sum(1.0, -tiny).unwrap();
    assert_eq!(x.try_mul(y).map(parts), Ok((1.0, -tiny * tiny)));
    assert_eq!(x.try_mul(x), Err(Inexact));
}

#[test]
fn four_components_and_checked_narrowing() -> Result<(), ConversionError> {
    let d = f64::EPSILON * f64::EPSILON;
    let pair = DoubleDouble::two_sum(1.0, d)?;
    let x = QuadDouble::from(pair);
    assert_eq!(DoubleDouble::try_from(x)?, pair);
    let square = x.try_mul(x)?;
    assert_eq!(pair.try_mul(pair), Err(Inexact));
    assert_eq!(square.components(), [1.0, 2.0 * d, d * d, 0.0]);
    assert_eq!(DoubleDouble::try_from(square), Err(Inexact));
    let cube = square.try_mul(x)?;
    assert_eq!(cube.components(), [1.0, 3.0 * d, 3.0 * d * d, d * d * d]);
    assert_eq!(cube.try_mul(x), Err(Inexact));
    assert_eq!(cube.try_add(QuadDouble::from_f64(U)?), Err(Inexact));
    assert_eq!(cube.try_sub(cube)?.components().map(f64::to_bits), [0; 4]);
    assert_eq!(cube.try_sub(x)?.try_add(x)?, cube);
    Ok(())
}

#[test]
fn four_component_normalization_and_midpoints() -> Result<(), ConversionError> {
    let gap = f64::EPSILON * f64::EPSILON;
    let low = gap * gap;
    let terms = [1.0, gap, low, U];
    for a in 0..4 {
        for b in 0..3 {
            let mut p = terms;
            p.swap(a, 3);
            p.swap(b, 2);
            assert_eq!(QuadDouble::from_components(p)?.components(), terms);
            p.swap(0, 1);
            assert_eq!(QuadDouble::from_components(p)?.components(), terms);
        }
    }
    for sign in [-1.0, 1.0] {
        // Only the smallest subnormal decides which side of the
        // midpoint the result falls on.
        let x = QuadDouble::from_components([U, HALF, 1.0, 0.0].map(|v| sign * v))?;
        assert_eq!(
            x.components(),
            [sign * 1.0f64.next_up(), -sign * HALF, sign * U, 0.0]
        );
        let y = QuadDouble::from_components([sign, -sign * U, sign * HALF, 0.0])?;
        assert_eq!(y.components(), [sign, sign * HALF, -sign * U, 0.0]);
    }
    let a = QuadDouble::from_components([1.0, gap, low, low * HALF])?;
    assert_eq!(a.try_add(QuadDouble::from_f64(U)?), Err(Inexact));
    let x = QuadDouble::from_components([1.0, 1.0, -2.0, U])?;
    assert_eq!(x.components(), [U, 0.0, 0.0, 0.0]);
    Ok(())
}

#[test]
fn four_component_range_and_zero() -> Result<(), ConversionError> {
    for x in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        assert_eq!(QuadDouble::from_f64(x), Err(NonFinite));
        assert_eq!(
            QuadDouble::from_components([0.0, U, 0.0, x]),
            Err(NonFinite)
        );
    }
    let wide = QuadDouble::from_components([f64::MAX, 1.0, f64::EPSILON, U])?;
    assert_eq!(wide.try_add(wide), Err(Range));
    assert_eq!(wide.try_mul(wide), Err(Range));
    let z = QuadDouble::from_f64(-0.0)?;
    assert_eq!(wide.try_mul(z)?.hi().to_bits(), (-0.0f64).to_bits());
    assert_eq!(
        DoubleDouble::try_from(z)?.hi().to_bits(),
        (-0.0f64).to_bits()
    );
    let x = QuadDouble::from_components([1.0, HALF, HALF * HALF, U])?;
    assert_eq!(x.try_mul(QuadDouble::from_f64(0.5)?), Err(Inexact));
    assert_eq!(
        x.try_mul(QuadDouble::from_f64(2.0)?)?
            .try_mul(QuadDouble::from_f64(0.5)?)?,
        x
    );
    let tail = f64::from_bits((1023 + 969) << 52);
    let a = QuadDouble::from_components([f64::MAX, tail, 1.0, U])?;
    let b = QuadDouble::from_components([-f64::MAX, tail, -1.0, U])?;
    assert_eq!(a.try_add(b)?.components(), [2.0 * tail, 2.0 * U, 0.0, 0.0]);
    Ok(())
}

#[test]
fn signed_zero_add_and_sub() -> Result<(), ConversionError> {
    let pos_bits = 0.0f64.to_bits();
    let neg_bits = (-0.0f64).to_bits();
    let dd_pos = DoubleDouble::from_f64(0.0)?;
    let dd_neg = DoubleDouble::from_f64(-0.0)?;
    for (a, b, expected) in [
        (dd_pos, dd_pos, pos_bits),
        (dd_pos, dd_neg, pos_bits),
        (dd_neg, dd_pos, pos_bits),
        (dd_neg, dd_neg, neg_bits),
    ] {
        let sum = a.try_add(b)?;
        assert_eq!(sum.hi().to_bits(), expected);
        assert_eq!(sum.lo().to_bits(), pos_bits);
    }
    for (a, b, expected) in [
        (dd_pos, dd_pos, pos_bits),
        (dd_pos, dd_neg, pos_bits),
        (dd_neg, dd_pos, neg_bits),
        (dd_neg, dd_neg, pos_bits),
    ] {
        let diff = a.try_sub(b)?;
        assert_eq!(diff.hi().to_bits(), expected);
        assert_eq!(diff.lo().to_bits(), pos_bits);
    }
    let dd_x = DoubleDouble::two_sum(1.0, HALF)?;
    let dd_neg_x = DoubleDouble::two_sum(-1.0, -HALF)?;
    assert_eq!(dd_x.try_add(dd_neg_x)?.hi().to_bits(), pos_bits);
    assert_eq!(dd_x.try_add(dd_neg_x)?.lo().to_bits(), pos_bits);
    assert_eq!(dd_x.try_sub(dd_x)?.hi().to_bits(), pos_bits);
    assert_eq!(dd_x.try_sub(dd_x)?.lo().to_bits(), pos_bits);
    assert_eq!(dd_neg.try_add(dd_x)?, dd_x);
    assert_eq!(dd_x.try_add(dd_neg)?, dd_x);
    assert_eq!(dd_x.try_sub(dd_neg)?, dd_x);
    assert_eq!(dd_neg.try_sub(dd_x)?, dd_neg_x);

    let qd_pos = QuadDouble::from_f64(0.0)?;
    let qd_neg = QuadDouble::from_f64(-0.0)?;
    for (a, b, expected) in [
        (qd_pos, qd_pos, pos_bits),
        (qd_pos, qd_neg, pos_bits),
        (qd_neg, qd_pos, pos_bits),
        (qd_neg, qd_neg, neg_bits),
    ] {
        assert_eq!(
            a.try_add(b)?.components().map(f64::to_bits),
            [expected, 0, 0, 0]
        );
    }
    for (a, b, expected) in [
        (qd_pos, qd_pos, pos_bits),
        (qd_pos, qd_neg, pos_bits),
        (qd_neg, qd_pos, neg_bits),
        (qd_neg, qd_neg, pos_bits),
    ] {
        assert_eq!(
            a.try_sub(b)?.components().map(f64::to_bits),
            [expected, 0, 0, 0]
        );
    }
    let gap = f64::EPSILON * f64::EPSILON;
    let qd_x = QuadDouble::from_components([1.0, gap, gap * gap, U])?;
    let qd_neg_x = QuadDouble::from_components([-1.0, -gap, -gap * gap, -U])?;
    assert_eq!(
        qd_x.try_add(qd_neg_x)?.components().map(f64::to_bits),
        [0; 4]
    );
    assert_eq!(qd_x.try_sub(qd_x)?.components().map(f64::to_bits), [0; 4]);
    assert_eq!(qd_neg.try_add(qd_x)?, qd_x);
    assert_eq!(qd_x.try_add(qd_neg)?, qd_x);
    assert_eq!(qd_x.try_sub(qd_neg)?, qd_x);
    assert_eq!(qd_neg.try_sub(qd_x)?, qd_neg_x);
    Ok(())
}

#[cfg(feature = "alloc")]
mod reference {
    use numkit::{BigInt, BigUint, FloatExpansion, Rational};

    use super::{ConversionError, DoubleDouble, Inexact, QuadDouble, Range, parts};

    // Decode the significand directly so the oracle does not use the
    // binary decomposition helper shared by Rational and DoubleDouble.
    fn exact(x: f64) -> Result<Rational, ConversionError> {
        let bits = x.to_bits();
        let field = (bits >> 52) & 2047;
        let m = (bits & ((1 << 52) - 1)) | (u64::from(field != 0) << 52);
        let e = field.max(1) as i32 - 1075;
        let n = BigInt::from(m) << e.max(0) as usize;
        let d = BigUint::from(1u8) << (-e).max(0) as usize;
        Rational::from_ratio(if x.is_sign_negative() { -n } else { n }, d)
    }

    fn check(
        result: Result<DoubleDouble, ConversionError>,
        value: Rational,
    ) -> Result<(), ConversionError> {
        let hi = value.to_f64().value();
        if !hi.is_finite() {
            assert_eq!(result, Err(Range));
            return Ok(());
        }
        let lo = (value - exact(hi)?).to_f64();
        if lo.is_exact() {
            assert_eq!(result.map(parts), Ok((hi, lo.value())));
            assert_eq!(DoubleDouble::two_sum(hi, lo.value()), result);
        } else {
            assert_eq!(result, Err(Inexact));
        }
        Ok(())
    }

    fn word(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }

    #[test]
    fn binary64_exponents() -> Result<(), ConversionError> {
        let mut state = 1;
        for e in 0..2047 {
            // Include both widely separated and balanced exponents.
            let x = f64::from_bits((e << 52) | (word(&mut state) & 0x800f_ffff_ffff_ffff));
            for field in [2046 - e, word(&mut state) % 2047] {
                let y = f64::from_bits((field << 52) | (word(&mut state) & 0x800f_ffff_ffff_ffff));
                let (a, b) = (exact(x)?, exact(y)?);
                check(DoubleDouble::two_sum(x, y), &a + &b)?;
                check(DoubleDouble::two_prod(x, y), &a * &b)?;
            }
        }
        Ok(())
    }

    #[test]
    fn expansions_against_exact_fractions() -> Result<(), ConversionError> {
        let mut state = 123;
        for i in 0..600 {
            // Mix dense and sparse expansions, with correlated high
            // components to force cancellation in either direction.
            let mut sample = |e| {
                let bits = word(&mut state);
                let mask = if i % 2 == 0 {
                    0x800f_ffff_ffff_ffff
                } else {
                    0x8000_0000_0000_000f
                };
                f64::from_bits((e << 52) | (bits & mask))
            };
            let a = sample(1023u64);
            let b = sample(970 - i % 70);
            let c = match i % 3 {
                0 => a,
                1 => -a,
                _ => sample(1032 - i % 20),
            };
            let d = sample(968 - i % 80);
            let x = DoubleDouble::two_sum(a, b).unwrap();
            let y = DoubleDouble::two_sum(c, d).unwrap();
            let m = exact(a)? + exact(b)?;
            let n = exact(c)? + exact(d)?;
            check(x.try_add(y), &m + &n)?;
            check(x.try_sub(y), &m - &n)?;
            check(x.try_mul(y), &m * &n)?;
        }
        Ok(())
    }

    // Greedily round the exact rational residual after each component.
    // This checks the normalization, not only the reconstructed sum.
    fn check_quad(
        result: Result<QuadDouble, ConversionError>,
        mut exact_sum: Rational,
    ) -> Result<(), ConversionError> {
        let mut expected = [0.0; 4];
        for slot in &mut expected {
            *slot = exact_sum.to_f64().value();
            if !slot.is_finite() {
                assert_eq!(result, Err(Range));
                return Ok(());
            }
            exact_sum -= exact(*slot)?;
        }
        if exact_sum == Rational::ZERO {
            assert_eq!(result.map(QuadDouble::components), Ok(expected));
            assert_eq!(QuadDouble::from_components(expected), result);
        } else {
            assert_eq!(result, Err(Inexact));
        }
        Ok(())
    }

    fn quad_value(p: [f64; 4]) -> Result<Rational, ConversionError> {
        let [a, b, c, d] = p;
        Ok(exact(a)? + exact(b)? + exact(c)? + exact(d)?)
    }

    #[test]
    fn four_components_against_exact_fractions() -> Result<(), ConversionError> {
        let mut state = 721;
        for i in 0..600 {
            let mut sample = |e: u64| {
                let mask = if i % 2 == 0 {
                    0x800f_ffff_ffff_ffff
                } else {
                    0x8000_0000_0000_0000
                };
                f64::from_bits((e << 52) | (word(&mut state) & mask))
            };
            let gap = 43 + i % 62;
            let x = [
                sample(1023),
                sample(1023 - gap),
                sample(1023 - 2 * gap),
                sample(1023 - 3 * gap),
            ];
            let mut y = [sample(1027 - i % 10), sample(960), sample(870), sample(800)];
            match i % 5 {
                0 => y[0] = x[0],
                1 => y[0] = -x[0],
                2 => y[2..].fill(0.0),
                3 => y[1..].fill(0.0),
                _ => (),
            }
            let (a, b) = (quad_value(x)?, quad_value(y)?);
            let x = QuadDouble::from_components(x)?;
            let y = QuadDouble::from_components(y)?;
            check_quad(Ok(x), a.clone())?;
            check_quad(Ok(y), b.clone())?;
            check_quad(x.try_add(y), &a + &b)?;
            check_quad(x.try_sub(y), &a - &b)?;
            check_quad(x.try_mul(y), &a * &b)?;
        }
        Ok(())
    }

    fn expansion_value(terms: &[f64]) -> Result<Rational, ConversionError> {
        let mut sum = Rational::ZERO;
        for &x in terms {
            sum += exact(x)?;
        }
        Ok(sum)
    }

    fn check_variable(
        result: &FloatExpansion,
        mut residual: Rational,
    ) -> Result<(), ConversionError> {
        let parts = result.components();
        assert!((1..=40).contains(&parts.len()));
        assert_eq!(result.hi(), parts[0]);
        for &x in parts {
            if parts.len() > 1 {
                assert_ne!(x, 0.0);
            }
            assert_eq!(residual.to_f64().value(), x);
            residual -= exact(x)?;
        }
        assert_eq!(residual, Rational::ZERO);
        assert_eq!(FloatExpansion::from_components(parts)?, *result);
        Ok(())
    }

    #[test]
    fn variable_width_and_multiple_compactions() -> Result<(), ConversionError> {
        // Powers spaced 54 bits apart survive greedy nearest rounding
        // from the largest normal binade down into the subnormal grid.
        let wide: [f64; 39] = core::array::from_fn(|i| {
            let e = 1023 - 54 * i as i32;
            if e < -1022 {
                f64::from_bits(1 << (e + 1074))
            } else {
                f64::from_bits(((e + 1023) as u64) << 52)
            }
        });
        let sum = FloatExpansion::from_components(&wide)?;
        assert_eq!(sum.components(), wide);
        check_variable(&sum, expansion_value(&wide)?)?;
        let tiny = FloatExpansion::from_f64(f64::from_bits(1))?;
        let restored = sum.try_add(&tiny)?.try_sub(&sum)?;
        assert_eq!(restored, tiny);
        let mut repeated = Vec::new();
        for _ in 0..100 {
            repeated.extend(wide);
            repeated.extend(wide.map(|x| -x));
        }
        repeated.extend(wide.iter().copied().rev());
        assert_eq!(FloatExpansion::from_components(&repeated)?, sum);
        Ok(())
    }

    #[test]
    fn variable_width_arithmetic_against_rationals() -> Result<(), ConversionError> {
        let mut state = 71234;
        for i in 0..100 {
            // At least 100 cross products exercise the block reduction.
            // Keep products strictly above the subnormal grid.
            let mut generate = || {
                core::array::from_fn::<_, 10, _>(|k| {
                    let fraction = if i % 2 == 0 { 0x000f_ffff_ffff_ffff } else { 0 };
                    let bits = word(&mut state) & (fraction | 0x8000_0000_0000_0000);
                    f64::from_bits(((1240 - 59 * k as u64) << 52) | bits)
                })
            };
            let a = generate();
            let b = generate();
            let x = FloatExpansion::from_components(&a)?;
            let y = FloatExpansion::from_components(&b)?;
            let (m, n) = (expansion_value(&a)?, expansion_value(&b)?);
            check_variable(&x, m.clone())?;
            check_variable(&y, n.clone())?;
            check_variable(&x.try_add(&y)?, &m + &n)?;
            check_variable(&x.try_sub(&y)?, &m - &n)?;
            check_variable(&x.try_mul(&y)?, &m * &n)?;
        }
        Ok(())
    }

    #[test]
    fn variable_width_conversions_and_limits() -> Result<(), ConversionError> {
        let d = f64::EPSILON * f64::EPSILON;
        let pair = DoubleDouble::two_sum(1.0, d)?;
        let x = FloatExpansion::from(pair);
        assert_eq!(DoubleDouble::try_from(&x)?, pair);
        let square = x.try_mul(&x)?;
        let quad = QuadDouble::try_from(&square)?;
        assert_eq!(FloatExpansion::from(quad), square);
        assert_eq!(DoubleDouble::try_from(&square), Err(Inexact));
        let fourth = square.try_mul(&square)?;
        assert_eq!(fourth.components().len(), 5);
        assert_eq!(QuadDouble::try_from(&fourth), Err(Inexact));
        assert_eq!(FloatExpansion::from_components(&[])?.components(), &[0.0]);
        let negative_zero = FloatExpansion::from_components(&[-0.0])?;
        assert_eq!(
            negative_zero.try_mul(&x)?.hi().to_bits(),
            (-0.0f64).to_bits()
        );
        assert_eq!(x.try_sub(&x)?.hi().to_bits(), 0);
        let tiny = FloatExpansion::from_f64(f64::from_bits(1))?;
        assert_eq!(tiny.try_mul(&tiny), Err(Inexact));
        let large = FloatExpansion::from_f64(f64::MAX)?;
        assert_eq!(large.try_mul(&large), Err(Range));
        assert_eq!(large.try_add(&large), Err(Range));
        let huge = large.try_add(&x)?;
        assert_eq!(huge.try_sub(&large)?, x);
        for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            assert_eq!(
                FloatExpansion::from_f64(bad),
                Err(ConversionError::NonFinite)
            );
            assert_eq!(
                FloatExpansion::from_components(&[1.0, bad]),
                Err(ConversionError::NonFinite)
            );
        }
        Ok(())
    }

    #[test]
    fn variable_width_signed_zero_add_and_sub() -> Result<(), ConversionError> {
        let pos_bits = 0.0f64.to_bits();
        let neg_bits = (-0.0f64).to_bits();
        let pos = FloatExpansion::from_f64(0.0)?;
        let neg = FloatExpansion::from_f64(-0.0)?;
        for (a, b, expected) in [
            (&pos, &pos, pos_bits),
            (&pos, &neg, pos_bits),
            (&neg, &pos, pos_bits),
            (&neg, &neg, neg_bits),
        ] {
            let sum = a.try_add(b)?;
            assert_eq!(sum.components().len(), 1);
            assert_eq!(sum.hi().to_bits(), expected);
        }
        for (a, b, expected) in [
            (&pos, &pos, pos_bits),
            (&pos, &neg, pos_bits),
            (&neg, &pos, neg_bits),
            (&neg, &neg, pos_bits),
        ] {
            let diff = a.try_sub(b)?;
            assert_eq!(diff.components().len(), 1);
            assert_eq!(diff.hi().to_bits(), expected);
        }
        let d = f64::EPSILON * f64::EPSILON;
        let x = FloatExpansion::from(DoubleDouble::two_sum(1.0, d)?);
        let neg_x = FloatExpansion::from(DoubleDouble::two_sum(-1.0, -d)?);
        let cancel_add = x.try_add(&neg_x)?;
        assert_eq!(cancel_add.components().len(), 1);
        assert_eq!(cancel_add.hi().to_bits(), pos_bits);
        let cancel_sub = x.try_sub(&x)?;
        assert_eq!(cancel_sub.components().len(), 1);
        assert_eq!(cancel_sub.hi().to_bits(), pos_bits);
        assert_eq!(neg.try_add(&x)?, x);
        assert_eq!(x.try_add(&neg)?, x);
        assert_eq!(x.try_sub(&neg)?, x);
        assert_eq!(neg.try_sub(&x)?, neg_x);
        Ok(())
    }
}
