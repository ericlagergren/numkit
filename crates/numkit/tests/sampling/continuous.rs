//! Midpoint-grid sampling and guarded continuous quantiles.

use numkit::{Context, ConversionError::NonFinite, Decimal as D};

use super::{Invalid, Pcg32, Range, Test};

#[test]
fn reference_transforms_and_word_counts() -> Test {
    let mut raw = Pcg32::new(42, 54)?;
    let mut count = 0;
    // Generated independently from the PCG C word order using
    // sqrt(2) erfinv(2u−1) and −ln(1−u) at 200 and 370 decimal digits.
    for line in include_str!("continuous.txt").lines() {
        let fields: Vec<_> = line.split('|').collect();
        let word = u64::from_str_radix(fields[0], 16)?;
        let mut u = raw.clone();
        assert_eq!(u.unit_open(), fields[1].parse::<D>()?);
        let mut expected = raw.clone();
        assert_eq!(expected.next_u64(), word);
        assert_eq!(u, expected);
        for p in [1, 16, 96, 97] {
            let mut cx = Context::new(p)?;
            let mut standard = raw.clone();
            let mut exponential = raw.clone();
            let mut shifted = raw.clone();
            let mut faster = raw.clone();
            for (value, reference) in [
                (standard.normal(&D::ZERO, &D::ONE, p)?, fields[2]),
                (exponential.exponential(&D::ONE, p)?, fields[3]),
                (
                    shifted.normal(&D::new(-875, 3), &D::new(25, 1), p)?,
                    fields[4],
                ),
                (faster.exponential(&D::from(3), p)?, fields[5]),
            ] {
                assert_eq!(value, cx.round(&reference.parse::<D>()?), "{word:x} p={p}");
            }
            for stream in [standard, exponential, shifted, faster] {
                assert_eq!(stream, expected);
            }
        }
        raw.advance(2);
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn cancellation_retries_are_atomic() -> Test {
    let mut c = Context::new(96)?;
    let original = Pcg32::new(42, 54)?;
    let mut g = original.clone();
    // 121-digit negated first standard score. Its tiny displacement
    // from the true value requires refinement past the first pass.
    let mean:D="0.04622196003962136293602437474644994790473867649300649745871069209315637987002867205515810640360258642492619937351596297144".parse()?;
    let value:D="1.752575293483015280267722640496736393055938585885142739119186779338707332455396759745900758252585120896313662797341e-123".parse()?;
    assert_eq!(g.normal(&mean, &D::ONE, 96)?, c.round(&value));
    let mut expected = original.clone();
    expected.advance(2);
    assert_eq!(g, expected);

    // A rational approximation to the same score cancels more than
    // 230 leading digits. Directed refinement resolves it using the same words.
    let mean:D="45719510852927033088618843931226360630776686897470698806337903286828934781008630144373941883424140691162336804006551".parse()?;
    let scale:D="989129643436504390883483162648433177290689491893043062441752026546654708038175111583396112786073187955835311365597846".parse()?;
    let mut g = original.clone();
    // Independent erfinv at 370 and 600 digits agrees on the residual.
    let residual: D = "5.001498489189861503747812577110716e-118".parse()?;
    assert_eq!(g.normal(&mean, &scale, 34)?, residual);
    assert_eq!(g, expected);

    // Genuine overflow leaves both original words untouched.
    let max_scale = D::from_parts(false, 1u8.into(), numkit::MAX_EXPONENT)?;
    let huge_mean = D::from_parts(false, 99u8.into(), numkit::MAX_EXPONENT - 1)?;
    let mut g = original.clone();
    let mut overflow_stream = Pcg32::new(42, 54)?;
    // Third draw has positive score (~0.8295), so 9.9eMAX + 1eMAX * z > 10eMAX.
    overflow_stream.advance(4);
    let saved = overflow_stream.clone();
    assert_eq!(
        overflow_stream.normal(&huge_mean, &max_scale, 16),
        Err(Range)
    );
    assert_eq!(overflow_stream, saved);
    // Overflow in exponential when rate = 1e-(MAX_EXPONENT + 2) and -ln(1-U) > 1.
    let min_rate = D::from_parts(false, 1u8.into(), -numkit::MAX_EXPONENT - 2)?;
    assert_eq!(overflow_stream.exponential(&min_rate, 16), Err(Range));
    assert_eq!(overflow_stream, saved);
    // Underflow to zero when scale = 1e-(MAX_EXPONENT + 40).
    let tiny_scale = D::from_parts(false, 1u8.into(), -numkit::MAX_EXPONENT - 40)?;
    assert_eq!(g.normal(&D::ZERO, &tiny_scale, 16), Err(Range));
    assert_eq!(g, original);
    assert_eq!(g.unit_open(), original.clone().unit_open());
    Ok(())
}

#[test]
fn cancellation_across_former_guard_boundaries_and_extreme_scales() -> Test {
    let original = Pcg32::new(42, 54)?;
    let u = original.clone().unit_open();
    let z = Context::new(400)?.normal_inv_certified(&u);
    let mut exact = Context::UNLIMITED;
    // Test cancellation right below, at, and above each former guard (24, 80, 160) and beyond.
    for cancel in [23usize, 24, 25, 79, 80, 81, 159, 160, 161, 240] {
        let mean = -Context::new(cancel)?.round(&z);
        let mut g = original.clone();
        let got = g.normal(&mean, &D::ONE, 24)?;
        let expected = Context::new(24)?.fma(&D::ONE, &z, &mean);
        assert_eq!(got, expected, "cancel={cancel}");
        let mut replay = original.clone();
        replay.advance(2);
        assert_eq!(g, replay);
    }
    // Extreme scale cancellation at 1e300 and 1e-300 across 180 cancelled digits.
    let approx = Context::new(180)?.round(&z);
    for exp in [300i64, -300] {
        let scale = D::from_parts(false, 1u8.into(), exp)?;
        let mean = exact.mul(&(-&approx), &scale);
        let mut g = original.clone();
        let got = g.normal(&mean, &scale, 24)?;
        let expected = Context::new(24)?.fma(&scale, &z, &mean);
        assert_eq!(got, expected, "exp={exp}");
        let mut replay = original.clone();
        replay.advance(2);
        assert_eq!(g, replay);
    }
    Ok(())
}

#[test]
fn validation_and_scale_extremes() -> Test {
    let initial = Pcg32::new(1234, 5678)?;
    let mut g = initial.clone();
    assert_eq!(
        g.normal(&D::ZERO, &D::ONE, Context::MAX_PRECISION),
        Err(Range)
    );
    for precision in [0, Context::MAX_PRECISION + 1, usize::MAX] {
        assert_eq!(g.normal(&D::ZERO, &D::ONE, precision), Err(Range));
        assert_eq!(g.exponential(&D::ONE, precision), Err(Range));
    }
    for (d, error) in [
        (D::ZERO, Invalid),
        (-D::ZERO, Invalid),
        (-D::ONE, Invalid),
        (D::NAN, NonFinite),
        (D::INFINITY, NonFinite),
        (-D::INFINITY, NonFinite),
    ] {
        assert_eq!(g.normal(&D::ZERO, &d, 10), Err(error));
        assert_eq!(g.exponential(&d, 10), Err(error));
    }
    assert_eq!(g.normal(&D::INFINITY, &D::ONE, 10), Err(NonFinite));
    assert_eq!(g.normal(&D::NAN, &D::ONE, 10), Err(NonFinite));
    assert_eq!(g, initial);

    // One step either side of former 128-digit and 128-exponent limits, plus far beyond.
    let standard = initial.clone().normal(&D::ZERO, &D::ONE, 96)?;
    let unit = initial.clone().exponential(&D::ONE, 96)?;
    let mut exact = Context::UNLIMITED;
    for exp in [128i64, 129, 1000] {
        let tiny = D::from_parts(false, 1u8.into(), -exp)?;
        let huge = D::from_parts(false, 1u8.into(), exp)?;
        let zero: D = "-0e-999999999999".parse()?;
        assert_eq!(
            initial.clone().normal(&zero, &tiny, 96)?,
            exact.mul(&standard, &tiny)
        );
        assert_eq!(initial.clone().normal(&huge, &tiny, 96)?, huge);
        assert_eq!(
            initial.clone().exponential(&tiny, 96)?,
            exact.mul(&unit, &huge)
        );
        assert_eq!(
            initial.clone().exponential(&huge, 96)?,
            exact.mul(&unit, &tiny)
        );
    }
    let wide_129: D = "1".repeat(129).parse()?;
    let mut g_norm = initial.clone();
    let mut g_exp = initial.clone();
    let z = Context::new(160)?.normal_inv_certified(&initial.clone().unit_open());
    let loss = -Context::new(160)?.ln_certified(&exact.sub(&D::ONE, &initial.clone().unit_open()));
    assert_eq!(
        g_norm.normal(&wide_129, &wide_129, 24)?,
        Context::new(24)?.fma(&wide_129, &z, &wide_129)
    );
    assert_eq!(
        g_exp.exponential(&wide_129, 24)?,
        Context::new(24)?.div(&loss, &wide_129)
    );
    let mut replay = initial.clone();
    replay.advance(2);
    assert_eq!(g_norm, replay);
    assert_eq!(g_exp, replay);
    Ok(())
}

#[test]
fn stride_two_wraparound() -> Test {
    let initial = Pcg32::new(42, 54)?;
    let mut g = initial.clone();
    g.advance(u64::MAX - 1);
    let _ = g.normal(&D::ZERO, &D::ONE, 16)?;
    assert_eq!(g, initial);
    Ok(())
}
