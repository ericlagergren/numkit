//! Midpoint-grid sampling and continuous quantiles.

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
    // from the true value requires additional score precision.
    let mean:D="0.04622196003962136293602437474644994790473867649300649745871069209315637987002867205515810640360258642492619937351596297144".parse()?;
    let value:D="1.752575293483015280267722640496736393055938585885142739119186779338707332455396759745900758252585120896313662797341e-123".parse()?;
    assert_eq!(g.normal(&mean, &D::ONE, 96)?, c.round(&value));
    let mut expected = original.clone();
    expected.advance(2);
    assert_eq!(g, expected);

    // A rational approximation to the same score cancels more than
    // 230 leading digits. Independent erfinv results at 370 and 600
    // digits agree on this residual after exact scaling and addition.
    let mean:D="45719510852927033088618843931226360630776686897470698806337903286828934781008630144373941883424140691162336804006551".parse()?;
    let scale:D="989129643436504390883483162648433177290689491893043062441752026546654708038175111583396112786073187955835311365597846".parse()?;
    let mut g = original.clone();
    let residual: D = "5.001498489189861503747812577110716e-118".parse()?;
    assert_eq!(g.normal(&mean, &scale, 34)?, residual);
    assert_eq!(g, expected);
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
    for precision in [0, usize::MAX] {
        assert_eq!(g.normal(&D::ZERO, &D::ONE, precision), Err(Range));
        assert_eq!(g.exponential(&D::ONE, precision), Err(Range));
    }
    for (d, error) in [
        (D::ZERO, Invalid),
        (-D::ZERO, Invalid),
        (-D::ONE, Invalid),
        (D::NAN, NonFinite),
        (D::INFINITY, NonFinite),
        ("1e-129".parse()?, Range),
        ("1e129".parse()?, Range),
        ("1".repeat(129).parse()?, Range),
    ] {
        assert_eq!(g.normal(&D::ZERO, &d, 10), Err(error));
        assert_eq!(g.exponential(&d, 10), Err(error));
    }
    assert_eq!(g.normal(&D::INFINITY, &D::ONE, 10), Err(NonFinite));
    assert_eq!(g.normal(&"1e129".parse()?, &D::ONE, 10), Err(Range));
    assert_eq!(g, initial);

    let tiny: D = "1e-128".parse()?;
    let huge: D = "1e128".parse()?;
    let standard = initial.clone().normal(&D::ZERO, &D::ONE, 96)?;
    let unit = initial.clone().exponential(&D::ONE, 96)?;
    let zero: D = "-0e-999999999999".parse()?;
    let mut exact = Context::UNLIMITED;
    assert_eq!(g.normal(&zero, &tiny, 96)?, exact.mul(&standard, &tiny));
    assert_eq!(initial.clone().normal(&huge, &tiny, 96)?, huge);
    assert_eq!(
        initial.clone().exponential(&tiny, 96)?,
        exact.mul(&unit, &huge)
    );
    assert_eq!(
        initial.clone().exponential(&huge, 96)?,
        exact.mul(&unit, &tiny)
    );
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
