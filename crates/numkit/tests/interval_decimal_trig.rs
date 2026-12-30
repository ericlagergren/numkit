//! Paired sine and cosine on decimal arcs.
#![cfg(feature = "alloc")]

use std::collections::BTreeMap;

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Interval, MAX_EXPONENT, Rounding, Status,
};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

// Seven-digit floors for sin(n/2) and cos(n/2), n = 1 through 15.
// Independent reduction by multiples of π/2 and Taylor bounds at 480
// decimal places give the same floor from either end of each enclosure.
const LOWER: [(i128, i128); 15] = [
    (4794255, 8775825),
    (8414709, 5403023),
    (9974949, 7073720),
    (9092974, -4161469),
    (5984721, -8011437),
    (1411200, -9899925),
    (-3507833, -9364567),
    (-7568025, -6536437),
    (-9775302, -2107958),
    (-9589243, 2836621),
    (-7055404, 7086697),
    (-2794155, 9601702),
    (2151199, 9765876),
    (6569865, 7539022),
    (9379999, 3466353),
];

fn reference(n: i32) -> Result<(I, I), ConversionError> {
    if n == 0 {
        return Ok((I::singleton(D::ZERO)?, I::singleton(D::ONE)?));
    }
    let i = n.unsigned_abs() as usize;
    let &(s, c) = LOWER.get(i - 1).ok_or(ConversionError::Invalid)?;
    let sine = I::new(D::new(s, 7), D::new(s + 1, 7))?;
    let scale = if i == 3 { 8 } else { 7 };
    let cosine = I::new(D::new(c, scale), D::new(c + 1, scale))?;
    if n < 0 {
        Ok((sine.try_neg()?, cosine))
    } else {
        Ok((sine, cosine))
    }
}

#[test]
fn half_radian_grid() -> Test {
    let mut cx = Context::new(7)?;
    let half = |n: i32| D::new(5 * i128::from(n), 1);
    for lo in -15..=15 {
        for hi in lo..=15 {
            let x = I::new(half(lo), half(hi))?;
            let (s, c) = reference(lo)?;
            let (t, d) = reference(hi)?;
            let (mut sine, mut cosine) = (s.hull(t), c.hull(d));
            // The axis approximation misses by at most two millionths.
            // No nonzero axis is that close to a grid point.
            for k in -5i32..=5 {
                let axis = k * 1_570_796;
                if (lo * 500_000..=hi * 500_000).contains(&axis) {
                    let positive = k.rem_euclid(4) < 2;
                    let value = if positive { D::ONE } else { -D::ONE };
                    let exact = I::singleton(value)?;
                    if k % 2 == 0 {
                        cosine = cosine.hull(exact);
                    } else {
                        sine = sine.hull(exact);
                    }
                }
            }
            let pair = x.sin_cos_with(&mut cx)?;
            assert_eq!(pair, (sine, cosine), "{lo}/2 to {hi}/2");
        }
    }
    Ok(())
}

#[test]
fn narrow_peak_and_nearly_full_turn() -> Test {
    let mut cx = Context::new(7)?;
    let a: D = "1.57079632679489661".parse()?;
    let before = I::new(a.clone(), "1.570796326794896615".parse()?)?;
    let across = I::new(a, "1.57079632679489663".parse()?)?;
    let positive = I::new(D::new(4231321, 24), D::new(9231322, 24))?;
    let crossing = I::new(D::new(-1076868, 23), D::new(9231322, 24))?;
    let peak = I::new(D::new(9999999, 7), D::ONE)?;
    assert_eq!(before.cos_with(&mut cx)?, positive);
    assert_eq!(across.cos_with(&mut cx)?, crossing);
    assert_eq!(across.sin_with(&mut cx)?, peak);

    let gap = I::new(D::new(15724, 4), D::new(78524, 4))?;
    let wide = I::new(D::new(15724, 4), D::new(78525, 4))?;
    let unit = I::new(-D::ONE, D::ONE)?;
    let sine = I::new(-D::ONE, D::new(9999988, 7))?;
    assert_eq!(gap.sin_cos_with(&mut cx)?, (sine, unit.clone()));
    assert_eq!(wide.sin_cos_with(&mut cx)?, (unit.clone(), unit));
    Ok(())
}

#[test]
fn reduction_budget_and_width_overflow() -> Test {
    let mut cx = Context::new(16)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    let end = 1i128 << 63;
    let x = I::singleton(D::new(end, 0))?;
    let sine = I::new(D::new(9999303766734422, 16), D::new(9999303766734423, 16))?;
    let cosine = I::new(D::new(1180007651280023, 17), D::new(1180007651280024, 17))?;
    let (s, c) = x.sin_cos_with(&mut cx)?;
    assert_eq!((s, c), (sine.clone(), cosine.clone()));
    let expected = (sine.try_neg()?, cosine);
    assert_eq!(x.try_neg()?.sin_cos_with(&mut cx)?, expected);
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.clear_status().contains(Status::ROUNDED));

    for point in [
        D::new(end + 1, 0),
        D::from(1u128 << 100),
        -D::from(1u128 << 100),
        D::new(1, -30),
        -D::new(1, -30),
    ] {
        let mut lo_cx = Context::new(16)?.with_rounding(Rounding::Floor);
        let (s_lo, c_lo) = lo_cx.sin_cos_certified(&point);
        let mut hi_cx = Context::new(16)?.with_rounding(Rounding::Ceiling);
        let (s_hi, c_hi) = hi_cx.sin_cos_certified(&point);
        let (s, c) = I::singleton(point)?.sin_cos_with(&mut cx)?;
        assert!(s.encloses(I::new(s_lo, s_hi)?));
        assert!(c.encloses(I::new(c_lo, c_hi)?));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(cx.clear_status().contains(Status::ROUNDED));
    }

    let ten30 = D::new(1, -30);
    let step = D::new(1, 3);
    let half_step = D::new(5, 4);
    let narrow = I::new(ten30.clone(), ten30.clone() + step.clone())?;
    let neg_narrow = I::new(-(&ten30 + &step), -ten30.clone())?;
    for (arc, mid) in [
        (narrow, ten30.clone() + &half_step),
        (neg_narrow, -(&ten30 + &half_step)),
    ] {
        let (s, c) = arc.sin_cos_with(&mut cx)?;
        let (lo, hi) = arc.into_bounds();
        for sample in [lo, mid, hi] {
            let mut lo_cx = Context::new(16)?.with_rounding(Rounding::Floor);
            let (s_lo, c_lo) = lo_cx.sin_cos_certified(&sample);
            let mut hi_cx = Context::new(16)?.with_rounding(Rounding::Ceiling);
            let (s_hi, c_hi) = hi_cx.sin_cos_certified(&sample);
            assert!(s.encloses(I::new(s_lo, s_hi)?));
            assert!(c.encloses(I::new(c_lo, c_hi)?));
        }
    }
    cx.clear_status();

    // Split arc at huge magnitude where Floor(x.lo + STEP) needs >74 digits.
    let ten100 = D::new(1, -100);
    let wide_huge = I::new(ten100.clone(), ten100.clone() + D::from(4))?;
    let mut cx10 = Context::new(10)?;
    let (s_huge, c_huge) = wide_huge.sin_cos_with(&mut cx10)?;
    for sample in [
        ten100.clone(),
        ten100.clone() + D::from(2),
        ten100 + D::from(4),
    ] {
        let (s_lo, c_lo) = Context::new(10)?
            .with_rounding(Rounding::Floor)
            .sin_cos_certified(&sample);
        let (s_hi, c_hi) = Context::new(10)?
            .with_rounding(Rounding::Ceiling)
            .sin_cos_certified(&sample);
        assert!(s_huge.encloses(I::new(s_lo, s_hi)?));
        assert!(c_huge.encloses(I::new(c_lo, c_hi)?));
    }

    let huge = D::from_parts(false, 9u8.into(), MAX_EXPONENT)?;
    let full = I::new(-&huge, huge)?;
    let unit = I::new(-D::ONE, D::ONE)?;
    assert_eq!(full.sin_cos_with(&mut cx)?, (unit.clone(), unit));
    assert!(!cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn signed_zeros_and_tiny_corrections() -> Test {
    let zero = I::new(-D::ZERO, D::ZERO)?;
    let one = I::singleton(D::ONE)?;
    for mut cx in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        let (s, c) = zero.sin_cos_with(&mut cx)?;
        let (lo, hi) = s.into_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        assert_eq!(c, one);
        assert!(cx.status().is_empty());
        assert_eq!(one.sin_cos_with(&mut cx), Err(ConversionError::Range));
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }

    let p = 4500;
    let mut cx = Context::new(p)?;
    let (s, c) = one.sin_cos_with(&mut cx)?;
    let (s_lo_200, c_lo_200) = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .sin_cos_certified(&D::ONE);
    let (s_hi_200, c_hi_200) = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .sin_cos_certified(&D::ONE);
    assert!(I::new(s_lo_200, s_hi_200)?.encloses(s.clone()));
    assert!(I::new(c_lo_200, c_hi_200)?.encloses(c.clone()));
    let norm = s
        .square_with(&mut cx)?
        .add_with(&c.square_with(&mut cx)?, &mut cx)?;
    assert!(norm.contains(D::ONE));
    assert!(s.width_with(&mut Context::new(16)?)? <= D::new(1, p as i32 - 2));
    assert!(c.width_with(&mut Context::new(16)?)? <= D::new(1, p as i32 - 2));

    let mut cx = Context::new(5)?;
    let t = I::singleton(D::new(1, 500))?;
    let sine = I::new(D::new(99999, 505), D::new(1, 500))?;
    let cosine = I::new(D::new(99999, 5), D::ONE)?;
    let expected = (sine.clone(), cosine.clone());
    assert_eq!(t.sin_cos_with(&mut cx)?, expected);
    let reflected = (sine.try_neg()?, cosine);
    assert_eq!(t.try_neg()?.sin_cos_with(&mut cx)?, reflected);

    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let tiny = I::singleton(D::new(-1, 500))?;
    let (lo, hi) = tiny.sin_with(&mut cx)?.into_bounds();
    assert_eq!(lo, D::new(-1, 4));
    assert!(hi.is_zero() && hi.is_sign_negative());
    assert!(cx.status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn recenter_both_components() -> Test {
    let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    let point = Ball::new(D::ONE, D::ZERO)?;
    let (s, c) = point.sin_cos_with(&mut cx)?;
    assert_eq!(s, point.sin_with(&mut cx)?);
    assert_eq!(c, point.cos_with(&mut cx)?);
    assert_eq!(s.into_parts(), (D::new(84148, 5), D::new(1, 5)));
    assert_eq!(c.into_parts(), (D::new(54030, 5), D::new(1, 5)));
    let span = Ball::new(D::ZERO, D::from(2))?;
    let (s, c) = span.sin_cos_with(&mut cx)?;
    assert_eq!(s.into_parts(), (D::ZERO, D::ONE));
    assert_eq!(c.into_parts(), (D::new(29192, 5), D::new(70808, 5)));
    assert_eq!(cx.rounding, Rounding::Floor);

    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let zero = Ball::new(-D::ZERO, D::ZERO)?;
    let (s, c) = zero.sin_cos_with(&mut cx)?;
    assert!(s.center().is_sign_negative() && s.center().is_zero());
    assert!(s.is_singleton() && c.is_singleton());
    assert_eq!(c.center(), &D::ONE);
    for value in [s.center(), s.radius(), c.center(), c.radius()] {
        assert_eq!(value.exponent(), -2);
    }
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}

#[test]
#[ignore = "requires directed vectors from tools/transcendental.py"]
fn mpfr() -> Test {
    let data = std::fs::read_to_string(std::env::var("MPFR_VECTORS")?)?;
    let mut checked = BTreeMap::new();
    for row in data.lines() {
        let mut fields = row.split_whitespace();
        let [p, op, x] = [(); 3].map(|_| fields.next().unwrap_or_default());
        if !matches!(op, "sin" | "cos") {
            continue;
        }
        let x: D = x.parse()?;
        if x.abs() > D::new(1i128 << 63, 0) {
            continue;
        }
        // The eighth and ninth results use floor and ceiling. The
        // generator appends the scalar status after each value.
        let mut directed = fields.skip(7);
        let [lo, hi] = [(); 2].map(|_| {
            directed
                .next()
                .and_then(|s| s.split_once(':'))
                .map_or("", |(value, _)| value)
        });
        let expected = I::new(lo.parse()?, hi.parse()?)?;
        let mut cx = Context::new(p.parse()?)?;
        let (s, c) = I::singleton(x)?.sin_cos_with(&mut cx)?;
        let actual = if op == "sin" { s } else { c };
        assert!(actual.encloses(expected), "{row}: {actual}");
        *checked.entry(p).or_insert(0) += 1;
    }
    // Count only inputs within the reduction budget at each precision.
    let expected = [
        ("7", 295),
        ("16", 296),
        ("25", 296),
        ("34", 276),
        ("70", 296),
    ];
    assert_eq!(checked, BTreeMap::from(expected));
    Ok(())
}
