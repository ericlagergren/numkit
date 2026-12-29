//! Integer-shape beta enclosures against exact rational antiderivatives.

use numkit::{
    Ball, Context, Decimal as D, Rational,
    real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected defined image, got {other:?}").into()),
    }
}

fn choose(n: u32, k: u32) -> i128 {
    let mut result = 1;
    for i in 1..=k {
        result = result * i128::from(n - k + i) / i128::from(i);
    }
    result
}

// Expand (1-t)^(b-1), integrate from 0 to x and normalize by B(a,b).
// The absolute coefficient numerator is at most 64 × 3^64.
fn integral(a: u32, b: u32, x: &Rational) -> Rational {
    let scale = i128::from(a) * choose(a + b - 1, a);
    let mut sum = Rational::ZERO;
    for j in (0..b).rev() {
        let m = scale * choose(b - 1, j);
        let d = i128::from(a + j);
        assert_eq!(m % d, 0);
        let coefficient = if j.is_multiple_of(2) { m / d } else { -m / d };
        sum *= x;
        sum += Rational::from_integer(coefficient);
    }
    for _ in 0..a {
        sum *= x;
    }
    sum
}

fn compare(a: u32, b: u32, t: &D, p: usize) -> Result {
    let x = t.to_rational()?;
    let y = &Rational::ONE - &x;
    let lower = integral(a, b, &x);
    let upper = integral(b, a, &y);
    assert_eq!(&lower + &upper, Rational::ONE);
    let input = RealSet::from(Bounds::singleton(t.clone())?);
    let images = [
        (input.regularized_beta_at(a, b, p)?, lower),
        (input.regularized_beta_complement_at(a, b, p)?, upper),
    ];
    let tolerance = D::new(2, p as i32 - 1).to_rational()?;
    for (image, exact) in images {
        let (l, h) = defined(image)?.into_bounds();
        assert!(l >= D::ZERO && h <= D::ONE);
        let lo = l.to_rational()?;
        let hi = h.to_rational()?;
        assert!(lo <= exact && exact <= hi, "a={a}, b={b}, x={t}, p={p}");
        assert!(&hi - &lo <= &hi * &tolerance);
    }
    Ok(())
}

#[test]
fn exact_polynomial_integrals() -> Result {
    let mut count = 0;
    for n in 1..=64 {
        for a in 1..=n {
            compare(a, n + 1 - a, &D::new(5, 1), 16)?;
            count += 1;
        }
    }
    assert_eq!(count, 2080);
    for (a, b) in [(1, 1), (2, 3), (7, 12), (1, 64), (32, 33), (64, 1)] {
        for m in [0, 1, 125, 875, 999, 1000] {
            for p in [1, 7, 34] {
                compare(a, b, &D::new(m, 3), p)?;
            }
        }
    }
    Ok(())
}

#[test]
fn tiny_direct_tails_over_intervals_and_balls() -> Result {
    let tiny = D::new(1, 120);
    let center = Context::new(130)?.sub(&D::ONE, &D::new(2, 120));
    let ball = RealSet::from(Ball::new(center, tiny.clone())?);
    let interval = RealSet::from(Bounds::new(tiny, D::new(3, 120))?);
    let expected = Bounds::new(D::new(1, 7680), D::new(3i128.pow(64), 7680))?;
    for p in [7, 34, 68] {
        let low = defined(interval.regularized_beta_at(64, 1, p)?)?;
        let high = defined(ball.regularized_beta_complement_at(1, 64, p)?)?;
        assert_eq!(low, high);
        assert!(low.encloses(expected.clone()));
        assert!(*low.as_bounds().0 > D::ZERO);
        if p >= 34 {
            assert_eq!(low, expected);
        }
    }
    Ok(())
}

#[test]
fn original_domain_and_monotonicity() -> Result {
    let half = D::new(5, 1);
    let lower = D::new(6875, 4);
    let upper = D::new(3125, 4);
    let range = Bounds::new(-D::ONE, half.clone())?;
    let left = RealSet::from(range);
    let right = RealSet::from(Ball::new(D::ONE, half.clone())?);
    let partial = |x| SetImage::Partial(PartialRange::Bounded(x));
    let low = left.regularized_beta_at(2, 3, 8)?;
    let high = left.regularized_beta_complement_at(2, 3, 8)?;
    assert_eq!(low, partial(Bounds::new(D::ZERO, lower.clone())?));
    assert_eq!(high, partial(Bounds::new(upper.clone(), D::ONE)?));
    let low = right.regularized_beta_at(2, 3, 8)?;
    let high = right.regularized_beta_complement_at(2, 3, 8)?;
    assert_eq!(low, partial(Bounds::new(lower, D::ONE)?));
    assert_eq!(high, partial(Bounds::new(D::ZERO, upper)?));

    let unit = Bounds::new(D::ZERO, D::ONE)?;
    let exact = RealSet::from(Ball::new(half.clone(), half.clone())?);
    let full = exact.regularized_beta_at(1, 1, 8)?;
    assert_eq!(full, SetImage::Defined(unit.clone()));
    let wider = RealSet::from(Ball::new(half, D::ONE)?);
    assert_eq!(wider.regularized_beta_at(1, 1, 8)?, partial(unit));
    let touch = RealSet::from(Bounds::new(-D::ONE, D::ZERO)?);
    let at_zero = partial(Bounds::singleton(D::ZERO)?);
    assert_eq!(touch.regularized_beta_at(1, 1, 8)?, at_zero);
    Ok(())
}

#[test]
fn domain_checks_precede_outward_rounding() -> Result {
    let mut exact = Context::UNLIMITED;
    let radius = D::new(1, 80);
    let c = exact.add(&D::ONE, &D::new(2, 80));
    let outside = RealSet::from(Ball::new(c, radius.clone())?);
    let rounded = defined(outside.bounds_at(23)?)?;
    assert!(rounded.contains(D::ONE));
    let image = outside.regularized_beta_at(1, 1, 7)?;
    assert_eq!(image, SetImage::Undefined);
    let c = exact.add(&D::ONE, &radius);
    let tangent = RealSet::from(Ball::new(c, radius)?);
    let lower = tangent.regularized_beta_at(2, 3, 7)?;
    let upper = tangent.regularized_beta_complement_at(2, 3, 7)?;
    let only_one = PartialRange::Bounded(Bounds::singleton(D::ONE)?);
    let only_zero = PartialRange::Bounded(Bounds::singleton(D::ZERO)?);
    assert_eq!(lower, SetImage::Partial(only_one));
    assert_eq!(upper, SetImage::Partial(only_zero));
    Ok(())
}

#[test]
fn empty_shapes_and_precision_limits() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.regularized_beta_at(1, 64, 4096)?, SetImage::Empty);
    for (a, b) in [(0, 2), (3, 0)] {
        assert_eq!(x.regularized_beta_at(a, b, 8), Err(RealError::Domain));
    }
    for (a, b, p) in [(1, 1, 0), (1, 1, 4097), (2, 64, 8), (u32::MAX, 1, 8)] {
        let image = x.regularized_beta_complement_at(a, b, p);
        assert_eq!(image, Err(RealError::Limit));
    }
    let wide = RealSet::from(Ball::new(D::new(5, 1), D::new(1, 11_000_000))?);
    let expected = Bounds::new(D::new(49_999_999, 8), D::new(50_000_001, 8))?;
    assert_eq!(defined(wide.regularized_beta_at(1, 1, 8)?)?, expected);
    Ok(())
}

#[test]
fn inverse_both_exact_integral_probabilities() -> Result {
    let mut count = 0;
    let shapes = [
        (1, 1),
        (2, 3),
        (3, 2),
        (4, 4),
        (7, 12),
        (32, 33),
        (1, 64),
        (64, 1),
    ];
    for (a, b) in shapes {
        for m in [0, 1, 125, 500, 875, 999, 1000] {
            let root = D::new(m, 3);
            let x = root.to_rational()?;
            let y = &Rational::ONE - &x;
            let p = integral(a, b, &x).to_decimal_exact()?;
            let q = integral(b, a, &y).to_decimal_exact()?;
            let p = RealSet::from(Bounds::singleton(p)?);
            let q = RealSet::from(Bounds::singleton(q)?);
            let lower = defined(p.regularized_beta_inv_at(a, b, 7)?)?;
            let upper = defined(q.regularized_beta_complement_inv_at(a, b, 7)?)?;
            for range in [lower, upper] {
                assert!(range.contains(root.clone()), "a={a}, b={b}, x={root}");
                let mut cx = Context::new(16)?;
                let width = range.width_with(&mut cx)?;
                assert!(width <= cx.mul(&root, &D::new(4, 6)));
                count += 1;
            }
        }
    }
    assert_eq!(count, 112);
    Ok(())
}

#[test]
fn midpoint_ties_and_uncertain_comparisons() -> Result {
    let p = RealSet::from(Bounds::singleton(D::new(6875, 4))?);
    let q = RealSet::from(Bounds::singleton(D::new(3125, 4))?);
    let half = Bounds::singleton(D::new(5, 1))?;
    assert_eq!(defined(p.regularized_beta_inv_at(2, 3, 8)?)?, half);
    let x = defined(q.regularized_beta_complement_inv_at(2, 3, 8)?)?;
    assert_eq!(x, half);

    // At low precision the directed sums around F(0.5) straddle
    // the target. The two quarter probes retain the exact root.
    let p = RealSet::from(half);
    let answer = defined(p.regularized_beta_inv_at(32, 32, 1)?)?;
    assert!(answer.contains(D::new(5, 1)));
    let (l, h) = answer.into_bounds();
    assert!(l > D::ZERO && h < D::ONE);

    // The root is between zero and the smallest working subnormal.
    // There is no representable interior trial on that grid.
    let mut work = Context::new(23)?;
    let least = work.next_plus(&D::ZERO);
    let x = RealSet::from(Bounds::singleton(least)?);
    let unresolved = x.regularized_beta_inv_at(1, 2, 7);
    assert_eq!(unresolved, Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn tiny_probabilities_and_wide_exponents() -> Result {
    let p = RealSet::from(Bounds::singleton(D::new(1, 7680))?);
    let x = defined(p.regularized_beta_inv_at(64, 1, 16)?)?;
    assert!(x.contains(D::new(1, 120)));
    assert!(*x.as_bounds().0 > D::ZERO);

    let mut exact = Context::UNLIMITED;
    let tiny = D::new(1, 640);
    let near = exact.sub(&D::ONE, &tiny);
    let lower = RealSet::from(Bounds::singleton(near)?);
    let upper = RealSet::from(Bounds::singleton(tiny.clone())?);
    let x = defined(upper.regularized_beta_complement_inv_at(1, 64, 16)?)?;
    assert_eq!(defined(lower.regularized_beta_inv_at(1, 64, 16)?)?, x);
    assert!(x.contains(exact.sub(&D::ONE, &D::new(1, 10))));
    assert!(*x.as_bounds().1 < D::ONE);

    let c = exact.sub(&D::ONE, &D::new(2, 640));
    let ball = RealSet::from(Ball::new(c, tiny)?);
    let x = defined(ball.regularized_beta_complement_inv_at(64, 1, 16)?)?;
    assert!(x.contains(D::new(1, 10)));
    let (l, h) = x.into_bounds();
    assert!(l > D::ZERO && h > D::new(1, 10) && h < D::new(2, 10));

    let target = D::from_parts(false, 1u8.into(), -5_000_000_000)?;
    let root = D::from_parts(false, 1u8.into(), -2_500_000_000)?;
    let input = RealSet::from(Bounds::singleton(target)?);
    let value = defined(input.regularized_beta_inv_at(2, 1, 7)?)?;
    assert!(value.contains(root));
    assert!(*value.as_bounds().0 > D::ZERO);
    Ok(())
}

#[test]
fn inverse_coverage_and_limits() -> Result {
    let half = D::new(5, 1);
    let left = RealSet::from(Bounds::new(-D::ONE, D::new(6875, 4))?);
    let low = left.regularized_beta_inv_at(2, 3, 8)?;
    let range = Bounds::new(D::ZERO, half.clone())?;
    assert_eq!(low, SetImage::Partial(PartialRange::Bounded(range)));
    let left = RealSet::from(Bounds::new(-D::ONE, D::new(3125, 4))?);
    let high = left.regularized_beta_complement_inv_at(2, 3, 8)?;
    let range = Bounds::new(half, D::ONE)?;
    assert_eq!(high, SetImage::Partial(PartialRange::Bounded(range)));

    let outside = RealSet::from(Ball::new(D::from(3), D::ONE)?);
    let x = outside.regularized_beta_inv_at(2, 3, 16)?;
    assert_eq!(x, SetImage::Undefined);
    let input = RealSet::Empty;
    let x = input.regularized_beta_complement_inv_at(64, 1, 128)?;
    assert_eq!(x, SetImage::Empty);
    for (a, b, p) in [(2, 64, 8), (1, 2, 0), (1, 2, 129), (1, 2, 4096)] {
        let error = input.regularized_beta_inv_at(a, b, p);
        assert_eq!(error, Err(RealError::Limit));
    }
    let error = input.regularized_beta_complement_inv_at(0, 1, 8);
    assert_eq!(error, Err(RealError::Domain));
    Ok(())
}

#[test]
fn fisher_exact_density_integrals_and_reciprocity() -> Result {
    let mut count = 0;
    for (a, b) in [(1, 1), (2, 3), (3, 2), (7, 12), (32, 33), (1, 64), (64, 1)] {
        for m in [1, 125, 500, 875, 999] {
            // Substituting z = a X / (a X + b) in the F density gives
            // an integral with integer polynomial coefficients.
            let z = D::new(m, 3).to_rational()?;
            let w = &Rational::ONE - &z;
            let p = RealSet::from(Bounds::singleton(integral(a, b, &z).to_decimal_exact()?)?);
            let q = RealSet::from(Bounds::singleton(integral(b, a, &w).to_decimal_exact()?)?);
            let x = z.checked_div(&w)? * Rational::new(i128::from(b), u128::from(a))?;
            let inverse = Rational::ONE.checked_div(&x)?;
            for (image, expected) in [
                (p.f_inv_at(2 * a, 2 * b, 16)?, &x),
                (q.f_isf_at(2 * a, 2 * b, 16)?, &x),
                (p.f_isf_at(2 * b, 2 * a, 16)?, &inverse),
            ] {
                let (l, h) = defined(image)?.into_bounds();
                let lo = l.to_rational()?;
                let hi = h.to_rational()?;
                assert!(&lo <= expected && expected <= &hi, "a={a}, b={b}, z={z}");
                assert!(&hi - &lo <= expected * D::new(4, 15).to_rational()?);
                count += 1;
            }
        }
    }
    assert_eq!(count, 105);
    Ok(())
}

#[test]
fn fisher_domain_contacts_and_open_limits() -> Result {
    let x = |a, b| -> Result<RealSet> { Ok(Bounds::new(a, b)?.into()) };
    let zero = SetImage::Defined(Bounds::singleton(D::ZERO)?);
    let left = x(-D::ZERO, D::ZERO)?;
    let right = x(D::ONE, D::ONE)?;
    assert_eq!(left.f_inv_at(2, 4, 16)?, zero);
    assert_eq!(left.f_isf_at(2, 4, 16)?, SetImage::Undefined);
    assert_eq!(right.f_isf_at(2, 4, 16)?, zero);
    assert_eq!(right.f_inv_at(2, 4, 16)?, SetImage::Undefined);

    let full = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    for input in [
        x(D::ZERO, D::ONE)?,
        x(-D::ONE, D::from(2))?,
        RealSet::from(Ball::new(D::new(5, 1), D::new(5, 1))?),
    ] {
        assert_eq!(input.f_inv_at(2, 128, 16)?, full);
        assert_eq!(input.f_isf_at(128, 2, 16)?, full);
    }
    // F(2,2) has quantile p/(1-p), so the lower end of the ray
    // for p≥1/4 is 1/3 and needs downward rounding.
    let lo = x(-D::ONE, D::new(75, 2))?;
    let hi = x(D::new(25, 2), D::from(2))?;
    let ray = SetImage::Partial(PartialRange::AtLeast(D::new(333, 3)));
    assert_eq!(hi.f_inv_at(2, 2, 3)?, ray);
    assert_eq!(lo.f_isf_at(2, 2, 3)?, ray);
    let range = SetImage::Partial(PartialRange::Bounded(Bounds::new(D::ZERO, D::from(3))?));
    assert_eq!(lo.f_inv_at(2, 2, 3)?, range);
    assert_eq!(hi.f_isf_at(2, 2, 3)?, range);

    let radius = D::new(1, 120);
    let c = Context::UNLIMITED.clone().add(&D::ONE, &radius);
    let tangent = RealSet::from(Ball::new(c, radius)?);
    assert_eq!(tangent.f_inv_at(2, 2, 8)?, SetImage::Undefined);
    let only_zero = SetImage::Partial(PartialRange::Bounded(Bounds::singleton(D::ZERO)?));
    assert_eq!(tangent.f_isf_at(2, 2, 8)?, only_zero);
    let tangent = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    assert_eq!(tangent.f_inv_at(2, 2, 8)?, only_zero);
    assert_eq!(tangent.f_isf_at(2, 2, 8)?, SetImage::Undefined);
    Ok(())
}

#[test]
fn fisher_direct_tails_and_limits() -> Result {
    let tiny = D::new(1, 120);
    let center = Context::new(130)?.sub(&D::ONE, &D::new(2, 120));
    let p = RealSet::from(Ball::new(center, tiny.clone())?);
    let q = RealSet::from(Bounds::new(tiny, D::new(3, 120))?);
    let expected = Bounds::new(D::new(3333333, -113), D::new(1, -120))?;
    assert_eq!(defined(p.f_inv_at(2, 2, 7)?)?, expected);
    assert_eq!(defined(q.f_isf_at(2, 2, 7)?)?, expected);

    let small = D::from_parts(false, 1u8.into(), -5_000_000_000)?;
    let q = RealSet::from(Bounds::singleton(small)?);
    let range = defined(q.f_isf_at(2, 2, 16)?)?;
    assert_eq!(range.as_bounds().0.adjusted(), 4_999_999_999);
    assert_eq!(range.as_bounds().1.adjusted(), 5_000_000_000);

    let least = Context::new(23)?.next_plus(&D::ZERO);
    let x = RealSet::from(Bounds::singleton(least)?);
    assert_eq!(x.f_isf_at(2, 2, 7), Err(RealError::Limit));
    assert_eq!(RealSet::Empty.f_inv_at(2, 128, 128)?, SetImage::Empty);
    for (a, b) in [(0, 2), (4, 0)] {
        assert_eq!(x.f_inv_at(a, b, 1), Err(RealError::Domain));
    }
    for (a, b, p) in [
        (1, 2, 1),
        (2, 3, 1),
        (4, 128, 1),
        (u32::MAX - 1, 2, 1),
        (2, 2, 0),
        (2, 2, 129),
    ] {
        assert_eq!(x.f_isf_at(a, b, p), Err(RealError::Limit));
    }
    Ok(())
}

#[test]
fn student_quantiles_against_exact_density_integrals() -> Result {
    let half = D::new(5, 1).to_rational()?;
    let mut exact = Context::UNLIMITED;
    let mut count = 0;
    for m in [1, 2, 7, 16, 32] {
        for offset in [
            D::new(1, 60),
            D::new(5, 4),
            D::new(78125, 7),
            D::new(7812501, 9),
            D::new(125, 3),
            D::new(499, 3),
        ] {
            let z = exact.add(&D::new(5, 1), &offset).to_rational()?;
            let w = &Rational::ONE - &z;
            let p = RealSet::from(Bounds::singleton(integral(m, m, &z).to_decimal_exact()?)?);
            let q = RealSet::from(Bounds::singleton(integral(m, m, &w).to_decimal_exact()?)?);
            // True t is positive. Its square is rational even when t
            // is irrational, so test both inequalities without sqrt.
            let d = &z - &half;
            let square =
                (Rational::from_integer(i128::from(2 * m)) * &d * &d).checked_div(&(&z * &w))?;
            let lower = defined(p.student_t_inv_at(2 * m, 16)?)?;
            let upper = defined(q.student_t_isf_at(2 * m, 16)?)?;
            assert_eq!(
                lower.clone().try_neg()?,
                defined(p.student_t_isf_at(2 * m, 16)?)?
            );
            assert_eq!(
                upper.clone().try_neg()?,
                defined(q.student_t_inv_at(2 * m, 16)?)?
            );
            for range in [lower, upper] {
                let (l, h) = range.into_bounds();
                assert!(l > D::ZERO);
                let lo = l.to_rational()?;
                let hi = h.to_rational()?;
                assert!(
                    &lo * &lo <= square && square <= &hi * &hi,
                    "m={m}, offset={offset}"
                );
                assert!(&hi - &lo <= &hi * D::new(4, 15).to_rational()?);
                count += 1;
            }
        }
    }
    assert_eq!(count, 60);
    Ok(())
}

#[test]
fn student_tiny_median_offsets_and_survival() -> Result {
    let half = D::new(5, 1);
    let median = RealSet::from(Bounds::singleton(half.clone())?);
    let zero = SetImage::Defined(Bounds::singleton(D::ZERO)?);
    assert_eq!(median.student_t_inv_at(64, 128)?, zero);
    assert_eq!(median.student_t_isf_at(2, 1)?, zero);

    let tiny = D::new(1, 120);
    let center = Context::UNLIMITED.clone().add(&half, &D::new(2, 120));
    let ball = RealSet::from(Ball::new(center, tiny.clone())?);
    let centered = RealSet::from(Ball::new(half, tiny.clone())?);
    for df in [2, 12, 64] {
        let quantiles = defined(ball.student_t_inv_at(df, 34)?)?;
        assert!(quantiles.as_bounds().0 > &D::ZERO);
        assert_eq!(quantiles.as_bounds().0.adjusted(), -120);
        assert_eq!(quantiles.as_bounds().1.adjusted(), -120);
        assert_eq!(
            quantiles.try_neg()?,
            defined(ball.student_t_isf_at(df, 34)?)?
        );
        let range = defined(centered.student_t_inv_at(df, 16)?)?;
        let (l, h) = range.into_bounds();
        assert!(h > D::ZERO);
        assert_eq!(l, -h);
    }
    let probability = D::new(1, 7680);
    let q = RealSet::from(Bounds::singleton(probability)?);
    let t = defined(q.student_t_isf_at(64, 16)?)?;
    assert!(t.as_bounds().0 > &D::ZERO);
    assert_eq!(t.as_bounds().0.adjusted(), 120);
    assert_eq!(t.try_neg()?, defined(q.student_t_inv_at(64, 16)?)?);
    Ok(())
}

#[test]
fn student_open_endpoints_and_rays() -> Result {
    let x = |a, b| -> Result<RealSet> { Ok(Bounds::new(a, b)?.into()) };
    let half = D::new(5, 1);
    for excluded in [
        x(D::ZERO, D::ZERO)?,
        x(D::ONE, D::ONE)?,
        x(-D::ONE, D::ZERO)?,
        RealSet::from(Ball::new(D::from(2), D::ONE)?),
        RealSet::from(Ball::new(-D::ONE, D::ONE)?),
    ] {
        assert_eq!(excluded.student_t_inv_at(6, 7)?, SetImage::Undefined);
        assert_eq!(excluded.student_t_isf_at(6, 7)?, SetImage::Undefined);
    }
    let both = x(D::ZERO, D::ONE)?;
    let all = SetImage::Partial(PartialRange::Entire);
    assert_eq!(both.student_t_inv_at(6, 7)?, all);
    assert_eq!(both.student_t_isf_at(6, 7)?, all);
    let left = x(-D::ONE, half.clone())?;
    let right = x(half, D::ONE)?;
    let negative = SetImage::Partial(PartialRange::AtMost(D::ZERO));
    let positive = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    assert_eq!(left.student_t_inv_at(6, 7)?, negative);
    assert_eq!(left.student_t_isf_at(6, 7)?, positive);
    assert_eq!(right.student_t_inv_at(6, 7)?, positive);
    assert_eq!(right.student_t_isf_at(6, 7)?, negative);

    // ν=2 at p=3/4 has t=√(2/3). Bound the finite side of each ray.
    let right = x(D::new(75, 2), D::ONE)?;
    let low = SetImage::Partial(PartialRange::AtLeast(D::new(816, 3)));
    let high = SetImage::Partial(PartialRange::AtMost(D::new(-816, 3)));
    assert_eq!(right.student_t_inv_at(2, 3)?, low);
    assert_eq!(right.student_t_isf_at(2, 3)?, high);
    let empty = RealSet::Empty;
    assert_eq!(empty.student_t_inv_at(2, 128)?, SetImage::Empty);
    assert_eq!(empty.student_t_isf_at(0, 16), Err(RealError::Domain));
    assert_eq!(empty.student_t_inv_at(63, 16)?, SetImage::Empty);
    for (df, p) in [(65, 1), (66, 1), (2, 0), (64, 129)] {
        assert_eq!(empty.student_t_inv_at(df, p), Err(RealError::Limit));
    }
    Ok(())
}
