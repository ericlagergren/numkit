//! Direct density integrals and symmetry for measured Student probabilities.

use numkit::{Ball, Decimal as D, MAX_EXPONENT, Rational};
use numkit_real::{Bounds, DecimalSet as RealSet, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

// Integrate (1-s²)^(m-1) from 0 to y, by expanding the density directly.
fn primitive(m: u32, y: &Rational) -> Result<Rational> {
    let mut binomial = 1i128;
    let mut sum = Rational::ZERO;
    let mut power = y.clone();
    let square = y * y;
    for j in 0..m {
        let factor = Rational::new(binomial, u128::from(2 * j + 1))?;
        sum += factor * &power;
        power *= &square;
        binomial = -binomial * i128::from(m - 1 - j) / i128::from(j + 1);
    }
    Ok(sum)
}

fn compare(x: Bounds, exact: &Rational) -> Result {
    let (l, h) = x.into_bounds();
    assert!(l >= D::ZERO && h <= D::ONE);
    let lo = l.to_rational()?;
    let hi = h.to_rational()?;
    assert!(&lo <= exact && exact <= &hi);
    assert!(&hi - &lo <= &hi * D::new(2, 33).to_rational()?);
    Ok(())
}

#[test]
fn exact_density_integrals_and_reflections() -> Result {
    for m in 1..=32 {
        let df = 2 * m;
        let nu = i128::from(df);
        let area = primitive(m, &Rational::ONE)?;
        let normalizer = &area + &area;
        // Choose sqrt(df + t²) - t = k. Then t is dyadic and
        // s = t / sqrt(df + t²) is rational.
        for k in [1i128, 2, 4, 8, 16] {
            let t = Rational::new(nu - k * k, u128::try_from(2 * k)?)?
                .to_decimal_exact()
                .map_err(|_| "expected a dyadic point")?;
            let s = Rational::new(nu - k * k, u128::try_from(nu + k * k)?)?;
            let part = primitive(m, &s)?;
            let lower = (&area + &part).checked_div(&normalizer)?;
            let upper = (&area - &part).checked_div(&normalizer)?;
            let direct = point(t.clone())?;
            let mirror = point(-t)?;
            let cdf = direct.student_t_cdf_at(df, 34)?;
            let sf = direct.student_t_sf_at(df, 34)?;
            assert_eq!(cdf, mirror.student_t_sf_at(df, 34)?);
            assert_eq!(sf, mirror.student_t_cdf_at(df, 34)?);
            compare(defined(cdf)?, &lower)?;
            compare(defined(sf)?, &upper)?;
        }
    }
    Ok(())
}

#[test]
fn irrational_coordinate_and_small_tails() -> Result {
    // For df = 2, q = Pr(T > t) obeys
    // (1-2q)^2 = 2 t² q(1-q). The residual decreases on [0, 1/2].
    for t in [D::new(1, 2), D::ONE, D::from(5), D::new(1, -120)] {
        let x = t.to_rational()?;
        let twice = &x + &x;
        let factor = &x * &twice;
        let residual = |q: Rational| {
            let y = &Rational::ONE - &q;
            let s = &y - &q;
            &s * &s - &factor * &q * &y
        };
        let sf = defined(point(t)?.student_t_sf_at(2, 68)?)?;
        let (lo, hi) = sf.into_bounds();
        assert!(lo > D::ZERO && hi <= D::new(5, 1));
        assert!(residual(lo.to_rational()?) >= Rational::ZERO);
        assert!(residual(hi.to_rational()?) <= Rational::ZERO);
    }
    let large = D::new(1, -120);
    let x = point(large.clone())?;
    let y = point(-large)?;
    for p in [7, 34, 68] {
        let small = defined(x.student_t_sf_at(64, p)?)?;
        assert_eq!(small, defined(y.student_t_cdf_at(64, p)?)?);
        assert!(small.as_bounds().0 > &D::ZERO);
        assert_eq!(small.as_bounds().1.adjusted(), -7624);
        assert!(defined(x.student_t_cdf_at(64, p)?)?.contains(D::ONE));
    }

    // Squaring this finite argument would overflow. The true tail
    // falls below the least positive working decimal.
    let huge = point(D::from_parts(false, 9u8.into(), MAX_EXPONENT)?)?;
    let tiny = defined(huge.student_t_sf_at(2, 16)?)?;
    assert_eq!(tiny.as_bounds().0, &D::ZERO);
    assert!(tiny.as_bounds().1 > &D::ZERO);
    Ok(())
}

#[test]
fn zero_and_monotonicity_across_the_origin() -> Result {
    let half = Bounds::singleton(D::new(5, 1))?;
    let zero = point(-D::ZERO)?;
    let interval = RealSet::from(Bounds::new(D::from(-2), D::from(4))?);
    let ball = RealSet::from(Ball::new(D::ONE, D::from(3))?);
    let left = point(D::from(-2))?;
    let right = point(D::from(4))?;
    for df in [2, 4, 26, 64] {
        assert_eq!(defined(zero.student_t_cdf_at(df, 1)?)?, half);
        assert_eq!(defined(zero.student_t_sf_at(df, 4096)?)?, half);
        let lo = defined(left.student_t_cdf_at(df, 16)?)?;
        let hi = defined(right.student_t_cdf_at(df, 16)?)?;
        let cdf = Bounds::new(lo.into_bounds().0, hi.into_bounds().1)?;
        let lo = defined(right.student_t_sf_at(df, 16)?)?;
        let hi = defined(left.student_t_sf_at(df, 16)?)?;
        let sf = Bounds::new(lo.into_bounds().0, hi.into_bounds().1)?;
        for x in [&interval, &ball] {
            assert_eq!(defined(x.student_t_cdf_at(df, 16)?)?, cdf);
            assert_eq!(defined(x.student_t_sf_at(df, 16)?)?, sf);
        }
    }
    Ok(())
}

#[test]
fn empty_and_limits() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.student_t_cdf_at(64, 4096)?, SetImage::Empty);
    assert_eq!(x.student_t_sf_at(2, 1)?, SetImage::Empty);
    assert_eq!(x.student_t_cdf_at(0, 8), Err(RealError::Domain));
    assert_eq!(x.student_t_sf_at(1, 256)?, SetImage::Empty);
    for (df, p) in [(1, 257), (65, 8), (66, 8), (u32::MAX, 8), (2, 0), (2, 4097)] {
        assert_eq!(x.student_t_sf_at(df, p), Err(RealError::Limit));
    }
    Ok(())
}
