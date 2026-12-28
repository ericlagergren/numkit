//! Independent point enclosures and rounding decisions for issue #435.
use numkit::{
    Bid128, ConversionError, Decimal, Fixed64, QuadraticSurd, Rational, Rounding, binary::Float,
};
use numkit_real::{Bounds, Real, RealEndpoint, RealError};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
type Cents = Fixed64<2>;

fn balance<T: RealEndpoint>() -> Result<Real<T>> {
    Ok(Real::from(100) * Real::from(Rational::new(1, 20)?).exp())
}

fn power_gap<T: RealEndpoint>() -> Real<T> {
    let pi = Real::pi();
    pi.clone().exp() - (Real::e() * pi.ln()).exp()
}

fn cancellation<T: RealEndpoint>() -> Result<Real<T>>
where
    Real<T>: TryFrom<Decimal, Error = ConversionError>,
{
    let huge = Real::<T>::try_from(Decimal::new(1, -50))?;
    Ok(Real::from(-2) / ((&huge + Real::from(1)) - huge))
}

type Case<T> = (&'static str, &'static str, Real<T>);

fn cases<T: RealEndpoint>() -> Result<Vec<Case<T>>>
where
    Real<T>: TryFrom<Decimal, Error = ConversionError>,
{
    let tie = Real::from(Rational::new(249, 200)?);
    let step = Real::<T>::try_from(Decimal::new(1, 20))?;
    let half = Rational::new(1, 2)?;
    let surd = QuadraticSurd::new(half.clone(), half, Rational::from_integer(5))?;
    let ratio = (Real::from(Rational::new(-7, 3)?) + Real::from(Rational::new(5, 6)?))
        * Real::from(Rational::new(2, 7)?);
    let near_one = Real::from(1) + Real::<T>::try_from(Decimal::new(1, 24))?;
    let below_one = Real::from(1) - Real::<T>::try_from(Decimal::new(1, 36))?;
    Ok(vec![
        ("rational", "exact", ratio),
        ("cancellation", "exact", cancellation()?),
        ("below_tie", "exact", &tie - &step),
        ("tie", "exact", tie.clone()),
        ("above_tie", "exact", tie + step),
        ("pi", "arb", Real::pi()),
        ("e", "arb", Real::e()),
        ("root", "arb", Real::from(2).sqrt()),
        ("surd", "arb", Real::from(surd)),
        ("exp_negative", "arb", Real::from(-15).exp()),
        ("ln_near_one", "arb", near_one.ln()),
        ("sin_edge", "arb", (-Real::from(i32::MIN)).sin()),
        ("cos_ratio", "arb", Real::from(Rational::new(-17, 3)?).cos()),
        ("tan_one", "arb", Real::from(1).tan()),
        ("tan_two", "arb", Real::from(2).tan()),
        (
            "atan_small",
            "arb",
            Real::from(Rational::new(-1, 4)?).atan(),
        ),
        (
            "atan_three_quarters",
            "arb",
            Real::from(Rational::new(3, 4)?).atan(),
        ),
        (
            "atan_large",
            "arb",
            Real::<T>::try_from(Decimal::new(-1, -80))?.atan(),
        ),
        ("asin_half", "arb", Real::from(Rational::new(1, 2)?).asin()),
        ("asin_one", "arb", Real::from(1).asin()),
        ("asin_edge", "arb", (-&below_one).asin()),
        (
            "acos_negative_half",
            "arb",
            Real::from(Rational::new(-1, 2)?).acos(),
        ),
        ("acos_edge", "arb", below_one.acos()),
        (
            "sinh_negative",
            "arb",
            Real::from(Rational::new(-17, 3)?).sinh(),
        ),
        (
            "cosh_small",
            "arb",
            Real::<T>::try_from(Decimal::new(1, 12))?.cosh(),
        ),
        ("tanh_positive", "arb", Real::from(15).tanh()),
        ("balance", "arb", balance()?),
        ("power_gap", "arb", power_gap()),
    ])
}

fn width(bounds: &Bounds, digits: usize) -> Result<Decimal> {
    let (lo, hi) = bounds.as_bounds();
    let width = hi - lo;
    assert!(
        width >= Decimal::ZERO && width <= Decimal::new(1, i32::try_from(digits)?),
        "{bounds} exceeds 10^-{digits}"
    );
    Ok(width)
}

#[test]
fn contains_both_reference_endpoints() -> Result {
    let mut rows = include_str!("reference-v1.txt")
        .lines()
        .filter(|row| !row.starts_with('#'));
    for ((name, source, x), (_, _, binary)) in
        cases::<Decimal>()?.into_iter().zip(cases::<Float>()?)
    {
        let row = rows.next().ok_or("missing reference row")?;
        let mut cols = row.split_ascii_whitespace();
        assert_eq!(cols.next(), Some(name));
        assert_eq!(cols.next(), Some(source));
        let a: Decimal = cols.next().ok_or("missing lower endpoint")?.parse()?;
        let b: Decimal = cols.next().ok_or("missing upper endpoint")?.parse()?;
        assert!(cols.next().is_none());
        assert!(a <= b && &b - &a <= Decimal::new(1, 140), "{row}");
        if source == "arb" {
            assert!(a < b, "{row}");
        }
        // Compare exact ratios so rounding a reference to binary cannot
        // conceal an endpoint that missed the true value.
        let lower = a.to_rational()?;
        let upper = b.to_rational()?;
        for bits in [3, 53, 113, 256] {
            let bounds = binary.enclose(bits)?;
            let (lo, hi) = bounds.as_bounds();
            assert!(
                lo.to_rational()? <= lower && upper <= hi.to_rational()?,
                "{name} at {bits} bits"
            );
            assert!(hi - lo <= Float::unit(i64::try_from(bits)?)?);
        }
        for digits in [1, 2, 3, 16, 34, 36, 70, 100] {
            let y = x.enclose(digits)?;
            let (lo, hi) = y.as_bounds();
            assert!(lo <= &a && &b <= hi, "{name} d={digits}: {y} vs [{a}, {b}]");
            let _ = width(&y, digits)?;
            if digits == 34 && source == "exact" && name.ends_with("tie") {
                let cents = if name == "above_tie" { 125 } else { 124 };
                assert_eq!(
                    y.try_round_to::<Cents>(Rounding::HalfEven)?,
                    Some(Cents::from_raw(cents))
                );
            }
        }
    }
    assert!(rows.next().is_none(), "unexpected reference row");
    Ok(())
}

#[test]
fn deciding_intervals() -> Result {
    let x = balance::<Decimal>()?;
    let coarse = x.enclose(2)?;
    assert_eq!(coarse.to_string(), "[105.12, 105.13]");
    assert_eq!(coarse.try_round_to::<Cents>(Rounding::HalfEven)?, None);
    let deciding = x.enclose(3)?;
    assert_eq!(deciding.to_string(), "[105.127, 105.128]");
    assert_eq!(
        deciding.try_round_to::<Cents>(Rounding::HalfEven)?,
        Some(Cents::from_raw(10513))
    );

    let gap = power_gap::<Decimal>();
    assert!(*gap.enclose(1)?.as_bounds().0 > Decimal::ZERO);
    let deciding = gap.enclose(36)?;
    assert_eq!(
        deciding.try_round_to::<Bid128>(Rounding::HalfEven)?,
        Some(Bid128::parse_exact("0.6815349144182235323019341634048124")?)
    );
    Ok(())
}

#[test]
fn explicit_failures() -> Result {
    assert_eq!(
        balance::<Decimal>()?.enclose_with_limit(3, 3),
        Err(RealError::Unresolved)
    );
    assert_eq!(
        cancellation::<Decimal>()?.enclose_with_limit(16, 25),
        Err(RealError::Unresolved)
    );
    assert_eq!(Real::<Decimal>::pi().enclose(4097), Err(RealError::Limit));
    let outside = -Real::<Decimal>::from(i32::MIN) + Real::<Decimal>::from(1);
    assert_eq!(outside.sin().enclose(16), Err(RealError::Limit));
    assert_eq!(
        Real::<Decimal>::from(0).ln().enclose(16),
        Err(RealError::Domain)
    );
    Ok(())
}

/// Time only construction and evaluation. Check widths and stability outside
/// the timed regions, including stability of any reported failures.
fn measure(name: &str, build: fn() -> Result<Real>, digits: usize, limit: usize) -> Result {
    use std::time::Instant;

    let start = Instant::now();
    let x = build()?;
    let setup = start.elapsed().as_nanos();
    let start = Instant::now();
    let first = x.enclose_with_limit(digits, limit);
    let cold = start.elapsed().as_nanos();
    let mut samples = [0; 5];
    for ns in &mut samples {
        let start = Instant::now();
        let next = x.enclose_with_limit(digits, limit);
        *ns = start.elapsed().as_nanos();
        assert_eq!(first, next);
    }
    samples.sort_unstable();
    let outcome = match first {
        Ok(bounds) => width(&bounds, digits)?.to_string(),
        Err(error) => format!("{error:?}"),
    };
    println!(
        "{name} {digits} {limit} {outcome} {setup} {cold} {} {} {}",
        samples[0], samples[2], samples[4]
    );
    Ok(())
}

#[test]
#[ignore = "opt-in cost report, run in release mode"]
fn cost_by_width() -> Result {
    println!("case places ceiling width_or_error setup_ns first_ns min_ns median_ns max_ns");
    for digits in [16, 34, 70, 100, 1000, 4096] {
        measure("root", || Ok(Real::<Decimal>::from(2).sqrt()), digits, 4096)?;
        measure("cancellation", cancellation, digits, 4096)?;
        measure("balance", balance, digits, 4096)?;
        measure("power_gap", || Ok(power_gap()), digits, 4096)?;
    }
    measure("root", || Ok(Real::<Decimal>::from(2).sqrt()), 4096, 4112)?;
    measure("balance", balance, 4096, 4112)?;
    measure("power_gap", || Ok(power_gap()), 4096, 4112)?;
    measure("balance", balance, 3, 3)?;
    measure("cancellation", cancellation, 16, 25)?;
    #[cfg(target_os = "linux")]
    if let Ok(status) = std::fs::read_to_string("/proc/self/status")
        && let Some(peak) = status.lines().find(|line| line.starts_with("VmHWM:"))
    {
        println!("Test process {peak}");
    }
    Ok(())
}
