//! High-precision measured complex enclosures.
#![cfg(feature = "real")]

use numkit::{
    Ball, Complex, Context, Decimal, Rounding,
    binary::{Context as BinaryContext, Float},
    real::{
        Bounds, ComplexBallPolynomial, ComplexBoxFunctions, ComplexBoxInverseSines,
        ComplexBoxInverseTangents, ComplexBoxLog, ComplexBoxPower, RealEndpoint, RealError,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;
type BoxValue<T = Decimal> = Complex<Ball<T>>;

fn point<T: RealEndpoint>(re: T, im: T) -> Result<BoxValue<T>, numkit::ConversionError> {
    Ok(Complex::new(
        Ball::new(re, T::ZERO)?,
        Ball::new(im, T::ZERO)?,
    ))
}

fn box_bounds<T: RealEndpoint>(
    z: BoxValue<T>,
    cx: &mut T::Context,
) -> Result<Complex<Bounds<T>>, numkit::ConversionError> {
    Ok(Complex::new(
        z.re.interval_with(cx)?,
        z.im.interval_with(cx)?,
    ))
}

#[test]
fn acb_enclosures_above_the_former_limit() -> Test {
    let p = 4097;
    let mut cx = Context::new(p)?;
    let z = point(Decimal::new(5, 1), Decimal::new(25, 2))?;
    let w = point(Decimal::new(25, 2), Decimal::new(-125, 3))?;
    let bz = point(Float::from(0.5), Float::from(0.25))?;
    let mut binary = BinaryContext::new(p)?;
    assert_eq!(z.exp_at(Context::MAX_PRECISION), Err(RealError::Limit));
    assert_eq!(
        bz.exp_at(BinaryContext::MAX_PRECISION),
        Err(RealError::Limit)
    );
    let max_width: Decimal = "1e-4090".parse()?;

    for case in include_str!("measured_complex_precision.txt").lines() {
        let mut fields = case.split_whitespace();
        let op = fields.next().ok_or("missing operation")?;
        let reference = fields
            .map(str::parse::<Decimal>)
            .collect::<Result<Vec<_>, _>>()?;
        let [re_lo, re_hi, im_lo, im_hi] = reference.as_slice() else {
            return Err("expected four Acb endpoints".into());
        };
        let value = match op {
            "exp" => box_bounds(z.exp_at(p)?, &mut cx)?,
            "ln" => z.ln_at(p)?.hull(),
            "atan" => box_bounds(z.atan_at(p)?, &mut cx)?,
            "asin" => box_bounds(z.asin_at(p)?, &mut cx)?,
            "pow" => z.pow_at(&w, p)?.hull(),
            _ => return Err("unknown complex operation".into()),
        };
        for (axis, a, b) in [(&value.re, re_lo, re_hi), (&value.im, im_lo, im_hi)] {
            let (lo, hi) = axis.as_bounds();
            assert!(lo <= a && b <= hi, "{op} missed Acb enclosure");
            assert!(cx.sub(hi, lo) < max_width, "{op} lost significant digits");
        }
        if op == "exp" {
            let bounds = box_bounds(bz.exp_at(p)?, &mut binary)?;
            let mut down = binary.with_rounding(Rounding::Floor);
            let mut up = binary.with_rounding(Rounding::Ceiling);
            for (axis, a, b) in [(&bounds.re, re_lo, re_hi), (&bounds.im, im_lo, im_hi)] {
                assert!(axis.contains(down.from_decimal(a)));
                assert!(axis.contains(up.from_decimal(b)));
                let (lo, hi) = axis.as_bounds();
                let width = binary.sub(hi, lo).to_decimal_exact()?;
                assert!(width < "1e-1220".parse()?);
            }
        }
    }
    Ok(())
}

#[test]
fn exact_complex_prefix_and_roots_above_the_former_limit() -> Test {
    let p = 4097;
    let zero = Decimal::ZERO;
    let one = Decimal::ONE;
    let i = point(zero.clone(), one.clone())?;
    let unit = point(one.clone(), zero.clone())?;

    // log(1 + iz) = i z + z²/2 − i z³/3 + ...
    let f = ComplexBallPolynomial::new(&[i.clone(), unit.clone()])?;
    let log = f.ln_series_at(3, p)?;
    let [third, second, first, constant] = log.coefficients() else {
        return Err("expected a full cubic prefix".into());
    };
    assert_eq!(first, &i);
    assert_eq!(second, &point(Decimal::new(5, 1), zero.clone())?);
    assert_eq!(constant, &point(zero.clone(), zero.clone())?);
    let mut cx = Context::new(p)?;
    let product = third
        .im
        .mul_with(&Ball::new(Decimal::from(3), zero.clone())?, &mut cx)?;
    assert!(product.contains(&-one.clone()));
    assert!(product.radius() < &"1e-4090".parse()?);
    assert!(third.re.is_singleton() && third.re.contains(&zero));

    // z² + 1 has one root in each of the disjoint radius-0.25 disks at ±i.
    let f = ComplexBallPolynomial::new(&[unit.clone(), point(zero.clone(), zero.clone())?, unit])?;
    let radius = Decimal::new(25, 2);
    let disks = [
        (Complex::new(zero.clone(), one.clone()), radius.clone()),
        (Complex::new(zero, -one), radius),
    ];
    let cover = f.certify_root_cover_at(&disks, p)?;
    assert!(cover.complete);
    assert_eq!(cover.counts, [Some(1), Some(1)]);
    Ok(())
}

#[cfg(not(debug_assertions))]
#[test]
#[ignore = "run in release mode for comparative timings"]
fn measured_complex_bench() -> Test {
    use std::{hint::black_box, time::Instant};

    type Operation = fn(&BoxValue, usize) -> Result<BoxValue, RealError>;
    let cases: [(_, Operation); 3] = [
        ("exp", BoxValue::exp_at),
        ("atan", BoxValue::atan_at),
        ("asin", BoxValue::asin_at),
    ];
    let z = point(Decimal::new(5, 1), Decimal::new(25, 2))?;
    println!("architecture,operation,precision,iterations,median_ns_per_call");
    for (name, operation) in cases {
        for (precision, iterations) in [(70, 100), (4097, 3)] {
            let sample = operation(&z, precision);
            if matches!(sample, Err(RealError::Limit)) {
                println!(
                    "{},{name},{precision},{iterations},unsupported",
                    std::env::consts::ARCH
                );
                continue;
            }
            black_box(sample?);
            let mut times = [0; 5];
            for elapsed in &mut times {
                let start = Instant::now();
                for _ in 0..iterations {
                    black_box(operation(black_box(&z), precision)?);
                }
                *elapsed = start.elapsed().as_nanos() / iterations;
            }
            times.sort_unstable();
            println!(
                "{},{name},{precision},{iterations},{}",
                std::env::consts::ARCH,
                times[2]
            );
        }
    }
    Ok(())
}
