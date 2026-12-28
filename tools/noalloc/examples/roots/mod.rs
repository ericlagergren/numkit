//! Compare radius policies on the same Decimal square and square-root inputs.

use std::{hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use numkit::{CompactBall, Rounding::Floor};

use super::{
    B, Bid128, Ceiling, Context, ConversionError, Decimal, Op, Rational, Result, Status, Width,
    bounds, counter,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Path {
    Endpoints,
    Direct,
    Compact18,
    BidOverflow,
    BidBoth,
}

// A retry runs the full Decimal operation on the ORIGINAL input with a
// clean context. The path column still identifies the attempted policy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Selection {
    Native,
    RetryDomain,
    Broad,
    Clearance,
    RetryBid,
}

impl Path {
    const ALL: [Self; 5] = [
        Self::Endpoints,
        Self::Direct,
        Self::Compact18,
        Self::BidOverflow,
        Self::BidBoth,
    ];

    fn run(self, op: Op, args: &[B; 3], cx: Context) -> Result<(B, Selection)> {
        let a = &args[0];
        let direct = |why| Ok((op.direct(args, &mut { cx })?, why));
        match self {
            Self::Endpoints => Ok((op.endpoints(args, &mut { cx })?, Selection::Native)),
            Self::Direct => direct(Selection::Native),
            Self::Compact18 => {
                let compact = CompactBall::try_from(a.clone())?;
                let trial = match op {
                    Op::Square => compact.square_direct(&mut { cx }),
                    Op::Sqrt => compact.sqrt_direct(&mut { cx }),
                    _ => unreachable!(),
                };
                match trial {
                    Ok(b) => Ok((b.into(), Selection::Native)),
                    Err(ConversionError::Invalid) if a.center() >= a.radius() => {
                        direct(Selection::RetryDomain)
                    }
                    Err(e) => Err(e),
                }
            }
            Self::BidOverflow | Self::BidBoth => {
                let strict = self == Self::BidBoth;
                match op {
                    Op::Square if !a.is_singleton() && a.contains(&Decimal::ZERO) => {
                        direct(Selection::Broad)
                    }
                    Op::Square => match Width::Bid128.product(a, a, None, &mut { cx }, strict) {
                        Ok(output) => Ok((output, Selection::Native)),
                        Err(ConversionError::Range) => direct(Selection::RetryBid),
                        Err(e) => Err(e),
                    },
                    Op::Sqrt if a.center() < a.radius() => Err(ConversionError::Invalid),
                    Op::Sqrt => match bid_root(a, cx, strict) {
                        Ok(output) => Ok((output, Selection::Native)),
                        Err(why) => direct(why),
                    },
                    _ => unreachable!(),
                }
            }
        }
    }
}

// This probe uses fresh half-even contexts and unrestricted decimal
// exponents. Bound the center displacement from two directed square
// roots at p+4 digits. This includes the extra evaluations in timings.
fn bid_root(a: &B, mut cx: Context, strict: bool) -> std::result::Result<B, Selection> {
    let check = |(v, flags): (Bid128, Status)| {
        if !v.is_finite()
            || flags.contains(Status::OVERFLOW)
            || (strict && flags.contains(Status::UNDERFLOW))
        {
            Err(Selection::RetryBid)
        } else {
            Ok(v)
        }
    };
    let convert = |x: &Decimal, mode| {
        check(Bid128::try_from_with_status(x, mode).map_err(|_| Selection::RetryBid)?)
    };
    let r = convert(a.radius(), Ceiling)?;
    if r.to_decimal() > *a.center() {
        return Err(Selection::RetryDomain);
    }
    if !a.is_singleton() && a.radius().adjusted() >= a.center().adjusted() - 1 {
        return Err(Selection::Broad);
    }
    let m = cx.sqrt(a.center());
    let mut work = Context::new(cx.precision() + 4)
        .unwrap()
        .with_rounding(Ceiling);
    let (lo, e) = if cx.status().contains(Status::INEXACT) {
        let lo = work.sqrt_round(a.center(), Floor);
        let hi = work.sqrt_round(a.center(), Ceiling);
        let left = work.sub(&m, &lo);
        let right = work.sub(&hi, &m);
        let error = if left > right { left } else { right };
        (lo, convert(&error, Ceiling)?)
    } else {
        (m.clone(), Bid128::ZERO)
    };
    let radius = if r.is_zero() {
        e
    } else {
        // d ≤ √a. For every x in the ball, |√x−√a| ≤ r/d ≤ q,
        // hence √x + √a ≥ 2d−q. All denominator operations round down.
        let d = convert(&lo, Floor)?;
        if d.is_zero() || d.is_sign_negative() {
            return Err(Selection::Clearance);
        }
        let q = check(r.div_round(d, Ceiling))?;
        let denominator = check(check(d.add_round(d, Floor))?.sub_round(q, Floor))?;
        if denominator.is_zero() || denominator.is_sign_negative() {
            return Err(Selection::Clearance);
        }
        let spread = check(r.div_round(denominator, Ceiling))?;
        check(e.add_round(spread, Ceiling))?
    };
    Ok(B::new(m, radius.to_decimal()).expect("finite decimal probe"))
}

// Work on the original Decimal coordinates, independently of all
// conversions. Roots use exact rational squares of the returned bounds.
fn verify(op: Op, input: &B, out: &B) -> Result<()> {
    let [a, b] = bounds(input)?;
    let [lo, hi] = bounds(out)?;
    match op {
        Op::Square => {
            for y in [&a * &a, &b * &b] {
                assert!(lo <= y && y <= hi);
            }
            if a <= Rational::ZERO && b >= Rational::ZERO {
                assert!(lo <= Rational::ZERO && hi >= Rational::ZERO);
            }
        }
        Op::Sqrt => {
            assert!(a >= Rational::ZERO);
            assert!(lo <= Rational::ZERO || &lo * &lo <= a);
            assert!(hi >= Rational::ZERO && &hi * &hi >= b);
        }
        _ => unreachable!(),
    }
    Ok(())
}

fn measure(case: &str, op: Op, args: &[B; 3], path: Path, cx: Context) -> Result<()> {
    let (out, selection) = path.run(op, args, cx)?;
    verify(op, &args[0], &out)?;
    let width = out.radius() * Decimal::from(2);
    let live = counter::LIVE.load(Relaxed);
    const COUNT: usize = 32;
    let mut samples = [(0u128, 0usize, 0usize); 9];
    for sample in &mut samples {
        let before = counter::calls();
        counter::PEAK.store(live, Relaxed);
        let start = Instant::now();
        for _ in 0..COUNT {
            let _ = black_box(path.run(op, black_box(args), cx)?);
        }
        *sample = (
            start.elapsed().as_nanos() / COUNT as u128,
            (counter::calls() - before) / COUNT,
            counter::PEAK.load(Relaxed) - live,
        );
    }
    samples.sort_unstable();
    let (median, calls, peak) = samples[4];
    println!(
        "{case},{},{op:?},{path:?},{selection:?},{:e},{:e},{:e},{:e},{width:e},{calls},{peak},{},{median},{}",
        cx.precision(),
        args[0].center(),
        args[0].radius(),
        out.center(),
        out.radius(),
        samples[0].0,
        samples[8].0
    );
    Ok(())
}

pub(super) fn report() -> std::result::Result<(), Box<dyn std::error::Error>> {
    println!(
        "case,precision,op,path,selection,input_center,input_radius,output_center,output_radius,width,calls,peak_bytes,min_ns,median_ns,max_ns"
    );
    for (case, x, r) in [
        ("zero", "0", "0"),
        ("minus-zero", "-0", "0"),
        ("cross", "1", "2"),
        ("touch", "1", "1"),
        ("touch-floor", "1e-6176", "1e-6176"),
        ("touch-below", "1e-6177", "1e-6177"),
        ("gap18", "1.0000000000000000015", "1.000000000000000001"),
        (
            "gap34",
            "1.00000000000000000000000000000000015",
            "1.0000000000000000000000000000000001",
        ),
        ("thin", "4", "1e-80"),
        ("irrational", "2", "1e-10"),
        (
            "dense",
            "1.23456789012345678901234567890123456",
            "1.234567890123456789e-15",
        ),
        ("above", "1", "1e-6175"),
        ("floor", "1", "1e-6176"),
        ("below", "1", "1e-6177"),
        ("scaled", "1e-3000", "5e-3177"),
        ("tiny", "1e-6190", "1e-6230"),
        ("tiny-root", "2e-12352", "0"),
        ("huge", "1e6150", "1e6110"),
    ] {
        let zero = B::new(Decimal::ZERO, Decimal::ZERO)?;
        let args = [B::new(x.parse()?, r.parse()?)?, zero.clone(), zero];
        for p in [1, 16, 34, 100] {
            let cx = Context::new(p)?;
            for op in [Op::Square, Op::Sqrt] {
                for path in Path::ALL {
                    if matches!(op, Op::Sqrt) && args[0].center() < args[0].radius() {
                        assert_eq!(path.run(op, &args, cx), Err(ConversionError::Invalid));
                    } else {
                        measure(case, op, &args, path, cx)?;
                    }
                }
            }
        }
    }
    Ok(())
}
