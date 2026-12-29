//! Decimal set and interval widths, failures and single-threaded kernel costs.
//! Pipe stdout to tools/real/measured_odd.py to check the ranges with MPFR.

#[path = "../src/counter.rs"]
mod counter;

use std::{fmt::Debug, hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use numkit::{
    Context, ConversionError, Decimal,
    real::{Bounds, DecimalSet, PartialRange, RealError, SetImage},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type SetOp = fn(&DecimalSet, usize) -> std::result::Result<SetImage, RealError>;
type IntervalOp = fn(&Bounds, &mut Context) -> std::result::Result<Bounds, ConversionError>;

// Elapsed nanoseconds, allocation calls, peak additional live bytes.
type Sample = (u128, usize, usize);

fn timed<T>(f: impl FnOnce() -> T) -> (T, Sample) {
    let live = counter::LIVE.load(Relaxed);
    counter::PEAK.store(live, Relaxed);
    let calls = counter::calls();
    let start = Instant::now();
    let output = black_box(f());
    let ns = start.elapsed().as_nanos();
    let extra = counter::PEAK.load(Relaxed) - live;
    (output, (ns, counter::calls() - calls, extra))
}

fn measure<X, Y: Debug + PartialEq>(
    setup: impl FnOnce() -> Result<X>,
    f: impl Fn(&X) -> Y,
) -> Result<Y> {
    let (input, (setup_ns, setup_calls, setup_bytes)) = timed(setup);
    let input = input?;
    let run = || timed(|| f(black_box(&input)));
    let (first, (first_ns, first_calls, first_bytes)) = run();
    let mut samples = [Sample::default(); 5];
    for sample in &mut samples {
        let (again, stats) = run();
        assert_eq!(again, first);
        *sample = stats;
    }
    samples.sort_unstable();
    let (ns, calls, bytes) = samples[2];
    print!("{setup_ns},{setup_calls},{setup_bytes},{first_ns},{first_calls},{first_bytes},");
    print!("{},{ns},{},{calls},{bytes},", samples[0].0, samples[4].0);
    Ok(first)
}

fn bounded(bounds: Bounds) {
    let (lo, hi) = bounds.as_bounds();
    let mut exact = Context::UNLIMITED;
    let width = exact.sub(hi, lo);
    assert!(exact.status().is_empty() && width >= Decimal::ZERO);
    println!("bounded,{lo},{hi},{width}");
}

fn report(p: usize, case: &str, a: &str, b: &str) -> Result<()> {
    let bounds = || -> Result<Bounds> { Ok(Bounds::new(a.parse()?, b.parse()?)?) };
    let ops: [(&str, SetOp, IntervalOp); 4] = [
        ("sin", DecimalSet::sin_at, Bounds::sin_with),
        ("tan", DecimalSet::tan_at, Bounds::tan_with),
        ("sinh", DecimalSet::sinh_at, Bounds::sinh_with),
        ("tanh", DecimalSet::tanh_at, Bounds::tanh_with),
    ];
    for (op, measured, interval) in ops {
        print!("{p},{case},{a},{b},{op},set,");
        let value = measure(|| Ok(DecimalSet::from(bounds()?)), |x| measured(x, p))?;
        print!("-,");
        match value {
            Ok(SetImage::Defined(y)) => bounded(y),
            Ok(SetImage::Partial(PartialRange::Split {
                left_upper,
                right_lower,
            })) => {
                println!("split,{left_upper},{right_lower},-");
            }
            Ok(SetImage::Partial(PartialRange::Entire)) => println!("entire,-,-,-"),
            Ok(y) => return Err(format!("unexpected image {y:?}").into()),
            Err(e) => println!("{e:?},-,-,-"),
        }
        print!("{p},{case},{a},{b},{op},interval,");
        let (value, flags) = measure(
            || Ok((bounds()?, Context::new(p)?)),
            |(x, cx)| {
                let mut cx = *cx;
                (interval(x, &mut cx), cx.status())
            },
        )?;
        print!(
            "{},",
            format!("{flags:?}").replace(", ", "|").replace('"', "")
        );
        match value {
            Ok(y) => bounded(y),
            Err(e) => println!("{e:?},-,-,-"),
        }
    }
    Ok(())
}

fn main() -> Result<()> {
    let extended = match std::env::args().nth(1).as_deref() {
        Some("--extended") => true,
        None => false,
        _ => return Err("usage: measured_odd [--extended]".into()),
    };
    println!(
        "p,case,a,b,op,path,setup_ns,setup_calls,setup_bytes,first_ns,first_calls,first_bytes,min_ns,median_ns,max_ns,calls,peak_bytes,flags,outcome,lo,hi,width"
    );
    for p in [16_usize, 34, 70, 100, 1000, 4096] {
        if p > 100 && !extended {
            break;
        }
        // The first small term in the exponential majorant can have either parity.
        let half = format!("1e-{}", p.div_ceil(2));
        let third = format!("1e-{}", p.div_ceil(3));
        for (label, x) in [("half", &half), ("third", &third)] {
            report(p, label, x, x)?;
            let minus = format!("-{x}");
            report(p, &format!("neg_{label}"), &minus, &minus)?;
        }
        report(p, "zero", &format!("-{half}"), &half)?;
        if p <= 100 {
            report(p, "ordinary", "0.25", "0.5")?;
            report(p, "near", "1.57079632679489661", "1.570796326794896618")?;
            report(p, "pole", "1.57079632679489661", "1.57079632679489663")?;
            report(p, "wide", "-4", "4")?;
        }
    }
    Ok(())
}
