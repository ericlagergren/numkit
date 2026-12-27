//! Instrument complete product chains and verify each transition separately.

use std::{hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use numkit::CompactBall;

use super::{B, Context, ConversionError, Decimal, Result, bounds, compact_product, counter};

#[derive(Clone, Copy)]
enum Path {
    Full,
    RangeOnly,
    RejectTiny,
    Wide,
}

impl Path {
    fn name(self) -> &'static str {
        match self {
            Self::Full => "direct",
            Self::RangeOnly => "retry-overflow",
            Self::RejectTiny => "retry-both",
            Self::Wide => "compact-18",
        }
    }
}

fn verify(path: Path, i: usize, value: &B, factor: &B, next: &B) -> Result<()> {
    let [lo, hi] = bounds(next)?;
    let ys = bounds(factor)?;
    for x in bounds(value)? {
        for y in &ys {
            let witness = &x * y;
            assert!(
                lo <= witness && witness <= hi,
                "step {i} on {}",
                path.name()
            );
        }
    }
    Ok(())
}

struct Chain {
    initial: B,
    factors: [B; 2],
    steps: usize,
}

impl Chain {
    // Use a fresh context for every trial. A previous inexact center
    // must not charge another half ulp against an exact center.
    fn run<const CHECK: bool>(&self, path: Path, cx: Context) -> Result<(B, usize)> {
        if matches!(path, Path::Wide) {
            // Include the one-time conversion of the starting ball and both factors.
            let mut value = CompactBall::try_from(self.initial.clone())?;
            let [a, b] = self.factors.clone();
            let factors = [CompactBall::try_from(a)?, CompactBall::try_from(b)?];
            for (i, factor) in factors.iter().cycle().take(self.steps).enumerate() {
                let next = value.mul_direct(factor, &mut { cx })?;
                if CHECK {
                    verify(
                        path,
                        i,
                        &value.into(),
                        &factor.clone().into(),
                        &next.clone().into(),
                    )?;
                }
                value = next;
            }
            return Ok((value.into(), 0));
        }
        let mut value = self.initial.clone();
        let mut retries = 0;
        for (i, factor) in self.factors.iter().cycle().take(self.steps).enumerate() {
            let next = match path {
                Path::Full => value.mul_direct(factor, &mut { cx })?,
                _ => match compact_product(
                    &value,
                    factor,
                    &mut { cx },
                    matches!(path, Path::RejectTiny),
                ) {
                    Ok(out) => out,
                    Err(ConversionError::Range) => {
                        retries += 1;
                        value.mul_direct(factor, &mut { cx })?
                    }
                    Err(e) => return Err(e),
                },
            };
            if CHECK {
                verify(path, i, &value, factor, &next)?;
            }
            value = next;
        }
        Ok((value, retries))
    }

    fn measure(&self, case: &str, path: Path, cx: Context) -> Result<()> {
        let (out, retries) = self.run::<true>(path, cx)?;
        let width = out.radius() * &Decimal::from(2);
        let mut samples = [(0u128, 0usize, 0usize); 9];
        for sample in &mut samples {
            let before = counter::calls();
            let live = counter::LIVE.load(Relaxed);
            counter::PEAK.store(live, Relaxed);
            let start = Instant::now();
            let _ = black_box(black_box(self).run::<false>(path, cx)?);
            *sample = (
                start.elapsed().as_nanos(),
                counter::calls() - before,
                counter::PEAK.load(Relaxed) - live,
            );
        }
        samples.sort_unstable();
        let (median, calls, peak) = samples[4];
        println!(
            "{case},{},{},{},{width},{retries},{calls},{peak},{},{median},{}",
            cx.precision(),
            self.steps,
            path.name(),
            samples[0].0,
            samples[8].0
        );
        Ok(())
    }
}

pub(super) fn report() -> std::result::Result<(), Box<dyn std::error::Error>> {
    println!("case,precision,steps,path,width,retries,calls,peak_bytes,min_ns,median_ns,max_ns");
    for p in [34, 100, 1000] {
        let cx = Context::new(p)?;
        let factor = |digit: &str| -> std::result::Result<B, Box<dyn std::error::Error>> {
            Ok(B::new(
                format!("1.0000{}", digit.repeat(p - 5)).parse::<Decimal>()?,
                Decimal::new(1, 38),
            )?)
        };
        let small = [factor("7")?, factor("3")?];
        let power = |e: i32| B::new(Decimal::new(1, -e), Decimal::new(1, 38 - e));
        let steps = if p == 1000 { 128 } else { 1024 };
        for (case, initial, factors) in [
            ("unit", power(0)?, small.clone()),
            ("tiny", power(-410)?, small.clone()),
            ("huge", power(450)?, small),
            ("swing", power(410)?, [power(-220)?, power(220)?]),
        ] {
            let chain = Chain {
                initial,
                factors,
                steps,
            };
            for path in [Path::Full, Path::RangeOnly, Path::RejectTiny, Path::Wide] {
                chain.measure(case, path, cx)?;
            }
        }
    }
    Ok(())
}
