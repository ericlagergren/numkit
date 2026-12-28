//! Instrument complete product chains and verify each transition separately.

use std::{hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use numkit::CompactBall;

use super::{B, Context, ConversionError, Decimal, Result, Width, bounds, counter};

#[derive(Clone, Copy)]
enum Path {
    Full,
    RangeOnly(Width),
    RejectTiny(Width),
    Wide,
}

impl Path {
    const ALL: [Self; 8] = [
        Self::Full,
        Self::RangeOnly(Width::Bid64),
        Self::RejectTiny(Width::Bid64),
        Self::Wide,
        Self::RangeOnly(Width::Bid128),
        Self::RejectTiny(Width::Bid128),
        Self::RangeOnly(Width::Bid256),
        Self::RejectTiny(Width::Bid256),
    ];

    const fn name(self) -> &'static str {
        match self {
            Self::Full => "direct",
            Self::RangeOnly(Width::Bid64) => "retry-overflow",
            Self::RejectTiny(Width::Bid64) => "retry-both",
            Self::RangeOnly(Width::Bid128) => "bid128-retry-overflow",
            Self::RejectTiny(Width::Bid128) => "bid128-retry-both",
            Self::RangeOnly(Width::Bid256) => "bid256-retry-overflow",
            Self::RejectTiny(Width::Bid256) => "bid256-retry-both",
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
                Path::Wide => unreachable!(),
                Path::RangeOnly(width) | Path::RejectTiny(width) => match width.product(
                    &value,
                    factor,
                    None,
                    &mut { cx },
                    matches!(path, Path::RejectTiny(_)),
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
        // Exact subnormal 1e-6176 must not trigger a BID128 retry.
        // At 1e-6177 BID128 needs a retry to preserve the radius.
        if matches!(case, "floor128" | "below128") {
            let (exponent, expected_retries) = match path {
                Path::RangeOnly(Width::Bid64) => (-398, 0),
                Path::RejectTiny(Width::Bid64) => (self.initial.radius().exponent(), self.steps),
                Path::RangeOnly(Width::Bid128) => (-6176, 0),
                Path::RejectTiny(Width::Bid128) if case == "below128" => (-6177, self.steps),
                _ => (self.initial.radius().exponent(), 0),
            };
            assert_eq!(
                out.radius(),
                &Decimal::from_parts(false, 1u8.into(), exponent)?
            );
            assert_eq!(retries, expected_retries);
        }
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
            for path in Path::ALL {
                chain.measure(case, path, cx)?;
            }
        }
        if p == 34 {
            let one = B::new(Decimal::ONE, Decimal::ZERO)?;
            let identity = [one.clone(), one];
            let unit = |scale| B::new(Decimal::ONE, Decimal::new(1, scale));
            for (case, initial, factors) in [
                ("floor128", unit(6176)?, identity.clone()),
                ("below128", unit(6177)?, identity),
                ("tiny128", power(-6190)?, [factor("7")?, factor("3")?]),
                ("huge128", power(6150)?, [factor("7")?, factor("3")?]),
            ] {
                let chain = Chain {
                    initial,
                    factors,
                    steps: 8,
                };
                for path in Path::ALL {
                    chain.measure(case, path, cx)?;
                }
            }
        }
    }
    Ok(())
}
