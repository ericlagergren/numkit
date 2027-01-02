//! Instrument complete product chains and verify each transition separately.

mod nine;

use std::{hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use nine::Ball9;
use numkit::{CompactBall, DecimalUint, Status};

use super::{B, Context, ConversionError, Decimal, Op, Result, Width, bounds, counter, measure};

#[derive(Clone, Copy)]
enum Path {
    Full,
    RangeOnly(Width),
    RejectTiny(Width),
    Wide,
    Nine,
}

impl Path {
    const ALL: [Self; 9] = [
        Self::Full,
        Self::RangeOnly(Width::Bid64),
        Self::RejectTiny(Width::Bid64),
        Self::Wide,
        Self::Nine,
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
            Self::Nine => "compact-9",
        }
    }
}

// One-off cost from borrowed full balls, including both input clones
// and conversions, the center product and expansion of the result.
pub(super) fn one_product(case: &str, inputs: &[B; 3], cx: Context) -> Result<()> {
    measure(
        case,
        Op::Mul,
        Path::Wide.name(),
        inputs,
        cx,
        |[a, b, _], c| {
            let x = CompactBall::try_from(a.clone())?;
            let y = CompactBall::try_from(b.clone())?;
            Ok(x.mul_direct(&y, c)?.into())
        },
    )?;
    measure(
        case,
        Op::Mul,
        Path::Nine.name(),
        inputs,
        cx,
        |[a, b, _], c| {
            let x = Ball9::pack(a.clone())?;
            let y = Ball9::pack(b.clone())?;
            x.product(&y, *c)?.expand()
        },
    )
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

// Only for the fresh nearest-even contexts in this probe. Match the
// library's spacing at the rounded result, including inexact zero.
fn midpoint(a: &Decimal, b: &Decimal, mut cx: Context) -> Result<(Decimal, Decimal)> {
    let center = cx.mul(a, b);
    if !center.is_finite() || cx.status().contains(Status::OVERFLOW) {
        return Err(ConversionError::Range);
    }
    let error = if cx.status().contains(Status::INEXACT) {
        let spacing = center.adjusted() - cx.precision() as i64 + 1;
        let (c, e) = if center.is_zero() || spacing <= cx.etiny() {
            (1, cx.etiny())
        } else {
            (5, spacing - 1)
        };
        Decimal::from_coefficient(false, DecimalUint::new(c), e)?
    } else {
        Decimal::ZERO
    };
    Ok((center, error))
}

struct Chain {
    initial: B,
    factors: [B; 2],
    steps: usize,
}

impl Chain {
    // Both compact paths include one-time conversions. Keep the radius
    // packed between steps, including when the midpoint needs rounding.
    fn fixed<const CHECK: bool, T: Clone>(
        &self,
        path: Path,
        cx: Context,
        pack: impl Fn(B) -> Result<T>,
        expand: impl Fn(T) -> Result<B>,
        product: impl Fn(&T, &T, Context) -> Result<T>,
    ) -> Result<(B, usize)> {
        let mut value = pack(self.initial.clone())?;
        let [a, b] = self.factors.clone();
        let factors = [pack(a)?, pack(b)?];
        if CHECK {
            assert!(expand(value.clone())?.contains_ball(&self.initial));
            for (x, original) in factors.iter().zip(&self.factors) {
                assert!(expand(x.clone())?.contains_ball(original));
            }
        }
        for (i, factor) in factors.iter().cycle().take(self.steps).enumerate() {
            let next = product(&value, factor, cx)?;
            if CHECK {
                verify(
                    path,
                    i,
                    &expand(value)?,
                    &expand(factor.clone())?,
                    &expand(next.clone())?,
                )?;
            }
            value = next;
        }
        Ok((expand(value)?, 0))
    }

    // Feed the optional FLINT tool exact fractions. The center sequence
    // and allowances are independent of the radius representation.
    fn mag_input(&self, case: &str, cx: Context) -> Result<()> {
        println!(
            "{case} {} {} {}",
            cx.precision(),
            self.steps,
            self.initial.radius().to_rational()?
        );
        let mut a = self.initial.center().clone();
        for b in self.factors.iter().cycle().take(self.steps) {
            let (next, error) = midpoint(&a, b.center(), cx)?;
            println!(
                "{} {} {} {}",
                a.abs().to_rational()?,
                b.center().abs().to_rational()?,
                b.radius().to_rational()?,
                error.to_rational()?
            );
            a = next;
        }
        Ok(())
    }

    // Use a fresh context for every trial. A previous inexact center
    // must not charge another half ulp against an exact center.
    fn run<const CHECK: bool>(&self, path: Path, cx: Context) -> Result<(B, usize)> {
        if matches!(path, Path::Wide) {
            return self.fixed::<CHECK, _>(
                path,
                cx,
                CompactBall::try_from,
                |x| Ok(x.into()),
                |a, b, mut c| a.mul_direct(b, &mut c),
            );
        }
        if matches!(path, Path::Nine) {
            return self.fixed::<CHECK, _>(path, cx, Ball9::pack, Ball9::expand, Ball9::product);
        }
        let mut value = self.initial.clone();
        let mut retries = 0;
        for (i, factor) in self.factors.iter().cycle().take(self.steps).enumerate() {
            let next = match path {
                Path::Full => value.mul_direct(factor, &mut { cx })?,
                Path::Wide | Path::Nine => unreachable!(),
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

fn factor(p: usize, digit: &str) -> std::result::Result<B, Box<dyn std::error::Error>> {
    Ok(B::new(
        format!("1.0000{}", digit.repeat(p - 5)).parse::<Decimal>()?,
        Decimal::new(1, 38),
    )?)
}

fn power(e: i32) -> Result<B> {
    B::new(Decimal::new(1, -e), Decimal::new(1, 38 - e))
}

fn cases(p: usize) -> std::result::Result<[(&'static str, Chain); 4], Box<dyn std::error::Error>> {
    let small = [factor(p, "7")?, factor(p, "3")?];
    let steps = if p == 1000 { 128 } else { 1024 };
    Ok([
        ("unit", power(0)?, small.clone()),
        ("tiny", power(-410)?, small.clone()),
        ("huge", power(450)?, small),
        ("swing", power(410)?, [power(-220)?, power(220)?]),
    ]
    .map(|(name, initial, factors)| {
        (
            name,
            Chain {
                initial,
                factors,
                steps,
            },
        )
    }))
}

pub(super) fn report(mag_input: bool) -> std::result::Result<(), Box<dyn std::error::Error>> {
    if !mag_input {
        eprintln!(
            "inline bytes: Decimal {}, Ball<Decimal> {}, CompactBall {}, Radius9 {}, Ball9 {}",
            size_of::<Decimal>(),
            size_of::<B>(),
            size_of::<CompactBall>(),
            size_of::<nine::Radius>(),
            size_of::<Ball9>()
        );
        println!(
            "case,precision,steps,path,width,retries,calls,peak_bytes,min_ns,median_ns,max_ns"
        );
    }
    for p in [34, 100, 1000] {
        let cx = Context::new(p)?;
        for (case, chain) in cases(p)? {
            if mag_input {
                chain.mag_input(case, cx)?;
                continue;
            }
            for path in Path::ALL {
                chain.measure(case, path, cx)?;
            }
        }
        if !mag_input && p == 34 {
            let one = B::new(Decimal::ONE, Decimal::ZERO)?;
            let identity = [one.clone(), one];
            let unit = |scale| B::new(Decimal::ONE, Decimal::new(1, scale));
            for (case, initial, factors) in [
                ("floor128", unit(6176)?, identity.clone()),
                ("below128", unit(6177)?, identity),
                ("tiny128", power(-6190)?, [factor(p, "7")?, factor(p, "3")?]),
                ("huge128", power(6150)?, [factor(p, "7")?, factor(p, "3")?]),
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

#[test]
fn bid64_chain_regressions() -> std::result::Result<(), Box<dyn std::error::Error>> {
    for (p, name, retries) in [(34, "tiny", 1024), (1000, "unit", 127)] {
        let cx = Context::new(p)?;
        let (_, chain) = cases(p)?
            .into_iter()
            .find(|(case, _)| *case == name)
            .unwrap();
        let (full, _) = chain.run::<false>(Path::Full, cx)?;
        assert_eq!(
            chain.run::<false>(Path::RejectTiny(Width::Bid64), cx)?.1,
            retries
        );
        if p == 34 {
            let (wide, _) = chain.run::<false>(Path::RangeOnly(Width::Bid64), cx)?;
            assert!(wide.radius() > &(full.radius() * &Decimal::new(5, -45)));
        }
        for (path, tolerance) in [(Path::Wide, 14), (Path::Nine, 5)] {
            let (out, repeats) = chain.run::<true>(path, cx)?;
            assert_eq!(repeats, 0);
            assert_eq!(out.center(), full.center());
            assert!(out.radius() >= full.radius());
            let slack = full.radius() * &Decimal::new(1, tolerance);
            assert!(out.radius() <= &(full.radius() + &slack));
        }
    }
    Ok(())
}
