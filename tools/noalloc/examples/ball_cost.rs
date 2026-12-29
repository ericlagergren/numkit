//! Measure the cost and width of converting through endpoints versus
//! keeping a decimal center and an upward radius. Single-threaded only.
#[path = "chains/mod.rs"]
mod chains;
#[path = "../src/counter.rs"]
mod counter;
#[path = "roots/mod.rs"]
mod roots;

use std::{hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use numkit::{
    Ball, Bid64, Bid128, Bid256, Context, ConversionError, Decimal, Rational, Rounding::Ceiling,
    Status,
};

type B = Ball<Decimal>;
type Result<T> = std::result::Result<T, ConversionError>;

#[derive(Clone, Copy, Debug)]
enum Op {
    Add,
    Sub,
    Mul,
    Fma,
    Square,
    Recip,
    Div,
    Sqrt,
}

impl Op {
    fn endpoints(self, [a, b, c]: &[B; 3], cx: &mut Context) -> Result<B> {
        match self {
            Self::Add => a.add_with(b, cx),
            Self::Sub => a.sub_with(b, cx),
            Self::Mul => a.mul_with(b, cx),
            Self::Fma => B::from_interval_with(
                a.interval_with(cx)?.mul_add_with(
                    &b.interval_with(cx)?,
                    &c.interval_with(cx)?,
                    cx,
                )?,
                cx,
            ),
            Self::Square => B::from_interval_with(a.interval_with(cx)?.square_with(cx)?, cx),
            Self::Recip => B::new(Decimal::ONE, Decimal::ZERO)?.div_with(a, cx),
            Self::Div => a.div_with(b, cx),
            Self::Sqrt => a.sqrt_with(cx),
        }
    }

    fn direct(self, [a, b, c]: &[B; 3], cx: &mut Context) -> Result<B> {
        match self {
            Self::Add => a.add_direct(b, cx),
            Self::Sub => a.sub_direct(b, cx),
            Self::Mul => a.mul_direct(b, cx),
            Self::Fma => a.fma_direct(b, c, cx),
            Self::Square => a.square_direct(cx),
            Self::Recip => a.recip_direct(cx),
            Self::Div => a.div_direct(b, cx),
            Self::Sqrt => a.sqrt_direct(cx),
        }
    }

    // Rational corner witnesses, including the interior minimum for square.
    // Compare roots by squaring, so no rounded reference enters the check.
    fn check(self, inputs: &[B; 3], output: &B) -> Result<()> {
        let [lo, hi] = bounds(output)?;
        let [a, b, c] = inputs;
        if matches!(self, Self::Square) && a.contains(&Decimal::ZERO) {
            assert!(lo <= Rational::ZERO && hi >= Rational::ZERO);
        }
        for x in bounds(a)? {
            if matches!(self, Self::Sqrt) {
                assert!(lo <= Rational::ZERO || &lo * &lo <= x);
                assert!(hi >= Rational::ZERO && &hi * &hi >= x);
                continue;
            }
            for y in bounds(b)? {
                for z in bounds(c)? {
                    let value = match self {
                        Self::Add => &x + &y,
                        Self::Sub => &x - &y,
                        Self::Mul => &x * &y,
                        Self::Fma => &x * &y + z,
                        Self::Square => &x * &x,
                        Self::Recip => x.checked_recip()?,
                        Self::Div => x.checked_div(&y)?,
                        Self::Sqrt => unreachable!(),
                    };
                    assert!(
                        lo <= value && value <= hi,
                        "{self:?}: {value} outside {output}"
                    );
                }
            }
        }
        Ok(())
    }
}

fn bounds(x: &B) -> Result<[Rational; 2]> {
    let m = x.center().to_rational()?;
    let r = x.radius().to_rational()?;
    Ok([&m - &r, m + r])
}

#[derive(Clone, Copy)]
enum Width {
    Bid64,
    Bid128,
    Bid256,
}

impl Width {
    const ALL: [Self; 3] = [Self::Bid64, Self::Bid128, Self::Bid256];

    const fn name(self) -> &'static str {
        match self {
            Self::Bid64 => "bid64-radius",
            Self::Bid128 => "bid128-radius",
            Self::Bid256 => "bid256-radius",
        }
    }

    // Round all magnitudes up. Include conversion in both directions.
    // Use fresh half-even contexts and in-range, normal centers or exact zero.
    fn product(
        self,
        a: &B,
        b: &B,
        addend: Option<&B>,
        cx: &mut Context,
        reject_underflow: bool,
    ) -> Result<B> {
        let center = match addend {
            Some(c) => cx.fma(a.center(), b.center(), c.center()),
            None => cx.mul(a.center(), b.center()),
        };
        // The BID methods are inherent, with identical signatures.
        macro_rules! radius {
            ($format:ty) => {{
                let check = |(v, flags): ($format, Status)| {
                    if !v.is_finite()
                        || flags.contains(Status::OVERFLOW)
                        || (reject_underflow && flags.contains(Status::UNDERFLOW))
                    {
                        return Err(ConversionError::Range);
                    }
                    Ok(v)
                };
                let up = |x: &Decimal| check(<$format>::try_from_with_status(x, Ceiling)?);
                let r = up(a.radius())?;
                let s = up(b.radius())?;
                let x = up(&a.center().abs())?;
                let y = up(&b.center().abs())?;
                let cross = check(x.mul_add_mul_round(s, y, r, Ceiling))?;
                let mut radius = check(r.mul_add_round(s, cross, Ceiling))?;
                if let Some(c) = addend {
                    radius = check(radius.add_round(up(c.radius())?, Ceiling))?;
                }
                if cx.status().contains(Status::INEXACT) {
                    let half = Decimal::from_parts(false, 5u8.into(), center.exponent() - 1)?;
                    radius = check(radius.add_round(up(&half)?, Ceiling))?;
                }
                radius.to_decimal()
            }};
        }
        let radius = match self {
            Self::Bid64 => radius!(Bid64),
            Self::Bid128 => radius!(Bid128),
            Self::Bid256 => radius!(Bid256),
        };
        B::new(center, radius)
    }
}

fn measure(
    case: &str,
    op: Op,
    path: &str,
    inputs: &[B; 3],
    cx: Context,
    run: impl Fn(&[B; 3], &mut Context) -> Result<B>,
) -> Result<()> {
    let result = run(inputs, &mut { cx })?;
    op.check(inputs, &result)?;
    let width = result.radius() * &Decimal::from(2);
    let count = if cx.precision() <= 100 { 100 } else { 10 };
    let mut samples = [(0u128, 0usize, 0usize); 9];
    for sample in &mut samples {
        let before = counter::calls();
        let live = counter::LIVE.load(Relaxed);
        counter::PEAK.store(live, Relaxed);
        let start = Instant::now();
        for _ in 0..count {
            let _ = black_box(run(black_box(inputs), &mut { cx })?);
        }
        *sample = (
            start.elapsed().as_nanos() / count as u128,
            (counter::calls() - before) / count,
            counter::PEAK.load(Relaxed) - live,
        );
    }
    samples.sort_unstable();
    let (median, calls, peak) = samples[4];
    println!(
        "{case},{},{op:?},{path},{width},{calls},{peak},{},{median},{}",
        cx.precision(),
        samples[0].0,
        samples[8].0
    );
    Ok(())
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    match std::env::args().nth(1).as_deref() {
        Some("--chains") => return chains::report(false),
        Some("--mag-input") => return chains::report(true),
        Some("--roots") => return roots::report(),
        _ => {}
    }
    let ball = |x, r| B::new(x, r);
    let ops = [
        Op::Add,
        Op::Sub,
        Op::Mul,
        Op::Fma,
        Op::Square,
        Op::Recip,
        Op::Div,
        Op::Sqrt,
    ];
    println!("case,precision,op,path,width,calls,peak_bytes,min_ns,median_ns,max_ns");
    for p in [16, 34, 70, 100, 1000] {
        let cx = Context::new(p)?;
        // Match the number of input digits to the working precision.
        let digits = |d: &str| format!("1.{}", d.repeat(p - 1)).parse::<Decimal>();
        let x = digits("7")?;
        let y = digits("3")?;
        let r: Decimal = format!("0.00{}", "1".repeat(p)).parse()?;
        let s: Decimal = format!("0.00{}", "2".repeat(p)).parse()?;
        let dense = [
            ball(x.clone(), r)?,
            ball(y.clone(), s)?,
            ball(-(&x * &y), Decimal::ZERO)?,
        ];
        let narrow = [
            ball(Decimal::new(1, -60), Decimal::new(1, 60))?,
            ball(Decimal::new(3, 0), Decimal::new(1, 70))?,
            ball(Decimal::new(-3, -60), Decimal::ZERO)?,
        ];
        let signed = [
            ball(-x, Decimal::new(1, 30))?,
            ball(y, Decimal::new(1, 40))?,
            ball(digits("9")?, Decimal::new(9, 31))?,
        ];
        for (case, inputs, operations) in [
            ("dense", &dense, ops.as_slice()),
            ("narrow", &narrow, ops.as_slice()),
            ("signed", &signed, &[Op::Fma]),
        ] {
            for &op in operations {
                measure(case, op, "endpoints", inputs, cx, |x, c| op.endpoints(x, c))?;
                measure(case, op, "direct", inputs, cx, |x, c| op.direct(x, c))?;
                if matches!(op, Op::Mul | Op::Fma) {
                    for width in Width::ALL {
                        measure(case, op, width.name(), inputs, cx, |[a, b, c], cx| {
                            width.product(a, b, matches!(op, Op::Fma).then_some(c), cx, false)
                        })?;
                    }
                }
                if matches!(op, Op::Mul) {
                    chains::one_product(case, inputs, cx)?;
                }
            }
        }
    }
    Ok(())
}
