//! One certified operation per process. Keep input, formatting and checks
//! outside the timed region. See tools/bench-series.sh for a paired run.
use std::{env, error::Error, time::Instant};

use numkit::{Context, Decimal, Rounding, Status};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let op = args.next().ok_or("missing operation")?;
    let p: usize = args.next().ok_or("missing precision")?.parse()?;
    let input = args.next().ok_or("missing input")?;
    let x: Decimal = match input.as_str() {
        "dense" => {
            // Deterministic full-precision mantissa.
            let mut s = String::from(if matches!(op.as_str(), "ln" | "newton") {
                "1.3"
            } else {
                "0.3"
            });
            let mut state = 1u64;
            for _ in 1..p {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                s.push(char::from(b'0' + ((state >> 32) % 10) as u8));
            }
            s.parse()?
        }
        "near" => format!("1.{}1", "0".repeat(p / 2)).parse()?,
        _ => input.parse()?,
    };
    let mut cx = Context::new(p)?;
    let start = Instant::now();
    let (a, b) = match op.as_str() {
        "ln" => (cx.ln_certified(&x), Decimal::ZERO),
        "newton" => (newton(&mut cx, &x, p)?, Decimal::ZERO),
        "atan" => (cx.atan_certified(&x), Decimal::ZERO),
        "sin_cos" => cx.sin_cos_certified(&x),
        "erf" => (cx.erf_certified(&x), Decimal::ZERO),
        _ => return Err("unknown operation".into()),
    };
    let elapsed = start.elapsed();
    assert!(a.is_finite() && b.is_finite());
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    eprintln!("{op},{p},{input},{}", elapsed.as_nanos());
    println!("{a}\n{b}");
    Ok(())
}

/// Benchmark-only inversion for 1 < m < 2. An approximation never
/// certifies its own accuracy. Use a directed exponential, its immediate
/// successor and the residual inequality in docs/math/log-bit-burst.md.
fn newton(cx: &mut Context, m: &Decimal, p: usize) -> Result<Decimal, Box<dyn Error>> {
    assert!(m > &Decimal::ONE && m < &Decimal::from(2));
    let mut y = Context::new(24)?.ln_certified(m);
    let mut w = 40usize;
    let mut target = p.checked_add(24).ok_or("working precision overflow")?;
    loop {
        let mut down = Context::new(w)?.with_rounding(Rounding::Floor);
        let mut up = down.with_rounding(Rounding::Ceiling);
        let exp_lo = down.exp_certified(&y);
        let exp_hi = up.next_plus(&exp_lo);
        let q_hi = up.div(m, &exp_lo);
        let r_hi = up.sub(&q_hi, &Decimal::ONE);
        let upper = up.add(&y, &r_hi);
        if w >= target {
            let q_lo = down.div(m, &exp_hi);
            let inverse = up.div(&Decimal::ONE, &q_lo);
            let correction = down.sub(&Decimal::ONE, &inverse);
            let lower = down.add(&y, &correction);
            let (mut a, mut b) = (*cx, *cx);
            let left = a.plus(&lower);
            let right = b.plus(&upper);
            if left.total_cmp(&right).is_eq()
                && a.status() == b.status()
                && a.status().contains(Status::INEXACT)
            {
                *cx = a;
                return Ok(left);
            }
            target = target.checked_mul(2).ok_or("precision overflow")?;
        }
        y = upper;
        w = target.min(w.checked_mul(2).ok_or("precision overflow")? - 4);
    }
}
