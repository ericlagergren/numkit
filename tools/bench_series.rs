//! One certified operation per process. Keep input, formatting and checks
//! outside the timed region. See tools/bench-series.sh for a paired run.
use std::{env, error::Error, time::Instant};

use numkit::{Context, Decimal, Status};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let op = args.next().ok_or("missing operation")?;
    let p: usize = args.next().ok_or("missing precision")?.parse()?;
    let input = args.next().ok_or("missing input")?;
    let x: Decimal = match input.as_str() {
        "dense" => {
            // Deterministic full-precision mantissa.
            let mut s = String::from(if op == "ln" { "1.3" } else { "0.3" });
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
