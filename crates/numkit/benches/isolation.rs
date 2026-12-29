//! Measure end-to-end isolation, including preparation and the entire search.
use std::{hint::black_box, time::Instant};

use numkit::{Context, Decimal, Interval, IsolationStop, Polynomial, RationalPolynomial};

#[allow(dead_code, unused_imports)]
#[path = "../examples/wilkinson.rs"]
mod example;

type Result = std::result::Result<(), Box<dyn std::error::Error>>;

fn measure(name: &str, c: &[Decimal], lo: i32, hi: i32, limit: u32) -> Result {
    let domain = Interval::new(lo.into(), hi.into())?;
    let run = || Polynomial::new(black_box(c)).isolate_roots(black_box(domain.clone()), limit);
    let start = Instant::now();
    let cover = run()?;
    let cycles = (2_000_000 / start.elapsed().as_nanos().max(1)).clamp(1, 1000);
    assert!(cover.splits <= limit);
    if matches!(name, "wilkinson" | "squared") {
        for i in 1..=20 {
            assert!(
                cover
                    .simple
                    .iter()
                    .chain(&cover.unresolved)
                    .any(|x| x.contains(i.into()))
            );
        }
    }
    if name == "squared" {
        assert!(cover.simple.is_empty());
    } else if cover.stop == IsolationStop::Complete {
        let count = match name {
            "wilkinson" => 20,
            "perturbed" => 10,
            "quadratic" => 2,
            "positive" => 0,
            _ => return Err("unexpected complete cover".into()),
        };
        assert_eq!(cover.simple.len(), count);
    }
    let mut samples = [0.0; 7];
    for time in &mut samples {
        let start = Instant::now();
        for _ in 0..cycles {
            let _ = black_box(run()?);
        }
        *time = start.elapsed().as_secs_f64() * 1e6 / cycles as f64;
    }
    samples.sort_by(f64::total_cmp);
    println!(
        "{name},{limit},{:?},{},{},{},{:.2}",
        cover.stop,
        cover.splits,
        cover.simple.len(),
        cover.unresolved.len(),
        samples[3]
    );
    Ok(())
}

fn decimals(p: &RationalPolynomial) -> Vec<Decimal> {
    let mut cx = Context::UNLIMITED;
    p.coefficients()
        .iter()
        .map(|a| a.to_decimal(&mut cx))
        .collect()
}

fn main() -> Result {
    println!("case,limit,stop,splits,simple,unresolved,median_us");
    measure("quadratic", &[1, 0, -2].map(Decimal::from), -2, 2, 32)?;
    measure("positive", &[1, 0, 1].map(Decimal::from), -2, 2, 32)?;
    measure("mixed", &[1, -1, -1, 1].map(Decimal::from), -2, 2, 32)?;
    // Bound CI time on revisions that exhaust the entire split budget.
    let limit = if std::env::args().any(|s| s == "--short") {
        64
    } else {
        20_000
    };
    let w = example::wilkinson();
    measure("squared", &decimals(&(&w * &w)), 0, 21, 128)?;
    measure("wilkinson", &decimals(&w), 0, 21, limit)?;
    measure("perturbed", &decimals(&example::perturbed()?), 0, 21, limit)
}
