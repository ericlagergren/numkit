//! Repeated evaluation of fixed expressions, excluding graph construction.
use std::{hint::black_box, time::Instant};

use numkit::{Context, Decimal};
use numkit_real::DecimalReal as Real;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let root = Real::from(2).sqrt();
    let offset = Real::try_from(Decimal::new(1, -40))?;
    // Rotation preserves the squared length of a unit vector.
    let angle = Real::pi() / Real::from(6);
    let x = angle.clone().sin();
    let y = angle.cos();
    let workloads = [
        ("shared-root", root.clone() * root, 2),
        (
            "independent-roots",
            Real::from(2).sqrt() * Real::from(2).sqrt(),
            2,
        ),
        ("rotation", x.clone() * x + y.clone() * y, 1),
        ("cancellation", (offset.clone() + Real::from(1)) - offset, 1),
    ];
    let mut exact = Context::UNLIMITED;
    println!("expression,places,median_ns_per_enclosure");
    for digits in [6usize, 24, 64] {
        for (name, expression, answer) in &workloads {
            let interval = expression.enclose(digits)?;
            assert!(interval.contains(Decimal::from(*answer)));
            let (lo, hi) = interval.as_bounds();
            assert!(exact.sub(hi, lo) <= Decimal::new(1, digits as i32));
            assert!(exact.clear_status().is_empty());
            let mut samples = [0; 9];
            for elapsed in &mut samples {
                let start = Instant::now();
                for _ in 0..32 {
                    let _ = black_box(black_box(expression).enclose(black_box(digits))?);
                }
                *elapsed = start.elapsed().as_nanos();
            }
            samples.sort_unstable();
            println!("{name},{digits},{:.2}", samples[4] as f64 / 32.);
        }
    }
    Ok(())
}
