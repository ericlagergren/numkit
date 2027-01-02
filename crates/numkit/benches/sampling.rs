//! Same seeded draws across revisions, including a former Range case.
use std::{hint::black_box, time::Instant};

use numkit::{ConversionError, Decimal as D, sampling::Pcg32};

fn measure<T>(
    name: &str,
    p: usize,
    draws: usize,
    mut draw: impl FnMut(&mut Pcg32) -> Result<T, ConversionError>,
) -> Result<(), ConversionError> {
    let seed = Pcg32::new(42, 54)?;
    let mut times = [0; 9];
    let mut successes = 0;
    for elapsed in &mut times {
        let mut rng = seed.clone();
        successes = 0;
        let start = Instant::now();
        for _ in 0..draws {
            match black_box(draw(black_box(&mut rng))) {
                Ok(_) => successes += 1,
                Err(ConversionError::Range) if name == "deep" => (),
                Err(error) => return Err(error),
            }
        }
        *elapsed = start.elapsed().as_nanos();
    }
    times.sort_unstable();
    println!(
        "{name},{p},{successes},{draws},{}",
        times[4] / draws as u128
    );
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mean = [D::from(2), D::ZERO, D::new(-75, 2)];
    let lower = [1, 0, 0, -1, 2, 0, 3, -2, 1].map(D::from);
    println!("case,precision,successes,draws,median_ns_per_draw");
    for p in [16, 34, 96] {
        measure("scalar", p, 12, |g| g.normal(&mean[2], &lower[4], p))?;
        measure("vector3", p, 4, |g| g.multivariate_normal(&mean, &lower, p))?;
    }
    // Reset each trial so the mean cancels the same first score.
    let location = "0.04622196003962136293602437474644994790473867649300649745871069209315637987002867205515810640360258642492619937351596297144".parse()?;
    measure("cancel", 96, 1, |g| g.normal(&location, &D::ONE, 96))?;
    let scale = "989129643436504390883483162648433177290689491893043062441752026546654708038175111583396112786073187955835311365597846".parse()?;
    let offset = "45719510852927033088618843931226360630776686897470698806337903286828934781008630144373941883424140691162336804006551".parse()?;
    measure("deep", 34, 1, |g| g.normal(&offset, &scale, 34))?;
    Ok(())
}
