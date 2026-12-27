//! Zoom into the Mandelbrot set past the resolution of `f64`.
use std::env;

use numkit::{Complex, DecimalConvert, Fixed64, d128, dec};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

const ROWS: i64 = 21;
const COLUMNS: i64 = 57;
const LIMIT: u32 = 250;
const SHADES: &[u8] = b" .:-=+*#%";

/// Count the steps of z ← z² + c until |z| exceeds 2, or stop at the limit.
fn decimal(x: d128, y: d128) -> u32 {
    let c = Complex::new(x, dec!(1 as d128) + y);
    let mut z = Complex::new(d128::ZERO, d128::ZERO);
    let mut n = 0;
    while n < LIMIT && z.norm_sqr() <= dec!(4 as d128) {
        z = z * z + c;
        n += 1;
    }
    n
}

fn binary(x: f64, y: f64) -> u32 {
    let (a, b) = (x, 1.0 + y);
    let (mut re, mut im) = (0.0, 0.0);
    let mut n = 0;
    while n < LIMIT && re * re + im * im <= 4.0 {
        (re, im) = (re * re - im * im + a, 2.0 * re * im + b);
        n += 1;
    }
    n
}

/// Sample a grid around the point i. Character cells are about twice as
/// tall as they are wide, so a row spans two steps.
fn grid(mut sample: impl FnMut(i64, i64) -> Result<u32>) -> Result<Vec<u32>> {
    let mut counts = Vec::new();
    for row in 0..ROWS {
        for column in 0..COLUMNS {
            counts.push(sample(column - COLUMNS / 2, 2 * (ROWS / 2 - row))?);
        }
    }
    Ok(counts)
}

fn decimal_grid(step: d128) -> Result<Vec<u32>> {
    let offset =
        |k| -> Result<d128> { Ok(d128::try_from_exact(&Fixed64::<0>::from_raw(k))? * step) };
    grid(|x, y| Ok(decimal(offset(x)?, offset(y)?)))
}

fn binary_grid(step: f64) -> Result<Vec<u32>> {
    grid(|x, y| Ok(binary(x as f64 * step, y as f64 * step)))
}

/// Count the different escape times. One means a blank picture.
fn levels(counts: &[u32]) -> usize {
    let mut counts = counts.to_vec();
    counts.sort_unstable();
    counts.dedup();
    counts.len()
}

fn draw(counts: &[u32]) -> String {
    let mut picture = String::new();
    for row in counts.chunks(COLUMNS as usize) {
        for &n in row {
            let shade = SHADES[n as usize % SHADES.len()];
            picture.push(if n == LIMIT { '@' } else { shade.into() });
        }
        picture.push('\n');
    }
    picture
}

fn main() -> Result<()> {
    let step = env::args().nth(1).unwrap_or_else(|| "5e-20".into());
    let size: d128 = step.parse()?;
    // The grid needs a few digits below the step out of the 34 available.
    if !(dec!(1e-30 as d128)..=dec!(0.05 as d128)).contains(&size) {
        return Err("expected a step from 1e-30 through 0.05".into());
    }
    let zoomed = decimal_grid(size)?;
    let coarse = binary_grid(step.parse()?)?;
    print!("{}", draw(&zoomed));
    println!(
        "step {step}: {} levels in d128, {} in f64",
        levels(&zoomed),
        levels(&coarse)
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{LIMIT, Result, binary_grid, decimal_grid, levels};

    #[test]
    fn spirals_repeat_at_depth() -> Result<()> {
        // From c = i the orbit falls into a cycle of two points, i − 1 and
        // −i, with multiplier 4 + 4i. Eight turns around it magnify the
        // picture by exactly (4 + 4i)⁸ = 2²⁰ without rotating it.
        let outer = decimal_grid("1.048576e-16".parse()?)?;
        let inner = decimal_grid("1e-22".parse()?)?;
        let same = outer.iter().zip(&inner);
        let same = same.filter(|&(&a, &b)| a == LIMIT && b == LIMIT || a + 16 == b);
        assert_eq!(same.count(), outer.len());
        Ok(())
    }

    #[test]
    fn binary_floating_point_runs_out_first() -> Result<()> {
        // Both types draw the same picture at a coarse scale.
        assert_eq!(binary_grid(1e-3)?, decimal_grid("1e-3".parse()?)?);
        // Every orbit then rounds to that of i, which never escapes.
        assert_eq!(binary_grid(5e-20)?, vec![LIMIT; binary_grid(5e-20)?.len()]);
        assert!(levels(&decimal_grid("5e-20".parse()?)?) > 15);
        Ok(())
    }
}
