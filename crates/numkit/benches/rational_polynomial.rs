//! End-to-end dense multiplication, including denominator clearing and reduction.
use core::hint::black_box;
use std::time::Instant;

use numkit::{ConversionError, Rational as R, RationalPolynomial as P};

fn schoolbook(a: &P, b: &P) -> P {
    let mut out = vec![R::ZERO; a.coefficients().len() + b.coefficients().len() - 1];
    for (i, x) in a.coefficients().iter().enumerate() {
        for (slot, y) in out.iter_mut().skip(i).zip(b.coefficients()) {
            *slot += x * y;
        }
    }
    P::new(out)
}

fn median_us(mut op: impl FnMut() -> P) -> f64 {
    let mut samples = [0.0; 7];
    for time in &mut samples {
        let start = Instant::now();
        let _ = black_box(op());
        *time = start.elapsed().as_secs_f64() * 1e6;
    }
    samples.sort_by(f64::total_cmp);
    samples[3]
}

fn main() -> Result<(), ConversionError> {
    println!("coefficients,terms,schoolbook_us,operator_us");
    for (name, scale) in [
        ("integer", R::ONE),
        ("fraction", R::new(1, 97)?),
        (
            "wide",
            R::from_integer(2).checked_powi(320)? / R::from_integer(97),
        ),
    ] {
        for n in [16i128, 32, 64, 128, 256] {
            let input = |step: i128| {
                P::new(
                    (0..n)
                        .map(|i| {
                            let x = R::from_integer((i * step) % 41 - 20);
                            &scale * x + R::ONE
                        })
                        .collect::<Vec<_>>(),
                )
            };
            let a = input(11);
            let b = input(19);
            assert_eq!(&a * &b, schoolbook(&a, &b));
            let reference = median_us(|| schoolbook(black_box(&a), black_box(&b)));
            let product = median_us(|| black_box(&a) * black_box(&b));
            println!("{name},{n},{reference:.2},{product:.2}");
        }
    }
    Ok(())
}
