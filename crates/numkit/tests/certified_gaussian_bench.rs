//! Timings for Gaussian refinement on the direct API.
#![cfg(feature = "apd")]

use std::{hint::black_box, time::Instant};

use numkit::{Context, Decimal, Status};

#[test]
#[ignore = "run in release mode for comparative timings"]
fn gaussian_refinement_bench() -> Result<(), Box<dyn std::error::Error>> {
    type Operation = fn(&mut Context, &Decimal) -> Decimal;
    let cases: [(_, Operation, _, _, _); 8] = [
        ("erf", Context::erf_certified, "0.5", 4097, 5),
        ("erfc", Context::erfc_certified, "15", 34, 200),
        ("cdf", Context::normal_cdf_certified, "-0.5", 34, 200),
        ("sf", Context::normal_sf_certified, "20", 34, 200),
        ("pdf", Context::normal_pdf_certified, "0", 4097, 5),
        ("erf_inv", Context::erf_inv_certified, "0.5", 513, 5),
        ("erfc_inv", Context::erfc_inv_certified, "1e-50", 34, 40),
        ("normal_inv", Context::normal_inv_certified, "0.25", 513, 5),
    ];
    println!("architecture,operation,precision,iterations,median_ns_per_call");
    for (name, operation, argument, precision, iterations) in cases {
        let x = argument.parse()?;
        let context = Context::new(precision)?;
        let mut warm = context;
        let expected = operation(&mut warm, &x);
        assert!(expected.is_finite(), "{name} {argument} at {precision}");
        let flags = Status::ROUNDED | Status::INEXACT;
        assert_eq!(warm.status(), flags);

        let mut times = [0; 5];
        for elapsed in &mut times {
            let start = Instant::now();
            for _ in 0..iterations {
                let mut cx = context;
                let result = operation(&mut cx, black_box(&x));
                let _ = black_box(result);
                let _ = black_box(cx.status());
            }
            *elapsed = start.elapsed().as_nanos() / iterations;
        }
        times.sort_unstable();
        println!(
            "{},{name},{precision},{iterations},{}",
            std::env::consts::ARCH,
            times[2]
        );
    }
    Ok(())
}
