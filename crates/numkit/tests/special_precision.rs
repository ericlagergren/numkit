//! Independent Arb and Acb enclosures beyond the former precision and order cutoffs.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding};

type Test = Result<(), Box<dyn std::error::Error>>;

fn evaluate(c: &mut Context, case: &str) -> Result<Decimal, String> {
    let h = Decimal::new(5, 1);
    let one = Decimal::ONE;
    Ok(match case {
        "K" => c.elliptic_k(&h),
        "E" => c.elliptic_e(&h),
        "Pi" => c.elliptic_pi(&h, &h),
        "F" => c.elliptic_f(&h, &h),
        "Einc" => c.elliptic_e_inc(&h, &h),
        "Piinc" => c.elliptic_pi_inc(&h, &h, &h),
        "sn" => c.jacobi_sn(&one, &h),
        "cn" => c.jacobi_cn(&one, &h),
        "dn" => c.jacobi_dn(&one, &h),
        "wp" => c.weierstrass_p(&one, &Decimal::from(3), &one),
        "Li65/1" => c.polylog(65, &one),
        "Li128/-1" => c.polylog(128, &-one),
        "Li67/0.875" => c.polylog(67, &Decimal::new(875, 3)),
        "Li3/-2" => c.polylog(3, &Decimal::from(-2)),
        "Li4/-2" => c.polylog(4, &Decimal::from(-2)),
        _ => return Err(format!("unknown case {case}")),
    })
}

#[test]
fn independent_enclosures() -> Test {
    let mut count = 0;
    for line in include_str!("special_precision.txt").lines() {
        let [case, digits, lo, hi]: [&str; 4] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "invalid row")?;
        let (lo, hi): (Decimal, Decimal) = (lo.parse()?, hi.parse()?);
        for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
            let mut c = Context::new(digits.parse()?)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&lo);
            let flags = oracle.clear_status();
            assert!(expected.total_cmp(&oracle.round(&hi)).is_eq(), "{case}");
            assert_eq!(flags, oracle.status());
            let got = evaluate(&mut c, case)?;
            assert!(
                got.total_cmp(&expected).is_eq(),
                "{case} {mode:?} {got} != {expected}"
            );
            assert_eq!(c.status(), flags, "{case} {mode:?}");
        }
        count += 1;
    }
    assert_eq!(count, 15);
    Ok(())
}

#[cfg(not(debug_assertions))]
#[test]
#[ignore = "run optimized on native hosts"]
fn native_benchmark() -> Test {
    use std::{hint::black_box, time::Instant};

    use numkit::Status;

    for (case, p) in [
        ("K", 34),
        ("K", 520),
        ("sn", 140),
        ("wp", 140),
        ("F", 140),
        ("Li65/1", 150),
        ("Li3/-2", 150),
    ] {
        let mut c = Context::new(p)?;
        let mut times = [0; 5];
        for elapsed in &mut times {
            let start = Instant::now();
            let value = black_box(evaluate(&mut c, black_box(case))?);
            *elapsed = start.elapsed().as_nanos();
            assert!(value.is_finite());
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        times.sort_unstable();
        println!("{},{case},{p},{} ns", std::env::consts::ARCH, times[2]);
    }
    Ok(())
}

#[test]
fn sparse_inputs_too_small_for_the_default_grid() -> Test {
    let tiny: Decimal = "1e-1000000000010000000".parse()?;
    for mode in [Rounding::Ceiling, Rounding::Floor, Rounding::HalfEven] {
        for x in [tiny.clone(), -&tiny] {
            let mut c = Context::new(32)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&x);
            assert_eq!(c.polylog(3, &x), expected);
            assert_eq!(c.clear_status(), oracle.status());
            assert_eq!(c.elliptic_f(&x, &Decimal::ONE), expected);
            assert_eq!(c.clear_status(), oracle.status());
        }
    }
    Ok(())
}
