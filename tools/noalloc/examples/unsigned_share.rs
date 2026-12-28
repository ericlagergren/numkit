//! Proportional payouts, comparing identical amounts and full-width inputs.

use std::{hint::black_box, time::Instant};

use numkit::{Rounding::Down, UFixed128, UFixed256};

/// Time only the checked product and division, including its Result.
fn measure<T>(mut payout: impl FnMut() -> T) -> f64 {
    const N: usize = 20_000;
    let start = Instant::now();
    for _ in 0..N {
        let _ = black_box(payout());
    }
    start.elapsed().as_secs_f64() * 1e9 / N as f64
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let reserve = 335178131417124386511423988320291688283_u128;
    let held = 316802883603393709484401759518976204864_u128;
    let total = 339261519820175648072984483609472906820_u128;
    let short = || {
        UFixed128::<18>::from_raw(black_box(reserve)).checked_mul_div_to::<0, 0, 18>(
            UFixed128::from_raw(black_box(held)),
            UFixed128::from_raw(black_box(total)),
            Down,
        )
    };
    let wide = || {
        UFixed256::<18>::from_u128(black_box(reserve)).checked_mul_div_to::<0, 0, 18>(
            UFixed256::from_u128(black_box(held)),
            UFixed256::from_u128(black_box(total)),
            Down,
        )
    };
    assert_eq!(short()?.raw(), 312989809778678840363225409354254324765);
    assert_eq!(wide()?, UFixed256::from_u128(short()?.raw()));

    // 64 decimal places in the reserve, 60 in the share register.
    let pool = UFixed256::<64>::parse_exact(
        "114055207898756452492217420233557589235470934895655955578865720247794432695335e-64",
    )?;
    let owner = UFixed256::<60>::parse_exact(
        "107802435079941377939344587043088442211394355723711365120735010711367123694779e-60",
    )?;
    let supply = UFixed256::<60>::parse_exact(
        "115444712969604246837300272053661844129710174711643642347339211255889390251015e-60",
    )?;
    let full = || {
        black_box(pool).checked_mul_div_to::<60, 60, 64>(black_box(owner), black_box(supply), Down)
    };
    assert_eq!(
        full()?,
        UFixed256::parse_exact(
            "106504913293623126650205033337454479015269248132252451999923756821160097130748e-64"
        )?
    );

    // Warm each path once, then rotate which one runs first.
    let _ = (measure(short), measure(wide), measure(full));
    println!("trial,u128_ns,u256_ns,u256_full_ns");
    for i in 0..21 {
        let (a, b, c) = match i % 3 {
            0 => (measure(short), measure(wide), measure(full)),
            1 => {
                let b = measure(wide);
                let c = measure(full);
                (measure(short), b, c)
            }
            _ => {
                let c = measure(full);
                (measure(short), measure(wide), c)
            }
        };
        println!("{i},{a:.3},{b:.3},{c:.3}");
    }
    Ok(())
}
