//! Exact half-turn results respect the destination exponent clamp.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

#[test]
fn exact_half_turns() -> Result<(), Box<dyn std::error::Error>> {
    for (x, sin, cos) in [
        ("-0.00", "-0", "1"),
        ("1.0", "0", "-1"),
        ("-2", "-0", "1"),
        ("-1e100", "-0", "1"),
        ("0.5", "1", "0"),
        ("-0.50", "-1", "0"),
        ("1.5", "-1", "0"),
        ("-1.5", "1", "0"),
    ] {
        let x: Decimal = x.parse()?;
        let mut cx = Context::new(4)?.with_exponents(-1, 1)?;
        assert_eq!(cx.sin_pi(&x).to_string(), sin);
        assert_eq!(cx.cos_pi(&x).to_string(), cos);
        assert_eq!(cx.status(), Status::EMPTY);

        // Etop = 1 − 4 + 1 = −2. Exact zeros and units both need
        // clamping, including when the rounding direction changes.
        cx = cx.with_clamp(true).with_traps(Status::CLAMPED);
        for mode in [Rounding::Floor, Rounding::Ceiling] {
            cx.rounding = mode;
            cx.raise(Status::DIVISION_BY_ZERO);
            assert_eq!(cx.sin_pi(&x).to_string(), format!("{sin}.00"));
            assert_eq!(cx.check(), Err(Status::CLAMPED));
            assert_eq!(
                cx.clear_status(),
                Status::DIVISION_BY_ZERO | Status::CLAMPED
            );
            assert_eq!(cx.cos_pi(&x).to_string(), format!("{cos}.00"));
            assert_eq!(cx.check(), Err(Status::CLAMPED));
            assert_eq!(cx.clear_status(), Status::CLAMPED);
        }
    }
    Ok(())
}
