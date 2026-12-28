//! Stable two-input logarithms on decimal words.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn mpfr_signs_quanta_and_flags() -> Test {
    let mut count = 0;
    for line in include_str!("word_logaddexp.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let x = fields.next().ok_or("x")?;
        let y = fields.next().ok_or("y")?;
        for mode in MODES {
            let (want, mask) = fields
                .next()
                .ok_or("result")?
                .split_once(':')
                .ok_or("status")?;
            let rounded = Status::INEXACT | Status::ROUNDED;
            let tiny = rounded | Status::SUBNORMAL | Status::UNDERFLOW;
            let flags = match mask {
                "288" => rounded,
                "1824" => tiny,
                "1825" => tiny | Status::CLAMPED,
                _ => return Err("unexpected fixture status".into()),
            };
            macro_rules! check {
                ($a:ty,$b:ty) => {{
                    let xy = x.parse::<$a>()?.logaddexp_round(y.parse()?, mode);
                    let yx = y.parse::<$b>()?.logaddexp_round(x.parse()?, mode);
                    for pair in [(xy.0.to_string(), xy.1), (yx.0.to_string(), yx.1)] {
                        assert_eq!(pair, (want.to_string(), flags), "p={p}, {x}, {y}, {mode:?}");
                        count += 1;
                    }
                }};
            }
            match p {
                7 => check!(Bid32, Dpd32),
                16 => check!(Bid64, Dpd64),
                25 => check!(Bid96, Dpd96),
                34 => check!(Bid128, Dpd128),
                70 => check!(Bid256, Dpd256),
                _ => return Err("unexpected width".into()),
            }
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 2700);
    Ok(())
}

#[test]
fn exact_infinite_limits_and_diagnostics() -> Test {
    const LN_TWO: Bid32 = Bid32::ZERO.logaddexp(Bid32::ZERO);
    assert_eq!(LN_TWO, "0.6931472".parse()?);
    const NEG: Dpd256 = Dpd256::NEG_INFINITY;
    const VALUE: Dpd256 = NEG.logaddexp(Dpd256::ONE);
    assert_eq!(VALUE, Dpd256::ONE);
    let zero = "-0E+1000".parse::<Dpd256>()?;
    let q = "NaN7".parse::<Dpd256>()?;
    let s = "-sNaN4".parse::<Dpd256>()?;
    let high = Dpd256::INFINITY;
    for mode in MODES {
        for (x, y, want, flags) in [
            (NEG, NEG, "-Infinity", Status::EMPTY),
            (high, NEG, "Infinity", Status::EMPTY),
            (NEG, zero, "-0E+1000", Status::EMPTY),
            (Dpd256::MAX, high, "Infinity", Status::EMPTY),
            (q, high, "NaN7", Status::EMPTY),
            (q, s, "-NaN4", Status::INVALID_OPERATION),
        ] {
            let (z, status) = x.logaddexp_round(y, mode);
            assert_eq!(z.to_string(), want);
            assert_eq!(status, flags);
        }
        let least = Dpd256::MIN_POSITIVE_SUBNORMAL;
        assert_eq!(least.logaddexp_round(NEG, mode), (least, Status::SUBNORMAL));
    }
    Ok(())
}

#[test]
fn enormous_gaps_keep_the_side_of_zero() -> Test {
    let tiny = Bid256::MIN_POSITIVE_SUBNORMAL;
    let high = Bid256::MAX;
    let underflow = Status::INEXACT | Status::ROUNDED | Status::SUBNORMAL | Status::UNDERFLOW;
    for mode in MODES {
        for (a, to_zero, negative) in [
            (
                -Bid256::ZERO,
                !matches!(
                    mode,
                    Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
                ),
                false,
            ),
            (
                -tiny,
                matches!(mode, Rounding::Down | Rounding::Ceiling),
                true,
            ),
        ] {
            let (z, flags) = a.logaddexp_round(-high, mode);
            assert_eq!(z.is_sign_negative(), negative);
            if to_zero {
                assert!(z.is_zero());
                assert_eq!(flags, underflow | Status::CLAMPED);
            } else {
                assert_eq!(z.abs(), tiny);
                assert_eq!(flags, underflow);
            }
        }
        let (z, flags) = high.logaddexp_round(high, mode);
        let rounded = Status::INEXACT | Status::ROUNDED;
        if matches!(mode, Rounding::Up | Rounding::Ceiling) {
            assert_eq!((z, flags), (Bid256::INFINITY, rounded | Status::OVERFLOW));
        } else {
            assert_eq!((z, flags), (high, rounded));
        }
    }
    Ok(())
}

#[test]
fn unresolved_cancellation_keeps_attempt_flags_private() -> Test {
    // C = ceil(ln(2) * 10^70) / 10^70, h near sqrt(2(C-ln(2))).
    // For x,y = -C ± h, MPFR encloses the result in (7.75,7.76)*10^-108.
    let c = "0.6931471805599453094172321214581765680755001343602552541206800094933937"
        .parse::<Bid256>()?;
    let h = "1.24924221257844258512995068483858586E-35".parse()?;
    let (x, y) = ((-c).const_add(h), (-c).const_sub(h));
    for mode in MODES {
        let (z, flags) = x.logaddexp_round(y, mode);
        assert!(z.is_nan() && !z.is_signaling());
        assert_eq!(flags, Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
