//! Arithmetic-geometric means checked against directed MPFR enclosures.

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
fn mpfr_values_quanta_and_flags() -> Test {
    let mut count = 0;
    for line in include_str!("word_agm.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let emin = fields.next().ok_or("emin")?.parse::<i64>()?;
        let emax = fields.next().ok_or("emax")?.parse::<i64>()?;
        let left = fields.next().ok_or("x")?;
        let right = fields.next().ok_or("y")?;
        for mode in MODES {
            let (want, mask) = fields
                .next()
                .ok_or("result")?
                .split_once(':')
                .ok_or("status")?;
            let flags = match mask {
                "288" => Status::INEXACT | Status::ROUNDED,
                "1824" => Status::INEXACT | Status::ROUNDED | Status::SUBNORMAL | Status::UNDERFLOW,
                _ => return Err("unexpected fixture status".into()),
            };
            macro_rules! check {
                ($a:ty, $b:ty) => {{
                    assert_eq!((p, emin, emax), (<$a>::DIGITS, <$a>::EMIN, <$a>::EMAX));
                    let xy = left
                        .parse::<$a>()?
                        .arithmetic_geometric_mean_round(right.parse()?, mode);
                    let yx = right
                        .parse::<$b>()?
                        .arithmetic_geometric_mean_round(left.parse()?, mode);
                    for pair in [(xy.0.to_string(), xy.1), (yx.0.to_string(), yx.1)] {
                        assert_eq!(
                            pair,
                            (want.to_string(), flags),
                            "p={p}, {left}, {right}, {mode:?}"
                        );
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
                _ => return Err("unexpected fixture width".into()),
            }
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 1200);
    Ok(())
}

#[test]
fn const_and_special_inputs() -> Test {
    const TWO: Bid32 = Bid32::ONE.const_add(Bid32::ONE);
    const AGM: Bid32 = Bid32::ONE.arithmetic_geometric_mean(TWO);
    assert_eq!(AGM, "1.456791".parse()?);

    let zero = "-0.000".parse::<Dpd256>()?;
    let fine = "1.0000".parse::<Dpd256>()?;
    let tiny = Dpd256::MIN_POSITIVE_SUBNORMAL;
    let q = "NaN3".parse::<Dpd256>()?;
    let s = "-sNaN8".parse::<Dpd256>()?;
    for mode in MODES {
        for (x, y, expected, flags) in [
            (zero, zero, "0", Status::EMPTY),
            (Dpd256::MAX, zero, "0", Status::EMPTY),
            (fine, Dpd256::ONE, "1.0000", Status::EMPTY),
            (Dpd256::ONE, fine, "1.0000", Status::EMPTY),
            (zero, Dpd256::INFINITY, "NaN", Status::INVALID_OPERATION),
            (-Dpd256::ONE, zero, "NaN", Status::INVALID_OPERATION),
            (q, Dpd256::INFINITY, "NaN3", Status::EMPTY),
            (q, s, "-NaN8", Status::INVALID_OPERATION),
        ] {
            let (result, status) = x.arithmetic_geometric_mean_round(y, mode);
            assert_eq!(result.to_string(), expected);
            assert_eq!(status, flags);
        }
        assert_eq!(
            tiny.arithmetic_geometric_mean_round(tiny, mode),
            (tiny, Status::SUBNORMAL)
        );
    }
    Ok(())
}

#[test]
fn adjacent_inputs_are_strictly_below_the_arithmetic_midpoint() -> Test {
    let mut x = Bid256::ONE;
    for _ in 0..10 {
        let y = x.next_up();
        for mode in MODES {
            let want = match mode {
                Rounding::Up | Rounding::Ceiling => y,
                Rounding::ZeroFiveUp if x == Bid256::ONE || x.to_string().ends_with('5') => y,
                _ => x,
            };
            let (z, status) = x.arithmetic_geometric_mean_round(y, mode);
            assert_eq!(z, want, "{x}, {y}, {mode:?}");
            assert_eq!(status, Status::INEXACT | Status::ROUNDED);
        }
        x = y;
    }
    Ok(())
}

#[test]
fn fixed_width_refusal_is_specific_to_the_requested_rounding() -> Test {
    // Directed MPFR gives C - 0.49999999997222... . At this scale
    // 77 significant digits leave just seven fractional places.
    let c = "18000000001E59".parse::<Bid256>()?;
    let k = "6E34".parse()?;
    let (x, y) = (c.const_sub(k), c.const_add(k));
    let (z, status) = x.arithmetic_geometric_mean_round(y, Rounding::HalfEven);
    assert!(z.is_nan() && !z.is_signaling());
    assert_eq!(status, Status::INSUFFICIENT_STORAGE);
    for (mode, want) in [(Rounding::Floor, c.next_down()), (Rounding::Ceiling, c)] {
        assert_eq!(
            x.arithmetic_geometric_mean_round(y, mode),
            (want, Status::INEXACT | Status::ROUNDED)
        );
    }
    Ok(())
}

#[test]
fn matching_projections_do_not_prove_inexactness() -> Test {
    // The limit is just above C - 1. Both sides round to C - 1 but
    // the enclosure still contains that value, so INEXACT is unproved.
    let c = "16000000001E59".parse::<Bid256>()?;
    let k = "8E34".parse()?;
    let (x, y) = (c.const_sub(k), c.const_add(k));
    let (z, status) = x.arithmetic_geometric_mean_round(y, Rounding::HalfEven);
    assert!(z.is_nan());
    assert_eq!(status, Status::INSUFFICIENT_STORAGE);
    Ok(())
}
