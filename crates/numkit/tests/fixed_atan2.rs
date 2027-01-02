//! Polar angle projections from exact coefficients and directed MPFR endpoints.

use numkit::{
    Compact64, ConversionError, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256,
    Numeric, Rounding, Scaled96, Scaled128, Scaled256,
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

fn words(m: &str) -> Result<[u64; 4], ConversionError> {
    Ok(m.parse::<Fixed256<0>>()?.raw())
}

fn integer(m: [u64; 4]) -> String {
    Fixed256::<0>::from_raw(m).to_string()
}

#[test]
fn directed_endpoints_and_exact_axes() -> Test {
    let mut count = 0;
    for line in include_str!("fixed_atan2.txt").lines() {
        let mut input = line.split_whitespace();
        let kind = input.next().ok_or("type")?;
        let my = input.next().ok_or("y")?;
        let sy = input.next().ok_or("ys")?.parse::<i32>()?;
        let mx = input.next().ok_or("x")?;
        let sx = input.next().ok_or("xs")?.parse::<i32>()?;
        macro_rules! check {
            ($y:expr, $x:expr, $parts:expr) => {{
                let y = $y;
                let x = $x;
                let parts = $parts;
                for turns in [false, true] {
                    for mode in MODES {
                        let want = input.next().ok_or("missing reference")?;
                        let value = if turns {
                            y.checked_atan2_pi(x, mode)
                        } else {
                            y.checked_atan2(x, mode)
                        };
                        let got = match value {
                            Ok(v) => {
                                let (coefficient, s) = parts(v);
                                format!("{coefficient}:{s}")
                            }
                            Err(ConversionError::Range) => String::from("range"),
                            Err(e) => return Err(e.into()),
                        };
                        assert_eq!(got, want, "{kind} {my} {sy} {mx} {sx} {turns} {mode:?}");
                        count += 1;
                    }
                }
            }};
        }
        macro_rules! fixed {
            ($t:ty) => {
                check!(my.parse::<$t>()?, mx.parse::<$t>()?, |v: $t| (
                    v.to_string(),
                    0
                ))
            };
        }
        match kind {
            "fixed32" => fixed!(Fixed32<0>),
            "fixed64" => fixed!(Fixed64<0>),
            "fixed96" => fixed!(Fixed96<0>),
            "fixed128" => fixed!(Fixed128<0>),
            "fixed256" => fixed!(Fixed256<0>),
            "numeric" => fixed!(Numeric<76,0>),
            "scaled96" => check!(
                Scaled96::new(my.parse()?, sy)?,
                Scaled96::new(mx.parse()?, sx)?,
                |v: Scaled96| (v.coefficient(), v.scale())
            ),
            "scaled128" => check!(
                Scaled128::new(my.parse()?, sy),
                Scaled128::new(mx.parse()?, sx),
                |v: Scaled128| (v.coefficient(), v.scale())
            ),
            "scaled256" => check!(
                Scaled256::new(words(my)?, sy),
                Scaled256::new(words(mx)?, sx),
                |v: Scaled256| (integer(v.coefficient()), v.scale())
            ),
            "compact" => check!(
                Compact64::new(my.parse()?, sy)?,
                Compact64::new(mx.parse()?, sx)?,
                |v: Compact64| (v.coefficient(), v.scale())
            ),
            "dotnet" => {
                let y = my.parse::<i128>()?;
                let x = mx.parse::<i128>()?;
                check!(
                    DotNetDecimal::new(y < 0, y.unsigned_abs(), sy.try_into()?)?,
                    DotNetDecimal::new(x < 0, x.unsigned_abs(), sx.try_into()?)?,
                    |v: DotNetDecimal| {
                        let sign = if v.is_sign_negative() { "-" } else { "" };
                        (format!("{sign}{}", v.coefficient()), v.scale())
                    }
                );
            }
            _ => return Err("unknown format".into()),
        }
        assert!(input.next().is_none());
    }
    assert_eq!(count, 10460);
    Ok(())
}

#[test]
fn both_signed_axes_and_origins() -> Test {
    for mode in MODES {
        for neg in [false, true] {
            for left in [false, true] {
                let y = DotNetDecimal::new(neg, 0, 28)?;
                for m in [0, 1] {
                    let x = DotNetDecimal::new(left, m, 0)?;
                    let z = y.checked_atan2_pi(x, mode)?;
                    assert_eq!(
                        (z.is_sign_negative(), z.coefficient(), z.scale()),
                        (neg, u128::from(left), 0)
                    );
                    let a = y.checked_atan2(x, mode)?;
                    assert_eq!(a.is_sign_negative(), neg);
                    if left {
                        // π × 10^28 has fractional part 0.79502884…
                        let lower = 31_415_926_535_897_932_384_626_433_832;
                        let down = matches!(mode, Rounding::Down | Rounding::ZeroFiveUp)
                            || (neg && mode == Rounding::Ceiling)
                            || (!neg && mode == Rounding::Floor);
                        assert_eq!(
                            (a.coefficient(), a.scale()),
                            (lower + u128::from(!down), 28)
                        );
                    } else {
                        assert_eq!((a.coefficient(), a.scale()), (0, 0));
                    }
                }
                let y = DotNetDecimal::new(neg, 1, 0)?;
                let x = DotNetDecimal::new(left, 0, 28)?;
                let z = y.checked_atan2_pi(x, mode)?;
                assert_eq!(
                    (z.is_sign_negative(), z.coefficient(), z.scale()),
                    (neg, 5, 1)
                );
            }
        }
    }
    Ok(())
}

#[test]
fn one_unit_gap_across_a_midpoint() -> Test {
    let b = format!("1{}1", "0".repeat(75));
    let x = Scaled256::new(words(&b)?, 0);
    // The ratio of significands exceeds 2.5 - 0.5e-76 by less than
    // 1e-152. The cubic term crosses this midpoint only in the first row.
    for sign in ["", "-"] {
        let a = words(&format!("{sign}25{}2", "0".repeat(74)))?;
        for (k, want) in [
            (76, format!("{sign}24{}", "9".repeat(75))),
            (77, format!("{sign}25{}", "0".repeat(75))),
        ] {
            for mode in MODES.iter().take(5) {
                let y = Scaled256::new(a, k);
                let z = y.checked_atan2(x, *mode)?;
                assert_eq!((z.coefficient(), z.scale()), (words(&want)?, k + 76));
            }
        }
    }
    Ok(())
}

#[test]
fn distant_grids_and_signed_ties() -> Test {
    const HALF: i128 = 5 * 10i128.pow(37);
    for mode in MODES {
        for sign in [-1, 1] {
            let tiny = Scaled128::new(sign, i32::MAX);
            let huge = Scaled128::new(1, i32::MIN);
            let up = matches!(mode, Rounding::Up | Rounding::ZeroFiveUp)
                || (mode == Rounding::Ceiling && sign > 0)
                || (mode == Rounding::Floor && sign < 0);
            let down = matches!(mode, Rounding::Down)
                || (mode == Rounding::Floor && sign > 0)
                || (mode == Rounding::Ceiling && sign < 0);
            // Midpoints are approached from below in magnitude.
            let half = tiny.checked_atan2(Scaled128::new(2, 0), mode)?;
            let one = tiny.checked_atan2(Scaled128::new(1, 0), mode)?;
            let below = sign * i128::from(up);
            assert_eq!((half.coefficient(), half.scale()), (below, i32::MAX));
            assert_eq!(
                (one.coefficient(), one.scale()),
                (sign * i128::from(!down), i32::MAX)
            );
            for z in [
                tiny.checked_atan2(huge, mode)?,
                tiny.checked_atan2_pi(huge, mode)?,
            ] {
                assert_eq!((z.coefficient(), z.scale()), (below, i32::MAX));
            }
            let stick = mode == Rounding::ZeroFiveUp;
            let one = tiny.checked_atan2_pi(Scaled128::new(-1, i32::MIN), mode)?;
            assert_eq!(
                (one.coefficient(), one.scale()),
                (sign * (2 * HALF - i128::from(down || stick)), 38)
            );
            let y = Scaled128::new(sign, i32::MIN);
            let left = y.checked_atan2_pi(Scaled128::new(-1, i32::MAX), mode)?;
            let right = y.checked_atan2_pi(Scaled128::new(1, i32::MAX), mode)?;
            assert_eq!(
                (left.coefficient(), left.scale()),
                (sign * (HALF + i128::from(up)), 38)
            );
            assert_eq!(
                (right.coefficient(), right.scale()),
                (sign * (HALF - i128::from(down || stick)), 38)
            );
        }
    }
    Ok(())
}

#[test]
fn const_diagonals_and_overflow() -> Test {
    type Fine = Fixed32<{ i16::MAX }>;
    const LARGE: Result<Fine, ConversionError> =
        Fine::from_raw(1).checked_atan2(Fine::from_raw(1), Rounding::Down);
    assert_eq!(LARGE, Err(ConversionError::Range));
    const TURN: Result<Scaled128, ConversionError> =
        Scaled128::new(-100, 2).checked_atan2_pi(Scaled128::new(-10, 1), Rounding::HalfEven);
    assert_eq!((TURN?.coefficient(), TURN?.scale()), (-75, 2));
    Ok(())
}
