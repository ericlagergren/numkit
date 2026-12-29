//! Gamma recurrence, independent MPFR samples and poles.
#[path = "support/fixtures.rs"]
mod fixtures;

use numkit::{Dpd128, Fixed64, d64, d256};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

/// The first 100 digits by mpmath at 400 decimal digits.
#[cfg(feature = "alloc")]
#[test]
fn long_values() -> Result {
    use numkit::{Context, Decimal, Rounding};

    for (arg, answer) in [
        (
            "0.3",
            "2.991568987687590628312516515904917791112806024921715112744119650956388767876320217990259952557650565",
        ),
        (
            "7.5",
            "1.871254305797788346476077053603950424041772232446084254462288403763852862837571358047687164049712761e+3",
        ),
        (
            "-3.7",
            "2.516439959024226435101081346813130602125491899396636226768045062673083813120953069027228869674422797e-1",
        ),
        (
            "123.456",
            "8.853149329319084138365117106579971867680727444164913818966428832924959566383644026990104599469217379e+203",
        ),
    ] {
        let (x, want): (Decimal, Decimal) = (arg.parse()?, answer.parse()?);
        for p in [16, 34, 71, 98] {
            for mode in [Rounding::HalfEven, Rounding::Down, Rounding::Up] {
                let mut c = Context::new(p)?.with_rounding(mode);
                assert_eq!(c.gamma(&x), c.round(&want), "gamma({arg}) {p} {mode:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn reference_values() -> Result {
    for line in fixtures::rows(include_str!("gamma.txt"), 20, 0x452bfded7e420817) {
        let (s, t) = line.split_once(' ').ok_or("row")?;
        macro_rules! check {
            ($t:ty) => {{
                let x = s.parse::<$t>()?;
                assert_eq!(x.try_gamma()?, t.parse::<$t>()?, "gamma({s})");
            }};
        }
        check!(d64);
        check!(Dpd128);
        check!(d256);
        #[cfg(feature = "alloc")]
        {
            use numkit::{Context, Decimal};
            let x = s.parse::<Decimal>()?;
            for p in [7, 34, 100] {
                let mut cx = Context::new(p)?;
                assert_eq!(cx.gamma(&x), cx.round(&t.parse()?), "gamma({s}) at {p}");
            }
        }
    }
    Ok(())
}
#[test]
fn boundaries() -> Result {
    assert_eq!(d64::ZERO.try_gamma()?, d64::INFINITY);
    assert_eq!((-d64::ZERO).try_gamma()?, -d64::INFINITY);
    assert_eq!(d64::INFINITY.try_gamma()?, d64::INFINITY);
    for s in ["-1", "-99", "-1e300", "-Infinity", "sNaN"] {
        assert!(s.parse::<d64>()?.try_gamma()?.is_nan());
    }
    assert_eq!("1e-300".parse::<d64>()?.try_gamma()?, "1e300".parse()?);
    assert_eq!("-1e-300".parse::<d64>()?.try_gamma()?, "-1e300".parse()?);
    assert_eq!("1e100".parse::<d64>()?.try_gamma()?, d64::INFINITY);
    assert!(
        "-1000000000.5"
            .parse::<d64>()?
            .try_gamma()?
            .is_sign_negative()
    );
    assert_eq!(
        Fixed64::<8>::from_raw(50_000_000).try_gamma()?.raw(),
        177_245_385
    );
    assert_eq!(Fixed64::<0>::from_raw(10).try_gamma()?.raw(), 362_880);
    Ok(())
}
#[cfg(feature = "alloc")]
#[test]
fn flags() -> Result {
    use numkit::{Context, Decimal, Status};
    let mut cx = Context::UNLIMITED;
    assert_eq!(
        cx.gamma(&Decimal::from(21)),
        Decimal::from(2_432_902_008_176_640_000u64)
    );
    assert_eq!(cx.status(), Status::EMPTY);
    assert!(cx.gamma(&Decimal::from(-3)).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.gamma(&Decimal::ZERO).is_infinite());
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    assert!(cx.gamma(&Decimal::new(5, 1)).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn exponent_limits_in_stirling_projection() -> Result {
    use numkit::{Context, Decimal, Rounding, Status};

    let inexact = Status::INEXACT | Status::ROUNDED;
    let overflow = inexact | Status::OVERFLOW;
    let underflow = inexact | Status::UNDERFLOW | Status::SUBNORMAL;
    // The logarithms have magnitude greater than 3e19 by Stirling's
    // formula and reflection. The half-integer sines give each sign.
    for (input, floor, ceiling, flags) in [
        ("900000000000000000.5", "9.99e5", "Infinity", overflow),
        ("-900000000000000000.5", "-1e-7", "-0e-7", underflow),
        ("-900000000000000001.5", "0e-7", "1e-7", underflow),
    ] {
        let x: Decimal = input.parse()?;
        for (mode, expected) in [(Rounding::Floor, floor), (Rounding::Ceiling, ceiling)] {
            let mut cx = Context::new(3)?.with_exponents(-5, 5)?.with_rounding(mode);
            let expected: Decimal = expected.parse()?;
            let got = cx.gamma(&x);
            assert!(got.total_cmp(&expected).is_eq(), "{input} {mode:?}: {got}");
            let flags = if expected.is_zero() {
                flags | Status::CLAMPED
            } else {
                flags
            };
            assert_eq!(cx.status(), flags, "{input} {mode:?}");
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn near_integers() -> Result {
    use numkit::{Context, Decimal, Rounding, Status};
    // The reference has 130 digits, enough to show the second term.
    for line in fixtures::rows(include_str!("gamma_near.txt"), 108, 0xf4379addce1b0d27) {
        let (s, t) = line.split_once(' ').ok_or("row")?;
        let (x, y) = (s.parse::<Decimal>()?, t.parse::<Decimal>()?);
        for p in [1, 7, 16, 34, 50] {
            for mode in [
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
            ] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let z = cx.gamma(&x);
                assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
                assert_eq!(z.to_string(), cx.round(&y).to_string(), "{s} {p} {mode:?}");
            }
        }
    }
    Ok(())
}

/// The distance from an integer must not decide the size of the workspace.
#[cfg(feature = "alloc")]
#[test]
fn distances_beyond_the_workspace() -> Result {
    use numkit::{Context, Decimal, Rounding, Status};
    let zeros = "0".repeat(30_000);
    let nines = "9".repeat(30_000);
    for (x, floor, nearest, ceiling) in [
        ("1e-1000", "9.999999e999", "1e1000", "1e1000"),
        ("-1e-1000", "-1.000001e1000", "-1e1000", "-1e1000"),
        ("4e-1000", "2.499999e999", "2.5e999", "2.5e999"),
        (
            "3e-20000",
            "3.333333e19999",
            "3.333333e19999",
            "3.333334e19999",
        ),
        (
            "1e-999999999999999",
            "9.999999e999999999999998",
            "1e999999999999999",
            "1e999999999999999",
        ),
        (&format!("1.{zeros}1"), "0.9999999", "1", "1"),
        (&format!("0.{nines}"), "1", "1", "1.000001"),
        (&format!("2.{zeros}1"), "1", "1", "1.000001"),
        (&format!("4.{nines}"), "23.99999", "24", "24"),
        (
            &format!("-1.{zeros}1"),
            "9.999999e30000",
            "1e30001",
            "1e30001",
        ),
        (
            &format!("-0.{nines}"),
            "-1.000001e30000",
            "-1e30000",
            "-1e30000",
        ),
    ] {
        let label = x.get(..40).unwrap_or(x);
        let x: Decimal = x.parse()?;
        for (mode, z) in [
            (Rounding::Floor, floor),
            (Rounding::HalfEven, nearest),
            (Rounding::Ceiling, ceiling),
        ] {
            let mut cx = Context::new(7)?.with_rounding(mode);
            assert_eq!(cx.gamma(&x), z.parse::<Decimal>()?, "{label} {mode:?}");
            assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    // The leading term follows the exponent limits of the context.
    let mut cx = Context::DECIMAL64;
    assert_eq!(cx.gamma(&"-1e-400".parse::<Decimal>()?), -Decimal::INFINITY);
    assert!(cx.status().contains(Status::OVERFLOW));
    // A long operand that no shortcut covers has a bounded cost as well.
    let long = format!("1.5{zeros}1").parse::<Decimal>()?;
    let mut cx = Context::DEFAULT;
    assert_eq!(cx.gamma(&long), "0.8862269254527580".parse::<Decimal>()?);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn positive_exponent_integer() -> Result {
    use numkit::{Context, Decimal};

    // Both inputs exceed the exact factorial shortcut at this precision.
    let mut cx = Context::DEFAULT;
    let expected = cx.gamma(&Decimal::from(1000));
    let flags = cx.clear_status();
    assert_eq!(cx.gamma(&"1e3".parse::<Decimal>()?), expected);
    assert_eq!(cx.status(), flags);
    Ok(())
}

/// Truncate the positive solution above 2 of Γ(x) = 1.5 at 680 places.
/// With mpmath at 760 digits Γ(x) − 1.5 is about −1.006 × 10⁻⁶⁸⁰.
#[cfg(feature = "alloc")]
#[test]
fn below_halfway_after_a_long_common_prefix() -> Result {
    use numkit::{Context, Decimal, Rounding, Status};

    let x: Decimal = "2.66276634532014729544129874272811879543145515134628183757342612635483126061\
        8343464371814945416130634902557281625264076520743423793392217841611201504693\
        2586116580070884873970381297322465722736738762195406780262188048068662590360\
        7324230345060587899993919300574995215325451738315419843861900216630597278992\
        5523687578186778700740751112986559956906009997750388400288148766924849672506\
        6675303881644783150873837395814075954522884307175500731322952155846406911938\
        7908455032931405516975466096752450604358172819583899066460977784105236714837\
        2151708812250017439061148940724452356131466736649254633510634743571159228113\
        30631549907680624754860787317910417680353944170814623717748552936384488562"
        .parse()?;
    let mut cx = Context::new(1)?.with_rounding(Rounding::HalfEven);
    assert_eq!(cx.gamma(&x), Decimal::ONE);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn shifted_stirling_rounding() -> Result {
    use numkit::{Context, Decimal, Rounding};
    for line in fixtures::rows(include_str!("gamma.txt"), 20, 0x452bfded7e420817) {
        let (arg, value) = line.split_once(' ').ok_or("row")?;
        let x: Decimal = arg.parse()?;
        if arg.starts_with('-') || !arg.contains('.') {
            continue;
        }
        let want: Decimal = value.parse()?;
        for p in [16, 17, 34, 35, 70] {
            for mode in [
                Rounding::HalfEven,
                Rounding::HalfUp,
                Rounding::HalfDown,
                Rounding::HalfCeiling,
                Rounding::HalfFloor,
                Rounding::Down,
                Rounding::Up,
                Rounding::Ceiling,
                Rounding::Floor,
                Rounding::ZeroFiveUp,
            ] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                assert_eq!(cx.gamma(&x), cx.round(&want), "gamma({arg}) p{p} {mode:?}");
            }
        }
    }
    Ok(())
}
