//! Cross-check generated results from independent decimal implementations.

use std::{env, fs};

use numkit::{Context, Decimal, Rounding, Status};

#[test]
#[ignore = "requires generated oracle data"]
fn arithmetic() {
    // In the order of tools/oracle.py.
    let modes = [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::Down,
        Rounding::Up,
        Rounding::Floor,
        Rounding::Ceiling,
        Rounding::HalfDown,
        Rounding::ZeroFiveUp,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
    ];
    let mut n = 0;
    let mut errors = 0;
    for line in fs::read_to_string(env::var("ORACLE").unwrap())
        .unwrap()
        .lines()
    {
        let v = line.split_whitespace().collect::<Vec<_>>();
        assert_eq!(v.len(), 9);
        let p = v[1].parse().unwrap();
        let mut c = Context::new(p)
            .unwrap()
            .with_rounding(modes[v[2].parse::<usize>().unwrap()]);
        let (x, y, z): (Decimal, Decimal, Decimal) = (
            v[3].parse().unwrap(),
            v[4].parse().unwrap(),
            v[5].parse().unwrap(),
        );
        let result = match v[0] {
            "add" => c.add(&x, &y),
            "sub" => c.sub(&x, &y),
            "mul" => c.mul(&x, &y),
            "div" => c.div(&x, &y),
            "fma" => c.fma(&x, &y, &z),
            _ => panic!(),
        };
        let flags = c.status();
        let mut expected = Status::EMPTY;
        if v[7].parse::<bool>().unwrap() {
            expected |= Status::ROUNDED;
        }
        if v[8].parse::<bool>().unwrap() {
            expected |= Status::INEXACT;
        }
        if result.to_string() != v[6] || flags != expected {
            errors += 1;
            eprintln!("{line} | {result} {flags:?}")
        }
        n += 1
    }
    eprintln!("{n} cases, {errors} differences");
    assert!(n > 0);
    if let Ok(expected) = env::var("EXPECTED_ARITHMETIC") {
        assert_eq!(n, expected.parse::<usize>().unwrap());
    }
    assert_eq!(errors, 0)
}

#[test]
#[ignore = "requires generated mpmath data"]
fn trig() {
    let mut n = 0;
    let mut errors = 0;
    for line in fs::read_to_string(env::var("TRIG").unwrap())
        .unwrap()
        .lines()
    {
        let v = line.split_whitespace().collect::<Vec<_>>();
        let p = v[1].parse().unwrap();
        let mut c = Context::new(p).unwrap();
        let x: Decimal = v[2].parse().unwrap();
        let z = match v[0] {
            "sin" => c.sin(&x),
            "cos" => c.cos(&x),
            "tan" => c.tan(&x),
            "atan" => c.atan(&x),
            "asin" => c.asin(&x),
            "acos" => c.acos(&x),
            _ => panic!(),
        };
        if z != v[3].parse::<Decimal>().unwrap() {
            errors += 1;
            eprintln!("{line} | {z}")
        }
        n += 1
    }
    eprintln!("{n} cases, {errors} differences");
    assert_eq!(n, 1520);
    assert_eq!(errors, 0)
}

#[test]
#[ignore = "requires GCC BID data"]
fn bid() {
    use numkit::{Bid32, Bid64, Bid128, Dpd32, Dpd64, Dpd128};
    let mut n = 0;
    let mut errors = 0;
    for line in fs::read_to_string(env::var("BID").unwrap())
        .unwrap()
        .lines()
    {
        let mut fields = line.split_whitespace();
        let width = fields.next().unwrap();
        let nums = fields
            .map(|s| u128::from_str_radix(s, 16).unwrap())
            .collect::<Vec<_>>();
        macro_rules! check {
            ($t:ty, $read:ident, $write:ident) => {{
                let x = <$t>::$read(nums[0] as _);
                let y = <$t>::$read(nums[1] as _);
                for (i, v) in [x + y, x - y, x * y, x / y].into_iter().enumerate() {
                    let want = nums[i + 2];
                    if u128::from(v.$write()) != want {
                        errors += 1;
                        if errors < 30 {
                            eprintln!("{width} {x} {i} {y} => {v} vs BID {want:x} {line}")
                        }
                    }
                    n += 1
                }
            }};
        }
        match width {
            "32" => {
                check!(Bid32, from_bits, to_bits);
                check!(Dpd32, from_bid_bits, to_bid_bits);
            }
            "64" => {
                check!(Bid64, from_bits, to_bits);
                check!(Dpd64, from_bid_bits, to_bid_bits);
            }
            "128" => {
                check!(Bid128, from_bits, to_bits);
                check!(Dpd128, from_bid_bits, to_bid_bits);
            }
            _ => panic!(),
        }
    }
    eprintln!("{n} cases, {errors} differences");
    assert_eq!(n, 72_000);
    assert_eq!(errors, 0)
}

#[test]
#[ignore = "requires Python Fraction data"]
fn fixed() {
    use numkit::{ConversionError, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256};
    let mut n = 0;
    for line in fs::read_to_string(env::var("FIXED").unwrap())
        .unwrap()
        .lines()
    {
        let v = line.split_whitespace().collect::<Vec<_>>();
        assert_eq!(v.len(), 9);
        let expected = |s: &str| match s {
            "overflow" => Err(ConversionError::Range),
            "zero_divisor" => Err(ConversionError::DivisionByZero),
            _ => Ok(s.to_owned()),
        };
        macro_rules! check {
            ($ty:ty) => {{
                let a = format!("{}e-{}", v[2], v[1]).parse::<$ty>().unwrap();
                let b = format!("{}e-{}", v[3], v[1]).parse::<$ty>().unwrap();
                for (i, z) in [
                    a.checked_add(b),
                    a.checked_sub(b),
                    a.checked_mul(b, Rounding::HalfEven),
                    a.checked_div(b, Rounding::HalfEven),
                    a.checked_rem(b),
                ]
                .into_iter()
                .enumerate()
                {
                    assert_eq!(
                        z.map(|t| t.raw()),
                        expected(v[i + 4])
                            .map(|s| format!("{s}e-{}", v[1]).parse::<$ty>().unwrap().raw()),
                        "{line} op {i}"
                    );
                    n += 1
                }
            }};
        }

        macro_rules! scale {
            ($t:ident) => {
                match v[1] {
                    "0" => check!($t<0>),
                    "2" => check!($t<2>),
                    "18" => check!($t<18>),
                    "40" => check!($t<40>),
                    _ => panic!(),
                }
            };
        }
        match v[0] {
            "32" => scale!(Fixed32),
            "256" => scale!(Fixed256),
            "64" => scale!(Fixed64),
            "96" => scale!(Fixed96),
            "128" => scale!(Fixed128),
            "net" => {
                let (a, b) = (
                    v[2].parse::<DotNetDecimal>().unwrap(),
                    v[3].parse().unwrap(),
                );
                for (i, z) in [
                    a.checked_add(b),
                    a.checked_sub(b),
                    a.checked_mul(b),
                    a.checked_div(b),
                    a.checked_rem(b),
                ]
                .into_iter()
                .enumerate()
                {
                    let want = expected(v[i + 4]).map(|s| s.parse::<Decimal>().unwrap());
                    assert_eq!(z.map(Decimal::from), want, "{line} op {i}");
                    n += 1
                }
            }
            _ => panic!(),
        }
    }
    assert_eq!(n, 120_000);
}

#[test]
#[ignore = "requires generated mpmath data for representable inputs"]
fn fixed_trig() {
    use numkit::{Dpd32, Dpd64, Dpd128, d32, d64, d128};

    let mut n = 0;
    for line in fs::read_to_string(env::var("FIXED_TRIG").unwrap())
        .unwrap()
        .lines()
    {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        macro_rules! check {
            ($t:ty) => {{
                let x = fields[2].parse::<$t>().unwrap();
                let z = match fields[0] {
                    "sin" => x.try_sin(),
                    "cos" => x.try_cos(),
                    "tan" => x.try_tan(),
                    "atan" => x.try_atan(),
                    "asin" => x.try_asin(),
                    "acos" => x.try_acos(),
                    _ => panic!(),
                };
                assert_eq!(z, Ok(fields[3].parse::<$t>().unwrap()), "{line}");
            }};
        }
        match fields[1] {
            "7" => {
                check!(d32);
                check!(Dpd32);
            }
            "16" => {
                check!(d64);
                check!(Dpd64);
            }
            "34" => {
                check!(d128);
                check!(Dpd128);
            }
            _ => panic!(),
        }
        n += 1;
    }
    assert_eq!(n, 1154);
    eprintln!("{n} fixed-width cases per encoding");
}

#[test]
#[ignore = "requires extended mpmath vectors"]
fn extended_math() {
    use numkit::{
        DotNetDecimal, Dpd32, Dpd64, Dpd128, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256,
        Scaled96, Scaled128, Scaled256, d32, d64, d128,
    };

    let mut n = 0;
    let vectors = fs::read_to_string(env::var("EXTENDED").unwrap()).unwrap();
    for line in vectors.lines() {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        let input = fields[2];
        macro_rules! check {
            ($t:ty) => {{
                let a = input.parse::<$t>().unwrap();
                let z = match fields[0] {
                    "sin_pi" => a.try_sin_pi(),
                    "cos_pi" => a.try_cos_pi(),
                    "hypot3" => {
                        a.try_hypot3(&<$t>::try_from(2).unwrap(), &<$t>::try_from(3).unwrap())
                    }
                    "log" => a.try_log(&<$t>::try_from(3).unwrap()),
                    "compound" => a.try_pow(&"1e60".parse::<$t>().unwrap()),
                    "exp2" => a.try_exp2(),
                    "log2" => a.try_log2(),
                    "cbrt" => a.try_cbrt(),
                    "ln_1p" => a.try_ln_1p(),
                    "exp_m1" => a.try_exp_m1(),
                    "sinh" => a.try_sinh(),
                    "cosh" => a.try_cosh(),
                    "tanh" => a.try_tanh(),
                    "asinh" => a.try_asinh(),
                    "acosh" => a.try_acosh(),
                    "atanh" => a.try_atanh(),
                    _ => panic!("{line}"),
                };
                assert_eq!(
                    z,
                    Ok(fields[3].parse::<$t>().unwrap()),
                    "{} {line}",
                    stringify!($t)
                );
                n += 1;
            }};
        }
        match fields[1] {
            "7" => {
                check!(d32);
                check!(Dpd32);
            }
            "16" => {
                check!(d64);
                check!(Dpd64);
            }
            "34" => {
                check!(d128);
                check!(Dpd128);
            }
            "fixed256" => {
                check!(Fixed256<70>);
                continue;
            }
            "fixed32" => {
                check!(Fixed32<3>);
                continue;
            }
            "scaled96" => {
                check!(Scaled96);
                continue;
            }
            "scaled128" => {
                check!(Scaled128);
                continue;
            }
            "scaled256" => {
                check!(Scaled256);
                continue;
            }
            "fixed64" => {
                check!(Fixed64<6>);
                continue;
            }
            "fixed96" => {
                check!(Fixed96<12>);
                continue;
            }
            "fixed128" => {
                check!(Fixed128<24>);
                continue;
            }
            "dotnet" => {
                check!(DotNetDecimal);
                continue;
            }
            "80" => {}
            _ => panic!("{line}"),
        }
        let x = input.parse::<Decimal>().unwrap();
        let mut ctx = Context::new(fields[1].parse().unwrap()).unwrap();
        let z = match fields[0] {
            "sin_pi" => ctx.sin_pi(&x),
            "cos_pi" => ctx.cos_pi(&x),
            "hypot3" => ctx.hypot3(&x, &Decimal::from(2), &Decimal::from(3)),
            "log" => ctx.log_base(&x, &Decimal::from(3)),
            "exp2" => ctx.exp2(&x),
            "log2" => ctx.log2(&x),
            "cbrt" => ctx.cbrt(&x),
            "ln_1p" => ctx.ln_1p(&x),
            "exp_m1" => ctx.exp_m1(&x),
            "sinh" => ctx.sinh(&x),
            "cosh" => ctx.cosh(&x),
            "tanh" => ctx.tanh(&x),
            "asinh" => ctx.asinh(&x),
            "acosh" => ctx.acosh(&x),
            "atanh" => ctx.atanh(&x),
            _ => panic!("{line}"),
        };
        assert_eq!(z, fields[3].parse::<Decimal>().unwrap(), "Context {line}");
        n += 1;
    }
    assert_eq!(n, 19_913);
    eprintln!("{n} extended math comparisons");
}

#[test]
#[ignore = "requires Fraction vectors from tools/policies.py"]
fn rounding_policies() {
    use std::collections::BTreeSet;

    use numkit::{
        Compact64, ConversionError, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
        Scaled96, Scaled128, Scaled256,
    };

    let data = fs::read_to_string(env::var("POLICIES").unwrap()).unwrap();
    let mut seen = BTreeSet::new();
    let mut comparisons = 0;
    for line in data.lines() {
        let [kind, index, mode, scale, x, y, product, quotient] =
            line.split_whitespace().collect::<Vec<_>>()[..]
        else {
            panic!("{line}")
        };
        let index = index.parse::<usize>().unwrap();
        assert!(index < 128 && seen.insert((kind, index, mode)), "{line}");
        let scale = scale.parse::<i32>().unwrap();
        let rounding = match mode {
            "half_even" => Rounding::HalfEven,
            "half_ceiling" => Rounding::HalfCeiling,
            "half_floor" => Rounding::HalfFloor,
            "half_down" => Rounding::HalfDown,
            "half_up" => Rounding::HalfUp,
            "floor" => Rounding::Floor,
            "ceiling" => Rounding::Ceiling,
            "05up" => Rounding::ZeroFiveUp,
            "up" => Rounding::Up,
            "down" => Rounding::Down,
            _ => panic!("{line}"),
        };
        macro_rules! expected {
            ($ty:ty, $text:expr) => {
                match $text {
                    "overflow" => Err(ConversionError::Range),
                    "zero_divisor" => Err(ConversionError::DivisionByZero),
                    raw => Ok(<$ty>::parse_exact(&format!("{raw}e{}", -scale))
                        .unwrap()
                        .raw()),
                }
            };
        }
        macro_rules! fixed {
            ($ty:ty) => {{
                let a = <$ty>::parse_exact(x).unwrap();
                let b = <$ty>::parse_exact(y).unwrap();
                assert_eq!(
                    a.checked_mul(b, rounding).map(|z| z.raw()),
                    expected!($ty, product),
                    "{line} mul"
                );
                assert_eq!(
                    a.checked_div(b, rounding).map(|z| z.raw()),
                    expected!($ty, quotient),
                    "{line} div"
                );
                comparisons += 2;
            }};
        }
        macro_rules! scaled {
            ($ty:ty) => {{
                let a = <$ty>::parse_quantum(x).unwrap();
                let b = <$ty>::parse_quantum(y).unwrap();
                assert_eq!((a.scale(), b.scale(), scale), (-2, 3, -2));
                let result = a.checked_div_to(b, scale, rounding);
                assert_eq!(
                    result.map(|z| (z.raw(), z.scale())),
                    expected!($ty, quotient).map(|r| (r, scale)),
                    "{line}"
                );
                comparisons += 1;
            }};
        }
        match kind {
            "fixed32" => fixed!(Fixed32<-2>),
            "fixed64" => fixed!(Fixed64<-2>),
            "fixed96" => fixed!(Fixed96<-2>),
            "fixed128" => fixed!(Fixed128<-2>),
            "fixed256" => fixed!(Fixed256<-2>),
            "numeric1" => fixed!(Numeric<1,0>),
            "numeric18" => fixed!(Numeric<18,2>),
            "numeric38" => fixed!(Numeric<38,-3>),
            "numeric76" => fixed!(Numeric<76,40>),
            "scaled56" => scaled!(Compact64),
            "scaled96" => scaled!(Scaled96),
            "scaled128" => scaled!(Scaled128),
            "scaled256" => scaled!(Scaled256),
            _ => panic!("{line}"),
        }
    }
    assert_eq!(seen.len(), 13 * 128 * 10);
    assert_eq!(comparisons, 22 * 128 * 10);
    eprintln!("{comparisons} policy comparisons");
}
