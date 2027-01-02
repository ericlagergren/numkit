//! Common directed MPFR reference format for the Gaussian functions.

use numkit::{Context, Decimal, Rounding, Status};

pub(super) const MODES: [Rounding; 10] = [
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

pub(super) type Test = Result<(), Box<dyn std::error::Error>>;

pub(super) type Function = fn(&mut Context, &Decimal) -> Decimal;

pub(super) fn inexact() -> Status {
    Status::INEXACT | Status::ROUNDED
}

pub(super) fn check(cases: &str, expected_count: usize) -> Test {
    check_modes(cases, expected_count, &MODES)
}

pub(super) fn check_modes(cases: &str, expected_count: usize, modes: &[Rounding]) -> Test {
    let mut count = 0;
    for line in cases.lines() {
        let mut fields = line.split_whitespace();
        let emin = fields
            .next()
            .ok_or("missing Gaussian reference field")?
            .parse()?;
        let emax = fields
            .next()
            .ok_or("missing Gaussian reference field")?
            .parse()?;
        let p = fields
            .next()
            .ok_or("missing Gaussian reference field")?
            .parse()?;
        let op = fields.next().ok_or("missing Gaussian reference field")?;
        let f = match op {
            "erf" => Context::erf_certified,
            "erfc" => Context::erfc_certified,
            "cdf" => Context::normal_cdf_certified,
            "sf" => Context::normal_sf_certified,
            "pdf" => Context::normal_pdf_certified,
            "erf_inv" => Context::erf_inv_certified,
            "erfc_inv" => Context::erfc_inv_certified,
            "normal_inv" => Context::normal_inv_certified,
            _ => return Err(format!("unknown operation {op}").into()),
        };
        let x: Decimal = fields
            .next()
            .ok_or("missing Gaussian reference field")?
            .parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for &mode in modes {
            cx.rounding = mode;
            let (number, bits) = fields
                .next()
                .ok_or("missing Gaussian reference field")?
                .split_once(':')
                .ok_or("missing reference flags")?;
            let mask = bits.parse::<u16>()?;
            let mut expected = Status::EMPTY;
            for (bit, flag) in [
                (0, Status::CLAMPED),
                (5, Status::INEXACT),
                (7, Status::OVERFLOW),
                (8, Status::ROUNDED),
                (9, Status::SUBNORMAL),
                (10, Status::UNDERFLOW),
            ] {
                if mask & (1 << bit) != 0 {
                    expected |= flag;
                }
            }
            let got = f(&mut cx, &x);
            let flags = cx.clear_status();
            assert_eq!(got.to_string(), number, "{op} {x} {mode:?} {flags:?}");
            assert_eq!(flags, expected, "{op} {x} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, expected_count);
    Ok(())
}
