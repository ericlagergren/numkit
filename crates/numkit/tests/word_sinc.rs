//! Normalized sinc on BID and DPD words in all ten rounding modes.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, DecimalTrigRound, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    Rounding, Status,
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

fn generic<T: DecimalTrigRound>(x: T, r: Rounding) -> (T, Status) {
    x.sinc_pi_round(r)
}

#[test]
fn directed_mpfr_and_even_symmetry() -> Test {
    let mut count = 0;
    for line in include_str!("word_sinc.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().ok_or("precision")?.parse::<usize>()?;
        let input = fields.next().ok_or("x")?;
        for mode in MODES {
            let want = fields.next().ok_or("result")?;
            macro_rules! check {
                ($a:ty, $b:ty) => {{
                    let x = input.parse::<$a>()?;
                    let y = input.parse::<$b>()?;
                    let (z, flags) = x.sinc_pi_round(mode);
                    let (w, other) = generic(-y, mode);
                    for (got, status) in [(z.to_string(), flags), (w.to_string(), other)] {
                        assert_eq!(got, want, "p={p}, {input}, {mode:?}");
                        assert_eq!(
                            status,
                            Status::INEXACT | Status::ROUNDED,
                            "p={p}, {input}, {mode:?}"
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
                _ => return Err("unexpected width".into()),
            }
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 1900);
    Ok(())
}

#[test]
fn constant_and_exceptional_values() -> Test {
    const HALF: Bid32 = Bid32::ONE.const_div(Bid32::ONE.const_add(Bid32::ONE));
    const VALUE: Bid32 = HALF.sinc_pi();
    assert_eq!(VALUE, "0.6366198".parse()?);

    for mode in MODES {
        for (x, want, flags) in [
            ("-0.000", "1", Status::EMPTY),
            ("0E+100", "1", Status::EMPTY),
            ("-5.0000", "0", Status::EMPTY),
            ("1E+1572864", "0", Status::EMPTY),
            ("-1E+1572864", "0", Status::EMPTY),
            ("Infinity", "NaN", Status::INVALID_OPERATION),
            ("-Infinity", "NaN", Status::INVALID_OPERATION),
            ("-sNaN2", "-NaN2", Status::INVALID_OPERATION),
            ("NaN8", "NaN8", Status::EMPTY),
        ] {
            let (z, s) = x.parse::<Dpd256>()?.sinc_pi_round(mode);
            assert_eq!(z.to_string(), want);
            assert_eq!(s, flags);
        }
    }
    Ok(())
}

#[test]
fn smallest_nonzero_inputs_approach_one_from_below() -> Test {
    macro_rules! check {
        ($t:ty) => {{
            let down = <$t>::ONE.next_down();
            let up = down.next_up();
            let tiny = <$t>::MIN_POSITIVE_SUBNORMAL;
            for mode in MODES {
                let want = match mode {
                    Rounding::Floor | Rounding::Down | Rounding::ZeroFiveUp => down,
                    _ => up,
                };
                for x in [tiny, -tiny] {
                    let (z, status) = x.sinc_pi_round(mode);
                    assert_eq!(z.to_bits(), want.to_bits(), "{x} {mode:?}");
                    assert_eq!(status, Status::INEXACT | Status::ROUNDED);
                }
            }
        }};
    }
    check!(Bid32);
    check!(Dpd32);
    check!(Bid64);
    check!(Dpd64);
    check!(Bid96);
    check!(Dpd96);
    check!(Bid128);
    check!(Dpd128);
    check!(Bid256);
    check!(Dpd256);
    Ok(())
}
