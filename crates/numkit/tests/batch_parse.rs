//! The batch scanner has exactly the scalar syntax, rounding and flags.
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Rounding,
    Scaled96, Scaled128, Scaled256, Status, batch::BatchError,
};

#[test]
fn exact_and_failure_boundaries() {
    type T = Fixed64<2>;
    let mut values = [T::ZERO; 3];
    T::batch_parse_exact(&["12.340", "-5e-2", "0"], &mut values).unwrap();
    assert_eq!(values.map(T::raw), [1234, -5, 0]);
    let mut out = values;
    assert_eq!(
        T::batch_parse_exact(&["bad"], &mut out),
        Err(BatchError::Length)
    );
    assert_eq!(out, values);
    for (s, error) in [
        ("", ConversionError::Invalid),
        ("💸", ConversionError::Invalid),
        ("0.001", ConversionError::Inexact),
        ("1e30", ConversionError::Range),
        ("Infinity", ConversionError::NonFinite),
    ] {
        let mut dst = values;
        assert_eq!(
            T::batch_parse_exact(&["1", s, "?"], &mut dst),
            Err(BatchError::Row { index: 1, error })
        );
        assert_eq!(dst, [T::from_raw(100), values[1], values[2]]);
    }
    for s in ["-0.00", "1.000"] {
        assert_eq!(
            T::batch_parse_quantum(&[s, "1", "2"], &mut out),
            Err(BatchError::Row {
                index: 0,
                error: ConversionError::Inexact
            })
        );
        assert_eq!(out, values);
    }
    T::batch_parse_exact(&[], &mut []).unwrap();
}

#[test]
fn fixed_parser_equivalence() {
    macro_rules! check {
        ($t:ty) => {{
            type T = $t;
            let input = ["-1.255", "0.005", "12.345", "7e-3", "9.0"];
            let mut out = [T::ZERO; 5];
            for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
                T::batch_parse_round(&input, &mut out, mode).unwrap();
                assert_eq!(out, input.map(|s| T::parse_round(s, mode).unwrap()));
            }
        }};
    }
    check!(Fixed32<2>);
    check!(Fixed64<2>);
    check!(Fixed96<2>);
    check!(Fixed128<2>);
    check!(Fixed256<2>);
    check!(Numeric<6,2>);
    check!(Scaled96);
    check!(Scaled128);
    check!(Scaled256);
    check!(Compact64);
    check!(DotNetDecimal);
}

#[test]
fn ieee_syntax_status_and_payloads() {
    macro_rules! check {
        ($t:ty) => {{
            type T = $t;
            let fields = [
                "-0.00",
                "1.000000000000000000000000000000000000000000000000000000000000000000000000003",
                "1e9999999",
                "-Infinity",
                "NaN456",
                "sNaN2",
            ];
            let mut out = [(T::ZERO, Status::EMPTY); 6];
            T::batch_parse_round(&fields, &mut out, Rounding::Ceiling).unwrap();
            for (field, (x, flags)) in fields.into_iter().zip(out) {
                let (expected, status) = T::parse_round(field, Rounding::Ceiling).unwrap();
                assert_eq!(x.to_bits(), expected.to_bits());
                assert_eq!(flags, status);
            }
            let mut dst = [T::ZERO; 2];
            T::batch_parse_quantum(&["1.00", "-0.00"], &mut dst).unwrap();
            assert_eq!(
                dst[1].to_bits(),
                T::parse_quantum("-0.00").unwrap().to_bits()
            );
            let mut pairs = [(T::ONE, Status::EMPTY); 2];
            assert_eq!(
                T::batch_parse_round(&["2", "2e+"], &mut pairs, Rounding::Down),
                Err(BatchError::Row {
                    index: 1,
                    error: ConversionError::Invalid
                })
            );
            assert_eq!(pairs[1], (T::ONE, Status::EMPTY));
        }};
    }
    check!(Bid32);
    check!(Bid64);
    check!(Bid96);
    check!(Bid128);
    check!(Bid256);
    check!(Dpd32);
    check!(Dpd64);
    check!(Dpd96);
    check!(Dpd128);
    check!(Dpd256);
}

/// Mix vector-width fields with signs, short rows, exponents, overflow,
/// and non-ASCII digits. Compare each committed row with const parsing.
#[test]
fn vector_width_and_fallbacks() {
    let good = [
        "+1234567890123456",
        "-00000000000000.00",
        "1000000000000000.5",
        "314159265358979.3238462643383279",
        "-.0123456789012345678901234567890",
        "99999999999999999999999999999999",
        "-1234567890123456.5000e-000000009",
        "+1234.e+000000001",
        "1",
        "1234567890123456789e123456789",
        "0000000000000000000000000000000001",
        "1234567890123456e-123456789",
        "-9999999999999999999999.999999999",
    ];
    for field in [
        "0000000000000001.",
        "00000000000000..00",
        "0000000000000000\0",
        "１２３４５６７８９",
        "1234567890123456E-",
        "1234567890123456.5000e-00000000x",
        "1234567890123456.5000e-0000000é",
        "123456789012345x1234567890123456",
    ] {
        for i in 0..=good.len() {
            let mut input = good.to_vec();
            input.insert(i, field);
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
                let mut actual = vec![(Bid64::ONE, Status::EMPTY); input.len()];
                let mut expected = actual.clone();
                let result = Bid64::batch_parse_round(&input, &mut actual, mode);
                let want = input.iter().zip(&mut expected).enumerate().try_for_each(
                    |(index, (text, out))| {
                        *out =
                            Bid64::const_parse_round(text, mode).map_err(|_| BatchError::Row {
                                index,
                                error: ConversionError::Invalid,
                            })?;
                        Ok(())
                    },
                );
                assert_eq!(result, want, "{field:?} at {i} in {mode:?}");
                for ((x, sx), (y, sy)) in actual.into_iter().zip(expected) {
                    assert_eq!(
                        (x.to_bits(), sx),
                        (y.to_bits(), sy),
                        "{field:?} at {i} in {mode:?}"
                    );
                }
            }
        }
    }
}
