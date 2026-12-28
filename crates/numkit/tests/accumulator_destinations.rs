//! Direct IEEE finalization, including the core-only decimal256 storage path.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, BorrowedDot, BorrowedSum, Dpd32, Dpd64, Dpd96, Dpd128,
    Dpd256, ExactDot, ExactSum, Rounding, Status,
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

macro_rules! destinations {
    ($check:ident) => {
        $check!(Bid32, DECIMAL32);
        $check!(Dpd32, DECIMAL32);
        $check!(Bid64, DECIMAL64);
        $check!(Dpd64, DECIMAL64);
        $check!(Bid96, DECIMAL96);
        $check!(Dpd96, DECIMAL96);
        $check!(Bid128, DECIMAL128);
        $check!(Dpd128, DECIMAL128);
        $check!(Bid256, DECIMAL256);
        $check!(Dpd256, DECIMAL256);
    };
}

// Compare the reduction paths with the destination's direct binary
// arithmetic, including the preferred exponent and every condition.
macro_rules! compare {
    ($sum:ident, $dot:ident, $x:expr, $y:expr) => {{
        let (x, y) = ($x, $y);
        $sum.push(x)?;
        $sum.push(y)?;
        $dot.add_product(x, y)?;
        let (a, b) = (x.const_operand(), y.const_operand());
        macro_rules! check {
            ($d:ty, $ctx:ident) => {
                for mode in MODES {
                    for (got, want) in [
                        ($sum.finish_to::<$d>(mode), <$d>::const_add_from(a, b, mode)),
                        ($dot.finish_to::<$d>(mode), <$d>::const_mul_from(a, b, mode)),
                    ] {
                        assert_eq!(
                            (got.0.to_bits(), got.1),
                            (want.0.to_bits(), want.1),
                            "{x} {y} {mode:?} {got:?} {want:?}"
                        );
                    }
                }
            };
        }
        destinations!(check);
        assert_eq!(($sum.len(), $dot.len()), (2, 1));
    }};
}

#[test]
fn every_owned_interchange_source_and_destination() -> Test {
    macro_rules! source {
        ($s:ty, $ctx:ident) => {{
            let mut sum = ExactSum::<$s>::new();
            let mut dot = ExactDot::<$s>::new();
            compare!(sum, dot, "1.234565".parse::<$s>()?, "-5e-98".parse::<$s>()?);
        }};
    }
    #[cfg(feature = "alloc")]
    destinations!(source);
    #[cfg(not(feature = "alloc"))]
    {
        source!(Bid32, DECIMAL32);
        source!(Dpd32, DECIMAL32);
        source!(Bid64, DECIMAL64);
        source!(Dpd64, DECIMAL64);
        source!(Bid96, DECIMAL96);
        source!(Dpd96, DECIMAL96);
        source!(Bid128, DECIMAL128);
        source!(Dpd128, DECIMAL128);
    }
    Ok(())
}

#[test]
fn both_borrowed_encodings_and_full_product_width() -> Test {
    let mut sums = vec![0; BorrowedSum::<Bid256>::WORDS];
    let mut dots = vec![0; BorrowedDot::<Bid256>::WORDS];
    macro_rules! source {
        ($s:ty) => {{
            let mut sum = BorrowedSum::<$s>::new(&mut sums)?;
            let mut dot = BorrowedDot::<$s>::new(&mut dots)?;
            let x = "9".repeat(70).parse::<$s>()?;
            let y = format!("-8{}1", "2".repeat(68)).parse::<$s>()?;
            compare!(sum, dot, x, y);
            dot.add_product(-x, y)?;
            assert_eq!(
                dot.finish_to::<Dpd32>(Rounding::Floor).0.to_bits(),
                (-Dpd32::ZERO).to_bits()
            );
        }};
    }
    source!(Bid256);
    source!(Dpd256);
    Ok(())
}

#[test]
fn a_distant_digit_decides_both_halfway_results() -> Test {
    let even = Rounding::HalfEven;
    let mut sum = ExactSum::<Bid128>::new();
    let mut dot = ExactDot::<Dpd128>::new();
    sum.push("1.0000000000000005".parse()?)?;
    dot.add_product("0.50000000000000025".parse()?, "2".parse()?)?;
    for got in [sum.finish_to::<Dpd64>(even), dot.finish_to::<Dpd64>(even)] {
        assert_eq!(got.0, Dpd64::ONE);
    }
    sum.push("1e-3000".parse()?)?;
    dot.add_product("1e-1500".parse()?, "1e-1500".parse()?)?;
    for got in [sum.finish_to::<Dpd64>(even), dot.finish_to::<Dpd64>(even)] {
        assert_eq!(
            got,
            (Dpd64::ONE.next_up(), Status::INEXACT | Status::ROUNDED)
        );
    }
    for x in [
        sum.finish_round(even).0.const_operand(),
        dot.finish_round(even).0.const_operand(),
    ] {
        assert_eq!(Dpd64::const_from_rounded(x, even)?, Dpd64::ONE);
    }
    // Even the widest destination can need a sticky bit beyond six bins.
    let mut wide = ExactSum::<Bid128>::new();
    for term in ["1", "5e-70", "1e-3000"] {
        wide.push(term.parse()?)?;
    }
    assert_eq!(wide.finish_to::<Dpd256>(even).0, Dpd256::ONE.next_up());
    Ok(())
}

#[test]
fn overflow_and_underflow_belong_to_the_destination() -> Test {
    let even = Rounding::HalfEven;
    let mut sum = ExactSum::<Dpd32>::new();
    sum.push(Dpd32::MAX)?;
    sum.push(Dpd32::MAX)?;
    assert!(sum.finish_round(even).1.contains(Status::OVERFLOW));
    assert_eq!(
        sum.finish_to::<Bid64>(even),
        ("1.9999998e97".parse()?, Status::EMPTY)
    );
    let mut dot = ExactDot::<Bid32>::new();
    let tiny = Bid32::MIN_POSITIVE_SUBNORMAL;
    dot.add_product(tiny, tiny)?;
    assert!(dot.finish_round(even).1.contains(Status::UNDERFLOW));
    assert_eq!(
        dot.finish_to::<Dpd64>(even),
        ("1e-202".parse()?, Status::EMPTY)
    );
    let mut narrow = ExactSum::<Dpd64>::new();
    narrow.push("1e-101".parse()?)?;
    assert_eq!(narrow.finish_to::<Bid32>(even), (tiny, Status::SUBNORMAL));
    narrow.push("-5e-102".parse()?)?;
    let flags = Status::UNDERFLOW | Status::INEXACT | Status::SUBNORMAL | Status::ROUNDED;
    assert_eq!(narrow.finish_to::<Bid32>(Rounding::Up), (tiny, flags));
    assert_eq!(
        narrow.finish_to::<Bid32>(even),
        (Bid32::ZERO, flags | Status::CLAMPED)
    );
    Ok(())
}

#[test]
fn empty_signed_zeros_and_cancellation_keep_the_preferred_quantum() -> Test {
    let mut sum = ExactSum::<Dpd128>::new();
    let mut dot = ExactDot::<Dpd128>::new();
    let floor = Rounding::Floor;
    for got in [sum.finish_to::<Bid32>(floor), dot.finish_to::<Bid32>(floor)] {
        assert_eq!(
            (got.0.to_bits(), got.1),
            (Bid32::ZERO.to_bits(), Status::EMPTY)
        );
    }
    sum.push("-0.00000".parse()?)?;
    dot.add_product("-0.00".parse()?, "1.000".parse()?)?;
    for mode in MODES {
        for got in [sum.finish_to::<Bid32>(mode), dot.finish_to::<Bid32>(mode)] {
            assert_eq!(
                (got.0.to_string(), got.1),
                ("-0.00000".into(), Status::EMPTY)
            );
        }
    }
    let mut other = ExactSum::<Dpd128>::new();
    for x in [Dpd128::MAX, -Dpd128::MAX] {
        other.push(x)?;
        dot.add_product(x, Dpd128::MAX)?;
    }
    sum.merge(&other)?;
    for mode in MODES {
        let expected = if mode == floor { "-0.00000" } else { "0.00000" };
        for got in [sum.finish_to::<Bid32>(mode), dot.finish_to::<Bid32>(mode)] {
            assert_eq!(got.0.to_string(), expected);
            assert_eq!(got.1, Status::EMPTY);
        }
    }
    sum.push("-0e-3000".parse()?)?;
    let (zero, flags) = sum.finish_to::<Bid32>(floor);
    assert_eq!(zero.to_bits(), "-0e-101".parse::<Bid32>()?.to_bits());
    assert_eq!(flags, Status::CLAMPED);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn exact_decimal_oracle_for_all_destinations_and_modes() -> Test {
    use numkit::{Context, Decimal};

    // Accumulate x + z and x*y + z, then independently round the two
    // exact Decimal results in the destination IEEE context.
    for (x, y, z) in [
        ("1.0000000000000005", "1", "1e-3000"),
        ("1.0000000000000015", "1", "-1e-3000"),
        ("-1.0000000000000005", "1", "-1e-3000"),
        ("1e-101", "1e-50", "-5e-102"),
        ("-1e-398", "0.5", "1e-400"),
        ("1e-6176", "1e-6176", "-2e-6176"),
        ("-1e6144", "1e6144", "1e-6176"),
        ("9.999999999999999e384", "1.000000000000001", "5e368"),
        ("1e-70", "5", "1"),
        ("1.000000000000000000000000000000001", "0.25", "-1.00"),
    ] {
        let (x, y, z) = (
            x.parse::<Dpd128>()?,
            y.parse::<Dpd128>()?,
            z.parse::<Dpd128>()?,
        );
        let mut sum = ExactSum::<Dpd128>::new();
        sum.push(x)?;
        sum.push(z)?;
        let mut dot = ExactDot::<Dpd128>::new();
        dot.add_product(x, y)?;
        dot.add_product(z, Dpd128::ONE)?;
        let (a, b, c) = (Decimal::from(x), Decimal::from(y), Decimal::from(z));
        let total = &a + &c;
        let product = &(&a * &b) + &c;
        macro_rules! check {
            ($d:ty, $ctx:ident) => {
                for mode in MODES {
                    for (actual, exact) in [
                        (sum.finish_to::<$d>(mode), &total),
                        (dot.finish_to::<$d>(mode), &product),
                    ] {
                        let mut cx = Context::$ctx.with_rounding(mode);
                        let expected = cx.round(exact);
                        assert!(
                            Decimal::from(actual.0).total_cmp(&expected).is_eq(),
                            "{x} {y} {z} {mode:?} {actual:?} {expected:e}"
                        );
                        assert_eq!(actual.1, cx.status(), "{x} {y} {z} {mode:?}");
                    }
                }
            };
        }
        destinations!(check);
    }
    Ok(())
}

#[test]
fn same_format_finish_matches_direct_destination() -> Test {
    let mut sum = ExactSum::<Bid128>::new();
    let mut dot = ExactDot::<Bid128>::new();
    for value in [Bid128::ONE, "1e2000".parse()?, "1e-2000".parse()?] {
        sum.push(value)?;
        dot.add_product(value, value)?;
    }
    for mode in MODES {
        for (a, b) in [
            (sum.finish_round(mode), sum.finish_to::<Bid128>(mode)),
            (dot.finish_round(mode), dot.finish_to::<Bid128>(mode)),
        ] {
            assert_eq!(a.0.to_bits(), b.0.to_bits());
            assert_eq!(a.1, b.1);
        }
    }
    Ok(())
}
