//! Check the target-side payloads using defmt's host-only mock encoder.
use defmt::{
    Format,
    export::{fetch_bytes, fetch_string_index, make_formatter},
};
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128,
    Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Scaled96, Scaled128, Scaled256,
    Status, UFixed64, UFixed128,
};
use numkit_defmt::{Flags, Raw, Value};

type Test = Result<(), Box<dyn std::error::Error>>;

fn payload(value: impl Format) -> Vec<u8> {
    value.format(make_formatter());
    fetch_bytes()
}

// Every write! has a two-byte interned format tag. The mock assigns these
// sequentially. Static sign and class strings have no additional payload.
fn finite(value: impl Format, negative: bool, groups: &[u32], exponent: i64) {
    let mut next = fetch_string_index();
    let mut expected = Vec::new();
    if negative {
        expected.extend(next.to_le_bytes());
        next += 1;
    }
    for group in groups {
        expected.extend(next.to_le_bytes());
        expected.extend(group.to_le_bytes());
        next += 1;
    }
    expected.extend(next.to_le_bytes());
    expected.extend(exponent.to_le_bytes());
    assert_eq!(payload(value), expected);
}

#[test]
fn signed_decimal_families_preserve_quantum() -> Test {
    macro_rules! check {
        ($($t:ty),+ $(,)?) => {$(
            finite(Value("-12.30".parse::<$t>()?), true, &[1230], -2);
        )+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
        Fixed32<2>, Fixed64<2>, Fixed96<2>, Fixed128<2>, Fixed256<2>, Numeric<9, 2>,
        Scaled96, Scaled128, Scaled256, Compact64, DotNetDecimal,
    );
    finite(Value("-0.000".parse::<Dpd128>()?), true, &[0], -3);
    finite(Value(Bid64::ZERO), false, &[0], 0);
    Ok(())
}

#[test]
fn binary_decimal_groups_and_extreme_exponents() -> Test {
    finite(
        Value(Fixed32::<0>::from_raw(999_999_999)),
        false,
        &[999_999_999],
        0,
    );
    finite(
        Value(Fixed32::<0>::from_raw(1_000_000_000)),
        false,
        &[1, 0],
        0,
    );
    finite(
        Value("1000000000000000001".parse::<Bid128>()?),
        false,
        &[1, 0, 1],
        0,
    );
    // Absolute coefficient is 2^255. The second and third groups both
    // require a leading zero when rendered by the decoder.
    finite(
        Value(Fixed256::<0>::MIN),
        true,
        &[
            57896, 44618658, 97711785, 492504343, 953926634, 992332820, 282019728, 792003956,
            564819968,
        ],
        0,
    );
    finite(
        Value(Fixed32::<{ i16::MIN }>::from_raw(1)),
        false,
        &[1],
        32768,
    );
    finite(
        Value(Dpd256::MIN_POSITIVE_SUBNORMAL),
        false,
        &[1],
        Dpd256::EMIN - Dpd256::DIGITS as i64 + 1,
    );
    Ok(())
}

#[test]
fn every_coefficient_length_through_256_bits() -> Test {
    let digits = "123456789000000000".repeat(5);
    for n in 1..=77 {
        let coefficient = &digits[..n];
        let x = coefficient.parse::<Fixed256<0>>()?;
        let groups = coefficient
            .as_bytes()
            .rchunks(9)
            .rev()
            .map(|block| core::str::from_utf8(block).unwrap().parse::<u32>())
            .collect::<Result<Vec<_>, _>>()?;
        finite(Value(x), false, &groups, 0);
        finite(Value(-x), true, &groups, 0);
    }
    Ok(())
}

#[test]
fn unsigned_full_words_and_negative_scale() {
    let mut expected = fetch_string_index().to_le_bytes().to_vec();
    expected.extend(u64::MAX.to_le_bytes());
    expected.extend((-2i32).to_le_bytes());
    assert_eq!(payload(Value(UFixed64::<2>::MAX)), expected);
    let mut expected = fetch_string_index().to_le_bytes().to_vec();
    expected.extend(u128::MAX.to_le_bytes());
    expected.extend(32768i32.to_le_bytes());
    assert_eq!(payload(Value(UFixed128::<{ i16::MIN }>::MAX)), expected);
}

#[test]
fn specials_and_raw_interchange_bytes() -> Test {
    for x in [Bid64::NAN, Bid64::SNAN, Bid64::INFINITY] {
        assert_eq!(payload(Value(x)).len(), 2);
        assert_eq!(payload(Value(-x)).len(), 4);
    }
    let payload_nan = "-sNaN123".parse::<Dpd64>()?;
    let mut expected = fetch_string_index().to_le_bytes().to_vec();
    expected.extend(8u32.to_le_bytes());
    expected.extend(payload_nan.to_be_bytes());
    assert_eq!(payload(Raw(payload_nan)), expected);
    let bits = [0xff; 32];
    let mut expected = fetch_string_index().to_le_bytes().to_vec();
    expected.extend(32u32.to_le_bytes());
    expected.extend(bits);
    assert_eq!(payload(Raw(Bid256::from_be_bytes(bits))), expected);
    Ok(())
}

#[test]
fn named_conditions_preserve_combinations() {
    assert_eq!(Flags::from(Status::EMPTY), Flags::empty());
    assert_eq!(Flags::from(Status::ALL), Flags::all());
    let combined = Flags::from(Status::INEXACT | Status::ROUNDED | Status::UNDERFLOW);
    assert_eq!(combined, Flags::INEXACT | Flags::ROUNDED | Flags::UNDERFLOW);
    defmt::export::fmt(&combined);
    let bytes = fetch_bytes();
    assert!(bytes.ends_with(&combined.bits().to_le_bytes()));
}
