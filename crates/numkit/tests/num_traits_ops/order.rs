//! IEEE total order through num-traits, including redundant encodings.

use core::{cmp::Ordering, fmt::Debug, ops::Neg};

use num_traits::float::TotalOrder;
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, DecimalInterchange, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
};

/// The only comparison available here is the upstream trait method.
fn ordered<T: TotalOrder + Debug>(values: &[T]) {
    for (i, x) in values.iter().enumerate() {
        for (j, y) in values.iter().enumerate() {
            assert_eq!(x.total_cmp(y), i.cmp(&j), "{x:?} vs {y:?}");
        }
    }
}

/// A redundant encoding must tie with the expected canonical value.
fn redundant<T: DecimalInterchange + TotalOrder + Neg<Output = T>>(raw: T, canonical: T) {
    assert!(!raw.is_canonical());
    assert!(canonical.is_canonical());
    assert!(raw.canonical().to_bits() == canonical.to_bits());
    for (x, y) in [(raw, canonical), (-raw, -canonical)] {
        assert_eq!(TotalOrder::total_cmp(&x, &y), Ordering::Equal);
        assert_eq!(TotalOrder::total_cmp(&y, &x), Ordering::Equal);
    }
}

/// Build raw native words from their big-endian bytes at any width.
fn raw<T: DecimalInterchange>(bytes: &[u8]) -> T {
    let Ok(word) = T::Bytes::try_from(bytes) else {
        panic!("wrong width");
    };
    T::from_be_bytes(word)
}

/// For positive numbers the finer quantum comes first within a cohort.
/// All comparisons reverse on negation, including the order of NaN payloads.
fn interchange<T: DecimalInterchange + TotalOrder + Neg<Output = T> + Debug>(dpd: bool) {
    let n = |s: &str| T::parse_exact(s).unwrap();
    let high_zero = n(&format!("0e{}", T::EMAX - T::DIGITS as i64 + 1));
    let positive = [
        n(&format!("0e{}", T::EMIN - T::DIGITS as i64 + 1)),
        n("0.00"),
        T::ZERO,
        high_zero,
        T::MIN_POSITIVE_SUBNORMAL,
        T::MIN_POSITIVE,
        n("1.00"),
        n("1.0"),
        T::ONE,
        n("12.00"),
        n("12"),
        T::MAX,
        T::INFINITY,
        T::SNAN,
        n("sNaN4"),
        T::SNAN.with_payload(T::MAX_PAYLOAD).unwrap(),
        T::NAN,
        n("NaN4"),
        T::NAN.with_payload(T::MAX_PAYLOAD).unwrap(),
    ];
    let mut both: Vec<_> = positive.iter().rev().map(|x| -*x).collect();
    both.extend(positive);
    ordered(&both);

    let mut bytes = vec![0xff; T::ZERO.to_be_bytes().as_ref().len()];
    *bytes.first_mut().unwrap() = 0x7b;
    redundant(raw(&bytes), T::INFINITY);
    if dpd {
        // Declet 0x3ff is a redundant encoding of 999.
        for (base, expected) in [(T::ZERO, "999"), (T::NAN, "NaN999"), (T::SNAN, "sNaN999")] {
            bytes.copy_from_slice(base.to_be_bytes().as_ref());
            let [.., hi, lo] = bytes.as_mut_slice() else {
                panic!("short native word");
            };
            *hi |= 3;
            *lo = 0xff;
            redundant(raw(&bytes), n(expected));
        }
    } else {
        // A steered coefficient above the decimal maximum represents zero
        // at its encoded quantum. Out-of-range NaN diagnostics become zero.
        for (top, expected) in [(0x77, high_zero), (0x7d, T::NAN), (0x7f, T::SNAN)] {
            *bytes.first_mut().unwrap() = top;
            redundant(raw(&bytes), expected);
        }
    }
}

#[test]
fn all_decimal_words() {
    interchange::<Bid32>(false);
    interchange::<Bid64>(false);
    interchange::<Bid96>(false);
    interchange::<Bid128>(false);
    interchange::<Bid256>(false);
    interchange::<Dpd32>(true);
    interchange::<Dpd64>(true);
    interchange::<Dpd96>(true);
    interchange::<Dpd128>(true);
    interchange::<Dpd256>(true);
}

#[test]
fn method_lookup() {
    fn decimal<T: DecimalInterchange>(x: &T, y: &T) -> Ordering {
        x.total_cmp(y)
    }
    let (x, y) = (-Bid64::ZERO, Bid64::ZERO);
    assert_eq!(x, y);
    assert_eq!(x.total_cmp(&y), Ordering::Less);
    assert_eq!(decimal(&x, &y), Ordering::Less);
    assert_eq!(TotalOrder::total_cmp(&x, &y), Ordering::Less);
}

#[cfg(feature = "alloc")]
#[test]
fn arbitrary_precision() {
    let values = [
        "-NaN99999999999999999999999999999999999999999999999",
        "-NaN1",
        "-sNaN9",
        "-Infinity",
        "-12",
        "-12.00",
        "-0",
        "-0.000",
        "0.000",
        "0",
        "1e-1000000000000",
        "1.00",
        "1",
        "1e1000000000000",
        "Infinity",
        "sNaN",
        "sNaN9",
        "NaN1",
        "NaN99999999999999999999999999999999999999999999999",
    ]
    .map(|s| s.parse::<numkit::Decimal>().unwrap());
    ordered(&values);
    #[cfg(has_allocator_api)]
    {
        let arena = std::alloc::System;
        ordered(&values.map(|x| x.clone_in(&arena)));
    }
}
