//! Interval literals round outward and read back what Display writes.
#![cfg(test)]

use core::{
    fmt::{Debug, Display},
    str::FromStr,
};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Interval,
    IntervalEndpoint, Numeric, Scaled96, Scaled128, Scaled256,
};

/// Read the text back with the same signs and quanta.
#[track_caller]
fn round_trip<T: IntervalEndpoint + Debug + Display>(x: Interval<T>) {
    let y: Interval<T> = x.to_string().parse().unwrap();
    assert!(x.lower().total_cmp(&y.lower()).is_eq(), "{x}");
    assert!(x.upper().total_cmp(&y.upper()).is_eq(), "{x}");
}

fn common<T: IntervalEndpoint + Debug + Display + FromStr>() {
    let read = |s: &str| s.parse::<Interval<T>>();
    let n = |s: &str| T::from_str(s).ok().unwrap();
    // A quarter always fits. A longer third needs both directions, even if
    // only the last of its digits lies beyond the scanner's window.
    let zeros = "0".repeat(150);
    let above = format!("0.25{zeros}1");
    let x = read(&format!("[{above}, {above}]")).unwrap();
    assert_eq!(x.lower(), n("0.25"));
    assert!(x.upper() > n("0.25"));
    let x = read(&format!("[-{above}, -{above}]")).unwrap();
    assert_eq!(x.upper(), n("-0.25"));
    assert!(x.lower() < n("-0.25"));
    round_trip(x);
    round_trip(read("[-1.5, 2.25]").unwrap());
    round_trip(read("[0, 0]").unwrap());
    round_trip::<T>(Interval::enclose(&Bid32::ONE).unwrap());

    assert_eq!(
        read("  [ -0.5 ,+1.25e0 ]\n"),
        Interval::new(n("-0.5"), n("1.25"))
    );
    // Compare the exact literals. Rounding would hide the wrong order.
    let invalid = Err(ConversionError::Invalid);
    let next = format!("0.25{zeros}2");
    assert!(read(&format!("[{above}, {next}]")).is_ok());
    assert_eq!(read(&format!("[{next}, {above}]")), invalid);
    assert_eq!(read(&format!("[-{above}, -{next}]")), invalid);
    assert!(read(&format!("[-{next}, -{above}]")).is_ok());
    assert_eq!(read(&format!("[{above}, 0.25]")), invalid);
    assert!(read(&format!("[0.25, {above}]")).is_ok());
    // Equal numbers with different layouts are in order either way round.
    assert!(read(&format!("[25e-2, 0.0025{zeros}E2]")).is_ok());
    assert!(read(&format!("[0.0025{zeros}E2, 25e-2]")).is_ok());
    assert!(read("[0, -0]").is_ok());
    assert_eq!(read("[2, 1]"), invalid);
    assert_eq!(read("[1, -1]"), invalid);
    for s in [
        "",
        "1",
        "[1]",
        "[]",
        "[,]",
        "[1,]",
        "[,1]",
        "[1, 2",
        "1, 2]",
        "(1, 2)",
        "[1, 2, 3]",
        "[[1, 2]]",
        "[1 2]",
        "[1; 2]",
        "[1, x]",
        "[1, 2]]",
        "[1, 1e]",
        "[é, 1]",
        "[0, 1e99999999999999999999]",
    ] {
        assert_eq!(read(s), invalid, "{s:?}");
    }
    for s in [
        "[-inf, 1]",
        "[1, Infinity]",
        "[NaN, 1]",
        "[1, sNaN]",
        "[-inf, inf]",
    ] {
        assert_eq!(read(s), Err(ConversionError::NonFinite), "{s}");
    }
}

#[test]
fn every_format() {
    common::<Bid32>();
    common::<Bid64>();
    common::<Bid96>();
    common::<Bid128>();
    common::<Bid256>();
    common::<Dpd32>();
    common::<Dpd64>();
    common::<Dpd96>();
    common::<Dpd128>();
    common::<Dpd256>();
    common::<Fixed32<2>>();
    common::<Fixed64<2>>();
    common::<Fixed96<3>>();
    common::<Fixed128<20>>();
    common::<Fixed256<40>>();
    common::<Numeric<9, 4>>();
    common::<Compact64>();
    common::<Scaled96>();
    common::<Scaled128>();
    common::<Scaled256>();
    common::<DotNetDecimal>();
}

#[test]
fn integer_oracle() {
    // Thousandths read into tenths, with floor and ceiling from integers.
    for a in -125i32..=125 {
        for b in [a, a + 1, a + 99] {
            let text = |v: i32| {
                let sign = if v < 0 { "-" } else { "" };
                format!("{sign}{}.{:03}", v.abs() / 1000, v.abs() % 1000)
            };
            let x: Interval<Fixed32<1>> = format!("[{}, {}]", text(a), text(b)).parse().unwrap();
            let want = (a.div_euclid(100), -(-b).div_euclid(100));
            assert_eq!((x.lower().raw(), x.upper().raw()), want);

            // Reading integers into hundreds has the same raw bounds.
            let y: Interval<Fixed64<-2>> = format!("[{a}, {b}]").parse().unwrap();
            assert_eq!(y.lower().raw(), i64::from(want.0));
            assert_eq!(y.upper().raw(), i64::from(want.1));
            round_trip(y);
        }
    }
}

#[test]
fn extremes() {
    macro_rules! words {
        ($($t:ident),+) => {$(
            // Straddle a decade boundary with changes beyond the scanner's
            // window. The step below the boundary is ten times smaller.
            let p = <$t as numkit::DecimalInterchange>::DIGITS;
            for e in [-5, 0, 9] {
                let a = format!("0.{}e{e}", "9".repeat(151));
                let b = format!("1.{}1e{e}", "0".repeat(150));
                let c = format!("1.{}2e{e}", "0".repeat(150));
                let lo = format!("0.{}e{e}", "9".repeat(p)).parse::<$t>().unwrap();
                let hi = format!("1.{}1e{e}", "0".repeat(p - 2)).parse::<$t>().unwrap();
                let read = |s: &str| s.parse::<Interval<$t>>();
                let x = read(&format!("[{a}, {b}]")).unwrap();
                let y = read(&format!("[-{b}, -{a}]")).unwrap();
                assert_eq!(x.bounds(), (lo, hi));
                assert_eq!(y.bounds(), (-hi, -lo));
                round_trip(x);
                round_trip(y);
                let invalid = Err(ConversionError::Invalid);
                assert_eq!(read(&format!("[{b}, {a}]")), invalid);
                assert_eq!(read(&format!("[-{a}, -{b}]")), invalid);
                // These share every retained digit and the same sticky bit.
                assert_eq!(read(&format!("[{c}, {b}]")), invalid);
                assert_eq!(read(&format!("[-{b}, -{c}]")), invalid);
            }
            let tiny = $t::MIN_POSITIVE_SUBNORMAL;
            for x in [
                Interval::new($t::MIN, $t::MAX),
                Interval::new(-tiny, tiny),
                Interval::new(-$t::ZERO, $t::ZERO),
                Interval::new($t::ZERO, -$t::ZERO),
                Interval::new("1.500".parse().unwrap(), "2E+9".parse().unwrap()),
            ] {
                round_trip(x.unwrap());
            }
            let x: Interval<$t> = "[-1e-9999999999, 1e-9999999999]".parse().unwrap();
            assert_eq!(x.bounds(), (-tiny, tiny));
            let x: Interval<$t> = "[1e-9999999999, 1]".parse().unwrap();
            assert_eq!(x.bounds(), ($t::ZERO, $t::ONE));
            for s in ["[0, 1e9999999999]", "[1e9999999998, 1e9999999999]"] {
                assert_eq!(s.parse::<Interval<$t>>(), Err(ConversionError::Range));
            }
            assert_eq!(
                "[1e9999999999, 1e9999999998]".parse::<Interval<$t>>(),
                Err(ConversionError::Invalid)
            );
        )+};
    }
    words!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    macro_rules! fixed {
        ($($t:ty),+) => {$( round_trip(Interval::new(<$t>::MIN, <$t>::MAX).unwrap()); )+};
    }
    fixed!(
        Fixed32<9>,
        Fixed64<-3>,
        Fixed96<2>,
        Fixed128<38>,
        Fixed256<76>
    );
    fixed!(Numeric<5, 2>, DotNetDecimal);
    assert_eq!(
        "[-0.01, 2147483.6471]".parse::<Interval<Fixed32<3>>>(),
        Err(ConversionError::Range)
    );
    // A tie for the nearest mode still has to widen.
    let x: Interval<Bid32> = "[1.0000005, 1.0000015]".parse().unwrap();
    assert_eq!(x.to_string(), "[1.000000, 1.000002]");
}

#[cfg(feature = "alloc")]
#[test]
fn arbitrary_precision() {
    use numkit::Decimal;

    let long = format!("[-0.{}1, 1.50]", "0".repeat(300));
    let x: Interval<Decimal> = long.parse().unwrap();
    assert_eq!(x.into_bounds().1, "1.5".parse().unwrap());
    for s in ["[1.5, 2E+9]", "[-7, -0.00]"] {
        assert_eq!(s.parse::<Interval<Decimal>>().unwrap().to_string(), s);
    }
    assert_eq!(
        "[2, 1]".parse::<Interval<Decimal>>(),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        "[2, x]".parse::<Interval<Decimal>>(),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        "[2, inf]".parse::<Interval<Decimal>>(),
        Err(ConversionError::NonFinite)
    );
}
