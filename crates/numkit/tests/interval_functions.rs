//! Tight bounds for exponentials, logarithms, roots, powers and integral
//! rounding, from MPFR, exact powers and integer arithmetic.
#![cfg(test)]

use core::fmt::Debug;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DecimalExpRound, DecimalRound,
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, Interval, IntervalEndpoint, Numeric, Rounding, Scaled96, Scaled128, Scaled256,
    Status,
};

fn vectors<T: DecimalExpRound + Debug>() {
    let mut count = 0;
    for line in include_str!("interval_functions.txt").lines() {
        let mut row = line.split_whitespace();
        let [op, n, a, b, lo, hi] = [(); 6].map(|_| row.next().unwrap());
        assert!(row.next().is_none());
        // One input has too many digits for the seven-digit formats.
        let (Ok(a), Ok(b)) = (T::parse_exact(a), T::parse_exact(b)) else {
            assert!(T::DIGITS < 16);
            continue;
        };
        let x = Interval::new(a, b).unwrap();
        let got = match op {
            "exp2" => x.try_exp2(),
            "exp10" => x.try_exp10(),
            "expm1" => x.try_exp_m1(),
            "log2" => x.try_log2(),
            "log10" => x.try_log10(),
            "log1p" => x.try_ln_1p(),
            "cbrt" => x.try_cbrt(),
            "powi" => x.try_powi(n.parse().unwrap()),
            _ => panic!("unexpected function"),
        };
        let lo = T::parse_round(lo, Rounding::Floor).unwrap().0;
        let hi = T::parse_round(hi, Rounding::Ceiling).unwrap().0;
        assert_eq!(got, Interval::new(lo, hi), "{line}");
        count += 1;
    }
    assert!(count >= 50);
}

fn domains<T: DecimalExpRound + Debug>() {
    let (z, one, tiny) = (T::ZERO, T::ONE, T::MIN_POSITIVE_SUBNORMAL);
    let neg = |x: T| x.try_neg().unwrap();
    let read = |s: &str| s.parse::<Interval<T>>().unwrap();
    let new = |a, b| Interval::new(a, b).unwrap();
    let invalid = Err(ConversionError::Invalid);
    let range = Err(ConversionError::Range);
    for x in [
        new(z, one),
        new(neg(z), one),
        new(neg(one), one),
        new(neg(one), neg(tiny)),
    ] {
        assert_eq!(x.try_log2(), invalid);
        assert_eq!(x.try_log10(), invalid);
    }
    assert_eq!(new(neg(one), one).try_ln_1p(), invalid);
    let edge = new(neg(one).next_up(), z).try_ln_1p().unwrap();
    assert!(edge.lower() < neg(one) && edge.upper() == z);

    // Exact values have singleton images, away from any ambiguity.
    for (x, log) in [("[1E-20, 1E-20]", "[-20, -20]"), ("[1E+9, 1E+9]", "[9, 9]")] {
        assert_eq!(read(x).try_log10().unwrap(), read(log));
        assert_eq!(read(log).try_exp10().unwrap(), read(x));
    }
    assert_eq!(read("[-2, 10]").try_exp2().unwrap(), read("[0.25, 1024]"));
    assert_eq!(read("[0.25, 1024]").try_log2().unwrap(), read("[-2, 10]"));
    let zero = new(neg(z), z);
    assert_eq!(zero.try_exp_m1(), Ok(zero));
    assert_eq!(zero.try_ln_1p(), Ok(zero));
    assert_eq!(zero.try_exp2().unwrap(), read("[1, 1]"));

    let full = new(T::MIN, T::MAX);
    assert_eq!(full.try_exp2(), range);
    assert_eq!(full.try_exp_m1(), range);
    let low = new(T::MIN, z);
    assert_eq!(low.try_exp2().unwrap().bounds(), (z, one));
    assert_eq!(low.try_exp_m1().unwrap().bounds(), (neg(one), z));
    let least = Interval::singleton(tiny).unwrap();
    assert_eq!(least.try_exp_m1().unwrap().bounds(), (tiny, tiny.next_up()));
    assert_eq!(least.try_ln_1p().unwrap().bounds(), (z, tiny));
    assert_eq!(least.try_exp2().unwrap().bounds(), (one, one.next_up()));

    // Powers at zero, at the ends of the range and with extreme exponents.
    let unit = new(neg(one), one);
    for x in [zero, unit, full] {
        assert_eq!(x.try_powi(0).unwrap().bounds(), (one, one));
        assert_eq!(x.try_powi(1), Ok(x));
        for n in [-1, -2, i32::MIN] {
            assert_eq!(x.try_powi(n), Err(ConversionError::DivisionByZero));
        }
    }
    assert_eq!(
        new(neg(z), one).try_powi(-1),
        Err(ConversionError::DivisionByZero)
    );
    assert_eq!(zero.try_powi(3), Ok(zero));
    assert_eq!(unit.try_powi(i32::MAX), Ok(unit));
    assert_eq!(new(z, one).try_powi(i32::MAX), Ok(new(z, one)));
    assert_eq!(
        new(neg(one), neg(one)).try_powi(i32::MIN),
        Ok(new(one, one))
    );
    for n in [2, 3, i32::MAX] {
        assert_eq!(full.try_powi(n), range);
        assert_eq!(least.try_powi(n).unwrap().bounds(), (z, tiny));
        assert_eq!(least.try_powi(-n), range);
    }
    let below = Interval::singleton(neg(tiny)).unwrap();
    assert_eq!(below.try_powi(3).unwrap().bounds(), (neg(tiny), z));
    let large = Interval::singleton(T::MAX).unwrap();
    assert_eq!(large.try_powi(-2).unwrap().bounds(), (z, tiny));

    // The cube root cannot overflow or underflow.
    let root = full.try_cbrt().unwrap();
    assert_eq!(root.lower(), neg(root.upper()));
    assert!(root.try_powi(3).is_err() || root.try_powi(3).unwrap().encloses(full));
    let root = least.try_cbrt().unwrap();
    assert!(root.lower() > tiny && root.try_powi(3).unwrap().encloses(least));
}

#[test]
fn directed_word_functions() {
    macro_rules! check {
        ($($t:ident),+) => {$(
            vectors::<$t>();
            domains::<$t>();
        )+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
}

/// Seven-digit words cannot hold every exponent. Compare with binary
/// exponentiation in 70 digits, whose error is far below the gap.
#[test]
fn exponents_beyond_the_format() {
    let read = |s: &str| s.parse::<Interval<Bid32>>().unwrap();
    let x = read("[1.000001, 1.000001]");
    assert_eq!(x.try_powi(i32::MAX), Err(ConversionError::Range));
    let y = x.try_powi(-i32::MAX).unwrap();
    assert_eq!(y.bounds(), (Bid32::ZERO, Bid32::MIN_POSITIVE_SUBNORMAL));
    for n in [10_000_001, -10_000_001, 98_765_431] {
        let got = x.try_powi(n).unwrap();
        // Binary powers with 70 digits have a relative error below 1E-60.
        let step = |x: Bid256, y: Bid256| {
            let (z, flags) = x.mul_round(y, Rounding::HalfEven);
            assert!(!flags.contains(Status::OVERFLOW));
            z
        };
        let (mut p, mut q) = (Bid256::ONE, Bid256::from(x.lower()));
        let mut k = n.unsigned_abs();
        while k > 0 {
            if k % 2 == 1 {
                p = step(p, q);
            }
            q = step(q, q);
            k /= 2;
        }
        if n < 0 {
            p = Bid256::ONE.div_round(p, Rounding::HalfEven).0;
        }
        assert!(
            Bid256::from(got.lower()) < p && p < Bid256::from(got.upper()),
            "{n}"
        );
        assert_eq!(got.lower().next_up(), got.upper());
    }
}

/// Cube roots and integral rounding for every endpoint format.
fn endpoints<T: IntervalEndpoint + DecimalRound + Debug>() {
    let read = |s: &str| s.parse::<Interval<T>>().unwrap();
    let raw = |x: Interval<T>| (x.lower(), x.upper());
    let whole = |a: i32, b: i32| raw(read(&format!("[{a}, {b}]")));
    assert_eq!(raw(read("[-8, 27]").try_cbrt().unwrap()), whole(-2, 3));
    let root = read("[-2, 3]").try_cbrt().unwrap();
    let cube = root.try_mul(root).unwrap().try_mul(root).unwrap();
    assert!(cube.encloses(read("[-2, 3]")));
    assert_eq!(
        read("[-2, 3]").try_recip(),
        Err(ConversionError::DivisionByZero)
    );
    let third = read("[3, 4]").try_recip().unwrap();
    assert_eq!(third.lower(), read("[0.25, 0.25]").lower());
    assert!(
        third
            .try_mul(read("[3, 3]"))
            .unwrap()
            .contains(read("[1, 1]").lower())
    );
    assert_eq!(
        read("[-4, -3]").try_recip().unwrap(),
        third.try_neg().unwrap()
    );

    // Quarters from −3 to 3 against integer division.
    let quarter = |v: i32| {
        format!(
            "{}{}.{:02}",
            if v < 0 { "-" } else { "" },
            v.abs() / 4,
            v.abs() % 4 * 25
        )
    };
    for a in -12..=12 {
        for b in a..=12 {
            let x = read(&format!("[{}, {}]", quarter(a), quarter(b)));
            assert_eq!(
                raw(x.try_floor().unwrap()),
                whole(a.div_euclid(4), b.div_euclid(4))
            );
            assert_eq!(
                raw(x.try_ceil().unwrap()),
                whole(-(-a).div_euclid(4), -(-b).div_euclid(4))
            );
            assert_eq!(raw(x.try_trunc().unwrap()), whole(a / 4, b / 4));
            // Ties go up, so add half before the floor.
            assert_eq!(
                raw(x.try_round_to_int(Rounding::HalfCeiling).unwrap()),
                whole((a + 2).div_euclid(4), (b + 2).div_euclid(4))
            );
        }
    }
}

#[test]
fn every_endpoint_format() {
    endpoints::<Bid32>();
    endpoints::<Bid64>();
    endpoints::<Bid96>();
    endpoints::<Bid128>();
    endpoints::<Bid256>();
    endpoints::<Dpd32>();
    endpoints::<Dpd64>();
    endpoints::<Dpd96>();
    endpoints::<Dpd128>();
    endpoints::<Dpd256>();
    endpoints::<Fixed32<2>>();
    endpoints::<Fixed64<4>>();
    endpoints::<Fixed96<9>>();
    endpoints::<Fixed128<20>>();
    endpoints::<Fixed256<40>>();
    endpoints::<Numeric<9, 4>>();
    endpoints::<Compact64>();
    endpoints::<Scaled96>();
    endpoints::<Scaled128>();
    endpoints::<Scaled256>();
    endpoints::<DotNetDecimal>();
}

#[test]
fn integer_cube_roots() {
    // The root of n thousandths is floor(cbrt(n)) tenths.
    type Mills = Fixed32<3>;
    for n in -2000i32..=2000 {
        let x = Interval::singleton(Mills::from_raw(n)).unwrap();
        let (lo, hi) = x.try_cbrt().unwrap().bounds();
        let (lo, hi) = (i64::from(lo.raw()), i64::from(hi.raw()));
        // Compare cubes of thousandths with n · 10⁶.
        let want = i64::from(n) * 1_000_000;
        assert!(lo.pow(3) <= want && want <= hi.pow(3));
        assert_eq!(hi - lo, i64::from(lo.pow(3) != want));
    }
}

#[test]
fn integral_limits() {
    type Tenths = Fixed32<1>;
    let whole = Interval::new(Tenths::MIN, Tenths::MAX).unwrap();
    assert_eq!(whole.try_floor(), Err(ConversionError::Range));
    assert_eq!(whole.try_ceil(), Err(ConversionError::Range));
    assert_eq!(
        whole.try_trunc().unwrap().bounds(),
        (
            Tenths::from_raw(-2_147_483_640),
            Tenths::from_raw(2_147_483_640)
        )
    );
    let x = Interval::new(-Bid32::MIN_POSITIVE_SUBNORMAL, Bid32::MAX).unwrap();
    assert_eq!(x.try_floor().unwrap().bounds(), (-Bid32::ONE, Bid32::MAX));
    assert_eq!(x.try_ceil().unwrap().bounds(), (Bid32::ZERO, Bid32::MAX));
    let x: Interval<Bid32> = "[9999999, 9999999]".parse().unwrap();
    assert_eq!(x.try_ceil(), Ok(x));
    let x: Interval<Bid32> = "[0.9999999, 999999.9]".parse().unwrap();
    assert_eq!(x.try_ceil().unwrap(), "[1, 1000000]".parse().unwrap());
}

#[cfg(feature = "alloc")]
#[test]
fn exact_rational_powers() {
    use numkit::Rational;

    let text = [
        "-9.999999",
        "-1.000001",
        "-0.7",
        "0.03",
        "0.9999999",
        "1.5",
        "123.4567",
    ];
    let exact = |s: String| Rational::parse_decimal(&s).unwrap();
    for (i, a) in text.iter().enumerate() {
        for b in text.iter().skip(i) {
            let x: Interval<Bid32> = format!("[{a}, {b}]").parse().unwrap();
            for n in [-9, -4, -3, -2, -1, 1, 2, 3, 4, 7, 12] {
                if n < 0 && x.contains_zero() {
                    continue;
                }
                let y = x.try_powi(n).unwrap();
                let (lo, hi) = y.bounds();
                let points = [a, b].map(|s| exact(s.to_string()).checked_powi(n).unwrap());
                let [p, q] = points;
                let (mut least, most) = if p < q { (p, q) } else { (q, p) };
                if n % 2 == 0 && x.contains_zero() {
                    least = Rational::ZERO;
                }
                // Enclosing and tight at both ends.
                assert!(exact(lo.to_string()) <= least && most <= exact(hi.to_string()));
                assert!(least == exact(lo.to_string()) || exact(lo.next_up().to_string()) > least);
                assert!(most == exact(hi.to_string()) || exact(hi.next_down().to_string()) < most);
            }
        }
    }
}
