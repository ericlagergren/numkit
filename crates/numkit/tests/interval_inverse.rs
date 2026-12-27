//! Directed MPFR comparisons for interval inverse and hyperbolic functions.
#![cfg(test)]

use core::fmt::Debug;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, DecimalHyperbolicRound, DecimalTrigRound,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Interval, Rounding, Status,
};

fn check<T: DecimalTrigRound + DecimalHyperbolicRound + Debug>() {
    let exact = |s| {
        let (x, flags) = T::parse_round(s, Rounding::HalfEven).unwrap();
        assert_eq!(flags, Status::EMPTY);
        x
    };
    let mut count = 0;
    for line in include_str!("interval_inverse.txt").lines() {
        let mut row = line.split_whitespace();
        let [op, a, b, c, d, lo, hi] = [(); 7].map(|_| row.next().unwrap());
        assert!(row.next().is_none());
        let y = Interval::new(exact(a), exact(b)).unwrap();
        let got = match op {
            "asin" => y.try_asin(),
            "acos" => y.try_acos(),
            "atan" => y.try_atan(),
            "atan2" => y.try_atan2(Interval::new(exact(c), exact(d)).unwrap()),
            "sinh" => y.try_sinh(),
            "cosh" => y.try_cosh(),
            "tanh" => y.try_tanh(),
            "asinh" => y.try_asinh(),
            "acosh" => y.try_acosh(),
            "atanh" => y.try_atanh(),
            _ => panic!("unexpected function"),
        };
        let lo = T::parse_round(lo, Rounding::Floor).unwrap().0;
        let hi = T::parse_round(hi, Rounding::Ceiling).unwrap().0;
        assert_eq!(got, Interval::new(lo, hi), "{line}");
        count += 1;
    }
    assert_eq!(count, 20);

    let one = T::ONE;
    let z = T::ZERO;
    let all = Interval::new(one.try_neg().unwrap(), one).unwrap();
    let outside = Interval::new(z, one.next_up()).unwrap();
    let negative = outside.try_neg().unwrap();
    for bad in [outside, negative] {
        assert_eq!(bad.try_asin(), Err(ConversionError::Invalid));
        assert_eq!(bad.try_acos(), Err(ConversionError::Invalid));
    }
    let inner = one.next_down();
    let within = Interval::new(inner.try_neg().unwrap(), inner).unwrap();
    let t = within.try_atanh().unwrap();
    assert!(t.lower() < z && t.upper() > z);
    for pole in [all, Interval::new(inner, one).unwrap(), outside, negative] {
        assert_eq!(pole.try_atanh(), Err(ConversionError::Invalid));
    }
    let partial = Interval::new(inner, one.next_up()).unwrap();
    assert_eq!(partial.try_acosh(), Err(ConversionError::Invalid));
    let edge = Interval::new(one, one.next_up())
        .unwrap()
        .try_acosh()
        .unwrap();
    assert_eq!(edge.lower(), z);
    assert!(edge.upper() > z);

    let full = Interval::new(T::MIN, T::MAX).unwrap();
    assert_eq!(full.try_sinh(), Err(ConversionError::Range));
    assert_eq!(full.try_cosh(), Err(ConversionError::Range));
    assert_eq!(full.try_tanh(), Ok(all));
    let tiny = T::MIN_POSITIVE_SUBNORMAL;
    let pos = Interval::singleton(tiny).unwrap();
    assert_eq!(pos.try_tanh().unwrap().bounds(), (z, tiny));
    assert_eq!(pos.try_sinh().unwrap().bounds(), (tiny, tiny.next_up()));

    // Signed zeros select opposite principal angles on the cut.
    let zero = Interval::singleton(z).unwrap();
    let nz = zero.try_neg().unwrap();
    let x = Interval::singleton(one).unwrap();
    let left = x.try_neg().unwrap();
    let pi = zero.try_atan2(left).unwrap();
    assert!(pi.lower() > z);
    assert_eq!(nz.try_atan2(left), pi.try_neg());
    let hull = pi.hull(pi.try_neg().unwrap());
    let both = Interval::new(nz.lower(), z).unwrap();
    let signs = both.try_atan2(x).unwrap();
    assert!(signs.lower().is_sign_negative());
    assert!(!signs.upper().is_sign_negative());
    assert_eq!(both.try_atan2(left), Ok(hull));
    let touch = Interval::new(nz.lower(), one).unwrap();
    assert_eq!(touch.try_atan2(left), Ok(hull));
    assert_eq!(all.try_atan2(all), Err(ConversionError::Invalid));
    assert_eq!(both.try_atan2(zero), Err(ConversionError::Invalid));
    assert_eq!(touch.try_atan2(touch), Err(ConversionError::Invalid));
}

#[test]
fn directed_ranges_and_domain() {
    check::<Bid32>();
    check::<Dpd32>();
    check::<Bid64>();
    check::<Dpd64>();
    check::<Bid96>();
    check::<Dpd96>();
    check::<Bid128>();
    check::<Dpd128>();
    check::<Bid256>();
    check::<Dpd256>();
}
