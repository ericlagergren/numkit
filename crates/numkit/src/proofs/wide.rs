//! Check the native U512 representation against base-2^64 limbs.
use crate::bounded::{POWERS, Wide, bridge, digits};

/// Validate every entry of the production table before using it.
static POWERS_AS_LIMBS: [[u64; 8]; 155] = {
    let mut p = [[0; 8]; 155];
    let mut i = 0;
    while i < p.len() {
        p[i] = POWERS[i].into_limbs();
        i += 1;
    }
    assert!(bridge::valid_table(&p));
    p
};

/// Check the defining decimal interval for every coefficient, including zero.
#[kani::proof]
#[kani::unwind(10)]
fn digit_interval() {
    let a: [u64; 8] = kani::any();
    let m = Wide::from_limbs(a);
    let n = digits(m);
    assert!(
        bridge::interval(a, n, &POWERS_AS_LIMBS),
        "U512 decimal interval"
    );
    const MAX: u64 = u64::MAX;
    kani::cover!(matches!(a, [0, 0, 0, 0, 0, 0, 0, 0]) && n == 1, "zero");
    kani::cover!(
        matches!(a, [MAX, MAX, 0, 0, 0, 0, 0, 0]) && n == 39,
        "compact limit"
    );
    kani::cover!(
        matches!(a, [0, 0, 1, 0, 0, 0, 0, 0]) && n == 39,
        "first wide"
    );
    kani::cover!(
        matches!(a, [MAX, MAX, MAX, MAX, MAX, MAX, MAX, MAX]) && n == 155,
        "maximum"
    );
}

/// Link the zero predicate, compact dispatch and both output conversions
/// to the same little-endian interpretation used by the division proof.
#[kani::proof]
#[kani::unwind(65)]
fn representation() {
    let a: [u64; 8] = kani::any();
    let tail = kani::any();
    let m = Wide::from_limbs(a);
    let v = crate::bounded::Value {
        neg: kani::any(),
        m,
        e: kani::any(),
        tail,
    };
    let [lo, hi, c, d, e, f, g, h] = a;
    let fits = c | d | e | f | g | h == 0;
    let word = ((hi as u128) << 64) | lo as u128;
    assert!(m.into_limbs() == a);
    assert!(m.is_zero() == bridge::is_zero(a));
    assert!(m.is_zero() == (fits && word == 0));
    assert!(v.exact_zero() == (fits && word == 0 && !tail));
    assert!((m.bit_len() <= 128) == fits);
    assert!(m.wrapping_to::<u128>() == word);
    assert!(u128::try_from(m).ok() == fits.then_some(word));
    assert!(Wide::from(word).into_limbs() == [lo, hi, 0, 0, 0, 0, 0, 0]);
}
