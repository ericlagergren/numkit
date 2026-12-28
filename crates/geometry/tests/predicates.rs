//! Independent homogeneous determinants on a binary integer grid.
use core::cmp::Ordering::{Equal, Greater, Less};

use num_bigint::BigInt;
use numkit_geometry::{ConversionError, Point, incircle, orient2d};

fn integer(x: f64) -> BigInt {
    // x × 2¹⁰⁷⁴ directly from its binary encoding.
    let bits = x.to_bits();
    let e = ((bits >> 52) & 2047) as usize;
    assert!(e < 2047);
    let mut m = bits & ((1 << 52) - 1);
    if e != 0 {
        m |= 1 << 52;
    }
    let z = BigInt::from(m) << e.saturating_sub(1);
    if bits >> 63 == 0 { z } else { -z }
}

type Pair = [BigInt; 2];

fn det([x, y]: &Pair, [u, v]: &Pair, [a, b]: &Pair) -> BigInt {
    x * v + u * b + a * y - y * u - v * a - b * x
}

fn norm([x, y]: &Pair) -> BigInt {
    x * x + y * y
}

fn check([a, b, c, d]: [Point; 4]) {
    let [u, v, w, z] = [a, b, c, d].map(|p| p.map(integer));
    let area = det(&u, &v, &w);
    // Expand along the column of squared norms in the original
    // four-by-four matrix, without translating any point.
    let circle = norm(&u) * det(&v, &w, &z) - norm(&v) * det(&u, &w, &z)
        + norm(&w) * det(&u, &v, &z)
        - norm(&z) * &area;
    let zero = BigInt::from(0);
    assert_eq!(orient2d(a, b, c), Ok(area.cmp(&zero)), "{a:?} {b:?} {c:?}");
    assert_eq!(
        incircle(a, b, c, d),
        Ok(circle.cmp(&zero)),
        "{a:?} {b:?} {c:?} {d:?}"
    );
}

#[test]
fn handedness_repeats_and_degeneracy() {
    let a = [1.0, 0.0];
    let b = [0.0, 1.0];
    let c = [-1.0, 0.0];
    let z = [0.0, -0.0];
    assert_eq!(orient2d(a, b, c), Ok(Greater));
    assert_eq!(orient2d(c, b, a), Ok(Less));
    for (d, sign) in [
        (z, Greater),
        ([0.0, -1.0], Equal),
        ([0.0, 2.0], Less),
        (a, Equal),
    ] {
        assert_eq!(incircle(a, b, c, d), Ok(sign));
        assert_eq!(incircle(b, c, a, d), Ok(sign));
        assert_eq!(incircle(b, a, c, d), Ok(sign.reverse()));
    }
    assert_eq!(orient2d(z, [-0.0, 0.0], a), Ok(Equal));
    assert_eq!(incircle(z, a, a, b), Ok(Equal));
    // Three collinear points need not give a zero incircle determinant.
    assert_eq!(orient2d(c, z, a), Ok(Equal));
    assert_eq!(incircle(c, z, a, b), Ok(Greater));
    check([c, z, a, b]);
}

#[test]
fn nonfinite_in_every_coordinate() {
    for bad in [
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
        f64::from_bits(0xfff0_0000_0000_0001),
    ] {
        // Duplicate finite points cannot bypass input validation.
        for i in 0..8 {
            let mut points = [[0.0; 2]; 4];
            points[i / 2][i % 2] = bad;
            let [a, b, c, d] = points;
            if i < 6 {
                assert_eq!(orient2d(a, b, c), Err(ConversionError::NonFinite));
            }
            assert_eq!(incircle(a, b, c, d), Err(ConversionError::NonFinite));
        }
    }
}

#[test]
fn close_to_degeneracy_across_the_exponent_range() {
    for exponent in (1..=2023).step_by(3) {
        let r = f64::from_bits(exponent << 52);
        let e = f64::EPSILON;
        let a = [r * (1.0 + e), r];
        let b = [r, r * (1.0 - e)];
        // Exact determinant −r²e² even when both products round to r².
        assert_eq!(orient2d(a, b, [0.0, 0.0]), Ok(Less));
        for (y, sign) in [(r * (1.0 - e), Greater), (r, Equal), (r * (1.0 + e), Less)] {
            assert_eq!(incircle([r, 0.0], [0.0, r], [-r, 0.0], [0.0, -y]), Ok(sign));
        }
    }
}

#[test]
fn extreme_scales_and_one_ulp_changes() {
    let tiny = f64::from_bits(1);
    let large = f64::MAX;
    let n = f64::MIN_POSITIVE;
    let a = [large, -large];
    let b = [-large, large];
    for y in [tiny, -tiny, 0.0] {
        check([a, b, [0.0, y], [tiny, n]]);
    }
    for r in [tiny, n.next_down(), n, 1.0, large.next_down()] {
        for y in [r.next_down(), r, r.next_up()] {
            check([[r, 0.0], [0.0, r], [-r, 0.0], [0.0, -y]]);
        }
    }
    // A translated square near the ends of the binary64 range.
    for x in [large.next_down(), -large, 1.0, n] {
        let y = x.next_up();
        check([[x, x], [y, x], [y, y], [x, y]]);
        check([[x, x], [y, x], [y, y], [x, x.next_down().max(-large)]]);
    }
}

#[test]
fn integer_determinants_for_mixed_exponents() {
    let mut state = 0xa6ef_3d2f_293b_2c05u64;
    let mut bits = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        state
    };
    for i in 0..512 {
        let points = core::array::from_fn(|_| {
            core::array::from_fn(|_| {
                let mantissa_and_sign = bits() & 0x800f_ffff_ffff_ffff;
                let e = if i % 2 == 0 {
                    bits() % 2047
                } else {
                    1000 + bits() % 48
                };
                f64::from_bits(mantissa_and_sign | (e << 52))
            })
        });
        check(points);
    }
}

mod spatial;
