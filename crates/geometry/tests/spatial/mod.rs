//! Homogeneous integer determinants before translation.
use core::cmp::Ordering::{Equal, Greater, Less};

use num_bigint::BigInt;
use numkit_geometry::{ConversionError, Point3, insphere, orient3d};

use super::integer;

// Laplace expansion by rows, independent of the translated triple products.
fn determinant(rows: &[[BigInt; 5]], columns: u8) -> BigInt {
    let Some((row, rest)) = rows.split_first() else {
        return BigInt::from(1);
    };
    let mut positive = true;
    let mut result = BigInt::from(0);
    for (i, x) in row.iter().enumerate() {
        let bit = 1 << i;
        if columns & bit != 0 {
            let term = x * determinant(rest, columns ^ bit);
            if positive {
                result += term;
            } else {
                result -= term;
            }
            positive = !positive;
        }
    }
    result
}

fn check(points: [Point3; 5]) {
    let rows = points.map(|p| {
        let [x, y, z] = p.map(integer);
        let lift = &x * &x + &y * &y + &z * &z;
        [x, y, z, lift, BigInt::from(1)]
    });
    let [a, b, c, d, e] = points;
    let origin = BigInt::from(0);
    let volume = determinant(&rows[..4], 0b1_0111);
    let sphere = determinant(&rows, 0b1_1111);
    assert_eq!(orient3d(a, b, c, d), Ok(volume.cmp(&origin)), "{points:?}");
    assert_eq!(
        insphere(a, b, c, d, e),
        Ok(sphere.cmp(&origin)),
        "{points:?}"
    );
}

#[test]
fn orientation_and_sphere_conventions() {
    let a = [1.0, 0.0, 0.0];
    let b = [0.0, 1.0, 0.0];
    let c = [0.0, 0.0, 1.0];
    let d = [-0.0, 0.0, -0.0];
    assert_eq!(orient3d(a, b, c, d), Ok(Greater));
    assert_eq!(orient3d(b, a, c, d), Ok(Less));
    assert_eq!(orient3d(d, a, b, c), Ok(Less));
    assert_eq!(orient3d(a, b, [0.0; 3], d), Ok(Equal));
    for (e, sign) in [
        ([0.5; 3], Greater),
        ([1.0; 3], Equal),
        ([1.0, 1.0, 1.0_f64.next_up()], Less),
        ([1.0, 1.0, 1.0_f64.next_down()], Greater),
        ([0.0; 3], Equal),
    ] {
        assert_eq!(insphere(a, b, c, d, e), Ok(sign));
        assert_eq!(insphere(b, c, a, d, e), Ok(sign));
        assert_eq!(insphere(b, a, c, d, e), Ok(sign.reverse()));
        check([a, b, c, d, e]);
    }
    // Four coplanar points need not be concyclic.
    let q = [2.0, 2.0, 0.0];
    assert_eq!(orient3d(d, a, b, q), Ok(Equal));
    assert_eq!(insphere(d, a, b, q, c), Ok(Less));
    check([d, a, b, q, c]);
}

#[test]
fn all_coordinates_are_validated_even_with_repeated_points() {
    for bad in [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::from_bits(0x7ff0_0000_0000_0001),
    ] {
        for i in 0..15 {
            let mut points = [[0.0; 3]; 5];
            points[i / 3][i % 3] = bad;
            let [a, b, c, d, e] = points;
            if i < 12 {
                assert_eq!(orient3d(a, b, c, d), Err(ConversionError::NonFinite));
            }
            assert_eq!(insphere(a, b, c, d, e), Err(ConversionError::NonFinite));
        }
    }
}

#[test]
fn translation_is_part_of_the_exact_computation() {
    // A binary64 translation by d would make a and b identical.
    let a = [0.0; 3];
    let b = [f64::from_bits(1), 0.0, 0.0];
    let c = [0.0, 1.0, 0.0];
    let d = [1.0, 0.0, 1.0];
    assert_eq!(orient3d(a, b, c, d), Ok(Less));
    check([a, b, c, d, [1.0, 1.0, 1.0]]);
    let huge = f64::MAX;
    check([[-huge, huge, huge], b, c, [huge, -huge, huge], [-huge; 3]]);
}

#[test]
fn nearly_coplanar_and_cospherical_across_scales() {
    for exponent in (1..=2046).step_by(13) {
        let s = f64::from_bits(exponent << 52);
        let a = [s, 0.0, 0.0];
        let b = [0.0, s, 0.0];
        let c = [0.0, 0.0, s];
        let zero = [0.0; 3];
        let e = f64::EPSILON;
        // The exact triple product is −s³e².
        let u = [s * (1.0 + e), s, 0.0];
        let v = [s, s * (1.0 - e), 0.0];
        assert_eq!(orient3d(u, v, c, zero), Ok(Less));
        for (x, sign) in [(s.next_down(), Greater), (s, Equal), (s.next_up(), Less)] {
            assert_eq!(insphere(a, b, c, zero, [x, s, s]), Ok(sign));
        }
    }
}

#[test]
fn independent_integer_determinants_on_binary64_inputs() {
    let mut state = 0xa611_f5c0_359b_24f7u64;
    let mut bits = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        state
    };
    for i in 0..256 {
        let points = core::array::from_fn(|_| {
            core::array::from_fn(|_| {
                let mantissa_and_sign = bits() & 0x800f_ffff_ffff_ffff;
                let exponent = if i % 2 == 0 {
                    bits() % 2047
                } else {
                    1000 + bits() % 48
                };
                f64::from_bits(mantissa_and_sign | (exponent << 52))
            })
        });
        check(points);
    }
}
