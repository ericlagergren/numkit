//! Independent complex witnesses using conjugated Gaussian minors.
use numkit::Complex;
use numkit_arrays::VerifiedComplexPseudoinverse;

use super::{
    D, Entry, Q, Test, Verification, VerificationError, certified, endpoints, flatten, point,
};

type BoxEntry = Complex<Entry>;
type Gaussian = (i128, i128);

adapters!(BoxEntry, verified_complex_pseudoinverse);

fn z(x: i128, y: i128) -> BoxEntry {
    BoxEntry::new(point(x), point(y))
}

fn conj((x, y): Gaussian) -> Gaussian {
    (x, -y)
}
fn mul((x, y): Gaussian, (a, b): Gaussian) -> Gaussian {
    (x * a - y * b, x * b + y * a)
}
fn norm((x, y): Gaussian) -> i128 {
    x * x + y * y
}

// Two columns, all coordinates in hundredths. The Gram matrix is
// [[x,y],[conj(y),z]]. Apply its adjugate directly to Aᴴ.
fn inverse(a: [Gaussian; 6]) -> [[Q; 2]; 6] {
    let (mut x, mut y, mut z) = (0, (0, 0), 0);
    for row in a.as_chunks::<2>().0 {
        x += norm(row[0]);
        z += norm(row[1]);
        let t = mul(conj(row[0]), row[1]);
        y.0 += t.0;
        y.1 += t.1;
    }
    let d = x * z - norm(y);
    assert!(d > 0);
    core::array::from_fn(|k| {
        let i = 2 * (k % 3);
        let (u, v) = (conj(a[i]), conj(a[i + 1]));
        let (left, right) = if k < 3 {
            (mul((z, 0), u), mul(y, v))
        } else {
            (mul((x, 0), v), mul(conj(y), u))
        };
        [left.0 - right.0, left.1 - right.1].map(|v| Q::new(100 * v, d as u128).unwrap())
    })
}

#[test]
fn all_gaussian_corners_and_transposes() -> Test {
    let mid = [
        (200, 100),
        (0, -100),
        (100, -50),
        (200, 100),
        (0, 100),
        (100, -100),
    ];
    let axis = |v| Entry::new(D::new(v - 1, 2), D::new(v + 1, 2)).unwrap();
    let a = mid.map(|(x, y)| BoxEntry::new(axis(x), axis(y)));
    let at = [0, 2, 4, 1, 3, 5].map(|k| a[k].clone());
    let (bounds, q, r) = certified(run(3, 2, &a, 8)?);
    let (t, qt, rt) = certified(run(2, 3, &at, 8)?);
    assert_eq!((qt, rt), (q, r.clone()));
    let p = inverse(mid);
    for (k, v) in bounds.iter().enumerate() {
        assert_eq!(v, &t[2 * (k % 3) + k / 3]);
    }
    let pairs: Vec<_> = bounds
        .iter()
        .map(|v| [endpoints(&v.re), endpoints(&v.im)])
        .collect();
    for mask in 0..4096 {
        let sign = |i: usize| if mask & (1 << i) != 0 { 1 } else { -1 };
        let a = core::array::from_fn(|k| (mid[k].0 + sign(2 * k), mid[k].1 + sign(2 * k + 1)));
        for (k, entry) in inverse(a).into_iter().enumerate() {
            for (i, value) in entry.into_iter().enumerate() {
                let (lo, hi) = &pairs[k][i];
                assert!(lo <= &value && &value <= hi);
                assert!(&p[k][i] - &r <= value && value <= &p[k][i] + &r);
            }
        }
    }
    Ok(())
}

#[test]
fn conjugation_and_small_imaginary_pivot() -> Test {
    let a = [z(1, 0), z(0, 1)];
    for (m, n) in [(1, 2), (2, 1)] {
        let (b, q, r) = certified(run(m, n, &a, 1)?);
        assert_eq!((q, r), (Q::ZERO, Q::ZERO));
        let half = Entry::singleton(D::new(5, 1))?;
        let minus_half = Entry::singleton(D::new(-5, 1))?;
        assert_eq!(
            b,
            [
                BoxEntry::new(half, point(0)),
                BoxEntry::new(point(0), minus_half)
            ]
        );
    }
    let scalar = BoxEntry::new(point(0), Entry::singleton(D::new(1, 1024))?);
    let (b, _, _) = certified(run(1, 1, &[scalar], 1)?);
    assert_eq!(b[0].im, Entry::singleton(D::new(-1, -1024))?);
    Ok(())
}

#[test]
fn singular_normal_column_and_strict_contraction() -> Test {
    let a = [z(1, 0), z(0, 1), z(0, 0), z(0, 1), z(-1, 0), z(0, 0)];
    assert_eq!(
        run(2, 3, &a, 4)?,
        Verification::SingularMidpoint { column: 1 }
    );
    let interval = BoxEntry::new(point(0), Entry::new(D::from(-1), D::ONE)?);
    for (m, n) in [(1, 2), (2, 1)] {
        assert_eq!(
            run(m, n, &[z(1, 0), interval.clone()], 8)?,
            Verification::Unresolved { defect: Q::ONE }
        );
    }
    Ok(())
}

#[test]
fn empty_and_excessive_dimensions() -> Test {
    for (m, n) in [(0, 0), (0, 16), (16, 0)] {
        assert_eq!(
            certified(run(m, n, &[], 1)?),
            (Vec::new(), Q::ZERO, Q::ZERO)
        );
    }
    for (m, n, p) in [(17, 0, 1), (0, 17, 1), (9, 9, 1), (1, 1, 0), (0, 0, 4097)] {
        assert_eq!(
            run(m, n, &vec![z(0, 0); m * n], p),
            Err(VerificationError::Limit)
        );
    }
    let bad = BoxEntry::new(point(1), Entry::singleton(D::new(1, 1025))?);
    assert_eq!(run(1, 1, &[bad], 1), Err(VerificationError::Limit));
    Ok(())
}
