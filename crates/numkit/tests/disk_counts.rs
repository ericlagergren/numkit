//! Exact contour counts against independent root-distance comparisons.
#![cfg(feature = "alloc")]

use numkit::{
    Complex, ConversionError,
    DiskRootCount::{BoundaryRoot, Certified},
    Rational as Q, RationalPolynomial as P,
};

type Test = Result<(), ConversionError>;

fn point(x: i128, y: i128) -> Complex<Q> {
    Complex::new(Q::from_integer(x), Q::from_integer(y))
}

fn poly<const N: usize>(coefficients: [i128; N]) -> P {
    P::new(coefficients.map(Q::from_integer))
}

#[test]
fn constants_and_invalid_radii() -> Test {
    let center = point(-1, 1);
    assert_eq!(P::ZERO.count_roots_in_disk(&center, &Q::ONE)?, BoundaryRoot);
    assert_eq!(
        poly([-2]).count_roots_in_disk(&center, &Q::ONE)?,
        Certified(0)
    );
    for radius in [-Q::ONE, Q::ZERO] {
        assert_eq!(
            poly([1, 0]).count_roots_in_disk(&center, &radius),
            Err(ConversionError::Invalid)
        );
    }
    Ok(())
}

#[test]
fn boundary_including_missing_parameter() -> Test {
    let origin = point(0, 0);
    // -1 is reached only at infinity. The other cases include ordinary,
    // repeated and irrational points on the unit circle.
    for p in [
        poly([1, 1]),
        poly([1, -1]),
        poly([1, 0, 1]),
        poly([1, 0, 2, 0, 1]),
        poly([1, 0, 0, 0, 1]),
    ] {
        assert_eq!(p.count_roots_in_disk(&origin, &Q::ONE)?, BoundaryRoot);
        assert_eq!(
            p.count_roots_in_disk(&origin, &Q::new(99, 100)?)?,
            Certified(0)
        );
        assert_eq!(
            p.count_roots_in_disk(&origin, &Q::new(101, 100)?)?,
            Certified(p.degree().unwrap())
        );
    }
    Ok(())
}

#[test]
fn common_nonreal_parameter_roots() -> Test {
    // Reciprocal roots 1/2 and 2 produce a real transformed polynomial.
    // Its common factor with the zero imaginary part has no real root.
    let pair = poly([2, -5, 2]);
    let origin = point(0, 0);
    assert_eq!(pair.count_roots_in_disk(&origin, &Q::ONE)?, Certified(1));
    let repeated = &pair * &pair;
    assert_eq!(
        repeated.count_roots_in_disk(&origin, &Q::ONE)?,
        Certified(2)
    );
    let mixed = &repeated * poly([1, -3]) * poly([1, 0]);
    assert_eq!(mixed.count_roots_in_disk(&origin, &Q::ONE)?, Certified(3));
    let boundary = mixed * poly([1, 0, 1]);
    assert_eq!(
        boundary.count_roots_in_disk(&origin, &Q::ONE)?,
        BoundaryRoot
    );
    Ok(())
}

#[test]
fn exact_distances_to_known_roots() -> Test {
    // A repeated conjugate pair, a second pair and a repeated real root.
    let a = poly([1, -2, 5]);
    let b = poly([1, 4, 5]);
    let c = poly([1, -1]);
    let p = &a * &a * b * &c * &c;
    let roots = [
        (1, 2),
        (1, -2),
        (1, 2),
        (1, -2),
        (-2, 1),
        (-2, -1),
        (1, 0),
        (1, 0),
    ];
    for x in -4i128..=4 {
        for y in -4i128..=4 {
            let center = Complex::new(Q::new(x, 2)?, Q::new(y, 2)?);
            for r in 1i128..=6 {
                let distances = roots.map(|(a, b)| (x - 2 * a).pow(2) + (y - 2 * b).pow(2));
                let want = if distances.contains(&(r * r)) {
                    BoundaryRoot
                } else {
                    Certified(distances.iter().filter(|d| **d < r * r).count())
                };
                let actual = p.count_roots_in_disk(&center, &Q::new(r, 2)?)?;
                assert_eq!(actual, want, "twice center ({x}, {y}), twice radius {r}");
            }
        }
    }
    Ok(())
}

#[test]
fn separate_tight_complex_cluster() -> Test {
    let delta = Q::from_integer(10).checked_powi(-120)?;
    let center = point(0, 1);
    let a = poly([1, 0, 1]);
    let b = P::new([Q::ONE, -&delta - &delta, &delta * &delta + Q::ONE]);
    let p = &a * &a * b;
    assert_eq!(
        p.count_roots_in_disk(&center, &(&delta * Q::new(1, 2)?))?,
        Certified(2)
    );
    assert_eq!(p.count_roots_in_disk(&center, &delta)?, BoundaryRoot);
    assert_eq!(
        p.count_roots_in_disk(&center, &(&delta + &delta))?,
        Certified(3)
    );
    Ok(())
}

#[test]
fn perturb_wilkinson() -> Test {
    let mut c = (1..=20)
        .fold(poly([1]), |p, i| p * poly([1, -i]))
        .into_coefficients();
    c[1] -= Q::new(1, 1 << 23)?;
    let p = P::new(c);
    // The perturbed polynomial has ten real roots and five conjugate
    // pairs. Each open disk below has its center off the real axis.
    assert_eq!(p.real_root_counter().unwrap().count(..).distinct, 10);
    assert_eq!(
        p.count_roots_in_disk(&point(15, 100), &Q::from_integer(100))?,
        Certified(5)
    );
    assert_eq!(
        p.count_roots_in_disk(&point(15, -100), &Q::from_integer(100))?,
        Certified(5)
    );
    Ok(())
}
