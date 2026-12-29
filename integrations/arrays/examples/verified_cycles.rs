//! Maximum-order interval cycles with independent exact witnesses.
#![allow(
    clippy::expect_used,
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should stop the program"
)]

use std::fmt::Write;

use nalgebra::{DMatrix, DVector};
use numkit::{Complex, Decimal, Interval, Rational as Q};
use numkit_arrays::{
    ComponentCertificate, ComponentVerification, Verification, VerifiedComplexComponentSolve,
    VerifiedComplexSolve, VerifiedComponentSolve, VerifiedSolve,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
type Axis = Interval<Decimal>;
type Outcome = Option<(Vec<Axis>, ComponentCertificate)>;

fn point(n: i128) -> Axis {
    Axis::singleton(Decimal::from(n)).unwrap()
}

// Multiply a real interval by i^j. The solution is rotated by i^(-j).
fn rotate(x: Axis, j: usize) -> Complex<Axis> {
    let v = if j % 4 < 2 {
        x
    } else {
        let (lo, hi) = x.into_bounds();
        Axis::new(-hi, -lo).unwrap()
    };
    if j.is_multiple_of(2) {
        Complex::new(v, point(0))
    } else {
        Complex::new(point(0), v)
    }
}

fn outcome<V>(
    uniform: Verification<V>,
    component: ComponentVerification<V>,
    axes: impl FnOnce(V) -> Vec<Axis>,
) -> Outcome {
    let Verification::Unresolved { defect } = uniform else {
        panic!("expected a uniform defect of two");
    };
    assert_eq!(defect, Q::from_integer(2));
    match component {
        ComponentVerification::Certified {
            bounds,
            certificate,
        } => Some((axes(bounds), certificate)),
        ComponentVerification::Unresolved => None,
        ComponentVerification::SingularMidpoint { .. } => panic!("the midpoint is invertible"),
    }
}

fn solve(h: &[Q], complex: bool, digits: usize) -> Result<Outcome> {
    let n = h.len();
    let mut edges = Vec::with_capacity(n);
    for r in h {
        let bound = r.to_decimal_exact()?;
        edges.push(Axis::new(-&bound, bound)?);
    }
    let entry = |i: usize, j: usize| {
        if j == (i + 1) % n {
            edges[i].clone()
        } else {
            point(i128::from(i == j))
        }
    };
    let rhs = |i: usize| point(i128::from(i + 1 == n));
    if complex {
        let a = DMatrix::from_fn(n, n, |i, j| rotate(entry(i, j), j));
        let b = DVector::from_fn(n, |i, _| Complex::new(rhs(i), point(0)));
        Ok(outcome(
            a.verified_complex_solve(&b, digits)?,
            a.verified_complex_component_solve(&b, digits)?,
            |bounds| {
                bounds
                    .iter()
                    .flat_map(|z| [z.re.clone(), z.im.clone()])
                    .collect()
            },
        ))
    } else {
        let a = DMatrix::from_fn(n, n, entry);
        let b = DVector::from_fn(n, |i, _| rhs(i));
        Ok(outcome(
            a.verified_solve(&b, digits)?,
            a.verified_component_solve(&b, digits)?,
            |x| x.as_slice().to_vec(),
        ))
    }
}

// At the all-negative edge corner, write w = D x. Check the exact
// identity w_i - h_i w_(i+1) = b_i. At ε ≤ 0 use the singular closing
// edge inside the box and verify a nonzero null vector instead.
fn witness(h: &[Q], epsilon: &Q) -> Result<Vec<Q>> {
    let n = h.len();
    let singular = epsilon <= &Q::ZERO;
    let last = if singular {
        Q::ONE
    } else {
        Q::ONE.checked_div(epsilon)?
    };
    let w: Vec<_> = (0..n)
        .map(|i| Q::from_integer(1 << (n - 1 - i)) * &last)
        .collect();
    assert!(w[0] > Q::ZERO);
    for i in 0..n {
        let rhs = if !singular && i + 1 == n {
            Q::ONE
        } else {
            Q::ZERO
        };
        let edge = if singular && i + 1 == n {
            Q::new(1, 1 << (n - 1))?
        } else {
            h[i].clone()
        };
        assert!(edge > Q::ZERO && edge <= h[i]);
        assert_eq!(&w[i] - edge * &w[(i + 1) % n], rhs);
    }
    Ok(w)
}

fn verify(
    h: &[Q],
    w: &[Q],
    bounds: &[Axis],
    c: &ComponentCertificate,
    complex: bool,
) -> Result<()> {
    let n = h.len();
    let axes = if complex { 2 } else { 1 };
    assert_eq!(bounds.len(), axes * n);
    for v in [&c.center, &c.radii, &c.test_radii, &c.image_radii] {
        assert_eq!(v.len(), axes * n);
    }
    for i in 0..n {
        // Consecutive phases swap axes, including the wrap at even n.
        let active = i % axes;
        let negative = axes == 2 && matches!(i % 4, 1 | 2);
        for axis in 0..axes {
            let k = axes * i + axis;
            let next = axes * ((i + 1) % n) + (axes - 1 - axis);
            // Only the final coordinate of the midpoint solution is
            // nonzero, with magnitude one. Thus z = B |center|.
            let z = if next == bounds.len() - 1 {
                h[i].clone()
            } else {
                Q::ZERO
            };
            assert_eq!(c.image_radii[k], &z + &h[i] * &c.test_radii[next]);
            assert!(c.image_radii[k] < c.test_radii[k]);
            assert_eq!(c.radii[k], &z + &h[i] * &c.radii[next]);
            if axis != active {
                assert_eq!(bounds[k], point(0));
                assert_eq!(c.center[k], Q::ZERO);
                assert_eq!(c.radii[k], Q::ZERO);
                continue;
            }
            let center = if i + 1 == n { Q::ONE } else { Q::ZERO };
            assert_eq!(c.radii[k], &w[i] - &center);
            let exact = if negative { -&w[i] } else { w[i].clone() };
            assert_eq!(c.center[k], if negative { -center } else { center });
            let lo = &c.center[k] - &c.radii[k];
            let hi = &c.center[k] + &c.radii[k];
            assert_eq!(exact, if negative { lo.clone() } else { hi.clone() });
            let (a, b) = bounds[k].as_bounds();
            assert!(a.to_rational()? <= lo && hi <= b.to_rational()?);
        }
    }
    Ok(())
}

fn run() -> Result<String> {
    let mut csv = String::from(
        "family,order,epsilon,digits,uniform,component,first_upper_excess,last_upper_excess,last_witness,last_exact_radius\n",
    );
    for (name, n, complex) in [("real", 32, false), ("complex", 16, true)] {
        for value in ["0.3", "1e-12", "1e-50", "3e-50", "0", "-1e-50"] {
            let epsilon = value.parse::<Decimal>()?.to_rational()?;
            let mut h = vec![Q::from_integer(2); n];
            h[n - 1] = (Q::ONE - &epsilon) * Q::new(1, 1 << (n - 1))?;
            let w = witness(&h, &epsilon)?;
            let mut previous: Outcome = None;
            for digits in [3, 34] {
                let result = solve(&h, complex, digits)?;
                let label = format!("{name},{n},{value},{digits},unresolved");
                if epsilon <= Q::ZERO {
                    assert!(result.is_none());
                    writeln!(csv, "{label},unresolved,,,,")?;
                    continue;
                }
                let (bounds, c) = result.expect("positive slack must contract");
                verify(&h, &w, &bounds, &c, complex)?;
                if let Some((coarse, evidence)) = previous {
                    assert_eq!(c, evidence);
                    for (a, b) in coarse.iter().zip(&bounds) {
                        assert!(a.encloses(b.clone()));
                    }
                }
                // The first and last active axes both attain their upper
                // endpoints. At order 16 the final coordinate is +i w_n.
                let excess = |k: usize, x: &Q| -> Result<Decimal> {
                    let upper = bounds[k].as_bounds().1.to_rational()?;
                    let extra = (upper - x).checked_div(x)?;
                    assert!(
                        extra >= Q::ZERO
                            && extra < Decimal::new(1, digits as i32 - 1).to_rational()?
                    );
                    Ok(extra.to_decimal_exact()?)
                };
                let last = bounds.len() - 1;
                let first_extra = excess(0, &w[0])?;
                let last_extra = excess(last, &w[n - 1])?;
                writeln!(
                    csv,
                    "{label},certified,{first_extra},{last_extra},{},{}",
                    w[n - 1],
                    c.radii[last]
                )?;
                previous = Some((bounds, c));
            }
        }
    }
    Ok(csv)
}

fn main() -> Result<()> {
    print!("{}", run()?);
    Ok(())
}

#[test]
fn full_dimension_cycles() -> Result<()> {
    assert_eq!(run()?, include_str!("data/verified_cycles.csv"));
    Ok(())
}
