//! Complex Moore–Penrose checks and independent real block identities.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Complex, Rational as Q};
use numkit_arrays::{ExactMinimumNorm, ExactPseudoinverse};

type Z = Complex<Q>;
const ZERO: Z = Z::new(Q::ZERO, Q::ZERO);

fn z(re: i128, im: i128) -> Z {
    Z::new(Q::from_integer(re), Q::from_integer(im))
}

fn product(m: usize, k: usize, n: usize, a: &[Z], b: &[Z]) -> Vec<Z> {
    let mut data = Vec::new();
    for i in 0..m {
        for j in 0..n {
            let mut value = ZERO;
            for r in 0..k {
                value += &a[i * k + r] * &b[r * n + j];
            }
            data.push(value);
        }
    }
    data
}

fn hermitian(n: usize, a: &[Z]) {
    for i in 0..n {
        for j in 0..=i {
            assert_eq!(a[i * n + j], a[j * n + i].clone().conj());
        }
    }
}

// Replace each complex entry by [[re,-im],[im,re]]. The transposed
// real block matrix represents the complex adjoint. The real inverse
// must have the same blocks as the complex inverse, including zeros.
fn verify(n: usize, a: &[Z], b: &[Z], rank: usize) -> Result<(), Box<dyn std::error::Error>> {
    let m = b.len();
    let mut real = Vec::new();
    for i in 0..m {
        let row = &a[i * n..(i + 1) * n];
        for v in row {
            real.extend([v.re.clone(), -&v.im]);
        }
        for v in row {
            real.extend([v.im.clone(), v.re.clone()]);
        }
    }
    let rhs: Vec<_> = b
        .iter()
        .flat_map(|y| [y.re.clone(), y.im.clone()])
        .collect();
    macro_rules! check {
        ($a:expr, $b:expr, $real:expr, $rhs:expr) => {{
            let matrix = $a;
            let blocks = $real;
            let inverse = matrix.exact_pseudoinverse()?;
            let reference = blocks.exact_pseudoinverse()?;
            assert_eq!(inverse.rank, rank);
            assert_eq!(reference.rank, 2 * rank);
            assert_eq!((inverse.matrix.nrows(), inverse.matrix.ncols()), (n, m));
            let mut p = Vec::new();
            for i in 0..n {
                for j in 0..m {
                    let v = &inverse.matrix[(i, j)];
                    let r = &reference.matrix;
                    assert_eq!(r[(2 * i, 2 * j)], v.re);
                    assert_eq!(r[(2 * i + 1, 2 * j)], v.im);
                    assert_eq!(r[(2 * i, 2 * j + 1)], -&v.im);
                    assert_eq!(r[(2 * i + 1, 2 * j + 1)], v.re);
                    p.push(v.clone());
                }
            }
            let ap = product(m, n, m, a, &p);
            let pa = product(n, m, n, &p, a);
            assert_eq!(product(m, m, n, &ap, a), a);
            assert_eq!(product(n, n, m, &pa, &p), p);
            hermitian(m, &ap);
            hermitian(n, &pa);
            let fit = matrix.exact_minimum_norm(&$b)?;
            let expected = blocks.exact_minimum_norm(&$rhs)?;
            assert_eq!(fit.rank, rank);
            assert_eq!(fit.coefficients.len(), n);
            assert_eq!(fit.residual_sum_squares, expected.residual_sum_squares);
            let x = product(n, m, 1, &p, b);
            for (i, value) in x.iter().enumerate() {
                assert_eq!(fit.coefficients[i], *value);
                assert_eq!(expected.coefficients[2 * i], value.re);
                assert_eq!(expected.coefficients[2 * i + 1], value.im);
            }
        }};
    }
    #[cfg(feature = "ndarray")]
    check!(
        ndarray::ArrayView2::from_shape((m, n), a)?,
        ndarray::ArrayView1::from(b),
        ndarray::ArrayView2::from_shape((2 * m, 2 * n), &real)?,
        ndarray::ArrayView1::from(&rhs)
    );
    #[cfg(feature = "nalgebra")]
    check!(
        nalgebra::DMatrix::from_row_slice(m, n, a),
        nalgebra::DVector::from_row_slice(b),
        nalgebra::DMatrix::from_row_slice(2 * m, 2 * n, &real),
        nalgebra::DVector::from_row_slice(&rhs)
    );
    Ok(())
}

#[test]
fn gaussian_grid_including_zero_and_dependent_columns() -> Result<(), Box<dyn std::error::Error>> {
    let values = [ZERO, z(1, 0), z(-1, 0), z(0, 1), z(0, -1)];
    for mut seed in 0..625 {
        let a: [Z; 4] = core::array::from_fn(|_| {
            let x = values[seed % 5].clone();
            seed /= 5;
            x
        });
        let rank = if &a[0] * &a[3] != &a[1] * &a[2] {
            2
        } else {
            usize::from(a.iter().any(|v| v != &ZERO))
        };
        verify(2, &a, &[z(2, -3), z(-1, 1)], rank)?;
    }
    Ok(())
}

#[test]
fn tall_wide_and_nonintegral_coefficients() -> Result<(), Box<dyn std::error::Error>> {
    // [1, i] is isotropic under a plain transpose. Its squared
    // Hermitian norm is two and its pseudoinverse is [1, -i]ᵀ/2.
    verify(2, &[z(1, 0), z(0, 1)], &[z(2, 0)], 1)?;
    let t = Z::new(Q::new(1, 3)?, Q::new(-5, 7)?);
    let a = [z(1, 2), z(3, 0), ZERO, z(0, 1), z(2, 1), t.clone()];
    let at = [z(1, 2), z(0, 1), z(3, 0), z(2, 1), ZERO, t];
    verify(3, &a, &[z(2, 3), z(0, 1)], 2)?;
    verify(2, &at, &[z(2, 3), z(0, 1), z(1, -1)], 2)?;
    verify(
        3,
        &[
            ZERO,
            z(1, 0),
            z(0, 1),
            ZERO,
            z(1, -1),
            z(1, 1),
            ZERO,
            z(0, 1),
            z(-1, 0),
        ],
        &[ZERO, z(2, 0), z(-1, 2)],
        1,
    )?;
    Ok(())
}

#[test]
fn empty_shapes() -> Result<(), Box<dyn std::error::Error>> {
    verify(0, &[], &[], 0)?;
    verify(2, &[], &[], 0)?;
    verify(0, &[], &[z(3, 4)], 0)
}
