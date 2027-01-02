//! Strict inclusion for real and complex interval linear systems.

use numkit::Rational;

use super::VerificationError;

mod inverse;
pub use inverse::{
    ComponentInverseVerification, VerifiedComplexComponentInverse, VerifiedComponentInverse,
};

/// Exact evidence for a componentwise verification of Ax = b.
///
/// Let M and Δ be the matrix midpoint and radius, R = M⁻¹ and
/// B = |R|Δ. At the midpoint solution y, let z = |R|(rad(b) + Δ|y|).
/// All absolute values are entrywise. Vectors use logical row order.
/// For complex systems these formulas apply to the real block matrix.
/// Every vector interleaves real and imaginary coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ComponentCertificate {
    /// Exact midpoint solution y = R mid(b).
    pub center: Vec<Rational>,
    /// Tightened error bound r satisfying z + B r = r.
    /// The returned decimal intervals enclose y ± r.
    pub radii: Vec<Rational>,
    /// Positive test radii X around y, before tightening.
    pub test_radii: Vec<Rational>,
    /// Image bound z + B X, strictly smaller than X on every axis.
    pub image_radii: Vec<Rational>,
}

/// Result of the strict componentwise inclusion test.
#[derive(Debug, Clone, PartialEq)]
pub enum ComponentVerification<V> {
    /// Every admissible system has a unique solution inside the bounds.
    Certified {
        /// Component intervals including outward decimal rounding.
        bounds: V,
        /// Exact test box, image bounds and tightened radii.
        certificate: ComponentCertificate,
    },
    /// At least the midpoint matrix is singular.
    SingularMidpoint {
        /// First zero-based column without a pivot in the original matrix.
        column: usize,
    },
    /// The comparison system was singular or failed strict inclusion.
    /// Invertibility of the original family remains undecided.
    Unresolved,
}

/// Verify real interval systems with a separate error bound per coordinate.
pub trait VerifiedComponentSolve<Rhs> {
    /// Owned vector of solution intervals in the input array library.
    type Output;

    /// Enclose all solutions allowed by independent `Interval<Decimal>`
    /// entries. Use exact rationals for the midpoint inverse and an
    /// additional comparison system, then round each endpoint outward.
    /// A certificate can succeed when [`crate::VerifiedSolve`] fails its
    /// uniform infinity-norm test. An empty system has empty evidence.
    ///
    /// # Errors
    ///
    /// Shape and precision limits match
    /// [`crate::VerifiedSolve::verified_solve`]. Arithmetic and workspace errors
    /// propagate. Singular and unresolved outcomes are returned separately.
    fn verified_component_solve(
        &self,
        rhs: &Rhs,
        precision: usize,
    ) -> Result<ComponentVerification<Self::Output>, VerificationError>;
}

/// Verify complex interval systems with a separate bound per real axis.
pub trait VerifiedComplexComponentSolve<Rhs> {
    /// Owned vector of Cartesian solution enclosures.
    type Output;

    /// Enclose all solutions of Ax = b for independent rectangular
    /// `Complex<Interval<Decimal>>` entries. Use strict componentwise
    /// inclusion on the real block system. This can succeed when the
    /// uniform test in [`crate::VerifiedComplexSolve`] fails.
    ///
    /// Each [`ComponentCertificate`] vector contains 2n exact rationals,
    /// with component k at positions 2k (real) and 2k+1 (imaginary).
    /// A singular midpoint reports the original zero-based complex
    /// column. An unresolved comparison leaves invertibility undecided.
    ///
    /// # Errors
    ///
    /// Shape and precision limits match
    /// [`crate::VerifiedComplexSolve::verified_complex_solve`].
    /// Arithmetic and workspace errors propagate.
    fn verified_complex_component_solve(
        &self,
        rhs: &Rhs,
        precision: usize,
    ) -> Result<ComponentVerification<Self::Output>, VerificationError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::Index;

    use numkit::{Context, Decimal, Interval, Rational as Q};

    use super::{
        super::kernel::{
            BoxEntry, absolute, apply, checked_context, complex_bounds, complex_context,
            complex_entry, split,
        },
        ComponentCertificate, ComponentInverseVerification as Inverse, ComponentVerification,
        VerificationError,
    };
    use crate::solve::{SolveError, elimination};

    type Bounds = Interval<Decimal>;

    // Form B = |R| Δ by columns, like R. For point matrices B = 0.
    fn columns(inverse: &[Vec<Q>], delta: &[Vec<Q>]) -> Vec<Vec<Q>> {
        if delta.iter().flatten().all(|v| *v == Q::ZERO) {
            return vec![vec![Q::ZERO; inverse.len()]; inverse.len()];
        }
        (0..inverse.len())
            .map(|j| {
                let column: Vec<_> = delta.iter().map(|row| row[j].clone()).collect();
                apply(inverse, &column)
            })
            .collect()
    }

    struct Comparison {
        b: Vec<Vec<Q>>,
        // None represents the identity, when B = 0.
        inverse: Option<Vec<Vec<Q>>>,
    }

    // Form (I − B)⁻¹ once, independent of the number of right-hand sides.
    fn comparison(b: Vec<Vec<Q>>) -> Result<Option<Comparison>, VerificationError> {
        let n = b.len();
        let inverse = if b.iter().flatten().all(|v| *v == Q::ZERO) {
            None
        } else {
            let mut comparison = Vec::with_capacity(n * n);
            for i in 0..n {
                for (j, column) in b.iter().enumerate() {
                    let unit = if i == j { Q::ONE } else { Q::ZERO };
                    comparison.push(unit - &column[i]);
                }
            }
            match elimination::inverse(&comparison, n) {
                Ok(value) => Some(value),
                Err(SolveError::Singular { .. }) => return Ok(None),
                Err(e) => return Err(VerificationError::System(e)),
            }
        };
        Ok(Some(Comparison { b, inverse }))
    }

    // A positive test X with z + B X < X proves a contraction in the
    // weighted infinity norm with weights X. Solve (I − B) r = z and
    // (I − B) X = z + 1 with a single exact inverse. Check the actual
    // inclusions, including when the right-hand side is identically zero.
    fn certify(center: Vec<Q>, system: &Comparison, z: &[Q]) -> Option<ComponentCertificate> {
        let inflated: Vec<_> = z.iter().map(|v| v + Q::ONE).collect();
        let (radii, test_radii) = match &system.inverse {
            Some(inverse) => (apply(inverse, z), apply(inverse, &inflated)),
            None => (z.to_vec(), inflated),
        };

        let image = |x: &[Q]| {
            apply(&system.b, x)
                .into_iter()
                .zip(z)
                .map(|(g, r)| g + r)
                .collect::<Vec<_>>()
        };
        let image_radii = image(&test_radii);
        if radii.iter().any(|r| *r < Q::ZERO)
            || image_radii
                .iter()
                .zip(&test_radii)
                .any(|(h, x)| h >= x || *x <= Q::ZERO)
            || image(&radii) != radii
        {
            return None;
        }
        Some(ComponentCertificate {
            center,
            radii,
            test_radii,
            image_radii,
        })
    }

    fn append_bounds(
        certificate: &ComponentCertificate,
        cx: &mut Context,
        bounds: &mut Vec<Bounds>,
    ) -> Result<(), VerificationError> {
        for (y, r) in certificate.center.iter().zip(&certificate.radii) {
            let lo = Bounds::from_rational(&(y - r), cx)?.into_bounds().0;
            let hi = Bounds::from_rational(&(y + r), cx)?.into_bounds().1;
            bounds.push(Bounds::new(lo, hi)?);
        }
        Ok(())
    }

    pub(super) fn verify<'a, V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Bounds>,
        rhs: impl ExactSizeIterator<Item = &'a Bounds>,
        precision: usize,
        output: impl FnOnce(Vec<Bounds>) -> V,
    ) -> Result<ComponentVerification<V>, VerificationError> {
        let cx = checked_context(shape, Some(rhs.len()), precision)?;
        enclose(shape.0, |i, j| split(&matrix[(i, j)]), rhs, cx, output)
    }

    pub(super) fn complex<'a, V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = BoxEntry>,
        rhs: impl ExactSizeIterator<Item = &'a BoxEntry>,
        precision: usize,
        output: impl FnOnce(Vec<BoxEntry>) -> V,
    ) -> Result<ComponentVerification<V>, VerificationError> {
        let cx = complex_context(shape, Some(rhs.len()), precision)?;
        let n = shape.0.checked_mul(2).ok_or(VerificationError::Limit)?;
        let result = enclose(
            n,
            |i, j| complex_entry(matrix, i, j),
            rhs.flat_map(|z| [&z.re, &z.im]),
            cx,
            |data| output(complex_bounds(data)),
        )?;
        Ok(match result {
            ComponentVerification::SingularMidpoint { column } => {
                ComponentVerification::SingularMidpoint { column: column / 2 }
            }
            other => other,
        })
    }

    fn split_matrix(
        n: usize,
        entry: impl Fn(usize, usize) -> Result<(Q, Q), VerificationError>,
    ) -> Result<(Vec<Q>, Vec<Vec<Q>>), VerificationError> {
        let len = n.checked_mul(n).ok_or(VerificationError::Limit)?;
        let mut mid = Vec::new();
        mid.try_reserve_exact(len)
            .map_err(|_| VerificationError::Limit)?;
        let mut delta = Vec::new();
        delta
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        for i in 0..n {
            let mut row = Vec::with_capacity(n);
            for j in 0..n {
                let (m, r) = entry(i, j)?;
                mid.push(m);
                row.push(r);
            }
            delta.push(row);
        }
        Ok((mid, delta))
    }

    fn enclose<'a, V>(
        n: usize,
        entry: impl Fn(usize, usize) -> Result<(Q, Q), VerificationError>,
        rhs: impl Iterator<Item = &'a Bounds>,
        mut cx: Context,
        output: impl FnOnce(Vec<Bounds>) -> V,
    ) -> Result<ComponentVerification<V>, VerificationError> {
        let mut c = Vec::with_capacity(n);
        let mut residual = Vec::with_capacity(n);
        for value in rhs {
            let (m, r) = split(value)?;
            c.push(m);
            residual.push(r);
        }
        let (mid, delta) = split_matrix(n, entry)?;
        let mut inverse = match elimination::inverse(&mid, n) {
            Ok(value) => value,
            Err(SolveError::Singular { column }) => {
                return Ok(ComponentVerification::SingularMidpoint { column });
            }
            Err(e) => return Err(VerificationError::System(e)),
        };
        let center = apply(&inverse, &c);
        for value in inverse.iter_mut().flatten() {
            *value = absolute(value);
        }
        let magnitude: Vec<_> = center.iter().map(absolute).collect();
        for (r, row) in residual.iter_mut().zip(&delta) {
            for (v, x) in row.iter().zip(&magnitude) {
                *r += v * x;
            }
        }
        let z = apply(&inverse, &residual);
        let Some(system) = comparison(columns(&inverse, &delta))? else {
            return Ok(ComponentVerification::Unresolved);
        };
        let Some(certificate) = certify(center, &system, &z) else {
            return Ok(ComponentVerification::Unresolved);
        };
        let mut bounds = Vec::with_capacity(n);
        append_bounds(&certificate, &mut cx, &mut bounds)?;
        Ok(ComponentVerification::Certified {
            bounds: output(bounds),
            certificate,
        })
    }

    pub(super) fn inverse<V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Bounds>,
        precision: usize,
        output: impl FnOnce(Vec<Bounds>) -> Result<V, VerificationError>,
    ) -> Result<Inverse<V>, VerificationError> {
        let cx = checked_context(shape, None, precision)?;
        invert(shape.0, 1, |i, j| split(&matrix[(i, j)]), cx, output)
    }

    pub(super) fn complex_inverse<V>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = BoxEntry>,
        precision: usize,
        output: impl FnOnce(Vec<BoxEntry>) -> Result<V, VerificationError>,
    ) -> Result<Inverse<V>, VerificationError> {
        let cx = complex_context(shape, None, precision)?;
        let n = shape.0.checked_mul(2).ok_or(VerificationError::Limit)?;
        invert(
            n,
            2,
            |i, j| complex_entry(matrix, i, j),
            cx,
            |data| output(complex_bounds(data)),
        )
    }

    fn invert<V>(
        n: usize,
        stride: usize,
        entry: impl Fn(usize, usize) -> Result<(Q, Q), VerificationError>,
        mut cx: Context,
        output: impl FnOnce(Vec<Bounds>) -> Result<V, VerificationError>,
    ) -> Result<Inverse<V>, VerificationError> {
        let (mid, delta) = split_matrix(n, entry)?;
        let inverse = match elimination::inverse(&mid, n) {
            Ok(value) => value,
            Err(SolveError::Singular { column }) => {
                return Ok(Inverse::SingularMidpoint {
                    column: column / stride,
                });
            }
            Err(e) => return Err(VerificationError::System(e)),
        };
        let abs: Vec<Vec<_>> = inverse
            .iter()
            .map(|v| v.iter().map(absolute).collect())
            .collect();
        let Some(system) = comparison(columns(&abs, &delta))? else {
            return Ok(Inverse::Unresolved);
        };
        let mut bounds = Vec::with_capacity(n * (n / stride));
        let mut columns = Vec::with_capacity(n / stride);
        // Real identity columns 0, 2, ... give the original complex
        // inverse. Their right-hand sides are exact, so z = B |y|.
        for (center, magnitude) in inverse.into_iter().zip(abs).step_by(stride) {
            let z = apply(&system.b, &magnitude);
            let Some(certificate) = certify(center, &system, &z) else {
                return Ok(Inverse::Unresolved);
            };
            append_bounds(&certificate, &mut cx, &mut bounds)?;
            columns.push(certificate);
        }
        Ok(Inverse::Certified {
            bounds: output(bounds)?,
            columns,
        })
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, ArrayBase, Data, Ix1, Ix2};
    use numkit::{Decimal, Interval};

    use super::{
        super::kernel::BoxEntry, ComponentVerification, VerificationError,
        VerifiedComplexComponentSolve, VerifiedComponentSolve, kernel,
    };

    type Bounds = Interval<Decimal>;

    impl<S: Data<Elem = BoxEntry>, B: Data<Elem = BoxEntry>>
        VerifiedComplexComponentSolve<ArrayBase<B, Ix1>> for ArrayBase<S, Ix2>
    {
        type Output = Array1<BoxEntry>;

        fn verified_complex_component_solve(
            &self,
            rhs: &ArrayBase<B, Ix1>,
            precision: usize,
        ) -> Result<ComponentVerification<Self::Output>, VerificationError> {
            kernel::complex(self.dim(), self, rhs.iter(), precision, Array1::from_vec)
        }
    }

    impl<S: Data<Elem = Bounds>, B: Data<Elem = Bounds>> VerifiedComponentSolve<ArrayBase<B, Ix1>>
        for ArrayBase<S, Ix2>
    {
        type Output = Array1<Bounds>;

        fn verified_component_solve(
            &self,
            rhs: &ArrayBase<B, Ix1>,
            precision: usize,
        ) -> Result<ComponentVerification<Self::Output>, VerificationError> {
            kernel::verify(self.dim(), self, rhs.iter(), precision, Array1::from_vec)
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DVector, Dim, Matrix, Storage, U1, Vector};
    use numkit::{Decimal, Interval};

    use super::{
        super::kernel::BoxEntry, ComponentVerification, VerificationError,
        VerifiedComplexComponentSolve, VerifiedComponentSolve, kernel,
    };

    type Bounds = Interval<Decimal>;

    impl<R: Dim, C: Dim, S: Storage<BoxEntry, R, C>, N: Dim, B: Storage<BoxEntry, N, U1>>
        VerifiedComplexComponentSolve<Vector<BoxEntry, N, B>> for Matrix<BoxEntry, R, C, S>
    {
        type Output = DVector<BoxEntry>;

        fn verified_complex_component_solve(
            &self,
            rhs: &Vector<BoxEntry, N, B>,
            precision: usize,
        ) -> Result<ComponentVerification<Self::Output>, VerificationError> {
            kernel::complex(self.shape(), self, rhs.iter(), precision, DVector::from_vec)
        }
    }

    impl<R: Dim, C: Dim, S: Storage<Bounds, R, C>, N: Dim, B: Storage<Bounds, N, U1>>
        VerifiedComponentSolve<Vector<Bounds, N, B>> for Matrix<Bounds, R, C, S>
    {
        type Output = DVector<Bounds>;

        fn verified_component_solve(
            &self,
            rhs: &Vector<Bounds, N, B>,
            precision: usize,
        ) -> Result<ComponentVerification<Self::Output>, VerificationError> {
            kernel::verify(self.shape(), self, rhs.iter(), precision, DVector::from_vec)
        }
    }
}
