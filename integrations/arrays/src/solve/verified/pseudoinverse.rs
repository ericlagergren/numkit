//! Uniform Moore–Penrose bounds for full-rank rectangular families.
use super::{Verification, VerificationError};

/// Test full rank and enclose pseudoinverses of `Interval<Decimal>` matrices.
pub trait VerifiedPseudoinverse {
    /// Owned column-major interval matrix in the input array library.
    type Output;

    /// Enclose A⁺ for every independent choice of the input entries.
    /// The output has the dimensions exchanged, even with an empty axis.
    /// Only final endpoints round, outward to `precision` significant digits.
    ///
    /// Here [`Verification`] refers to the normal matrix BᵀB, with B = A
    /// for tall or square inputs and B = Aᵀ otherwise. A certificate
    /// proves rank min(rows, columns) for all members. The exact radius
    /// bounds the largest absolute entrywise displacement from the
    /// pseudoinverse of the midpoint, before endpoint rounding.
    /// A singular midpoint means the midpoint lacks full rank, with the
    /// missing pivot reported in the oriented normal matrix. A defect of
    /// at least one leaves full rank unresolved. Each individual matrix
    /// still has a pseudoinverse in either case.
    ///
    /// # Errors
    ///
    /// The longer axis is limited to 32 entries and the shorter to 16.
    /// Precision must lie in 1..=4096. Nonzero endpoints require at most
    /// 1,024 digits, adjusted exponent below 1,024 and scale at most 1,024.
    /// Arithmetic and workspace errors propagate.
    fn verified_pseudoinverse(
        &self,
        precision: usize,
    ) -> Result<Verification<Self::Output>, VerificationError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod normal {
    use core::ops::Index;

    use numkit::{Context, Decimal, Interval, Rational as Q};

    use super::{Verification, VerificationError};
    use crate::solve::{
        SolveError, elimination,
        verified::kernel::{absolute, apply, checked_context, max, split},
    };

    type Entry = Interval<Decimal>;

    struct Row {
        mid: Vec<Q>,
        radii: Vec<Q>,
    }

    // Column j of P = R Mᵀ and S = |R| Eᵀ corresponding to row j of
    // the oriented midpoint M and entrywise perturbation bound E.
    struct Column {
        point: Vec<Q>,
        magnitude: Vec<Q>,
        sensitivity: Vec<Q>,
    }

    fn gram(rows: &[Row], n: usize) -> Vec<Q> {
        let mut result = vec![Q::ZERO; n * n];
        for row in rows {
            for (i, a) in row.mid.iter().enumerate() {
                for (j, b) in row.mid.iter().enumerate() {
                    result[i * n + j] += a * b;
                }
            }
        }
        result
    }

    // With R = (MᵀM)⁻¹, bound the absolute row sums of R BᵀB − I
    // by those of |P| E + S (|M| + E), forming neither full product.
    fn precondition(rows: &[Row], inverse: &[Vec<Q>]) -> (Vec<Column>, Vec<Q>) {
        let magnitudes: Vec<Vec<Q>> = inverse
            .iter()
            .map(|column| column.iter().map(absolute).collect())
            .collect();
        let mut growth = vec![Q::ZERO; inverse.len()];
        let mut columns = Vec::with_capacity(rows.len());
        for row in rows {
            let point = apply(inverse, &row.mid);
            let magnitude: Vec<_> = point.iter().map(absolute).collect();
            let sensitivity = apply(&magnitudes, &row.radii);
            let spread: Q = row.radii.iter().cloned().sum();
            let size = row.mid.iter().map(absolute).sum::<Q>() + &spread;
            for ((g, p), s) in growth.iter_mut().zip(&magnitude).zip(&sensitivity) {
                *g += p * &spread + s * &size;
            }
            columns.push(Column {
                point,
                magnitude,
                sensitivity,
            });
        }
        (columns, growth)
    }

    // For p = P[:, j], compute |P| w + S (|eⱼ − M p| + w),
    // w = E |p|. Keeping the projection residual matters whenever
    // the column space is a proper subspace of the response space.
    fn forcing(j: usize, rows: &[Row], columns: &[Column]) -> Vec<Q> {
        let p = &columns[j];
        let mut bounds = vec![Q::ZERO; p.point.len()];
        for (k, (row, column)) in rows.iter().zip(columns).enumerate() {
            let w: Q = row.radii.iter().zip(&p.magnitude).map(|(e, x)| e * x).sum();
            let mut residual = if k == j { Q::ONE } else { Q::ZERO };
            for (m, x) in row.mid.iter().zip(&p.point) {
                residual -= m * x;
            }
            let u = absolute(&residual) + &w;
            for ((h, a), s) in bounds
                .iter_mut()
                .zip(&column.magnitude)
                .zip(&column.sensitivity)
            {
                *h += a * &w + s * &u;
            }
        }
        bounds
    }

    fn outward(center: &Q, radius: &Q, cx: &mut Context) -> Result<Entry, VerificationError> {
        let lo = Entry::from_rational(&(center - radius), cx)?
            .into_bounds()
            .0;
        let hi = Entry::from_rational(&(center + radius), cx)?
            .into_bounds()
            .1;
        Ok(Entry::new(lo, hi)?)
    }

    pub(super) fn verify<V>(
        (height, width): (usize, usize),
        a: &impl Index<(usize, usize), Output = Entry>,
        precision: usize,
        output: impl FnOnce(Vec<Entry>) -> Result<V, VerificationError>,
    ) -> Result<Verification<V>, VerificationError> {
        let (m, n) = (height.max(width), height.min(width));
        let mut cx = checked_context((m, m), None, precision)?;
        if n > 16 {
            return Err(VerificationError::Limit);
        }
        let wide = height < width;
        let mut rows = Vec::with_capacity(m);
        for i in 0..m {
            let mut mid = Vec::with_capacity(n);
            let mut radii = Vec::with_capacity(n);
            for j in 0..n {
                let index = if wide { (j, i) } else { (i, j) };
                let (x, e) = split(&a[index])?;
                mid.push(x);
                radii.push(e);
            }
            rows.push(Row { mid, radii });
        }
        let inverse = match elimination::inverse(&gram(&rows, n), n) {
            Ok(r) => r,
            Err(SolveError::Singular { column }) => {
                return Ok(Verification::SingularMidpoint { column });
            }
            Err(e) => return Err(VerificationError::System(e)),
        };
        let (columns, growth) = precondition(&rows, &inverse);
        let defect = max(&growth);
        if defect >= Q::ONE {
            return Ok(Verification::Unresolved { defect });
        }

        let gap = Q::ONE - &defect;
        let mut radius = Q::ZERO;
        let mut data = vec![Entry::singleton(Decimal::ZERO)?; m * n];
        for (j, column) in columns.iter().enumerate() {
            let h = forcing(j, &rows, &columns);
            let bound = max(&h).checked_div(&gap)?;
            for (i, ((p, u), g)) in column.point.iter().zip(&h).zip(&growth).enumerate() {
                // Transpose B⁺ back to A⁺ for wide inputs.
                let index = if wide { i * m + j } else { j * n + i };
                data[index] = outward(p, &(u + g * &bound), &mut cx)?;
            }
            radius = radius.max(bound);
        }
        Ok(Verification::Certified {
            bounds: output(data)?,
            defect,
            radius,
        })
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, ArrayBase, Data, Ix2, ShapeBuilder};
    use numkit::{Decimal, Interval};

    use super::{Verification, VerificationError, VerifiedPseudoinverse, normal};
    use crate::SolveError;

    type Entry = Interval<Decimal>;

    impl<S: Data<Elem = Entry>> VerifiedPseudoinverse for ArrayBase<S, Ix2> {
        type Output = Array2<Entry>;
        fn verified_pseudoinverse(
            &self,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            normal::verify(self.dim(), self, precision, |data| {
                Array2::from_shape_vec((self.ncols(), self.nrows()).f(), data)
                    .map_err(|_| VerificationError::System(SolveError::Capacity))
            })
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Dim, Matrix, Storage};
    use numkit::{Decimal, Interval};

    use super::{Verification, VerificationError, VerifiedPseudoinverse, normal};

    type Entry = Interval<Decimal>;

    impl<R: Dim, C: Dim, S: Storage<Entry, R, C>> VerifiedPseudoinverse for Matrix<Entry, R, C, S> {
        type Output = DMatrix<Entry>;
        fn verified_pseudoinverse(
            &self,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            normal::verify(self.shape(), self, precision, |data| {
                Ok(DMatrix::from_vec(self.ncols(), self.nrows(), data))
            })
        }
    }
}
