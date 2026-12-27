//! Enclosures of determinants over independent real interval entries.
use core::fmt;

use numkit::{ConversionError, Decimal, Interval};

/// Failure to enclose the determinant of an interval matrix.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DeterminantError {
    /// The matrix is rectangular.
    NonSquare {
        /// Number of rows.
        rows: usize,
        /// Number of columns.
        columns: usize,
    },
    /// Matrix order, precision or endpoint size exceeds a supported limit.
    Limit,
    /// A directed operation could not produce finite bounds.
    Arithmetic(ConversionError),
}

impl fmt::Display for DeterminantError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonSquare { rows, columns } => {
                write!(f, "expected a square matrix, got {rows} × {columns}")
            }
            Self::Limit => f.write_str("interval determinant size or precision limit exceeded"),
            Self::Arithmetic(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for DeterminantError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Arithmetic(e) => Some(e),
            _ => None,
        }
    }
}

impl From<ConversionError> for DeterminantError {
    fn from(error: ConversionError) -> Self {
        Self::Arithmetic(error)
    }
}

/// Determinant enclosures for square matrices of `Interval<Decimal>`.
pub trait VerifiedDeterminant {
    /// Enclose all determinants for independent real entries, rounding
    /// outward to `precision` significant digits. A result excluding zero
    /// certifies nonsingularity. An enclosure containing zero can be
    /// inconclusive. The empty determinant is one.
    ///
    /// Use complete pivoting only on intervals excluding zero. When no
    /// such pivot remains, expand by minors through order eight and use
    /// a symmetric Hadamard bound for larger remaining blocks.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare matrices, order above 32 and precision outside
    /// 1..=4096. Nonzero endpoints require at most 4096 digits and
    /// adjusted exponent in −4096..=4096. Arithmetic errors propagate.
    fn verified_determinant(&self, precision: usize)
    -> Result<Interval<Decimal>, DeterminantError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::Index;

    use numkit::Context;

    use super::{ConversionError, Decimal, DeterminantError, Interval};

    type I = Interval<Decimal>;

    // Do not carry extreme zero quanta into fused updates.
    fn endpoint(x: &Decimal) -> Result<Decimal, DeterminantError> {
        if x.is_zero() {
            return Ok(Decimal::ZERO);
        }
        if x.precision() > 4096 || x.adjusted().unsigned_abs() > 4096 {
            return Err(DeterminantError::Limit);
        }
        Ok(x.clone())
    }

    // Largest guaranteed absolute value in the trailing square.
    fn pivot(a: &[Vec<I>], k: usize) -> Option<(usize, usize)> {
        let mut best = None;
        for (i, row) in a.iter().enumerate().skip(k) {
            for (j, x) in row.iter().enumerate().skip(k) {
                if x.contains_zero() {
                    continue;
                }
                let (lo, hi) = x.as_bounds();
                let near = if lo.is_sign_negative() { hi } else { lo };
                if best.is_none_or(|(_, _, max)| near.total_cmp_abs(max).is_gt()) {
                    best = Some((i, j, near));
                }
            }
        }
        best.map(|(i, j, _)| (i, j))
    }

    // Each mask selects the columns of a minor on the first popcount
    // rows of this block. Expand along its last row from right to left.
    fn minors(a: &[Vec<I>], k: usize, cx: &mut Context) -> Result<I, ConversionError> {
        let n = a.len() - k;
        let mut minors = Vec::with_capacity(1 << n);
        minors.push(I::singleton(Decimal::ONE)?);
        for mask in 1usize..1 << n {
            let row = &a[k + mask.count_ones() as usize - 1];
            let mut sum = I::singleton(Decimal::ZERO)?;
            let mut negative = false;
            for j in (0..n).rev() {
                let bit = 1 << j;
                if mask & bit != 0 {
                    let minor = &minors[mask ^ bit];
                    let x = &row[k + j];
                    sum = if negative {
                        x.clone().try_neg()?.mul_add_with(minor, &sum, cx)?
                    } else {
                        x.mul_add_with(minor, &sum, cx)?
                    };
                    negative = !negative;
                }
            }
            minors.push(sum);
        }
        Ok(minors.swap_remove((1 << n) - 1))
    }

    // |det B|² ≤ product of the squared row norms of B.
    fn hadamard(a: &[Vec<I>], k: usize, cx: &mut Context) -> Result<I, ConversionError> {
        let mut product = I::singleton(Decimal::ONE)?;
        for row in &a[k..] {
            let mut norm = I::singleton(Decimal::ZERO)?;
            for x in &row[k..] {
                norm = norm.add_with(&x.square_with(cx)?, cx)?;
            }
            product = product.mul_with(&norm, cx)?;
        }
        let upper = product.sqrt_with(cx)?.into_bounds().1;
        I::new(-&upper, upper)
    }

    fn eliminate(mut a: Vec<Vec<I>>, cx: &mut Context) -> Result<I, ConversionError> {
        let n = a.len();
        let mut det = I::singleton(Decimal::ONE)?;
        for k in 0..n {
            let remaining = n - k;
            // Direct ad − bc avoids dividing by a variable pivot in 2 × 2.
            let choice = if remaining > 2 { pivot(&a, k) } else { None };
            let Some((i, j)) = choice else {
                let tail = if remaining <= 8 {
                    minors(&a, k, cx)?
                } else {
                    hadamard(&a, k, cx)?
                };
                return det.mul_with(&tail, cx);
            };
            a.swap(i, k);
            for row in &mut a[k..] {
                row.swap(j, k);
            }
            if (i != k) != (j != k) {
                det = det.try_neg()?;
            }
            let (head, rest) = a[k..].split_at_mut(1);
            let head = &head[0];
            det = det.mul_with(&head[k], cx)?;
            for row in rest {
                if row[k].is_singleton() && row[k].contains_zero() {
                    continue;
                }
                let factor = row[k].div_with(&head[k], cx)?.try_neg()?;
                for (target, entry) in row[k + 1..].iter_mut().zip(&head[k + 1..]) {
                    *target = factor.mul_add_with(entry, target, cx)?;
                }
            }
        }
        Ok(det)
    }

    pub(super) fn determinant(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = I>,
        precision: usize,
    ) -> Result<I, DeterminantError> {
        if rows != columns {
            return Err(DeterminantError::NonSquare { rows, columns });
        }
        if rows > 32 || !(1..=4096).contains(&precision) {
            return Err(DeterminantError::Limit);
        }
        let mut work = Context::new(precision + 16)
            .and_then(|cx| cx.with_exponents(-524_288, 524_288))
            .map_err(|_| DeterminantError::Limit)?;
        let mut output = Context::new(precision).map_err(|_| DeterminantError::Limit)?;
        let mut a = Vec::with_capacity(rows);
        for i in 0..rows {
            let mut row = Vec::with_capacity(rows);
            for j in 0..rows {
                let (lo, hi) = matrix[(i, j)].as_bounds();
                row.push(I::new(endpoint(lo)?, endpoint(hi)?)?);
            }
            a.push(row);
        }
        Ok(eliminate(a, &mut work)?.round_with(&mut output)?)
    }
}

#[cfg(feature = "ndarray")]
impl<S: ndarray::Data<Elem = Interval<Decimal>>> VerifiedDeterminant
    for ndarray::ArrayBase<S, ndarray::Ix2>
{
    fn verified_determinant(
        &self,
        precision: usize,
    ) -> Result<Interval<Decimal>, DeterminantError> {
        kernel::determinant(self.dim(), self, precision)
    }
}

#[cfg(feature = "nalgebra")]
impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Interval<Decimal>, R, C>>
    VerifiedDeterminant for nalgebra::Matrix<Interval<Decimal>, R, C, S>
{
    fn verified_determinant(
        &self,
        precision: usize,
    ) -> Result<Interval<Decimal>, DeterminantError> {
        kernel::determinant(self.shape(), self, precision)
    }
}
