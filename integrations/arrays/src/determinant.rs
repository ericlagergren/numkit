//! Enclosures of determinants over independent real and complex interval entries.
use core::fmt;

use numkit::{ConversionError, Decimal, Interval};

mod complex;
pub use complex::VerifiedComplexDeterminant;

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

    // The same complete pivoting and division-free fallbacks work over
    // both real intervals and complex rectangles. Every operation below
    // must enclose its exact result, even for correlated inputs.
    pub(super) trait Entry: Clone {
        fn checked(&self) -> Result<Self, DeterminantError>;
        fn real(value: Decimal) -> Result<Self, ConversionError>;
        fn symmetric(interval: I) -> Self;
        fn is_zero(&self) -> bool;
        // An endpoint whose absolute value bounds |self| from below.
        // None if the interval or box contains the origin.
        fn distance(&self) -> Option<&Decimal>;
        fn norm_sqr(&self, cx: &mut Context) -> Result<I, ConversionError>;
        fn neg(self) -> Result<Self, ConversionError>;
        fn product(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError>;
        fn add_product(
            &self,
            rhs: &Self,
            sum: &Self,
            cx: &mut Context,
        ) -> Result<Self, ConversionError>;
        fn quotient(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError>;
        fn rounded(&self, cx: &mut Context) -> Result<Self, ConversionError>;
    }

    impl Entry for I {
        fn checked(&self) -> Result<Self, DeterminantError> {
            let (lo, hi) = self.as_bounds();
            Ok(Self::new(endpoint(lo)?, endpoint(hi)?)?)
        }

        fn real(value: Decimal) -> Result<Self, ConversionError> {
            Self::singleton(value)
        }

        fn symmetric(interval: I) -> Self {
            interval
        }

        fn is_zero(&self) -> bool {
            self.is_singleton() && self.contains_zero()
        }

        fn distance(&self) -> Option<&Decimal> {
            if self.contains_zero() {
                return None;
            }
            let (lo, hi) = self.as_bounds();
            Some(if lo.is_sign_negative() { hi } else { lo })
        }

        fn norm_sqr(&self, cx: &mut Context) -> Result<I, ConversionError> {
            self.square_with(cx)
        }

        fn neg(self) -> Result<Self, ConversionError> {
            self.try_neg()
        }

        fn product(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
            self.mul_with(rhs, cx)
        }

        fn add_product(
            &self,
            rhs: &Self,
            sum: &Self,
            cx: &mut Context,
        ) -> Result<Self, ConversionError> {
            self.mul_add_with(rhs, sum, cx)
        }

        fn quotient(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
            self.div_with(rhs, cx)
        }

        fn rounded(&self, cx: &mut Context) -> Result<Self, ConversionError> {
            self.round_with(cx)
        }
    }

    // Largest guaranteed distance from the origin in the trailing square.
    fn pivot<T: Entry>(a: &[Vec<T>], k: usize) -> Option<(usize, usize)> {
        let mut best = None;
        for (i, row) in a.iter().enumerate().skip(k) {
            for (j, x) in row.iter().enumerate().skip(k) {
                let Some(near) = x.distance() else {
                    continue;
                };
                if best.is_none_or(|(_, _, max)| near.total_cmp_abs(max).is_gt()) {
                    best = Some((i, j, near));
                }
            }
        }
        best.map(|(i, j, _)| (i, j))
    }

    // Each mask selects the columns of a minor on the first popcount
    // rows of this block. Expand along its last row from right to left.
    fn minors<T: Entry>(a: &[Vec<T>], k: usize, cx: &mut Context) -> Result<T, ConversionError> {
        let n = a.len() - k;
        let mut minors = Vec::with_capacity(1 << n);
        minors.push(T::real(Decimal::ONE)?);
        for mask in 1usize..1 << n {
            let row = &a[k + mask.count_ones() as usize - 1];
            let mut sum = T::real(Decimal::ZERO)?;
            let mut negative = false;
            for j in (0..n).rev() {
                let bit = 1 << j;
                if mask & bit != 0 {
                    let minor = &minors[mask ^ bit];
                    let x = &row[k + j];
                    sum = if negative {
                        x.clone().neg()?.add_product(minor, &sum, cx)?
                    } else {
                        x.add_product(minor, &sum, cx)?
                    };
                    negative = !negative;
                }
            }
            minors.push(sum);
        }
        Ok(minors.swap_remove((1 << n) - 1))
    }

    // |det B|² ≤ product of the squared row norms of B.
    fn hadamard<T: Entry>(a: &[Vec<T>], k: usize, cx: &mut Context) -> Result<T, ConversionError> {
        let mut product = I::singleton(Decimal::ONE)?;
        for row in &a[k..] {
            let mut norm = I::singleton(Decimal::ZERO)?;
            for x in &row[k..] {
                norm = norm.add_with(&x.norm_sqr(cx)?, cx)?;
            }
            product = product.mul_with(&norm, cx)?;
        }
        let upper = product.sqrt_with(cx)?.into_bounds().1;
        Ok(T::symmetric(I::new(-&upper, upper)?))
    }

    fn eliminate<T: Entry>(mut a: Vec<Vec<T>>, cx: &mut Context) -> Result<T, ConversionError> {
        let n = a.len();
        let mut det = T::real(Decimal::ONE)?;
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
                return det.product(&tail, cx);
            };
            a.swap(i, k);
            for row in &mut a[k..] {
                row.swap(j, k);
            }
            if (i != k) != (j != k) {
                det = det.neg()?;
            }
            let (head, rest) = a[k..].split_at_mut(1);
            let head = &head[0];
            det = det.product(&head[k], cx)?;
            for row in rest {
                if row[k].is_zero() {
                    continue;
                }
                let factor = row[k].quotient(&head[k], cx)?.neg()?;
                for (target, entry) in row[k + 1..].iter_mut().zip(&head[k + 1..]) {
                    *target = factor.add_product(entry, target, cx)?;
                }
            }
        }
        Ok(det)
    }

    pub(super) fn determinant<T: Entry>(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = T>,
        precision: usize,
    ) -> Result<T, DeterminantError> {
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
                row.push(matrix[(i, j)].checked()?);
            }
            a.push(row);
        }
        Ok(eliminate(a, &mut work)?.rounded(&mut output)?)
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
