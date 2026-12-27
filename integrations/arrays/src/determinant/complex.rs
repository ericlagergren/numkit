//! Determinants of Cartesian boxes, with real and imaginary bounds.

use numkit::{Complex, Decimal, Interval};

use super::DeterminantError;

type BoxEntry = Complex<Interval<Decimal>>;

/// Determinant enclosures for matrices of `Complex<Interval<Decimal>>`.
pub trait VerifiedComplexDeterminant {
    /// Enclose the real and imaginary parts of every determinant allowed
    /// by the independent input boxes. The result certifies nonsingularity
    /// if either axis excludes zero. A box containing the origin can be
    /// inconclusive. The empty determinant is 1 + 0i.
    ///
    /// Complete pivoting chooses a rectangle separated from the origin.
    /// With no such pivot left, expand by minors through order eight or
    /// use Hadamard's inequality for larger remaining blocks.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare matrices, order above 32 or precision outside
    /// 1..=4096. Nonzero endpoints require at most 4096 digits and an
    /// adjusted exponent in −4096..=4096. Arithmetic failures propagate.
    fn verified_complex_determinant(&self, precision: usize) -> Result<BoxEntry, DeterminantError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod arithmetic {
    use numkit::{Context, ConversionError, Decimal, Interval};

    use super::{super::kernel::Entry, BoxEntry, DeterminantError};

    type I = Interval<Decimal>;

    impl Entry for BoxEntry {
        fn checked(&self) -> Result<Self, DeterminantError> {
            Ok(Self::new(self.re.checked()?, self.im.checked()?))
        }

        fn real(value: Decimal) -> Result<Self, ConversionError> {
            Ok(Self::new(
                I::singleton(value)?,
                I::singleton(Decimal::ZERO)?,
            ))
        }

        fn symmetric(interval: I) -> Self {
            Self::new(interval.clone(), interval)
        }

        fn is_zero(&self) -> bool {
            self.re.is_zero() && self.im.is_zero()
        }

        fn distance(&self) -> Option<&Decimal> {
            // Distance in the component maximum norm. A single axis
            // excluding zero suffices, including a purely imaginary pivot.
            match (self.re.distance(), self.im.distance()) {
                (Some(a), Some(b)) => Some(if a.total_cmp_abs(b).is_gt() { a } else { b }),
                (a, b) => a.or(b),
            }
        }

        fn norm_sqr(&self, cx: &mut Context) -> Result<I, ConversionError> {
            self.re
                .square_with(cx)?
                .add_with(&self.im.square_with(cx)?, cx)
        }

        fn neg(self) -> Result<Self, ConversionError> {
            Ok(Self::new(self.re.try_neg()?, self.im.try_neg()?))
        }

        fn product(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
            self.add_product(rhs, &Self::real(Decimal::ZERO)?, cx)
        }

        fn add_product(
            &self,
            rhs: &Self,
            sum: &Self,
            cx: &mut Context,
        ) -> Result<Self, ConversionError> {
            let ac = self.re.mul_add_with(&rhs.re, &sum.re, cx)?;
            let ad = self.re.mul_add_with(&rhs.im, &sum.im, cx)?;
            Ok(Self::new(
                self.im.clone().try_neg()?.mul_add_with(&rhs.im, &ac, cx)?,
                self.im.mul_add_with(&rhs.re, &ad, cx)?,
            ))
        }

        fn quotient(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
            // z / w = z conj(w) / |w|². Squaring a single interval
            // preserves nonnegativity even for an axis crossing zero.
            let norm = rhs.norm_sqr(cx)?;
            let conjugate = Self::new(rhs.re.clone(), rhs.im.clone().try_neg()?);
            let z = self.product(&conjugate, cx)?;
            Ok(Self::new(
                z.re.div_with(&norm, cx)?,
                z.im.div_with(&norm, cx)?,
            ))
        }

        fn rounded(&self, cx: &mut Context) -> Result<Self, ConversionError> {
            Ok(Self::new(self.re.round_with(cx)?, self.im.round_with(cx)?))
        }
    }
}

#[cfg(feature = "ndarray")]
impl<S: ndarray::Data<Elem = BoxEntry>> VerifiedComplexDeterminant
    for ndarray::ArrayBase<S, ndarray::Ix2>
{
    fn verified_complex_determinant(&self, precision: usize) -> Result<BoxEntry, DeterminantError> {
        super::kernel::determinant(self.dim(), self, precision)
    }
}

#[cfg(feature = "nalgebra")]
impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<BoxEntry, R, C>>
    VerifiedComplexDeterminant for nalgebra::Matrix<BoxEntry, R, C, S>
{
    fn verified_complex_determinant(&self, precision: usize) -> Result<BoxEntry, DeterminantError> {
        super::kernel::determinant(self.shape(), self, precision)
    }
}
