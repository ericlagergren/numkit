//! Checked four-component arithmetic using the same error-free transforms
//! and nearest-component extraction as the two-component representation.

use super::{ConversionError, DoubleDouble};

/// A finite sum of four binary64 components, ordered by decreasing magnitude.
/// Each is the nearest `f64` to the exact residual after the preceding
/// components, breaking ties to even. Trailing zeros are positive.
///
/// Checked operations retain every bit or return an error. Like
/// [`DoubleDouble`], they require IEEE binary64 arithmetic with gradual
/// underflow and round-to-nearest, ties-to-even. They use only `core`.
///
/// ```
/// use numkit::{ConversionError, DoubleDouble, QuadDouble};
///
/// let delta = f64::EPSILON * f64::EPSILON;
/// let x = DoubleDouble::two_sum(1.0, delta)?;
/// assert_eq!(x.try_mul(x), Err(ConversionError::Inexact));
/// let wide = QuadDouble::from(x);
/// let square = wide.try_mul(wide)?;
/// assert_eq!(square.components(), [1.0, 2.0 * delta, delta * delta, 0.0]);
/// # Ok::<(), ConversionError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
#[must_use]
pub struct QuadDouble {
    /// Leading binary64 and the three successive residuals.
    parts: [f64; 4],
}

impl QuadDouble {
    /// An exact singleton, preserving signed zero.
    ///
    /// # Errors
    ///
    /// An infinity or NaN gives [`ConversionError::NonFinite`].
    pub const fn from_f64(x: f64) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        Ok(Self {
            parts: [x, 0.0, 0.0, 0.0],
        })
    }

    /// Normalize the sum of four terms. The terms may overlap or arrive
    /// in any order. Exact cancellation returns positive zero.
    ///
    /// # Errors
    ///
    /// Nonfinite terms give [`ConversionError::NonFinite`]. An intermediate
    /// overflow gives [`ConversionError::Range`] even if cancellation later
    /// in the input would have made the result finite.
    pub fn from_components(mut parts: [f64; 4]) -> Result<Self, ConversionError> {
        if parts.iter().any(|x| !x.is_finite()) {
            return Err(ConversionError::NonFinite);
        }
        if parts[1..].iter().all(|&x| x == 0.0) {
            return Self::from_f64(parts[0]);
        }
        Self::collect(&mut parts)
    }

    /// The nearest binary64 value, breaking ties to even.
    pub const fn hi(self) -> f64 {
        self.parts[0]
    }

    /// All four components, with the most significant first.
    pub const fn components(self) -> [f64; 4] {
        self.parts
    }

    /// Collect up to four components and reject any unrepresented bits.
    fn collect(terms: &mut [f64]) -> Result<Self, ConversionError> {
        Ok(Self {
            parts: DoubleDouble::normalize(terms)?,
        })
    }

    /// Add exactly, returning positive zero on cancellation and negative zero
    /// for the sum of two negative zeros.
    ///
    /// # Errors
    ///
    /// An exact sum requiring more than four components gives
    /// [`ConversionError::Inexact`]. Intermediate overflow gives
    /// [`ConversionError::Range`].
    pub fn try_add(self, rhs: Self) -> Result<Self, ConversionError> {
        if self.hi() == 0.0 && rhs.hi() == 0.0 {
            return Self::from_f64(self.hi() + rhs.hi());
        }
        // Allow opposite high components to cancel before touching the tails.
        let [a, b, c, d] = self.parts;
        let [x, y, z, w] = rhs.parts;
        let high = DoubleDouble::two_sum(a, x)?;
        Self::collect(&mut [d, w, c, z, b, y, high.lo(), high.hi()])
    }

    /// Subtract exactly, returning positive zero on cancellation and negative
    /// zero for negative zero minus positive zero.
    ///
    /// # Errors
    ///
    /// As for [`Self::try_add`].
    pub fn try_sub(self, rhs: Self) -> Result<Self, ConversionError> {
        self.try_add(Self {
            parts: rhs.parts.map(|x| -x),
        })
    }

    /// Multiply exactly. A zero product keeps its sign.
    ///
    /// # Errors
    ///
    /// [`ConversionError::Inexact`] means a component product had bits
    /// below 2⁻¹⁰⁷⁴ or the exact result needed more than four components.
    /// Intermediate overflow gives [`ConversionError::Range`].
    pub fn try_mul(self, rhs: Self) -> Result<Self, ConversionError> {
        if self.hi() == 0.0 || rhs.hi() == 0.0 {
            return Self::from_f64(self.hi() * rhs.hi());
        }
        // Each of the 16 products contributes at most two nonzero terms.
        let mut terms = [0.0; 32];
        let mut slots = terms.iter_mut().rev();
        for a in self.parts {
            if a == 0.0 {
                break;
            }
            for b in rhs.parts {
                if b == 0.0 {
                    break;
                }
                let product = DoubleDouble::two_prod(a, b)?;
                for term in [product.hi(), product.lo()] {
                    if term != 0.0 {
                        *slots.next().ok_or(ConversionError::Range)? = term;
                    }
                }
            }
        }
        // Grow from the smaller cross products toward the leading product.
        let unused = slots.len();
        Self::collect(terms.get_mut(unused..).ok_or(ConversionError::Range)?)
    }
}

impl From<DoubleDouble> for QuadDouble {
    fn from(x: DoubleDouble) -> Self {
        Self {
            parts: [x.hi(), x.lo(), 0.0, 0.0],
        }
    }
}

impl TryFrom<QuadDouble> for DoubleDouble {
    type Error = ConversionError;

    /// Recover the pair only if both trailing components are zero.
    fn try_from(x: QuadDouble) -> Result<Self, ConversionError> {
        let [hi, lo, a, b] = x.parts;
        if a != 0.0 || b != 0.0 {
            return Err(ConversionError::Inexact);
        }
        Ok(Self { hi, lo })
    }
}
