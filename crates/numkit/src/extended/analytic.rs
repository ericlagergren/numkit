//! Directed elementary functions on closed, possibly unbounded real sets.

use super::{
    Ceiling, ConversionError, Decoration, ExtendedInterval, Floor, IntervalEndpoint, Rounding,
};
use crate::{
    DecimalExpRound, DecimalHyperbolicRound, DecimalInterchange, DecimalTrigRound, Status,
    interval::finite,
};

impl<T: IntervalEndpoint> ExtendedInterval<T> {
    /// Enclose real cube roots on both sides of zero.
    ///
    /// # Errors
    ///
    /// Finite outward bounds must fit the endpoint format.
    pub fn try_cbrt(self) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.bounds else {
            return Ok(self);
        };
        Ok(Self::new(
            lo.map(|x| x.cube_root_bound(Floor)).transpose()?,
            hi.map(|x| x.cube_root_bound(Ceiling)).transpose()?,
        )
        .capped(self.decoration))
    }
}

/// A directed scalar kernel with its IEEE conditions.
type Unary<T> = fn(T, Rounding) -> (T, Status);

impl<T: DecimalInterchange> ExtendedInterval<T> {
    /// On an unbounded side, the scalar kernel at infinity supplies the
    /// one-sided limit. Only a missing input can yield a missing output.
    /// Even finite saturation from an overflowing finite argument fails.
    fn increasing(self, f: Unary<T>) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.bounds else {
            return Ok(self);
        };
        let bound = |x: Option<T>, limit: T, mode| {
            let result = f(x.unwrap_or(limit), mode);
            if x.is_none() && result == (limit, Status::EMPTY) {
                Ok(None)
            } else {
                finite(result).map(Some)
            }
        };
        Ok(Self::new(
            bound(lo, T::NEG_INFINITY, Floor)?,
            bound(hi, T::INFINITY, Ceiling)?,
        )
        .capped(self.decoration))
    }

    /// An increasing function on (a, b) with infinite limits at both
    /// ends. A missing b denotes positive infinity. A clipped finite pole
    /// gives an unbounded result without evaluating the kernel there.
    fn open(self, a: T, b: Option<T>, f: Unary<T>) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.bounds else {
            return Ok(self);
        };
        if hi.is_some_and(|x| x <= a) || lo.zip(b).is_some_and(|(x, b)| x >= b) {
            return Ok(Self::empty());
        }
        let left = lo.is_none_or(|x| x <= a);
        let right = b.is_some_and(|b| hi.is_none_or(|x| x >= b));
        let d = if left || right {
            Decoration::Trv
        } else {
            self.decoration
        };
        let lower = lo
            .filter(|_| !left)
            .map(|x| finite(f(x, Floor)))
            .transpose()?;
        let upper = hi
            .filter(|_| !right)
            .map(|x| finite(f(x, Ceiling)))
            .transpose()?;
        Ok(Self::new(lower, upper).capped(d))
    }

    /// Restrict the input to a closed domain, preserving the original
    /// decoration when the entire set is valid.
    fn restrict(self, domain: Self) -> Self {
        if self.is_subset(domain) {
            self
        } else {
            self.intersection(domain).capped(Decoration::Trv)
        }
    }
}

impl<T: DecimalExpRound> ExtendedInterval<T> {
    /// Enclose the exponential. A missing lower endpoint gives zero as
    /// a closed lower bound even though the function is strictly positive.
    ///
    /// # Errors
    ///
    /// Rejects finite overflow and undecidable rounding.
    pub fn try_exp(self) -> Result<Self, ConversionError> {
        self.increasing(T::exp_round)
    }

    /// Enclose two raised to the input.
    ///
    /// # Errors
    ///
    /// Rejects finite overflow and undecidable rounding.
    pub fn try_exp2(self) -> Result<Self, ConversionError> {
        self.increasing(T::exp2_round)
    }

    /// Enclose ten raised to each value using directed endpoint rounding.
    ///
    /// # Errors
    ///
    /// Rejects finite overflow and undecidable rounding.
    pub fn try_exp10(self) -> Result<Self, ConversionError> {
        self.increasing(T::exp10_round)
    }

    /// Enclose exp(x) − 1, retaining relative precision near zero.
    ///
    /// # Errors
    ///
    /// Rejects finite overflow and undecidable rounding.
    pub fn try_exp_m1(self) -> Result<Self, ConversionError> {
        self.increasing(T::exp_m1_round)
    }

    /// Enclose natural logarithms of the positive part. A wholly
    /// nonpositive argument gives the empty set. A partial domain
    /// gives a missing lower bound and [Decoration::Trv].
    ///
    /// ```
    /// use numkit::{Bid64, Decoration, ExtendedInterval};
    /// let x = ExtendedInterval::new(Some(Bid64::ZERO), Some(Bid64::ONE));
    /// let y = x.try_ln()?;
    /// assert_eq!(y.bounds(), Some((None, Some(Bid64::ZERO))));
    /// assert_eq!(y.decoration(), Decoration::Trv);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_ln(self) -> Result<Self, ConversionError> {
        self.open(T::ZERO, None, T::ln_round)
    }

    /// Enclose base-two logarithms of the positive part.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_log2(self) -> Result<Self, ConversionError> {
        self.open(T::ZERO, None, T::log2_round)
    }

    /// Enclose base-ten logarithms of the positive part.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_log10(self) -> Result<Self, ConversionError> {
        self.open(T::ZERO, None, T::log10_round)
    }

    /// Enclose ln(1 + x) for the part strictly above −1.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_ln_1p(self) -> Result<Self, ConversionError> {
        self.open(T::ONE.try_neg()?, None, T::ln_1p_round)
    }
}

impl<T: DecimalHyperbolicRound> ExtendedInterval<T> {
    /// Enclose hyperbolic sine.
    ///
    /// # Errors
    ///
    /// Rejects finite overflow and undecidable rounding.
    pub fn try_sinh(self) -> Result<Self, ConversionError> {
        self.increasing(T::sinh_round)
    }

    /// Enclose hyperbolic cosine. A set spanning zero has minimum one.
    ///
    /// # Errors
    ///
    /// Rejects finite overflow and undecidable rounding.
    pub fn try_cosh(self) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.bounds else {
            return Ok(self);
        };
        let near = lo
            .filter(|x| *x > T::ZERO)
            .or_else(|| hi.filter(|x| *x < T::ZERO));
        let far = lo
            .zip(hi)
            .map(|(a, b)| if a.total_cmp_abs(&b).is_gt() { a } else { b });
        let lower = finite(near.unwrap_or(T::ZERO).cosh_round(Floor))?;
        let upper = far.map(|x| finite(x.cosh_round(Ceiling))).transpose()?;
        Ok(Self::new(Some(lower), upper).capped(self.decoration))
    }

    /// Enclose hyperbolic tangent with limiting values ±1.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_tanh(self) -> Result<Self, ConversionError> {
        self.increasing(T::tanh_round)
    }

    /// Enclose inverse hyperbolic sine.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_asinh(self) -> Result<Self, ConversionError> {
        self.increasing(T::asinh_round)
    }

    /// Enclose inverse hyperbolic cosine on the part at or above one.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_acosh(self) -> Result<Self, ConversionError> {
        self.restrict(Self::new(Some(T::ONE), None))
            .increasing(T::acosh_round)
    }

    /// Enclose inverse hyperbolic tangent on the part strictly between
    /// −1 and 1. Approaching either pole gives a missing bound.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_atanh(self) -> Result<Self, ConversionError> {
        self.open(T::ONE.try_neg()?, Some(T::ONE), T::atanh_round)
    }
}

impl<T: DecimalTrigRound> ExtendedInterval<T> {
    /// Enclose principal arcsine in radians on the part in `[-1, 1]`.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_asin(self) -> Result<Self, ConversionError> {
        self.restrict(Self::new(Some(T::ONE.try_neg()?), Some(T::ONE)))
            .increasing(T::asin_round)
    }

    /// Enclose principal arccosine in radians on the part in `[-1, 1]`.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_acos(self) -> Result<Self, ConversionError> {
        let x = self.restrict(Self::new(Some(T::ONE.try_neg()?), Some(T::ONE)));
        let Some((Some(lo), Some(hi))) = x.bounds else {
            return Ok(x);
        };
        Ok(Self::new(
            Some(finite(hi.acos_round(Floor))?),
            Some(finite(lo.acos_round(Ceiling))?),
        )
        .capped(x.decoration))
    }

    /// Enclose principal arctangent in radians with limiting angles ±π/2.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_atan(self) -> Result<Self, ConversionError> {
        self.increasing(T::atan_round)
    }
}
