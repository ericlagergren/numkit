//! Periodic images on decorated intervals of bounded IEEE decimal words.

use super::{Ceiling, Floor, Interval, IntervalEndpoint, finite};
use crate::{ConversionError, DecimalTrigRound, Decoration, ExtendedInterval};

impl<T: IntervalEndpoint + DecimalTrigRound> ExtendedInterval<T> {
    /// Enclose sine in radians, preserving the decoration. Unbounded
    /// inputs span the full unit range.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::try_sin`] errors on bounded inputs.
    pub fn try_sin(self) -> Result<Self, ConversionError> {
        self.periodic(Interval::try_sin)
    }

    /// Enclose cosine in radians, preserving the decoration. Unbounded
    /// inputs span the full unit range.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::try_cos`] errors on bounded inputs.
    pub fn try_cos(self) -> Result<Self, ConversionError> {
        self.periodic(Interval::try_cos)
    }

    /// Use the finite evaluator only where both endpoints exist.
    fn periodic(
        self,
        image: impl FnOnce(Interval<T>) -> Result<Interval<T>, ConversionError>,
    ) -> Result<Self, ConversionError> {
        let Some(ends) = self.bounds() else {
            return Ok(self);
        };
        let y = match ends {
            (Some(lo), Some(hi)) => image(Interval::new(lo, hi)?)?,
            _ => Interval::new(T::ONE.try_neg()?, T::ONE)?,
        };
        Ok(Self::from(y).weaken(self.decoration()))
    }

    /// Enclose tangent in radians. A proved pole gives the entire
    /// interval with [`Decoration::Trv`]. Use [`Self::try_tan_split`]
    /// to preserve a gap across a single pole.
    ///
    /// # Errors
    ///
    /// Rejects unresolved quadrant reduction or endpoint rounding
    /// and overflow of a finite bound.
    pub fn try_tan(self) -> Result<Self, ConversionError> {
        Ok(self.periodic_tangent(false)?.0)
    }

    /// Enclose tangent as one or two ordered intervals. Both rays of
    /// a split carry [`Decoration::Trv`]. Merge them if rounding closes
    /// the gap between their finite endpoints.
    ///
    /// ```
    /// use numkit::{Bid64, Decoration, ExtendedInterval};
    /// let x = ExtendedInterval::new(Some(Bid64::ONE), Some(Bid64::parse_exact("2")?));
    /// let (left, right) = x.try_tan_split()?;
    /// assert_eq!(left.decoration(), Decoration::Trv);
    /// assert!(right.is_some());
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The errors of [`Self::try_tan`] also apply to both ray boundaries.
    pub fn try_tan_split(self) -> Result<(Self, Option<Self>), ConversionError> {
        self.periodic_tangent(true)
    }

    /// Count pole crossings before evaluating finite tangent bounds.
    fn periodic_tangent(self, split: bool) -> Result<(Self, Option<Self>), ConversionError> {
        let Some(ends) = self.bounds() else {
            return Ok((self, None));
        };
        let entire = (Self::entire().weaken(Decoration::Trv), None);
        let (Some(lo), Some(hi)) = ends else {
            return Ok(entire);
        };
        let Some(arc) = Interval::new(lo, hi)?.quadrants()? else {
            return Ok(entire);
        };
        let poles = arc.poles();
        if poles == 2 || (poles == 1 && !split) {
            return Ok(entire);
        }
        let lower = finite(lo.tan_round(Floor))?;
        let upper = finite(hi.tan_round(Ceiling))?;
        if poles == 0 {
            let image = Interval::new(lower, upper)?;
            return Ok((Self::from(image).weaken(self.decoration()), None));
        }
        if upper >= lower {
            return Ok(entire);
        }
        let left = Self::new(None, Some(upper)).weaken(Decoration::Trv);
        let right = Self::new(Some(lower), None).weaken(Decoration::Trv);
        Ok((left, Some(right)))
    }
}
