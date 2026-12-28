//! Polar angles on decorated and unbounded decimal rectangles.

use super::{Bounds, Context, ConversionError, Decimal, direction, evaluate, full_cut};
use crate::{Decoration, ExtendedInterval};

/// Missing endpoints indicate unbounded sides, never coordinate values.
type Ends<'a> = (Option<&'a Decimal>, Option<&'a Decimal>);

/// Collect the non-origin corners and the axis limits of each ray.
/// The caller has already handled any jump across the cut.
fn envelope(y: Ends<'_>, x: Ends<'_>, cx: &mut Context) -> Result<Bounds, ConversionError> {
    let mut pi = None;
    let mut hull: Option<Bounds> = None;
    let mut include = |a: &Decimal, b: &Decimal| -> Result<(), ConversionError> {
        if !a.is_zero() || !b.is_zero() {
            let angle = direction(a, b, &mut pi, cx)?;
            hull = Some(match hull.take() {
                None => angle,
                Some(old) => old.hull(angle),
            });
        }
        Ok(())
    };

    for (end, vertical) in [(y.0, -Decimal::ONE), (y.1, Decimal::ONE)] {
        if let Some(a) = end {
            for b in [x.0, x.1].into_iter().flatten() {
                include(a, b)?;
            }
        } else {
            // Let |y| grow with x fixed.
            include(&vertical, &Decimal::ZERO)?;
        }
        // Let |x| grow with y fixed on the selected side. The sign
        // of its zero limit selects ±π at the negative end.
        let zero = if end.unwrap_or(&vertical).is_sign_negative() {
            -Decimal::ZERO
        } else {
            Decimal::ZERO
        };
        if x.0.is_none() {
            include(&zero, &-Decimal::ONE)?;
        }
        if x.1.is_none() {
            include(&zero, &Decimal::ONE)?;
        }
    }
    hull.ok_or(ConversionError::Invalid)
}

impl ExtendedInterval<Decimal> {
    /// Enclose the principal angles of `(x, self)` in radians.
    /// An isolated origin gives the empty interval. Other rectangles
    /// containing the origin use the remaining points and [`Decoration::Trv`].
    ///
    /// On negative x, the ordinate's signed zero selects +π or −π.
    /// Touching this cut from one side limits the decoration to
    /// [`Decoration::Dac`]. A jump between sides gives the outward hull
    /// of `[-π, π]` with at most [`Decoration::Def`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Decoration, ExtendedInterval};
    /// let ray = ExtendedInterval::new(Some(Decimal::ZERO), None);
    /// let sector = ray.atan2_with(&ray, &mut Context::new(5)?)?;
    /// assert_eq!(sector.decoration(), Decoration::Trv);
    /// let expected = (Some(Decimal::ZERO), Some(Decimal::new(15708, 4)));
    /// assert_eq!(sector.into_bounds(), Some(expected));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonzero angles have the work limits of [`crate::Interval::atan_with`].
    /// An empty result or a NaI needs no working precision.
    pub fn atan2_with(&self, x: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.is_nai() || x.is_nai() {
            return Ok(Self::nai());
        }
        let (Some(y), Some(horizontal)) = (self.as_bounds(), x.as_bounds()) else {
            return Ok(Self::empty());
        };
        let zero_y = self.contains(Decimal::ZERO);
        let negative_x = horizontal.0.is_none_or(|a| *a < Decimal::ZERO);
        let lower_negative = y.0.is_none_or(Decimal::is_sign_negative);
        let upper_negative = y.1.is_some_and(Decimal::is_sign_negative);
        let jump = negative_x && lower_negative != upper_negative;
        let cap = if zero_y && x.contains(Decimal::ZERO) {
            Decoration::Trv
        } else if jump {
            Decoration::Def
        } else if negative_x && zero_y {
            Decoration::Dac
        } else {
            Decoration::Com
        };
        let decoration = cap.min(self.decoration()).min(x.decoration());

        if let (Some(lo), Some(hi)) = y
            && lo.is_zero()
            && hi.is_zero()
        {
            if horizontal.0.is_some_and(Decimal::is_zero)
                && horizontal.1.is_some_and(Decimal::is_zero)
            {
                return Ok(Self::empty());
            }
            if !negative_x {
                let zeros = Bounds::new(lo.clone(), hi.clone())?;
                return Ok(Self::from(zeros.round_with(cx)?).weaken(decoration));
            }
        }
        let result = if jump {
            evaluate(cx, full_cut)?
        } else {
            evaluate(cx, |work| envelope(y, horizontal, work))?
        };
        Ok(Self::from(result).weaken(decoration))
    }
}
