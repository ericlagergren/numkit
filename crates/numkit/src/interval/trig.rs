//! Closed radian intervals. Count quadrant boundaries exactly without
//! forming a huge quotient by π/2. See docs/interval-trig.md.

use super::{Interval, IntervalEndpoint, finite, max, min};
use crate::{
    ConversionError, DecimalTrigRound, Fixed32,
    Rounding::{Ceiling, Floor},
    Status,
    elementary::Trig,
};

#[cfg(feature = "alloc")]
mod decimal;

/// Each endpoint supplies both the quadrant and two outward enclosures.
#[derive(Clone, Copy)]
struct Point<T> {
    /// Floor of 2x/π modulo four.
    quadrant: u8,
    /// Directed sine at the endpoint.
    sin: Interval<T>,
    /// Directed cosine at the endpoint.
    cos: Interval<T>,
}

mod decorated;

/// A bounded arc spanning fewer than four quadrant boundaries.
struct Arc<T> {
    /// Starting quadrant and outward endpoint values.
    left: Point<T>,
    /// Ending quadrant and outward endpoint values.
    right: Point<T>,
    /// Number of boundaries crossed in increasing angular order.
    count: u8,
}

impl<T> Arc<T> {
    /// Does the arc enter this quadrant?
    const fn crosses(&self, axis: u8) -> bool {
        let distance = (4 + axis - self.left.quadrant) % 4;
        distance > 0 && distance <= self.count
    }

    /// Only entry into quadrants one and three can cross a pole.
    const fn poles(&self) -> u8 {
        self.crosses(1) as u8 + self.crosses(3) as u8
    }
}

/// The upper neighbor of an inexact floor is the ceiling, including
/// across a decade or at the least subnormal.
fn enclosure<T: DecimalTrigRound>(
    (value, flags): (T, Status),
) -> Result<Interval<T>, ConversionError> {
    let lo = finite((value, flags))?;
    let hi = if flags.contains(Status::INEXACT) {
        lo.next_up()
    } else {
        lo
    };
    Ok(Interval { lo, hi })
}

/// Only zero can lie exactly on an axis. Assign ±0 to quadrant zero.
/// A negative nonzero result always has a strictly negative floor.
fn point<T: DecimalTrigRound>(x: T) -> Result<Point<T>, ConversionError> {
    let (sin, cos) = x.sin_cos_round(Floor);
    let (sin, cos) = (enclosure(sin)?, enclosure(cos)?);
    let quadrant = match (sin.lo < T::ZERO, cos.lo < T::ZERO) {
        (false, false) => 0,
        (false, true) => 1,
        (true, true) => 2,
        (true, false) => 3,
    };
    Ok(Point { quadrant, sin, cos })
}

impl<T: IntervalEndpoint + DecimalTrigRound> Interval<T> {
    /// Enclose the sine of every angle in the interval, in radians.
    ///
    /// # Errors
    ///
    /// Rejects undecidable endpoint rounding.
    pub fn try_sin(self) -> Result<Self, ConversionError> {
        self.trig(Trig::Sin)
    }

    /// Enclose the cosine of every angle in the interval, in radians.
    ///
    /// # Errors
    ///
    /// Rejects undecidable endpoint rounding.
    pub fn try_cos(self) -> Result<Self, ConversionError> {
        self.trig(Trig::Cos)
    }

    /// Enclose the tangent of every angle in the interval, in radians.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for an interval containing a
    /// pole. Rejects overflow and undecidable endpoint rounding.
    ///
    /// ```
    /// use numkit::{Bid64, ConversionError, Interval};
    /// let x = Interval::new(Bid64::ONE, Bid64::parse_exact("2")?)?;
    /// assert_eq!(x.try_sin()?.bounds().1, Bid64::ONE);
    /// assert_eq!(x.try_tan(), Err(ConversionError::Invalid));
    /// # Ok::<(), ConversionError>(())
    /// ```
    pub fn try_tan(self) -> Result<Self, ConversionError> {
        self.trig(Trig::Tan)
    }

    /// Crossing four quadrant boundaries reaches both extrema of each
    /// component and at least one tangent pole.
    fn all_axes(op: Trig) -> Result<Self, ConversionError> {
        match op {
            Trig::Tan => Err(ConversionError::Invalid),
            Trig::Sin | Trig::Cos => Self::new(T::ONE.try_neg()?, T::ONE),
        }
    }

    /// Return None when the interval reaches all four axes.
    fn quadrants(self) -> Result<Option<Arc<T>>, ConversionError> {
        // A width rounding up to seven already exceeds 2π, including
        // overflow. Avoid reducing either endpoint in this case.
        let (width, flags) = self.hi.sub_round(self.lo, Ceiling);
        if flags.contains(Status::OVERFLOW)
            || width >= T::try_from_exact(&Fixed32::<0>::from_raw(7))?
        {
            return Ok(None);
        }
        let a = point(self.lo)?;
        let b = if self.lo.total_cmp(&self.hi).is_eq() {
            a
        } else {
            point(self.hi)?
        };
        // Width < 7 permits at most five crossings. Zero or one requires
        // width < π, while four or five requires width > 3π/2.
        let count = (4 + b.quadrant - a.quadrant) % 4;
        if count < 2 && width >= T::try_from_exact(&Fixed32::<0>::from_raw(4))? {
            return Ok(None);
        }
        Ok(Some(Arc {
            left: a,
            right: b,
            count,
        }))
    }

    /// Include all extrema between the endpoints, rejecting poles.
    fn trig(self, op: Trig) -> Result<Self, ConversionError> {
        let Some(arc) = self.quadrants()? else {
            return Self::all_axes(op);
        };
        let (a, b) = (arc.left, arc.right);
        let (left, right, peak) = match op {
            Trig::Sin => (a.sin, b.sin, 1),
            Trig::Cos => (a.cos, b.cos, 0),
            Trig::Tan => {
                if arc.poles() != 0 {
                    return Err(ConversionError::Invalid);
                }
                return Self::new(
                    finite(self.lo.tan_round(Floor))?,
                    finite(self.hi.tan_round(Ceiling))?,
                );
            }
        };
        let lo = if arc.crosses(peak + 2) {
            T::ONE.try_neg()?
        } else {
            min(left.lo, right.lo)
        };
        let hi = if arc.crosses(peak) {
            T::ONE
        } else {
            max(right.hi, left.hi)
        };
        Self::new(lo, hi)
    }
}
