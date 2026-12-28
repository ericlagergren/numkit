//! Cancellative operations compare the exact widths before rounding.

use crate::{
    Context, ConversionError, Decimal, Decoration, ExtendedInterval, Interval, Rounding,
    Rounding::{Ceiling, Floor},
    ball::sum_sign,
    interval::directed,
};

/// Two finite bounds borrowed without copying the coefficients.
type Bounds<'a> = (&'a Decimal, &'a Decimal);

/// Recover a finite interval. An absent result means the second
/// interval is wider, independently of any rounding or exponent limits.
fn recover(
    (a, b): Bounds<'_>,
    (c, d): Bounds<'_>,
    add: bool,
    cx: &mut Context,
) -> Result<Option<Interval<Decimal>>, ConversionError> {
    // Exact sign of (b - a) - (d - c). The digit streams skip gaps
    // without aligning the endpoints or materializing either width.
    if sum_sign([(b, 1), (a, -1), (d, -1), (c, 1)]).is_lt() {
        return Ok(None);
    }
    let mut bound = |x: &Decimal, y: &Decimal, mode: Rounding| {
        directed(cx, mode, |work| {
            // A lone zero should not force an enormous preferred
            // exponent shift. Use arithmetic for two signed zeros.
            match (x.is_zero(), y.is_zero()) {
                (false, true) => work.round(x),
                (true, false) if add => work.round(y),
                (true, false) => work.minus(y),
                _ if add => work.add(x, y),
                _ => work.sub(x, y),
            }
        })
    };
    let (left, right) = if add { (d, c) } else { (c, d) };
    Interval::new(bound(a, left, Floor)?, bound(b, right, Ceiling)?).map(Some)
}

impl Interval<Decimal> {
    /// Recover an interval z with z + b equal to `self` before rounding.
    /// Round the recovered endpoints outward in the supplied context.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::new(Decimal::from(11), Decimal::from(14))?;
    /// let b = Interval::new(Decimal::from(10), Decimal::from(11))?;
    /// let z = x.cancel_sub_with(&b, &mut Context::new(3)?)?;
    /// assert_eq!(z.into_bounds(), (Decimal::ONE, Decimal::from(3)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A strictly wider `b` returns [`ConversionError::Invalid`] before
    /// updating the context. Both recovered bounds must fit.
    pub fn cancel_sub_with(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        recover(self.as_bounds(), b.as_bounds(), false, cx)?.ok_or(ConversionError::Invalid)
    }

    /// Recover an interval z with z − b equal to `self` before rounding.
    /// Round the recovered endpoints outward in the supplied context.
    ///
    /// # Errors
    ///
    /// The exact width and range restrictions of [`Self::cancel_sub_with`] apply.
    pub fn cancel_add_with(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        recover(self.as_bounds(), b.as_bounds(), true, cx)?.ok_or(ConversionError::Invalid)
    }
}

impl ExtendedInterval<Decimal> {
    /// Recover an interval z with z + b equal to `self` before rounding.
    /// A wider `b` gives the entire line. An empty `self` gives empty
    /// if `b` is empty or bounded. Other empty or unbounded cases give
    /// the entire line. Either NaI propagates. Every valid result has
    /// [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Both recovered finite bounds must fit the context.
    pub fn cancel_sub_with(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.cancel_with(b, false, cx)
    }

    /// Recover an interval z with z − b equal to `self` before rounding.
    /// Empty, unbounded, wider and NaI operands follow
    /// [`Self::cancel_sub_with`]. Every valid result has [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Both recovered finite bounds must fit the context.
    pub fn cancel_add_with(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.cancel_with(b, true, cx)
    }

    /// Reduce to finite endpoints without treating absent bounds as numbers.
    fn cancel_with(&self, b: &Self, add: bool, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.is_nai() || b.is_nai() {
            return Ok(Self::nai());
        }
        let z = match (self.as_bounds(), b.as_bounds()) {
            (Some((Some(l), Some(h))), Some((Some(c), Some(d)))) => {
                recover((l, h), (c, d), add, cx)?.map_or_else(Self::entire, Self::from)
            }
            (None, None | Some((Some(_), Some(_)))) => Self::empty(),
            _ => Self::entire(),
        };
        Ok(z.weaken(Decoration::Trv))
    }
}
