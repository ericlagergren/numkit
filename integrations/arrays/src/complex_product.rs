//! Unconjugated products of independent Cartesian complex boxes.

use numkit::{Ball, Complex, Context, ConversionError, Decimal, Interval, Status};

use crate::{CheckedMatMul, DotElement, Error};

type Bounds = Complex<Interval<Decimal>>;
type Balls = Complex<Ball<Decimal>>;

/// Exact rectangular hull of a complex dot product.
///
/// Accepts `Complex<Interval<Decimal>>` and `Complex<Ball<Decimal>>`.
/// Each real or imaginary component ranges independently, including
/// when the same storage appears twice. Products use ordinary complex
/// multiplication without conjugation. For a Hermitian dot product of
/// balls, conjugate the first input before accumulation.
///
/// For (a + bi)(c + di), each of ac, bd, ad and bc attains its extrema
/// at endpoint pairs. The terms of ac − bd use disjoint variables, as
/// do the terms of ad + bc. Thus interval sums and differences give
/// the exact range of each component. A corner of the resulting box
/// need not be attainable as a single complex value.
///
/// Products and partial sums use exact decimal arithmetic. Nonzero
/// endpoints, centers and radii are limited to 4,096 digits and absolute
/// adjusted exponent 4,096 before alignment. Zeros are normalized.
/// This limit applies to the inputs, including when large terms cancel.
/// Finalization leaves the state available for reuse.
///
/// ```
/// use numkit::{Ball, Complex, Context, Decimal};
/// use numkit_arrays::ComplexBoxDot;
///
/// let real = Ball::new(Decimal::ONE, Decimal::ONE)?;
/// let imag = Ball::new(Decimal::ZERO, Decimal::ONE)?;
/// let z = Complex::new(real, imag);
/// let mut sum = ComplexBoxDot::default();
/// sum.add_ball_product(&z, &z)?;
/// let mut cx = Context::new(8)?;
/// let bounds = sum.finish_bounds(&mut cx)?;
/// // For independent a,c in [0,2] and b,d in [-1,1], ac - bd ranges from -1 to 5.
/// assert_eq!(bounds.re.as_bounds(), (&Decimal::from(-1), &Decimal::from(5)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct ComplexBoxDot {
    sum: Option<Bounds>,
}

fn bounded(x: &Decimal) -> Result<Decimal, ConversionError> {
    if x.is_zero() {
        return Ok(Decimal::ZERO);
    }
    if x.precision() > 4096 || x.adjusted().unsigned_abs() > 4096 {
        return Err(ConversionError::Range);
    }
    Ok(x.clone())
}

fn endpoints(x: &Bounds) -> Result<Bounds, ConversionError> {
    let checked = |a: &Interval<Decimal>| {
        let (lo, hi) = a.as_bounds();
        Interval::new(bounded(lo)?, bounded(hi)?)
    };
    Ok(Complex::new(checked(&x.re)?, checked(&x.im)?))
}

fn expand(z: &Balls, exact: &mut Context) -> Result<Bounds, ConversionError> {
    let mut axis = |x: &Ball<Decimal>| {
        Ball::new(bounded(x.center())?, bounded(x.radius())?)?.interval_with(exact)
    };
    Ok(Complex::new(axis(&z.re)?, axis(&z.im)?))
}

impl ComplexBoxDot {
    /// Add the ordinary product of two rectangles given by endpoints.
    ///
    /// # Errors
    ///
    /// Exceeding the input limits or exhausting exact arithmetic returns
    /// an error without changing the accumulator.
    pub fn add_product(&mut self, a: &Bounds, b: &Bounds) -> Result<(), ConversionError> {
        let mut exact = Context::UNLIMITED;
        self.accumulate(endpoints(a)?, endpoints(b)?, &mut exact)
    }

    /// Add the ordinary product of two Cartesian balls. Compute their
    /// exact endpoints before taking the component ranges.
    ///
    /// # Errors
    ///
    /// As for [`Self::add_product`], with input limits on each center
    /// and radius. Failure leaves the accumulator unchanged.
    pub fn add_ball_product(&mut self, a: &Balls, b: &Balls) -> Result<(), ConversionError> {
        let mut exact = Context::UNLIMITED;
        let a = expand(a, &mut exact)?;
        let b = expand(b, &mut exact)?;
        self.accumulate(a, b, &mut exact)
    }

    fn accumulate(
        &mut self,
        a: Bounds,
        b: Bounds,
        exact: &mut Context,
    ) -> Result<(), ConversionError> {
        let ac = a.re.mul_with(&b.re, exact)?;
        let bd = a.im.mul_with(&b.im, exact)?;
        let ad = a.re.mul_with(&b.im, exact)?;
        let bc = a.im.mul_with(&b.re, exact)?;
        let mut re = ac.sub_with(&bd, exact)?;
        let mut im = ad.add_with(&bc, exact)?;
        if let Some(sum) = &self.sum {
            re = re.add_with(&sum.re, exact)?;
            im = im.add_with(&sum.im, exact)?;
        }
        if exact.status().contains(Status::INEXACT) {
            return Err(ConversionError::Range);
        }
        self.sum = Some(Complex::new(re, im));
        Ok(())
    }

    /// Round the exact lower endpoints down and upper endpoints up.
    /// An empty sum gives the point zero. The context retains status
    /// from both components with its rounding direction unchanged.
    ///
    /// # Errors
    ///
    /// Fails if an endpoint cannot be represented in the context.
    pub fn finish_bounds(&self, cx: &mut Context) -> Result<Bounds, ConversionError> {
        if let Some(sum) = &self.sum {
            return Ok(Complex::new(sum.re.round_with(cx)?, sum.im.round_with(cx)?));
        }
        let zero = Interval::singleton(Decimal::ZERO)?.round_with(cx)?;
        Ok(Complex::new(zero.clone(), zero))
    }

    /// Recenter each exact interval with [`Ball::from_interval_with`].
    /// The radius includes the error of rounding the center and may
    /// enlarge the hull. An empty sum gives the point zero.
    ///
    /// # Errors
    ///
    /// Fails if a center or radius cannot be represented in the context.
    pub fn finish_balls(&self, cx: &mut Context) -> Result<Balls, ConversionError> {
        if let Some(sum) = &self.sum {
            return Ok(Complex::new(
                Ball::from_interval_with(sum.re.clone(), cx)?,
                Ball::from_interval_with(sum.im.clone(), cx)?,
            ));
        }
        let zero = Ball::from_interval_with(Interval::singleton(Decimal::ZERO)?, cx)?;
        Ok(Complex::new(zero.clone(), zero))
    }
}

impl DotElement for Bounds {
    type Accumulator = ComplexBoxDot;
    fn add_product(
        state: &mut Self::Accumulator,
        a: &Self,
        b: &Self,
    ) -> Result<(), ConversionError> {
        state.add_product(a, b)
    }
}

impl DotElement for Balls {
    type Accumulator = ComplexBoxDot;
    fn add_product(
        state: &mut Self::Accumulator,
        a: &Self,
        b: &Self,
    ) -> Result<(), ConversionError> {
        state.add_ball_product(a, b)
    }
}

/// Enclose each entry of an ordinary complex matrix product.
///
/// Both operands use the same rectangle representation. Interval inputs
/// give outward-rounded endpoints and ball inputs give recentered balls.
/// Use [`CheckedMatMul::checked_matmul`] with a [`ComplexBoxDot`] finalizer
/// to choose the other representation. Each occurrence varies independently,
/// even for overlapping views. Sharing a measurement can make this enclosure
/// wider than necessary.
///
/// ```
/// # #[cfg(feature="ndarray")] {
/// use ndarray::arr2;
/// use numkit::{Complex, Context, Decimal, Interval};
/// use numkit_arrays::VerifiedComplexMatMul;
///
/// let one = Interval::singleton(Decimal::ONE)?;
/// let a = arr2(&[[Complex::new(one.clone(), one)]]);
/// let mut cx = Context::new(8)?;
/// let square = a.verified_complex_matmul(&a, &mut cx)?;
/// assert_eq!(square[(0,0)].re, Interval::singleton(Decimal::ZERO)?);
/// assert_eq!(square[(0,0)].im, Interval::singleton(Decimal::from(2))?);
/// # }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub trait VerifiedComplexMatMul<Rhs, T: DotElement>: CheckedMatMul<Rhs, T, Item = T> {
    /// Enclose A B, with one exact rectangular accumulator per entry.
    ///
    /// # Errors
    ///
    /// Shape and capacity checks precede arithmetic. Input or finalization
    /// errors report the output index in storage order. No partial matrix
    /// escapes. Status raised before failure remains visible.
    fn verified_complex_matmul(&self, rhs: &Rhs, cx: &mut Context) -> Result<Self::Output, Error>;
}

impl<M, Rhs> VerifiedComplexMatMul<Rhs, Bounds> for M
where
    M: CheckedMatMul<Rhs, Bounds, Item = Bounds>,
{
    fn verified_complex_matmul(&self, rhs: &Rhs, cx: &mut Context) -> Result<Self::Output, Error> {
        self.checked_matmul(rhs, |dot| dot.finish_bounds(cx))
    }
}

impl<M, Rhs> VerifiedComplexMatMul<Rhs, Balls> for M
where
    M: CheckedMatMul<Rhs, Balls, Item = Balls>,
{
    fn verified_complex_matmul(&self, rhs: &Rhs, cx: &mut Context) -> Result<Self::Output, Error> {
        self.checked_matmul(rhs, |dot| dot.finish_balls(cx))
    }
}
