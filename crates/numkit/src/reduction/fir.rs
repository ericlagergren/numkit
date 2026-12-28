//! Streaming FIR and IIR filters using exact products and one final rounding.

use super::Bins;
use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DecimalClassify,
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status,
    bounded::{Value, product_256},
    traits::decompose::formats,
};

/// A streaming finite impulse response filter over bounded decimals.
///
/// Supply taps in increasing order of delay. The first tap multiplies
/// the current sample. A push produces one output immediately using
/// the current and up to n−1 preceding accepted samples. At startup
/// omitted products do not affect the preferred exponent or zero sign.
/// Each output rounds once from exact products. The caller owns the
/// taps and the history buffer. This filter never allocates.
///
/// ```
/// use numkit::{Fir, Fixed64};
/// type Sample = Fixed64<2>;
/// // Half the current sample plus half the previous sample.
/// let taps = [Sample::from_raw(50); 2];
/// let mut history = [Sample::from_raw(0)];
/// let mut filter = Fir::new(&taps, &mut history)?;
/// assert_eq!(filter.push(Sample::from_raw(3))?.raw(), 2);
/// assert_eq!(filter.push(Sample::from_raw(1))?.raw(), 2);
/// filter.reset();
/// assert_eq!(filter.push(Sample::from_raw(1))?.raw(), 0);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Debug)]
pub struct Fir<'a, T> {
    /// Nonempty coefficients from newest to oldest sample.
    taps: &'a [T],
    /// Exactly n−1 slots, with initial contents ignored.
    history: Delay<'a, T>,
}

/// A finite circular delay line shared by FIR and IIR filters.
#[derive(Debug)]
struct Delay<'a, T> {
    /// Caller storage limited to the configured delay.
    history: &'a mut [T],
    /// Slot for the next successful push.
    next: usize,
    /// Number of initialized observations available for the next dot product.
    active: usize,
}

impl<'a, T: DecimalClassify + Copy> Fir<'a, T> {
    /// Borrow n finite taps and the first n−1 history slots. The buffer
    /// may be longer. Its initial contents and any extra slots are ignored.
    ///
    /// # Errors
    ///
    /// Empty taps give [`ConversionError::Invalid`], short history gives
    /// [`ConversionError::Range`] and a nonfinite coefficient gives
    /// [`ConversionError::NonFinite`]. Construction never writes the buffer.
    pub fn new(taps: &'a [T], history: &'a mut [T]) -> Result<Self, ConversionError> {
        let delay = taps.len().checked_sub(1).ok_or(ConversionError::Invalid)?;
        let history = Delay::new(history, delay)?;
        if !taps.iter().all(T::is_finite) {
            return Err(ConversionError::NonFinite);
        }
        Ok(Self { taps, history })
    }

    /// Forget all preceding samples without clearing the borrowed buffer.
    pub const fn reset(&mut self) {
        self.history.reset();
    }

    /// Compute each product in full precision and accumulate it into
    /// signed windows. The delay line remains untouched until final
    /// rounding succeeds. Each occupied window can require a replay.
    fn dot(
        &self,
        x: T,
        mode: Rounding,
        decode: fn(T) -> Option<Value>,
        feedback: impl Iterator<Item = (T, T)> + Clone,
    ) -> Result<Value, ConversionError> {
        let newest = core::iter::once(x).chain(self.history.previous());
        let pairs = self
            .taps
            .iter()
            .copied()
            .zip(newest)
            .map(|(a, b)| (a, b, false))
            .chain(feedback.map(|(a, b)| (a, b, true)))
            .map(|(a, b, subtract)| {
                let a = decode(a).ok_or(ConversionError::NonFinite)?;
                let mut b = decode(b).ok_or(ConversionError::NonFinite)?;
                // Toggle the decoded sign, so a signed minimum never
                // needs a positive representation in the sample type.
                b.neg ^= subtract;
                Ok::<_, ConversionError>((a, b))
            });
        let mut low = i64::MAX;
        let mut signs = 0;
        for pair in pairs.clone() {
            let (a, b) = pair?;
            low = low.min(a.e + b.e);
            signs |= if a.neg ^ b.neg { 2 } else { 1 };
        }
        let mut bins = Bins::new(low);
        loop {
            for pair in pairs.clone() {
                let (a, b) = pair?;
                bins.add(Value::new(a.neg ^ b.neg, product_256(a.m, b.m), a.e + b.e));
            }
            if !bins.advance() {
                break;
            }
        }
        let (head, neg) = bins.finish(signs, mode);
        Ok(head.value(neg, low))
    }
}

impl<'a, T: Copy> Delay<'a, T> {
    /// Reserve the requested prefix, ignoring its initial contents.
    fn new(history: &'a mut [T], len: usize) -> Result<Self, ConversionError> {
        let history = history.get_mut(..len).ok_or(ConversionError::Range)?;
        Ok(Self {
            history,
            next: 0,
            active: 0,
        })
    }

    /// Retain the borrowed storage but discard all observed entries.
    const fn reset(&mut self) {
        self.next = 0;
        self.active = 0;
    }

    /// Newest observation first, stopping before unused storage.
    fn previous(&self) -> impl Iterator<Item = T> + Clone {
        let (start, end) = self.history.split_at(self.next);
        start
            .iter()
            .rev()
            .chain(end.iter().rev())
            .take(self.active)
            .copied()
    }

    /// Commit a sample to the circular delay line. Zero-length delays
    /// have no history slots.
    fn record(&mut self, x: T) {
        if let Some(target) = self.history.get_mut(self.next) {
            *target = x;
            self.next += 1;
            if self.next == self.history.len() {
                self.next = 0;
            }
            self.active = self.history.len().min(self.active + 1);
        }
    }
}

/// Apply the destination's native final rounding and overflow policy.
macro_rules! filter {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $kind:ident) => {
        impl$(<$(const $s:i16),+>)? Fir<'_,$t$(<$($s),+>)?> $(where (): crate::NumericPrecision<$prec>)? {
            /// Accept one sample and round its output to nearest, ties
            /// to even. Use `push_round` for explicit mode and flags.
            ///
            /// # Errors
            ///
            /// Nonfinite samples and unrepresentable fixed or runtime
            /// results leave history unchanged. IEEE overflow accepts
            /// the sample and returns the rounded IEEE result.
            pub fn push(&mut self,x:$t$(<$($s),+>)?)->Result<$t$(<$($s),+>)?,ConversionError>{
                Ok(self.push_round(x,Rounding::HalfEven)?.0)
            }

            /// Accept one sample and return the rounded output plus
            /// conditions from this dot product alone.
            ///
            /// # Errors
            ///
            /// Nonfinite input gives [`ConversionError::NonFinite`].
            /// An unrepresentable fixed or runtime result gives
            /// [`ConversionError::Range`]. On error neither the sample
            /// nor any change to history is committed. IEEE overflow
            /// returns the IEEE result and flags and accepts the sample.
            pub fn push_round(&mut self,x:$t$(<$($s),+>)?,mode:Rounding)->Result<($t$(<$($s),+>)?,Status),ConversionError>{
                let value=self.dot(x,mode,<$t$(<$($s),+>)?>::finite_value,core::iter::empty())?;
                let result=<$t$(<$($s),+>)?>::finish_reduction(value,mode)?;
                self.history.record(x);
                Ok(result)
            }
        }
    };
}
formats!(filter);

/// A normalized direct-form I filter using two borrowed delay lines.
///
/// Supply feedforward taps b₀ through bₘ and feedback taps a₁ through
/// aₙ. The leading denominator coefficient a₀ is implicitly one.
/// Each output is the once-rounded sum of observed feedforward products
/// **minus** the observed feedback products. Only accepted, rounded
/// outputs enter the feedback line. Stability depends on the coefficients
/// and rounding. This filter never allocates.
///
/// ```
/// use numkit::{Fixed64, Iir};
/// type T = Fixed64<2>;
/// // y[t] = (x[t] + y[t−1]) / 2, rounded to cents.
/// let b = [T::from_raw(50)];
/// let a = [T::from_raw(-50)];
/// let mut outputs = [T::from_raw(0)];
/// let mut f = Iir::new(&b, &a, &mut [], &mut outputs)?;
/// assert_eq!(f.push(T::from_raw(100))?.raw(), 50);
/// assert_eq!(f.push(T::from_raw(100))?.raw(), 75);
/// assert_eq!(f.push(T::from_raw(100))?.raw(), 88);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Debug)]
pub struct Iir<'a, T> {
    /// Feedforward taps and previous accepted input samples.
    forward: Fir<'a, T>,
    /// Coefficients of past outputs, omitting the implicit leading one.
    feedback: &'a [T],
    /// Previous finite, rounded outputs.
    outputs: Delay<'a, T>,
}

impl<'a, T: DecimalClassify + Copy> Iir<'a, T> {
    /// Borrow finite taps in increasing order of delay. For m+1
    /// feedforward and n feedback taps reserve m input slots and n
    /// output slots. Initial contents and extra slots are ignored.
    /// Feedback may be empty. Overflow always rejects a sample, even
    /// in this case, to maintain finite state.
    ///
    /// # Errors
    ///
    /// Empty feedforward taps give [`ConversionError::Invalid`], short
    /// history gives [`ConversionError::Range`] and nonfinite taps give
    /// [`ConversionError::NonFinite`]. Construction never writes history.
    pub fn new(
        feedforward: &'a [T],
        feedback: &'a [T],
        input_history: &'a mut [T],
        output_history: &'a mut [T],
    ) -> Result<Self, ConversionError> {
        let forward = Fir::new(feedforward, input_history)?;
        let outputs = Delay::new(output_history, feedback.len())?;
        if !feedback.iter().all(T::is_finite) {
            return Err(ConversionError::NonFinite);
        }
        Ok(Self {
            forward,
            feedback,
            outputs,
        })
    }

    /// Forget both input and output histories without clearing either buffer.
    pub const fn reset(&mut self) {
        self.forward.reset();
        self.outputs.reset();
    }
}

/// Adapt final projection to each bounded format.
macro_rules! recursive_filter {
    ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $kind:ident) => {
        impl$(<$(const $s:i16),+>)? Iir<'_,$t$(<$($s),+>)?> $(where (): crate::NumericPrecision<$prec>)? {
            /// Compute and store one output with nearest, ties-to-even rounding.
            ///
            /// # Errors
            ///
            /// Nonfinite input or output overflow leaves both histories
            /// unchanged, as with `push_round`.
            pub fn push(&mut self,x:$t$(<$($s),+>)?)->Result<$t$(<$($s),+>)?,ConversionError>{
                Ok(self.push_round(x,Rounding::HalfEven)?.0)
            }

            /// Round the exact recurrence once and commit that rounded
            /// output for feedback. Return flags for this sample alone.
            ///
            /// # Errors
            ///
            /// A nonfinite sample gives [`ConversionError::NonFinite`].
            /// A result outside the destination range or IEEE overflow
            /// gives [`ConversionError::Range`], even if the rounding mode
            /// would select a finite endpoint. Errors preserve both
            /// history buffers and their positions.
            pub fn push_round(&mut self,x:$t$(<$($s),+>)?,mode:Rounding)->Result<($t$(<$($s),+>)?,Status),ConversionError>{
                let feedback=self.feedback.iter().copied().zip(self.outputs.previous());
                let value=self.forward.dot(x,mode,<$t$(<$($s),+>)?>::finite_value,feedback)?;
                let (y,flags)=<$t$(<$($s),+>)?>::finish_reduction(value,mode)?;
                if flags.contains(Status::OVERFLOW) || !y.is_finite(){
                    return Err(ConversionError::Range);
                }
                self.forward.history.record(x);
                self.outputs.record(y);
                Ok((y,flags))
            }
        }
    };
}
formats!(recursive_filter);
