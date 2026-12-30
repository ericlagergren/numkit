//! Standard normal probabilities and inverse Gaussian functions.
//! Newton iteration only supplies candidates for directed forward tests.

use num_traits::ToPrimitive;

use super::Work;
use crate::{BigInt, Context, Decimal, Operand};

/// Evaluate the smaller probability directly, switching to the central
/// distance when subtracting from one could lose the significant digits.
enum Target {
    /// Solve erf(y) = d, for 0 ≤ d ≤ 1/2.
    Center(Decimal),
    /// Solve erfc(y) = t, for 0 ≤ t ≤ 1/2.
    Tail(Decimal),
}

impl Work {
    /// Use twice the requested places for the alternating series and
    /// cancellation in 1 − erf. Larger arguments use the tail fraction.
    const fn normal(p: usize) -> Self {
        Self::new(2 * (p + 48))
    }

    /// Return the integer part of the square for the fraction, if needed.
    fn tail_square(&self, z: &BigInt) -> Option<u64> {
        let square = (z >> self.bits()).to_u64().unwrap_or(u64::MAX);
        (square >= (self.places / 2) as u64).then_some(square)
    }

    /// Newton correction for −ln(erfc(y)) = target. In the tail the
    /// exponential cancels in the derivative, leaving just 2D.
    fn tail_step(&self, y: &BigInt, target: &BigInt, root_pi: &BigInt) -> Option<BigInt> {
        let z = self.mul(y, y);
        if let Some(square) = self.tail_square(&z) {
            let d = self.tail_denominator(y, square);
            let log = self.ln(&self.decimal(&self.mul(root_pi, &d)));
            return Some(self.div(&(z + log - target), &(d << 1usize)));
        }
        let c = self.one() - self.mul(y, &self.erf_factor(&z));
        if c <= BigInt::ZERO {
            return None;
        }
        let residual = -self.ln(&self.decimal(&c)) - target;
        let exp = self.fixed(&self.exp(&-z));
        if exp == BigInt::ZERO {
            return None;
        }
        Some(self.mul(
            &residual,
            &self.div(&self.mul(root_pi, &c), &(exp << 1usize)),
        ))
    }

    /// Invert on the positive half-line. The tail seed follows from
    /// erfc(y) ≤ exp(−y²). For the center, y ≈ √π d / 2.
    fn invert(&self, target: &Target, p: usize) -> Option<BigInt> {
        let root_pi = self.sqrt(&self.pi());
        let (value, mut y, lost) = match target {
            Target::Center(d) => {
                let value = self.fixed(d);
                let y = self.mul(&value, &root_pi) >> 1usize;
                (value, y, (-d.adjusted()) as usize)
            }
            Target::Tail(t) => {
                let value = -self.ln(t);
                let y = self.sqrt(&value);
                (value, y, 0)
            }
        };
        for _ in 0..(p.ilog2() + 16) {
            let step = match target {
                Target::Tail(_) => self.tail_step(&y, &value, &root_pi)?,
                Target::Center(_) => {
                    let square = self.mul(&y, &y);
                    let residual = self.mul(&y, &self.erf_factor(&square)) - &value;
                    let exp = self.fixed(&self.exp(&square));
                    self.mul(&residual, &self.mul(&exp, &root_pi)) >> 1usize
                }
            };
            y -= &step;
            if y <= BigInt::ZERO {
                return None;
            }
            if self.below(&step, p + lost + 18) {
                return Some(y);
            }
        }
        None
    }
}

impl Context {
    /// Standard normal cumulative distribution function.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// assert_eq!(cx.normal_cdf(&Decimal::ONE).to_string(), "0.84134475");
    /// assert_eq!(cx.normal_inv(&Decimal::new(5, 1)), Decimal::ZERO);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn normal_cdf(&mut self, x: &impl Operand) -> Decimal {
        self.normal_cdf_certified(&x.as_decimal())
    }

    /// Standard normal survival probability P(Z > x), evaluated as Φ(−x).
    /// A positive x uses the small tail directly.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let x = Decimal::from(10);
    /// assert_eq!(cx.normal_cdf(&x), Decimal::ONE);
    /// assert_eq!(cx.normal_sf(&x).to_string(), "7.6198530E-24");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn normal_sf(&mut self, x: &impl Operand) -> Decimal {
        self.normal_sf_certified(&x.as_decimal())
    }

    /// Standard normal density exp(−x²/2) / √(2π).
    /// Both infinities give positive zero. All finite inputs, including
    /// zero, require finite precision. An exact context returns a quiet NaN
    /// with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// assert_eq!(cx.normal_pdf(&Decimal::ZERO).to_string(), "0.39894228");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn normal_pdf(&mut self, x: &impl Operand) -> Decimal {
        self.normal_pdf_certified(&x.as_decimal())
    }

    /// Standard normal quantile. At zero or one returns the signed
    /// infinity and signals division by zero. Outside [0, 1] signals invalid
    /// operation.
    pub fn normal_inv(&mut self, p: &impl Operand) -> Decimal {
        self.normal_inv_certified(&p.as_decimal())
    }

    /// Inverse complementary error function on [0, 2]. Endpoints
    /// signal division by zero.
    pub fn erfc_inv(&mut self, x: &impl Operand) -> Decimal {
        self.erfc_inv_certified(&x.as_decimal())
    }

    /// Inverse error function on [−1, 1], preserving signed zero.
    /// Endpoints signal division by zero. Outside the domain signals invalid
    /// operation.
    pub fn erf_inv(&mut self, x: &impl Operand) -> Decimal {
        self.erf_inv_certified(&x.as_decimal())
    }

    /// Estimate the inverse on a positive central or tail argument.
    /// The caller must independently verify the enclosing probes.
    pub(in crate::math) fn gaussian_seed(&mut self, x: Decimal, tail: bool) -> Option<Decimal> {
        let w = Work::normal(self.p);
        if !tail && x.adjusted() < -(self.p as i64 + 48) {
            let factor = w.decimal(&(w.sqrt(&w.pi()) >> 1usize));
            return Some(Decimal::raw(
                false,
                x.coeff.mul(&factor.coeff),
                x.exp + factor.exp,
            ));
        }
        let target = if tail {
            Target::Tail(x)
        } else {
            Target::Center(x)
        };
        let y = w.invert(&target, self.p)?;
        Some(w.decimal(&y))
    }
}
