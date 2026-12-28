//! Finite reductions with exact dyadic intermediates and one final rounding.

use num_integer::Integer;

use super::{Context, Float};
use crate::{
    BigUint, ConversionError, NumInterpolate, NumMean, NumMoments, NumNorm, NumQuadrature,
    NumWeightedMean, Population, Quadrature, Rounding, Status,
};

/// Checked reduction result.
type Result<T> = core::result::Result<T, ConversionError>;

/// Default, directed and exact forms of each slice reduction.
macro_rules! reductions {
    ($trait:ident; $($name:ident, $round:ident, $exact:ident, $t:ident, $tr:ident, $te:ident ($($arg:ident : $ty:ty),+);)+) => {
        impl Float {
            $(
                #[doc=concat!("Evaluate [`Context::",stringify!($name),"`] at default precision.")]
                ///
                /// # Errors
                ///
                /// Rejects invalid samples and excessive expansions.
                pub fn $name($($arg:$ty),+)->Result<Self>{Context::default().$name($($arg),+)}
                #[doc=concat!("Directed [`Self::",stringify!($name),"`] with final flags.")]
                ///
                /// # Errors
                ///
                /// Rejects invalid samples and excessive expansions.
                pub fn $round($($arg:$ty,)+ mode:Rounding)->Result<(Self,Status)>{
                    let mut cx=Context::DEFAULT.with_rounding(mode);
                    Ok((cx.$name($($arg),+)?,cx.status()))
                }
                #[doc=concat!("Exact [`Self::",stringify!($name),"`].")]
                ///
                /// # Errors
                ///
                /// Additionally rejects inexact results.
                pub fn $exact($($arg:$ty),+)->Result<Self>{
                    let mut cx=Context::UNLIMITED;
                    cx.$name($($arg),+)
                }
            )+
        }
        impl $trait for Float {
            $(
                fn $t($($arg:$ty),+)->Result<Self>{Self::$name($($arg),+)}
                fn $tr($($arg:$ty,)+mode:Rounding)->Result<(Self,Status)>{Self::$round($($arg,)+mode)}
                fn $te($($arg:$ty),+)->Result<Self>{Self::$exact($($arg),+)}
            )+
        }
    };
}

reductions!(NumMean; mean, mean_round, mean_exact, try_mean, try_mean_round, try_mean_exact(xs:&[Self]););
reductions!(NumWeightedMean; weighted_mean,weighted_mean_round,weighted_mean_exact,try_weighted_mean,try_weighted_mean_round,try_weighted_mean_exact(xs:&[Self],weights:&[Self]););
reductions!(NumNorm;
    norm_l1,norm_l1_round,norm_l1_exact,try_norm_l1,try_norm_l1_round,try_norm_l1_exact(xs:&[Self]);
    norm_l2,norm_l2_round,norm_l2_exact,try_norm_l2,try_norm_l2_round,try_norm_l2_exact(xs:&[Self]);
    norm_inf,norm_inf_round,norm_inf_exact,try_norm_inf,try_norm_inf_round,try_norm_inf_exact(xs:&[Self]);
    sum_squares,sum_squares_round,sum_squares_exact,try_sum_squares,try_sum_squares_round,try_sum_squares_exact(xs:&[Self]);
    mean_square,mean_square_round,mean_square_exact,try_mean_square,try_mean_square_round,try_mean_square_exact(xs:&[Self]);
    rms,rms_round,rms_exact,try_rms,try_rms_round,try_rms_exact(xs:&[Self]);
);
reductions!(NumMoments;
    variance,variance_round,variance_exact,try_variance,try_variance_round,try_variance_exact(xs:&[Self],p:Population);
    std_dev,std_dev_round,std_dev_exact,try_std_dev,try_std_dev_round,try_std_dev_exact(xs:&[Self],p:Population);
    covariance,covariance_round,covariance_exact,try_covariance,try_covariance_round,try_covariance_exact(xs:&[Self],ys:&[Self],p:Population);
);

impl NumInterpolate for Float {
    fn try_interpolate_round(
        &self,
        a: &(Self, Self),
        b: &(Self, Self),
        mode: Rounding,
    ) -> Result<(Self, Status)> {
        let mut cx = Context::DEFAULT.with_rounding(mode);
        Ok((cx.interpolate(self, a, b)?, cx.status()))
    }
    fn try_interpolate_exact(&self, a: &(Self, Self), b: &(Self, Self)) -> Result<Self> {
        let mut cx = Context::UNLIMITED;
        cx.interpolate(self, a, b)
    }
}

impl NumQuadrature for Float {
    fn try_integrate_round(
        xs: &[Self],
        step: Self,
        rule: Quadrature,
        mode: Rounding,
    ) -> Result<(Self, Status)> {
        let mut cx = Context::DEFAULT.with_rounding(mode);
        Ok((cx.integrate(xs, &step, rule)?, cx.status()))
    }
    fn try_integrate_exact(xs: &[Self], step: Self, rule: Quadrature) -> Result<Self> {
        let mut cx = Context::UNLIMITED;
        cx.integrate(xs, &step, rule)
    }
}

/// Check inputs before unbounded arithmetic so a resource error remains
/// distinct from an infinite or NaN sample.
fn finite(xs: &[Float]) -> Result<()> {
    if xs.iter().all(Float::is_finite) {
        Ok(())
    } else {
        Err(ConversionError::NonFinite)
    }
}

/// Keep sums and dot products in the wider intermediate exponent range.
fn sum(xs: &[Float]) -> Float {
    let mut c = Context::ACCUMULATOR;
    xs.iter().fold(Float::ZERO, |s, x| c.add(&s, x))
}

/// Accumulate the dot product without rounding the individual products.
fn dot(xs: &[Float], ys: &[Float]) -> Float {
    let mut c = Context::ACCUMULATOR;
    xs.iter()
        .zip(ys)
        .fold(Float::ZERO, |s, (x, y)| c.fma(x, y, &s))
}

impl Context {
    /// Divide an exact accumulator, optionally taking its square root
    /// before rounding. Retain both integer remainders in that case.
    fn ratio(&mut self, n: Float, d: Float, root: bool) -> Result<Float> {
        if !n.is_finite() || !d.is_finite() {
            return Err(ConversionError::Range);
        }
        if d.is_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        let x = if !root || n.is_zero() {
            self.div(&n, &d)
        } else if self.exact {
            let mut wide = Self::ACCUMULATOR;
            let q = wide.div(&n, &d);
            self.raise(wide.status());
            self.sqrt(&q)
        } else {
            let exp = (n.adjusted() - d.adjusted() - 1).div_euclid(2) - self.precision() as i64;
            let shift = n.exp - d.exp - 2 * exp;
            let (v, r) = (n.sig << shift.max(0)).div_rem(&(d.sig << (-shift).max(0)));
            let q = v.sqrt();
            let tail = r != BigUint::ZERO || &q * &q != v;
            self.finish(false, q, exp, tail)
        };
        if x.is_nan() {
            return Err(if self.exact {
                ConversionError::Inexact
            } else {
                ConversionError::Range
            });
        }
        Ok(x)
    }

    /// Arithmetic mean.
    ///
    /// # Errors
    ///
    /// Rejects empty or nonfinite input and unrepresentable exact results.
    pub fn mean(&mut self, xs: &[Float]) -> Result<Float> {
        if xs.is_empty() {
            return Err(ConversionError::Invalid);
        }
        finite(xs)?;
        if let [a, b] = xs {
            // Fuse the factor of 1/2 so even widely separated samples
            // can use the bounded addition kernel at finite precision.
            let half = |x: &Float| Float::finite(x.neg, x.sig.clone(), x.exp - 1);
            let z = self.add(&half(a), &half(b));
            return if z.is_finite() {
                Ok(z)
            } else {
                Err(ConversionError::Range)
            };
        }
        self.ratio(sum(xs), Float::from(xs.len()), false)
    }

    /// Divide the exact dot product by the signed weight sum.
    ///
    /// # Errors
    ///
    /// Rejects empty, mismatched or nonfinite inputs, zero weight totals and excessive expansions.
    pub fn weighted_mean(&mut self, xs: &[Float], weights: &[Float]) -> Result<Float> {
        if xs.is_empty() || xs.len() != weights.len() {
            return Err(ConversionError::Invalid);
        }
        finite(xs)?;
        finite(weights)?;
        self.ratio(dot(xs, weights), sum(weights), false)
    }

    /// Evaluate the line through two points.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite coordinates, vertical lines and excessive expansions.
    pub fn interpolate(
        &mut self,
        x: &Float,
        a: &(Float, Float),
        b: &(Float, Float),
    ) -> Result<Float> {
        if ![x, &a.0, &a.1, &b.0, &b.1].iter().all(|v| v.is_finite()) {
            return Err(ConversionError::NonFinite);
        }
        let mut c = Self::ACCUMULATOR;
        let u = c.sub(&b.0, x);
        let v = c.sub(x, &a.0);
        self.ratio(c.mul_add_mul(&a.1, &u, &b.1, &v), c.sub(&b.0, &a.0), false)
    }

    /// Uniform-grid quadrature.
    ///
    /// # Errors
    ///
    /// Rejects malformed grids, nonfinite samples and excessive expansions.
    pub fn integrate(&mut self, xs: &[Float], step: &Float, rule: Quadrature) -> Result<Float> {
        let d = rule.divisor(xs.len());
        if d == 0 {
            return Err(ConversionError::Invalid);
        }
        finite(xs)?;
        if !step.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        let mut c = Self::ACCUMULATOR;
        let total = xs.iter().enumerate().fold(Float::ZERO, |s, (i, x)| {
            c.fma(x, &Float::from(rule.weight(i, xs.len() - 1)), &s)
        });
        self.ratio(c.mul(&total, step), Float::from(d), false)
    }

    /// Sum of absolute values.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite input and excessive expansions.
    pub fn norm_l1(&mut self, xs: &[Float]) -> Result<Float> {
        finite(xs)?;
        let mut c = Self::ACCUMULATOR;
        let total = xs.iter().fold(Float::ZERO, |s, x| c.add(&s, &x.abs()));
        self.ratio(total, Float::ONE, false)
    }

    /// Largest absolute value.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs.
    pub fn norm_inf(&mut self, xs: &[Float]) -> Result<Float> {
        finite(xs)?;
        let largest = xs
            .iter()
            .max_by(|a, b| a.cmp_abs(b))
            .map_or(Float::ZERO, Float::abs);
        Ok(self.round(&largest))
    }

    /// Sum squared observations, retaining the exact numerator for roots.
    fn squares(&mut self, xs: &[Float], mean: bool, root: bool) -> Result<Float> {
        if mean && xs.is_empty() {
            return Err(ConversionError::Invalid);
        }
        finite(xs)?;
        let d = if mean {
            Float::from(xs.len())
        } else {
            Float::ONE
        };
        self.ratio(dot(xs, xs), d, root)
    }

    /// Euclidean length.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite samples and unrepresentable exact results.
    pub fn norm_l2(&mut self, xs: &[Float]) -> Result<Float> {
        self.squares(xs, false, true)
    }
    /// Sum of squares.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite samples and excessive expansions.
    pub fn sum_squares(&mut self, xs: &[Float]) -> Result<Float> {
        self.squares(xs, false, false)
    }
    /// Mean square.
    ///
    /// # Errors
    ///
    /// Rejects empty or nonfinite inputs and unrepresentable exact results.
    pub fn mean_square(&mut self, xs: &[Float]) -> Result<Float> {
        self.squares(xs, true, false)
    }
    /// Root mean square.
    ///
    /// # Errors
    ///
    /// Rejects empty or nonfinite inputs and unrepresentable exact results.
    pub fn rms(&mut self, xs: &[Float]) -> Result<Float> {
        self.squares(xs, true, true)
    }

    /// Center before division, so that a large offset cancels exactly.
    fn moment(&mut self, xs: &[Float], ys: &[Float], p: Population, root: bool) -> Result<Float> {
        let d = p.divisor(xs.len() as u64).ok_or(ConversionError::Invalid)?;
        if xs.len() != ys.len() {
            return Err(ConversionError::Invalid);
        }
        finite(xs)?;
        finite(ys)?;
        let n = Float::from(xs.len());
        let mut c = Self::ACCUMULATOR;
        let v = c.mul_sub_mul(&n, &dot(xs, ys), &sum(xs), &sum(ys));
        self.ratio(v, n * Float::from(d), root)
    }
    /// Variance with population or sample denominator.
    ///
    /// # Errors
    ///
    /// Rejects insufficient or nonfinite input and unrepresentable exact results.
    pub fn variance(&mut self, xs: &[Float], p: Population) -> Result<Float> {
        self.moment(xs, xs, p, false)
    }
    /// Standard deviation without intermediate variance rounding.
    ///
    /// # Errors
    ///
    /// Rejects insufficient or nonfinite input and unrepresentable exact results.
    pub fn std_dev(&mut self, xs: &[Float], p: Population) -> Result<Float> {
        self.moment(xs, xs, p, true)
    }
    /// Covariance with population or sample denominator.
    ///
    /// # Errors
    ///
    /// Rejects mismatched, insufficient or nonfinite inputs and unrepresentable exact results.
    pub fn covariance(&mut self, xs: &[Float], ys: &[Float], p: Population) -> Result<Float> {
        self.moment(xs, ys, p, false)
    }
}
