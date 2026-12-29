//! Adapters for measured functions with decimal-only certified kernels.
//! Convert the original measurement exactly, before any domain tests.

use super::{Bounds, PartialRange, RealError, RealSet, SetImage};
use crate::{
    Ball, ConversionError, Decimal, Rounding, Status,
    binary::{Context, Float},
    discrete::Binomial,
};

/// Round a finite decimal endpoint in one direction.
fn endpoint(x: &Decimal, cx: Context, mode: Rounding) -> Result<Float, RealError> {
    let mut work = cx.with_rounding(mode);
    let y = work.from_decimal(x);
    if !y.is_finite()
        || work
            .status()
            .intersects(Status::INSUFFICIENT_STORAGE | Status::OVERFLOW)
    {
        return Err(ConversionError::Range.into());
    }
    Ok(y)
}

/// Round both endpoints outward.
fn bounds(x: &Bounds, cx: Context) -> Result<Bounds<Float>, RealError> {
    let (lo, hi) = x.as_bounds();
    Ok(Bounds::new(
        endpoint(lo, cx, Rounding::Floor)?,
        endpoint(hi, cx, Rounding::Ceiling)?,
    )?)
}

/// Round an image outward. Rays that meet after rounding cover the line.
fn image(x: SetImage, cx: Context) -> Result<SetImage<Float>, RealError> {
    use PartialRange::{AtLeast, AtMost, Bounded, Entire, Split};
    Ok(match x {
        SetImage::Empty => SetImage::Empty,
        SetImage::Undefined => SetImage::Undefined,
        SetImage::Defined(b) => SetImage::Defined(bounds(&b, cx)?),
        SetImage::Partial(r) => SetImage::Partial(match r {
            Bounded(b) => Bounded(bounds(&b, cx)?),
            AtMost(x) => AtMost(endpoint(&x, cx, Rounding::Ceiling)?),
            AtLeast(x) => AtLeast(endpoint(&x, cx, Rounding::Floor)?),
            Split {
                left_upper,
                right_lower,
            } => {
                let left_upper = endpoint(&left_upper, cx, Rounding::Ceiling)?;
                let right_lower = endpoint(&right_lower, cx, Rounding::Floor)?;
                if left_upper < right_lower {
                    Split {
                        left_upper,
                        right_lower,
                    }
                } else {
                    Entire
                }
            }
            Entire => Entire,
        }),
    })
}

/// Define binary forms of the decimal functions, each with a digit cap.
macro_rules! measured {
    ($cap:literal; $($name:ident($($arg:ident: $ty:ty),*) $(with $($param:ident),+)?;)*) => {
        $(
            #[doc = concat!("Binary enclosure for `", stringify!($name), "` at the requested bit precision.")]
            ///
            /// # Errors
            #[doc = concat!("Requires exact conversion of inputs to decimal and at most ", stringify!($cap), " decimal output digits from the kernel.")]
            /// The domain and work limits of the decimal kernel apply.
            pub fn $name(
                &self, $($arg: $ty,)* $($($param: &Float,)+)? precision: usize,
            ) -> Result<SetImage<Float>, RealError> {
                self.evaluate(precision, $cap, |x, p| {
                    x.$name($($arg,)* $($(&$param.to_decimal_exact()?,)+)? p)
                })
            }
        )*
    };
}

impl RealSet<Float> {
    /// The same measurement with exact decimal endpoints.
    fn decimal(&self) -> Result<RealSet, RealError> {
        Ok(match self {
            Self::Empty => RealSet::Empty,
            Self::Interval(x) => {
                let (lo, hi) = x.as_bounds();
                RealSet::Interval(Bounds::new(lo.to_decimal_exact()?, hi.to_decimal_exact()?)?)
            }
            Self::Ball(b) => RealSet::Ball(Ball::new(
                b.center().to_decimal_exact()?,
                b.radius().to_decimal_exact()?,
            )?),
        })
    }

    /// Evaluate a decimal kernel with enough digits for the requested bits.
    fn evaluate(
        &self,
        bits: usize,
        cap: usize,
        eval: impl FnOnce(&RealSet, usize) -> Result<SetImage, RealError>,
    ) -> Result<SetImage<Float>, RealError> {
        let cx = Context::new(bits).map_err(|_| RealError::Limit)?;
        // 30103/100000 bounds log10(2) from above. Leave room for
        // guard digits without exceeding the individual kernel's budget.
        let digits = (bits as u64 * 30_103).div_ceil(100_000) as usize;
        if digits > cap {
            return Err(RealError::Limit);
        }
        image(eval(&self.decimal()?, (digits + 8).min(cap))?, cx)
    }

    /// Exact integer quantiles for measured binomial probabilities.
    ///
    /// # Errors
    /// Requires exact decimal conversion and supported rational levels.
    pub fn binomial_quantile(&self, law: &Binomial) -> Result<SetImage<Float>, RealError> {
        image(self.decimal()?.binomial_quantile(law)?, Context::UNLIMITED)
    }

    /// Exact integer inverse survival counts for measured probabilities.
    ///
    /// # Errors
    /// Requires exact decimal conversion and supported rational levels.
    pub fn binomial_isf(&self, law: &Binomial) -> Result<SetImage<Float>, RealError> {
        image(self.decimal()?.binomial_isf(law)?, Context::UNLIMITED)
    }

    measured! { 34;
        chi_square_inv_at(df: u32);
        chi_square_isf_at(df: u32);
        gamma_inv_at() with shape, scale;
        gamma_isf_at() with shape, scale;
        gamma_p_inv_at(n: u32);
        gamma_q_inv_at(n: u32);
    }

    measured! { 96;
        dirichlet_beta_at();
        hurwitz_zeta_at() with s;
    }

    measured! { 128;
        digamma_at();
        f_inv_at(df1: u32, df2: u32);
        f_isf_at(df1: u32, df2: u32);
        regularized_beta_inv_at(a: u32, b: u32);
        regularized_beta_complement_inv_at(a: u32, b: u32);
        polylog_at(s: u32);
        zeta_at();
    }

    measured! { 256;
        bessel_j_at(n: i32);
        bessel_i_at(n: i32);
        hyp2f1_at(a: i32, b: i32, c: i32);
        hyp1f1_at(a: i32, b: i32);
        hyp_pfq_at(top: &[i32], bottom: &[i32]);
        hyp0f1_at(b: i32);
        bessel_y_at(n: i32);
        bessel_k_at(n: i32);
        ei_at();
        expint_at(n: u32);
        fresnel_c_at();
        fresnel_s_at();
        si_at();
        ci_at();
    }

    measured! { 512;
        airy_ai_at();
        airy_bi_at();
        elliptic_k_at();
        elliptic_e_at();
        lambert_w0_at();
        lambert_wm1_at();
    }

    measured! { 4096;
        f_cdf_at(df1: u32, df2: u32);
        f_sf_at(df1: u32, df2: u32);
        student_t_cdf_at(df: u32);
        student_t_sf_at(df: u32);
        regularized_beta_at(a: u32, b: u32);
        regularized_beta_complement_at(a: u32, b: u32);
        binomial_cdf_at(n: u32, k: i64);
        binomial_sf_at(n: u32, k: i64);
        cauchy_inv_at();
        cauchy_isf_at();
        cauchy_cdf_at();
        cauchy_sf_at();
        lognormal_cdf_at() with mu, sigma;
        lognormal_sf_at() with mu, sigma;
        weibull_cdf_at() with shape, scale;
        weibull_sf_at() with shape, scale;
        gamma_p_at(n: u32);
        gamma_q_at(n: u32);
        poisson_cdf_at(k: u32);
        poisson_sf_at(k: u32);
    }
}
