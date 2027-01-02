//! Log-domain Weibull density and the singularity at the origin.

use crate::{
    Context, ConversionError, Decimal, Rounding,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Lower end of the working window for u = k ln(x/scale).
const LOW: Decimal = Decimal::new(-1, -19);
/// Upper end of the working window for u.
const HIGH: Decimal = Decimal::new(50, 0);

/// Outside [LOW, HIGH], g(u) ≤ −10¹⁹. Bound ln(k/x) by the
/// adjusted exponent gap plus one, in units of ln 10.
fn tail_bound(k: &Decimal, x: &Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
    let gap = i128::from(k.adjusted()) - i128::from(x.adjusted());
    if gap > 2_600_000_000_000_000_000 {
        return Err(RealError::Limit);
    }
    Ok(Bounds::new(Decimal::ZERO, cx.next_plus(&Decimal::ZERO))?)
}

/// Avoid requesting a certified logarithm arbitrarily close to 1.
/// Keep remote exponents intact even outside the working grid.
fn argument(x: &Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
    let y = Bounds::singleton(x.clone())?;
    if *x >= Decimal::new(5, 1) && *x <= Decimal::new(2, 0) {
        return Ok(y.round_with(cx)?);
    }
    Ok(y)
}

/// Enclose g(u) = u − exp(u) inside the working window. This
/// increases up to u = 0 and decreases after it, with maximum −1.
fn exponent(lo: Decimal, hi: Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
    let mut at = |v: Decimal| {
        let t = Bounds::singleton(v)?;
        t.sub_with(&t.exp_with(cx)?, cx)
    };
    if lo == hi {
        return Ok(at(lo)?);
    }
    let turn = lo < Decimal::ZERO && hi > Decimal::ZERO;
    let mut y = at(lo)?.hull(at(hi)?);
    if turn {
        y = y.hull(Bounds::singleton(-Decimal::ONE)?);
    }
    Ok(y)
}

/// The density and u at one positive argument.
/// A directed product overflow still locates the endpoint relative
/// to the turn. The bounds on u may be infinite.
struct Endpoint {
    /// Bounds on the density.
    value: Bounds,
    /// Lower bound on u.
    lo: Decimal,
    /// Upper bound on u.
    hi: Decimal,
}

/// A distribution prepared for repeated evaluation.
struct Law<'a> {
    /// The shape parameter.
    k: &'a Decimal,
    /// The exact scale parameter.
    scale: &'a Decimal,
    /// Bounds on the scale at the working precision.
    base: Bounds,
    /// Bounds on ln(k).
    log_k: Bounds,
}

impl Law<'_> {
    /// Evaluate the density and u at x > 0.
    fn endpoint(&self, x: &Decimal, cx: &mut Context) -> Result<Endpoint, RealError> {
        let arg = argument(x, cx)?;
        let (a, b) = arg.as_bounds();
        let (l, h) = self.base.as_bounds();
        let (lo, hi) = if x == self.scale {
            (Decimal::ZERO, Decimal::ZERO)
        } else {
            (
                super::log_hazard(a, self.k, h, cx.with_rounding(Rounding::Floor))?,
                super::log_hazard(b, self.k, l, cx.with_rounding(Rounding::Ceiling))?,
            )
        };
        if lo >= HIGH || hi <= LOW {
            return Ok(Endpoint {
                value: tail_bound(self.k, x, cx)?,
                lo,
                hi,
            });
        }
        let left = if lo < LOW { LOW } else { lo.clone() };
        let right = if hi > HIGH { HIGH } else { hi.clone() };
        let g = exponent(left, right, cx)?;
        let factor = self.log_k.sub_with(&arg.ln_with(cx)?, cx)?;
        let mut value = factor.add_with(&g, cx)?.exp_with(cx)?;
        if lo < LOW || hi > HIGH {
            value = value.hull(tail_bound(self.k, x, cx)?);
        }
        Ok(Endpoint { value, lo, hi })
    }

    /// For k > 1 the unique turn is at exp(u) = q = (k−1)/k.
    /// Choose the quotient form near 1 and the reciprocal for large k.
    fn peak(
        &self,
        lo: Decimal,
        hi: Decimal,
        cx: &mut Context,
    ) -> Result<Option<Bounds>, RealError> {
        if *self.k <= Decimal::ONE || lo > Decimal::ZERO {
            return Ok(None);
        }
        let k = Bounds::singleton(self.k.clone())?;
        let one = Bounds::singleton(Decimal::ONE)?;
        let q = if *self.k < Decimal::new(2, 0) {
            k.sub_with(&one, cx)?.div_with(&k, cx)?
        } else {
            one.sub_with(&one.div_with(&k, cx)?, cx)?
        };
        let turn = q.ln_with(cx)?;
        let (a, b) = turn.as_bounds();
        if hi < *a || lo > *b {
            return Ok(None);
        }
        let factor = self.log_k.sub_with(&self.base.ln_with(cx)?, cx)?;
        let correction = q.mul_with(&turn, cx)?.sub_with(&q, cx)?;
        Ok(Some(factor.add_with(&correction, cx)?.exp_with(cx)?))
    }
}

/// Classify the original measurement before rounding. A negative
/// argument contributes zero even when the origin is a pole.
fn signs(x: &RealSet) -> Option<(bool, bool)> {
    let z = Decimal::ZERO;
    match x {
        RealSet::Empty => None,
        RealSet::Interval(v) => {
            let (a, b) = v.as_bounds();
            Some((*a < z, *b > z))
        }
        RealSet::Ball(v) => Some((v.center() < v.radius(), *v.center() > -v.radius())),
    }
}

/// Project the nonnegative part when positive inputs exist. Retry
/// a positive ball whose rounded lower endpoint introduces zero.
fn project(input: &RealSet, cx: &mut Context) -> Result<Bounds, RealError> {
    if let RealSet::Ball(b) = input {
        if b.is_singleton() {
            return Ok(Bounds::singleton(b.center().clone())?);
        }
        if b.center() > b.radius() {
            let mut y = b.interval_with(cx)?;
            if y.contains_zero() {
                let mut wide = Context::new(8192).map_err(|_| RealError::Limit)?;
                y = b.interval_with(&mut wide)?;
                if y.contains_zero() {
                    return Err(RealError::Unresolved);
                }
            }
            return Ok(y);
        }
    }
    super::super::nonnegative(input, cx)?.ok_or(RealError::Unresolved)
}

/// Enclose the density for shape `k` and `scale` over a measurement.
fn density(x: &RealSet, k: &Decimal, scale: &Decimal, p: usize) -> Result<SetImage, RealError> {
    super::check(k, scale, p)?;
    if p > 256 {
        return Err(RealError::Limit);
    }
    let Some((negative, positive)) = signs(x) else {
        return Ok(SetImage::Empty);
    };
    let mut out = Context::new(p).map_err(|_| RealError::Limit)?;
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let touches = x.contains_zero();
    if touches && *k < Decimal::ONE {
        if !positive {
            return Ok(if negative {
                SetImage::Partial(PartialRange::Bounded(zero))
            } else {
                SetImage::Undefined
            });
        }
        if negative {
            return Ok(SetImage::Partial(PartialRange::AtLeast(Decimal::ZERO)));
        }
    }
    if !positive && (!touches || *k != Decimal::ONE) {
        return Ok(SetImage::Defined(zero));
    }
    let origin = if touches && *k == Decimal::ONE {
        let one = Bounds::singleton(Decimal::ONE)?;
        let peak = one.div_with(&Bounds::singleton(scale.clone())?, &mut out)?;
        if negative || !positive {
            let y = if negative { peak.hull(zero) } else { peak };
            return Ok(SetImage::Defined(y));
        }
        peak
    } else {
        zero
    };
    let guard = k.adjusted().clamp(0, 512) as usize;
    let mut cx = Context::new(p + 48 + guard).map_err(|_| RealError::Limit)?;
    let input = project(x, &mut cx)?;
    let (a, b) = input.as_bounds();
    let law = Law {
        k,
        scale,
        base: argument(scale, &mut cx)?,
        log_k: argument(k, &mut cx)?.ln_with(&mut cx)?,
    };
    let right = law.endpoint(b, &mut cx)?;
    let mut y = right.value;
    if a.is_zero() && *k < Decimal::ONE {
        let lower = y.round_with(&mut out)?.into_bounds().0;
        return Ok(SetImage::Partial(PartialRange::AtLeast(lower)));
    }
    if a != b {
        let lo = if a.is_zero() {
            y = y.hull(origin);
            Decimal::NEG_INFINITY
        } else {
            let left = law.endpoint(a, &mut cx)?;
            y = y.hull(left.value);
            left.lo
        };
        if let Some(peak) = law.peak(lo, right.hi, &mut cx)? {
            y = y.hull(peak);
        }
    }
    Ok(SetImage::Defined(y.round_with(&mut out)?))
}

impl RealSet {
    /// Enclose the Weibull density with fixed positive shape and scale.
    /// Negative arguments give zero. At zero, shapes below one have a
    /// pole, shape one gives the reciprocal scale, and larger shapes
    /// give zero. Include a possible interior maximum.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
    /// let y = x.weibull_pdf_at(&Decimal::new(5, 1), &Decimal::ONE, 16)?;
    /// assert_eq!(y, SetImage::Partial(PartialRange::AtLeast(Decimal::ZERO)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonpositive or nonfinite parameters give [`RealError::Domain`].
    /// Precision outside 1 through 256 significant digits, overflow
    /// or failed certification gives [`RealError::Limit`]. This includes
    /// a remote tail where the adjusted exponent of the shape exceeds
    /// that of the positive endpoint by more than 2.6 × 10¹⁸. A positive
    /// ball lower endpoint still indistinguishable from zero at 8192
    /// digits gives [`RealError::Unresolved`]. Arithmetic errors propagate.
    pub fn weibull_pdf_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        match density(self, shape, scale, precision) {
            Err(RealError::Arithmetic(ConversionError::Range)) => Err(RealError::Limit),
            other => other,
        }
    }
}
