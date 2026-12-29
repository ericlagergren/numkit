//! Series enclosures include both truncation and arithmetic error.
//!
//! Reduce exponential, sine, cosine and hyperbolic arguments to magnitude
//! at most one half. The default permits 32 halvings or 64 logarithm square roots.
//! Inverse circular functions use reciprocals and half angles.
//! Account for the remainder before undoing reduction so the restored
//! interval still encloses the exact value.

mod inverse;
pub(crate) use inverse::{Inverse, polar};

use crate::{
    FloatContext,
    real::{Bounds, RealEndpoint, RealError, adaptive::Meter},
};

/// Exact integer constant.
fn point<T: RealEndpoint>(n: u64) -> Result<Bounds<T>, RealError> {
    Ok(Bounds::singleton(T::from(n))?)
}

/// Every series below is evaluated on |x| <= 1/2. After the first omitted
/// term each successive absolute term is at most half its predecessor.
/// Thus twice the maximum absolute endpoint bounds the entire omitted
/// tail. The precision test only decides when to stop, never the error bound.
fn tail<T: RealEndpoint>(
    term: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Option<Bounds<T>>, RealError> {
    let (lo, hi) = term.as_bounds();
    let r = if lo.total_cmp_abs(hi).is_gt() {
        lo.try_abs()?
    } else {
        hi.try_abs()?
    };
    if !r.is_zero() && r.adjusted() >= -(cx.precision() as i64) {
        return Ok(None);
    }
    let error = Bounds::new(-r.clone(), r)?;
    Ok(Some(error.add_with(&error, cx)?))
}

/// Allow slightly more than the 3.322 terms per digit required by the
/// slowest geometric majorant. The context precision limit leaves room for twice this count.
fn terms(cx: &impl FloatContext) -> u64 {
    4 * cx.precision() as u64 + 8
}

/// Whether every value has magnitude at most 1/2.
pub(super) fn reduced<T: RealEndpoint>(x: &Bounds<T>) -> bool {
    let (lo, hi) = x.as_bounds();
    *lo >= -T::from(0.5) && *hi <= T::from(0.5)
}

/// atan (alternating) or atanh (same sign) via the odd powers of x.
pub(crate) fn odd_series<T: RealEndpoint>(
    x: &Bounds<T>,
    alternating: bool,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    if !reduced(x) {
        return Err(RealError::Unresolved);
    }
    let mut step = x.square_with(cx)?;
    if alternating {
        step = step.try_neg()?;
    }
    meter.term()?;
    let mut power = x.clone();
    let mut sum = x.clone();
    for j in 1..=terms(cx) {
        meter.term()?;
        power = power.mul_with(&step, cx)?;
        let term = power.div_with(&point(2 * j + 1)?, cx)?;
        if let Some(error) = tail(&term, cx)? {
            return Ok(sum.add_with(&error, cx)?);
        }
        sum = sum.add_with(&term, cx)?;
    }
    Err(RealError::Limit)
}

/// Machin's identity, pi = 16 atan(1/5) - 4 atan(1/239).
pub(crate) fn pi<C: FloatContext<Value: RealEndpoint<Context = C>>>(
    cx: &mut C,
    meter: &mut Meter,
) -> Result<Bounds<C::Value>, RealError> {
    let a = odd_series(
        &point::<C::Value>(1)?.div_with(&point(5)?, cx)?,
        true,
        cx,
        meter,
    )?;
    let b = odd_series(
        &point::<C::Value>(1)?.div_with(&point(239)?, cx)?,
        true,
        cx,
        meter,
    )?;
    Ok(a.mul_with(&point(16)?, cx)?
        .sub_with(&b.mul_with(&point(4)?, cx)?, cx)?)
}

/// Prove strict positivity before evaluating a logarithm or its composition with exp.
pub(super) fn log_domain<T: RealEndpoint>(x: &Bounds<T>) -> Result<(), RealError> {
    let (lo, hi) = x.as_bounds();
    if *hi <= T::ZERO {
        return Err(RealError::Domain);
    }
    if *lo <= T::ZERO {
        return Err(RealError::Unresolved);
    }
    Ok(())
}

/// Apply log(y) = 2 atanh((y-1)/(y+1)) after repeated square roots.
pub(crate) fn ln<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    log_domain(x)?;
    let mut y = x.clone();
    let one = point(1)?;
    let two = point(2)?;
    let limit = meter.reductions().max_square_roots;
    for n in 0..=limit {
        let (a, b) = y.as_bounds();
        if *a >= T::from(0.5) && *b <= T::from(1.5) {
            let z = y.sub_with(&one, cx)?.div_with(&y.add_with(&one, cx)?, cx)?;
            let mut result = odd_series(&z, false, cx, meter)?.mul_with(&two, cx)?;
            for _ in 0..n {
                result = result.mul_with(&two, cx)?;
            }
            return Ok(result);
        }
        if n < limit {
            meter.square_root()?;
            let next = y.sqrt_with(cx)?;
            // At one digit the upper bound of sqrt(2) is 2 again.
            // Repeating the same step cannot improve either endpoint.
            if next == y {
                return Err(RealError::Unresolved);
            }
            y = next;
        }
    }
    // A smaller configured limit can leave a coarse interval crossing
    // either boundary even when the exact argument would fit.
    let (lo, hi) = y.as_bounds();
    if *hi < T::from(0.5) || *lo > T::from(1.5) {
        Err(RealError::Limit)
    } else {
        Err(RealError::Unresolved)
    }
}

/// Reduce to [-1/2,1/2] without dividing by an approximate irrational.
fn halve<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<(Bounds<T>, u32), RealError> {
    let mut y = x.clone();
    let two = point(2)?;
    let limit = meter.reductions().max_halvings;
    // If |x| ≥ 2^u32::MAX then even the largest representable count
    // cannot reduce it to 1/2. Avoid billions of futile steps. A wide
    // interval may need refinement before this is true of every point.
    // Keep charging reductions when the caller set a step budget, so
    // exhaustion still reports Stop::Work and the actual step count.
    if limit == u32::MAX && meter.reductions().max_steps == usize::MAX {
        let (lo, hi) = x.as_bounds();
        let large = |z: &T| {
            !z.is_zero()
                && i128::from(z.adjusted()) * i128::from(T::RADIX.ilog2()) >= i128::from(limit)
        };
        if large(lo) || large(hi) {
            return Err(if !x.contains_zero() && large(lo) && large(hi) {
                RealError::Limit
            } else {
                RealError::Unresolved
            });
        }
    }
    for n in 0..=limit {
        if reduced(&y) {
            return Ok((y, n));
        }
        if n < limit {
            meter.halving()?;
            let next = y.div_with(&two, cx)?;
            if next == y {
                return Err(RealError::Unresolved);
            }
            y = next;
        }
    }
    // Cancellation can make a coarse interval straddle an argument limit.
    let (lo, hi) = y.as_bounds();
    if *lo > T::from(0.5) || *hi < -T::from(0.5) {
        Err(RealError::Limit)
    } else {
        Err(RealError::Unresolved)
    }
}

/// Exponential Taylor series followed by repeated squaring.
pub(crate) fn exp<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    let (y, halves) = halve(x, cx, meter)?;
    meter.term()?;
    let mut term = point(1)?;
    let mut sum = term.clone();
    for n in 1..=terms(cx) {
        meter.term()?;
        term = term.mul_with(&y, cx)?.div_with(&point(n)?, cx)?;
        if let Some(error) = tail(&term, cx)? {
            sum = sum.add_with(&error, cx)?;
            for _ in 0..halves {
                sum = sum.square_with(cx)?;
            }
            return Ok(sum);
        }
        sum = sum.add_with(&term, cx)?;
    }
    Err(RealError::Limit)
}

/// Tighten the odd component at the same stopping term n. If |t_n| ≤ r,
/// the sum of absolute terms *after* n is at most 2r|y|. The odd
/// subseries there starts at n+1 (even n) or n+2 (odd n). After
/// factoring out y its sign is the first coefficient's sign, also
/// for sine since the alternating magnitudes decrease. Multiply by
/// the full interval y to include inputs on both sides of zero.
fn odd_tail<T: RealEndpoint>(
    y: &Bounds<T>,
    term: &Bounds<T>,
    error: &Bounds<T>,
    n: u64,
    alternating: bool,
    mut cx: T::Context,
) -> Option<Bounds<T>> {
    let (lo, hi) = error.as_bounds();
    // Sine has a negative coefficient at indices 3 mod 4.
    let factor = if alternating && matches!(n % 4, 1 | 2) {
        Bounds::new(lo.clone(), T::ZERO)
    } else {
        Bounds::new(T::ZERO, hi.clone())
    }
    .ok()?;
    let rest = factor.mul_with(y, &mut cx).ok()?;
    let odd = if n.is_multiple_of(2) {
        rest
    } else if alternating && n % 4 == 3 {
        rest.sub_with(term, &mut cx).ok()?
    } else {
        rest.add_with(term, &mut cx).ok()?
    };
    odd.intersection(error.clone())
}

/// Split exp(i*y) or exp(y) into odd and even series. The absolute
/// exponential tail bounds both components. Both pairs obey the same
/// doubling identities s(2y) = 2sc and c(2y) = 2c² - 1.
pub(crate) fn pair<T: RealEndpoint>(
    x: &Bounds<T>,
    alternating: bool,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<(Bounds<T>, Bounds<T>), RealError> {
    let (y, halves) = halve(x, cx, meter)?;
    meter.term()?;
    let mut c = point(1)?;
    // Include the linear term even when it is below the absolute tail
    // threshold. This preserves relative accuracy for tiny arguments.
    meter.term()?;
    if y.is_singleton() && y.contains_zero() {
        return Ok((y, c));
    }
    let mut s = y.clone();
    let mut term = y.clone();
    for n in 2..=terms(cx) {
        meter.term()?;
        term = term.mul_with(&y, cx)?.div_with(&point(n)?, cx)?;
        if let Some(error) = tail(&term, cx)? {
            // Only small arguments lose relative accuracy to a common
            // absolute remainder. Keep the original bound as a fallback.
            let odd = if halves == 0 {
                odd_tail(&y, &term, &error, n, alternating, *cx)
            } else {
                None
            };
            s = s.add_with(odd.as_ref().unwrap_or(&error), cx)?;
            c = c.add_with(&error, cx)?;
            // cosh is at least one, even if the tail or interval
            // dependence would otherwise let its lower bound go below one.
            if !alternating && c.as_bounds().0 < &T::ONE {
                c = Bounds::new(T::ONE, c.into_bounds().1)?;
            }
            // Every restored pair still encloses the sine and cosine of
            // a real angle. Intersect before each doubling so excess width
            // cannot grow through repeated squaring, then once at output.
            for step in 0..=halves {
                if alternating {
                    s = circular_range(s)?;
                    c = circular_range(c)?;
                }
                if step == halves {
                    break;
                }
                let sc = s.mul_with(&c, cx)?;
                s = sc.add_with(&sc, cx)?;
                let cc = c.square_with(cx)?;
                c = cc.add_with(&cc, cx)?.sub_with(&point(1)?, cx)?;
            }
            return Ok((s, c));
        }
        let sum = if n % 2 == 0 { &mut c } else { &mut s };
        *sum = if alternating && n % 4 >= 2 {
            sum.sub_with(&term, cx)?
        } else {
            sum.add_with(&term, cx)?
        };
    }
    Err(RealError::Limit)
}

/// A disjoint interval would contradict the series enclosure.
fn circular_range<T: RealEndpoint>(x: Bounds<T>) -> Result<Bounds<T>, RealError> {
    x.intersection(Bounds::new(-T::ONE, T::ONE)?)
        .ok_or(RealError::Arithmetic(crate::ConversionError::Invalid))
}

/// Enclose the sine and cosine.
pub(crate) fn sin_cos<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<(Bounds<T>, Bounds<T>), RealError> {
    pair(x, true, cx, meter)
}

/// Sine of an argument in radians.
pub(crate) fn sin<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    Ok(sin_cos(x, cx, meter)?.0)
}

/// Cosine of an argument in radians.
pub(crate) fn cos<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    Ok(sin_cos(x, cx, meter)?.1)
}

/// Enclose the tangent.
pub(crate) fn tan<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    let (s, c) = sin_cos(x, cx, meter)?;
    crate::real::quotient(&s, &c, cx, meter)
}

/// Enclose the hyperbolic sine and cosine.
pub(crate) fn sinh_cosh<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<(Bounds<T>, Bounds<T>), RealError> {
    pair(x, false, cx, meter)
}

/// Enclose the hyperbolic sine.
pub(crate) fn sinh<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    Ok(sinh_cosh(x, cx, meter)?.0)
}

/// Enclose the hyperbolic cosine.
pub(crate) fn cosh<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    Ok(sinh_cosh(x, cx, meter)?.1)
}

/// Enclose the hyperbolic tangent, clipped to [−1, 1].
pub(crate) fn tanh<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    // For x ≥ 2p and p ≥ 1, 0 < 1 − tanh(x) < 2 exp(−4p)
    // < 2 (2/5)^(4p) < 10^(−p), since e > 5/2. The gap below one
    // at p places is at least this large in both radices. Reflect an
    // entirely negative tail by oddness. No large exponent is expanded.
    if !cx.is_unlimited()
        && let Some(limit) = cx.precision().checked_mul(2)
    {
        let threshold = T::from(limit);
        let (lo, hi) = x.as_bounds();
        if *lo >= threshold || *hi <= -threshold {
            let places = i64::try_from(cx.precision()).map_err(|_| RealError::Limit)?;
            let step = T::unit(places)?;
            let lower =
                crate::interval::directed(cx, crate::Rounding::Floor, |c| c.sub(&T::ONE, &step))?;
            return Ok(if lo.is_sign_negative() {
                Bounds::new(-T::ONE, -lower)?
            } else {
                Bounds::new(lower, T::ONE)?
            });
        }
    }
    let (s, c) = sinh_cosh(x, cx, meter)?;
    let unit = Bounds::new(-T::ONE, T::ONE)?;
    s.div_with(&c, cx)?
        .intersection(unit)
        .ok_or(RealError::Arithmetic(crate::ConversionError::Invalid))
}

#[cfg(test)]
mod tests {
    use super::{Bounds, FloatContext, Meter, RealEndpoint, RealError, pair};
    use crate::{Decimal, binary::Float, real::Limits};

    #[test]
    fn stopping_parity_and_mixed_sign_inputs() -> Result<(), RealError> {
        fn check<T: RealEndpoint + core::fmt::Debug>(p: usize) -> Result<(), RealError> {
            for (i, k) in [27, 20, 13, 10].into_iter().enumerate() {
                let x = T::from(1.0 / f64::from(1_u32 << k));
                let mixed = Bounds::new(-x.clone(), x.clone())?;
                let mut cx = T::Context::new(p).map_err(|_| RealError::Limit)?;
                let mut limits = Limits::new(p);
                // n=2,3,4,5 plus the constant term.
                limits.max_terms = i + 3;
                for circular in [true, false] {
                    let mut run =
                        |y: &Bounds<T>, policy| pair(y, circular, &mut cx, &mut Meter::new(policy));
                    let (s, c) = run(&mixed, limits)?;
                    assert!(s.contains_zero() && c.contains(T::ONE));
                    for point in [-x.clone(), x.clone()] {
                        let (at_point, _) = run(&Bounds::singleton(point)?, limits)?;
                        assert!(s.encloses(at_point));
                    }
                    let short = Limits {
                        max_terms: limits.max_terms - 1,
                        ..limits
                    };
                    assert_eq!(run(&mixed, short), Err(RealError::Limit));
                }
            }
            Ok(())
        }
        check::<Decimal>(16)?;
        check::<Float>(53)
    }
}
