//! Rational powers with exact roots and bounded working significands.

use alloc::{boxed::Box, collections::BTreeMap, rc::Rc, vec};
use core::{future::Future, pin::Pin};

use num_integer::Integer;
use num_traits::Pow;

use super::{Bounds, Cache, Height, Meter, Proof, RealEndpoint, RealError, check_overflow, run};
use crate::{
    BigInt, BigUint, ConversionError, FloatContext, MAX_EXPONENT, Rational, Rounding,
    coeff::{fives, perfect_root},
    interval::directed,
    real::{BinaryOp, Node, Real, UnaryOp, operation::nth_root, series},
};

/// A rational coefficient times an unevaluated power of the endpoint radix.
struct Scaled {
    /// Reduced rational coefficient.
    coefficient: Rational,
    /// Power of the endpoint radix.
    scale: i128,
    /// Largest input width, or the work precision if larger.
    bits: u64,
}

impl Scaled {
    /// Use the width of a stored coefficient to allow arithmetic without
    /// granting repeated squaring a larger allowance at every node.
    fn leaf(coefficient: Rational, scale: i128, p: usize) -> Self {
        let bits = Self::width(&coefficient).max((p.div_ceil(16) as u64).saturating_mul(64));
        let scale = if coefficient == Rational::ZERO {
            0
        } else {
            scale
        };
        Self {
            coefficient,
            scale,
            bits,
        }
    }

    /// Upper bound on the storage already occupied by either integer.
    fn width(ratio: &Rational) -> u64 {
        let limbs = ratio
            .numerator_limbs()
            .len()
            .max(ratio.denominator_limbs().len());
        (limbs as u64).saturating_mul(64)
    }

    /// Multiply by a radix power only when the resulting size is comparable
    /// to the working precision or an already stored coefficient.
    fn shift(coefficient: &Rational, scale: i128, radix: u8, bits: u64) -> Option<Rational> {
        if scale == 0 || coefficient == &Rational::ZERO {
            return Some(coefficient.clone());
        }
        let places = u64::try_from(scale.unsigned_abs()).ok()?;
        let factor_bits = if radix == 2 { 1 } else { 4 };
        if places > bits / factor_bits {
            return None;
        }
        let power = Pow::pow(BigUint::from(radix), places);
        let factor = Rational::from_ratio(power.into(), BigUint::ONE).ok()?;
        if scale < 0 {
            coefficient.checked_div(&factor).ok()
        } else {
            Some(coefficient * factor)
        }
    }

    /// Keep a common scale through addition and subtraction and cancel
    /// scales directly through multiplication and division.
    fn combine(&self, op: BinaryOp, rhs: &Self, radix: u8) -> Option<Self> {
        let bits = self.bits.max(rhs.bits);
        let (coefficient, scale) = match op {
            BinaryOp::Add | BinaryOp::Sub if rhs.coefficient == Rational::ZERO => {
                (self.coefficient.clone(), self.scale)
            }
            BinaryOp::Add if self.coefficient == Rational::ZERO => {
                (rhs.coefficient.clone(), rhs.scale)
            }
            BinaryOp::Sub if self.coefficient == Rational::ZERO => (-&rhs.coefficient, rhs.scale),
            BinaryOp::Add | BinaryOp::Sub => {
                let scale = self.scale.min(rhs.scale);
                let a = Self::shift(
                    &self.coefficient,
                    self.scale.checked_sub(scale)?,
                    radix,
                    bits,
                )?;
                let b = Self::shift(&rhs.coefficient, rhs.scale.checked_sub(scale)?, radix, bits)?;
                (
                    if matches!(op, BinaryOp::Add) {
                        a + b
                    } else {
                        a - b
                    },
                    scale,
                )
            }
            BinaryOp::Mul => (
                &self.coefficient * &rhs.coefficient,
                self.scale.checked_add(rhs.scale)?,
            ),
            BinaryOp::Div => (
                self.coefficient.checked_div(&rhs.coefficient).ok()?,
                self.scale.checked_sub(rhs.scale)?,
            ),
            _ => return None,
        };
        if Self::width(&coefficient) > bits {
            return None;
        }
        Some(Self {
            scale: if coefficient == Rational::ZERO {
                0
            } else {
                scale
            },
            coefficient,
            bits,
        })
    }

    /// Recognize a reduced rational qth root by checking both radix
    /// valuations and the two coprime residual integer parts.
    fn root(self, q: &BigUint, radix: u8) -> Option<Self> {
        if self.coefficient <= Rational::ZERO {
            return None;
        }
        let (n, mut d) = self.coefficient.into_parts();
        let mut a = n.into_parts().1;
        let degree = BigInt::from(q.clone());
        let divide = |e: i128| {
            if q == &BigUint::ONE {
                return Some(e);
            }
            let (quotient, remainder) = BigInt::from(e).div_rem(&degree);
            if remainder != BigInt::ZERO {
                return None;
            }
            i128::try_from(quotient).ok()
        };
        let twos = |x: &mut BigUint| {
            // Both reduced parts are nonzero.
            let count = x.trailing_zeros().unwrap_or_default();
            *x >>= count;
            i128::from(count)
        };
        let u = divide(self.scale.checked_add(twos(&mut a) - twos(&mut d))?)?;
        let root = |x: BigUint| {
            if q == &BigUint::ONE || x == BigUint::ONE {
                return Some(x);
            }
            // For a nontrivial root the input has at least q + 1 bits.
            // Only then convert the degree to a stored integer bit count.
            if q >= &BigUint::from(x.bits()) {
                return None;
            }
            perfect_root(&x, u64::try_from(q).ok()?)
        };
        let (scale, two, five) = if radix == 2 {
            (u, 0, 0)
        } else {
            let offset = i128::from(fives(&mut a, u64::MAX)) - i128::from(fives(&mut d, u64::MAX));
            let v = divide(self.scale.checked_add(offset)?)?;
            let scale = u.min(v);
            // The common part can be huge. Their difference is bounded
            // by the valuations of the stored coefficient alone.
            (
                scale,
                u64::try_from(u.checked_sub(scale)?).ok()?,
                u64::try_from(v.checked_sub(scale)?).ok()?,
            )
        };
        let a = (root(a)? << two) * Pow::pow(BigUint::from(5u8), five);
        let coefficient = Rational::from_ratio(a.into(), root(d)?).ok()?;
        Some(Self {
            coefficient,
            scale,
            bits: self.bits,
        })
    }

    /// Invert before rounding. This can turn a repeating root into an
    /// exact integer, and avoids overflow when the original root is tiny.
    fn reciprocal(self) -> Option<Self> {
        Some(Self {
            coefficient: self.coefficient.checked_recip().ok()?,
            scale: self.scale.checked_neg()?,
            bits: self.bits,
        })
    }
}

impl<T: RealEndpoint> Node<T> {
    /// Recover an exact rational operand after the pass has checked its
    /// children. Keep large radix shifts symbolic through rational arithmetic.
    fn power_operand(&self, cache: &Cache<T>, p: usize, radix: u8) -> Option<Scaled> {
        let mut values = BTreeMap::<_, Scaled>::new();
        let mut stack = vec![self];
        let from_endpoint = |x: &T| {
            let (coeff, _) = x.log_parts();
            let coefficient = Rational::from_ratio(coeff.into(), BigUint::ONE).ok()?;
            let coefficient = if x.is_sign_negative() {
                -coefficient
            } else {
                coefficient
            };
            Some(Scaled::leaf(coefficient, i128::from(x.exponent()), p))
        };
        while let Some(node) = stack.pop() {
            let key = core::ptr::from_ref(node);
            if values.contains_key(&key) {
                continue;
            }
            let bounds = &cache.get(&key)?.bounds;
            let value = match node {
                Self::Number(x) => Scaled::leaf(x.clone(), 0, p),
                Self::Surd(x) => Scaled::leaf(x.as_rational()?.clone(), 0, p),
                Self::Exact(x) => from_endpoint(x)?,
                _ if bounds.is_singleton() => from_endpoint(bounds.as_bounds().0)?,
                Self::Apply(UnaryOp::Neg, x) => {
                    let Some(value) = values.get(&Rc::as_ptr(&x.node)) else {
                        stack.extend([node, &x.node]);
                        continue;
                    };
                    Scaled {
                        coefficient: -&value.coefficient,
                        ..*value
                    }
                }
                Self::Combine(
                    op @ (BinaryOp::Add | BinaryOp::Sub | BinaryOp::Mul | BinaryOp::Div),
                    a,
                    b,
                ) => {
                    let (Some(u), Some(v)) = (
                        values.get(&Rc::as_ptr(&a.node)),
                        values.get(&Rc::as_ptr(&b.node)),
                    ) else {
                        stack.extend([node, &a.node, &b.node]);
                        continue;
                    };
                    u.combine(*op, v, radix)?
                }
                _ => return None,
            };
            values.insert(key, value);
        }
        values.remove(&core::ptr::from_ref(self))
    }
}

/// Enclose a positive scaled fraction directly at the work precision.
/// Clipping a scale beyond twice the global exponent range preserves the
/// same overflow or underflow because the stored coefficients are shorter
/// than the remaining gap. Split it between the bounded stored operands.
fn project<T: RealEndpoint>(
    coefficient: &Rational,
    scale: i128,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    let bound = 2 * i128::from(MAX_EXPONENT);
    let scale = scale.clamp(-bound, bound) as i64;
    let n = T::power_part(coefficient.numerator().into_parts().1, scale / 2)?;
    let d = T::power_part(coefficient.denominator(), scale / 2 - scale)?;
    let result = directed(cx, Rounding::Floor, |c| c.div(&n, &d))
        .and_then(|lo| Bounds::new(lo, directed(cx, Rounding::Ceiling, |c| c.div(&n, &d))?));
    result
        .inspect_err(|_| check_overflow::<T>(cx, |c| c.div(&n, &d)))
        .map_err(Into::into)
}

/// A specialized power can be resolved exactly, computed by outward
/// integer powers, or enclosed using a reassociated logarithm.
enum Prepared<'a, T: RealEndpoint> {
    /// A completed proof, or no specialization for these operands.
    Complete(Option<Proof<T>>),
    /// Positive factor, nonzero power and optional algebraic height.
    Integer(Bounds<T>, BigUint, Option<Rc<Height>>),
    /// Original base bounds and new exponent bounds.
    Logarithmic(&'a Bounds<T>, Bounds<T>),
}

/// Prepare the integer power of an exact rational root.
fn rational<'a, T: RealEndpoint>(
    base: Scaled,
    power: BigUint,
    cx: &mut T::Context,
) -> Result<Prepared<'a, T>, RealError> {
    let Scaled {
        coefficient, scale, ..
    } = base;
    let height = Rc::new(
        Height::rational(&coefficient)
            .scaled(scale)
            .positive_power(&power),
    );
    if coefficient == Rational::ONE {
        let scale = BigInt::from(scale) * BigInt::from(power);
        let scale = i128::try_from(&scale).unwrap_or_else(|_| {
            if scale < BigInt::ZERO {
                i128::MIN
            } else {
                i128::MAX
            }
        });
        let bounds = project::<T>(&coefficient, scale, cx)?;
        return Ok(Prepared::Complete(Some((bounds, Some(height)))));
    }
    Ok(Prepared::Integer(
        project::<T>(&coefficient, scale, cx)?,
        power,
        Some(height),
    ))
}

/// Raise the positive factor to the nonzero integer power. Each bit extends
/// the prefix k to 2k or 2k+1. The outward endpoint operations do not
/// expand an exact numerator or denominator to O(power) bits.
async fn enclose<T: RealEndpoint>(
    factor: Bounds<T>,
    power: BigUint,
    height: Option<Rc<Height>>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Proof<T>, RealError> {
    let mut result = factor.clone();
    for bit in (0..power.bits() - 1).rev() {
        meter.halving().await?;
        let lower = result.as_bounds().0;
        result = result.square_with(cx).inspect_err(|_| {
            check_overflow::<T>(cx, |c| c.mul(lower, lower));
        })?;
        if power.bit(bit) {
            result = result.mul_with(&factor, cx).inspect_err(|_| {
                check_overflow::<T>(cx, |c| c.mul(result.as_bounds().0, factor.as_bounds().0));
            })?;
        }
    }
    Ok((result, height))
}

/// Use the logarithmic enclosure on the reassociated operands after a
/// rational proof declines. Returning no result selects the original
/// operands in the caller when nothing was reassociated.
fn fallback<'a, T: RealEndpoint>(
    base: &'a Bounds<T>,
    combined: Option<&Scaled>,
    cx: &mut T::Context,
) -> Result<Prepared<'a, T>, RealError> {
    if cx.is_unlimited() {
        return Err(RealError::Arithmetic(ConversionError::Invalid));
    }
    let Some(exponent) = combined else {
        return Ok(Prepared::Complete(None));
    };
    let range = if exponent.coefficient.is_sign_negative() {
        project::<T>(&-&exponent.coefficient, exponent.scale, cx)?.try_neg()?
    } else {
        project::<T>(&exponent.coefficient, exponent.scale, cx)?
    };
    Ok(Prepared::Logarithmic(base, range))
}

/// Try the rational specialization after both original operands are ready.
fn prepare<'a, T: RealEndpoint>(
    a: &Real<T>,
    b: &Real<T>,
    cache: &'a Cache<T>,
    key: usize,
    cx: &mut T::Context,
) -> Result<Prepared<'a, T>, RealError> {
    let radix = T::ONE.log_parts().1;
    // An exact context uses a sentinel precision. Permit a native scale's
    // worth of work and sizes backed by stored operands in that context.
    let p = if cx.is_unlimited() {
        i128::BITS as usize / 4
    } else {
        cx.precision()
    };
    let original = a;
    let mut a = a;
    let mut base = cache
        .get(&Rc::as_ptr(&a.node))
        .ok_or(RealError::Unresolved)?;
    let (lo, hi) = base.bounds.as_bounds();
    if hi <= &T::ZERO {
        return Err(RealError::Domain);
    }
    let one = || {
        Ok(Prepared::Complete(Some((
            Bounds::singleton(T::ONE)?,
            Some(Rc::new(Height::rational(&Rational::ONE))),
        ))))
    };
    if base.bounds.is_singleton() && lo == &T::ONE {
        return one();
    }
    let mut exact = a.node.power_operand(cache, p, radix);
    if let Some(value) = &exact {
        if value.coefficient <= Rational::ZERO {
            return Err(RealError::Domain);
        }
        if value.coefficient == Rational::ONE && value.scale == 0 {
            return one();
        }
    }
    let Some(mut exponent) = b.node.power_operand(cache, p, radix) else {
        return fallback(&base.bounds, None, cx);
    };
    if exponent.coefficient == Rational::ZERO {
        return if lo > &T::ZERO || exact.is_some() {
            one()
        } else {
            Err(RealError::Unresolved)
        };
    }

    // A previously evaluated positive power is still a power of its
    // original base. Cross-cancel the exponents before testing for a root.
    while exact.is_none()
        && let Node::Combine(BinaryOp::Pow, inner, e) = a.node.as_ref()
    {
        let Some(combined) = e
            .node
            .power_operand(cache, p, radix)
            .and_then(|next| exponent.combine(BinaryOp::Mul, &next, radix))
        else {
            break;
        };
        exponent = combined;
        a = inner;
        base = cache
            .get(&Rc::as_ptr(&a.node))
            .ok_or(RealError::Unresolved)?;
        exact = a.node.power_operand(cache, p, radix);
    }
    let combined = (!Rc::ptr_eq(&a.node, &original.node)).then_some(&exponent);
    let Some(ratio) = Scaled::shift(&exponent.coefficient, exponent.scale, radix, exponent.bits)
    else {
        return fallback(&base.bounds, combined, cx);
    };
    let (n, q) = ratio.into_parts();
    let (sign, power) = n.into_parts();
    if power == BigUint::ZERO {
        return one();
    }
    let inverse = sign == num_bigint::Sign::Minus;
    if let Some(root) = exact.and_then(|x| x.root(&q, radix)) {
        let root = if inverse {
            root.reciprocal().ok_or(RealError::Limit)?
        } else {
            root
        };
        return rational::<T>(root, power, cx);
    }

    // The endpoint root is an optimization for small degrees. The
    // numerator stays arbitrary precision even when this path is taken.
    let Ok(degree) = u32::try_from(q) else {
        return fallback(&base.bounds, combined, cx);
    };
    series::log_domain(&base.bounds)?;
    let mut factor = base.bounds.clone();
    let mut height = base.height.as_deref().cloned();
    if degree > 1 {
        let root = if degree == 2 {
            factor = factor.sqrt_with(cx)?;
            UnaryOp::Sqrt
        } else {
            factor = nth_root(&factor, degree, cx)?;
            UnaryOp::Root(degree)
        };
        height = height.and_then(|h| h.apply(root, key));
    }
    if inverse {
        let one = Bounds::singleton(T::ONE)?;
        let hi = factor.as_bounds().1;
        factor = one.div_with(&factor, cx).inspect_err(|_| {
            check_overflow::<T>(cx, |c| c.div(&T::ONE, hi));
        })?;
        height = height.map(Height::reciprocal);
    }
    let height = height.map(|h| Rc::new(h.positive_power(&power)));
    Ok(Prepared::Integer(factor, power, height))
}

/// Keep unrestricted power arithmetic outside the traversal frame.
pub(super) fn unrestricted<T: RealEndpoint>(
    a: &Real<T>,
    b: &Real<T>,
    cache: &Cache<T>,
    key: usize,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Option<Proof<T>>, RealError> {
    match prepare(a, b, cache, key, cx)? {
        Prepared::Complete(result) => Ok(result),
        Prepared::Integer(factor, power, height) => {
            run!(enclose(factor, power, height, cx, meter)).map(Some)
        }
        Prepared::Logarithmic(base, exponent) => Ok(Some((
            BinaryOp::Pow.evaluate_unrestricted(base, &exponent, cx, meter)?,
            None,
        ))),
    }
}

/// A logarithmic fallback owns the new exponent through a pause.
async fn logarithmic<T: RealEndpoint>(
    base: &Bounds<T>,
    exponent: Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Proof<T>, RealError> {
    Ok((
        BinaryOp::pow_kernel(base, &exponent, cx, meter).await?,
        None,
    ))
}

/// The active arithmetic for a sliced power, sized for its selected algorithm.
pub(super) enum Sliced<'a, T: RealEndpoint> {
    /// Preparation settled the power or declined the specialization.
    Complete(Option<Proof<T>>),
    /// The selected specialization may suspend at work checkpoints.
    Kernel(Pin<Box<dyn Future<Output = Result<Proof<T>, RealError>> + 'a>>),
}

/// Allocate a continuation only when a sliced traversal reaches a power.
pub(super) fn kernel<'a, T: RealEndpoint>(
    a: &Real<T>,
    b: &Real<T>,
    cache: &'a Cache<T>,
    key: usize,
    cx: &'a mut T::Context,
    meter: &'a Meter,
) -> Result<Sliced<'a, T>, RealError> {
    Ok(match prepare(a, b, cache, key, cx)? {
        Prepared::Complete(result) => Sliced::Complete(result),
        Prepared::Integer(factor, power, height) => {
            Sliced::Kernel(Box::pin(enclose(factor, power, height, cx, meter)))
        }
        Prepared::Logarithmic(base, exponent) => {
            Sliced::Kernel(Box::pin(logarithmic(base, exponent, cx, meter)))
        }
    })
}
