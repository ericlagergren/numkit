//! Exact affine forms with one private noise symbol per new measurement.

use alloc::{rc::Rc, vec::Vec};

use crate::{
    Context, Decimal, Rational as Q,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// An enclosure for expressions that reuse the same measured input.
///
/// Assign each independent measurement with [`RealSet::affine`]. Reuse the
/// resulting value or its clone whenever a variable occurs again. Addition
/// and subtraction preserve common noise symbols. Multiplication bounds
/// quadratic remainders with a fresh symbol, so clone a computed product
/// when both uses must share that remainder.
///
/// ```
/// use numkit::{Decimal, Rational};
/// use numkit::real::{Affine, Bounds, RealSet, SetImage};
/// let unit = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
/// let x = unit.affine()?;
/// let y = Affine::constant(Rational::ONE)?.sub(&x)?;
/// let image = x.mul(&y)?.bounds_at(12)?;
/// assert_eq!(image, SetImage::Defined(Bounds::new(Decimal::ZERO, Decimal::new(25,2))?));
/// assert_eq!(x.sub(&x)?.symbols(),0);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
#[derive(Clone, Debug)]
pub struct Affine {
    /// No form denotes an empty set.
    form: Option<Form>,
}

/// The center plus a sum of coefficients times variables in [−1,1].
#[derive(Clone, Debug)]
struct Form {
    /// Exact offset.
    center: Q,
    /// At most one nonzero coefficient per symbol. Rc identity distinguishes
    /// independent observations, including identical input intervals.
    terms: Vec<(Rc<()>, Q)>,
}

/// Check the bit budget after rational reduction.
fn check(x: &Q) -> Result<(), RealError> {
    if x.numerator_limbs().len() > Affine::MAX_BITS / 64
        || x.denominator_limbs().len() > Affine::MAX_BITS / 64
    {
        Err(RealError::Limit)
    } else {
        Ok(())
    }
}

/// Bound decimal expansion before converting an input to a ratio.
fn input(x: &Decimal) -> Result<Q, RealError> {
    if x.is_zero() {
        return Ok(Q::ZERO);
    }
    let x = x.trim();
    if x.adjusted().unsigned_abs() > 4096 || x.scale() > 4096 {
        return Err(RealError::Limit);
    }
    let r = x.to_rational()?;
    check(&r)?;
    Ok(r)
}

/// Absolute value of an exact coefficient.
fn magnitude(x: &Q) -> Q {
    if x.is_sign_negative() { -x } else { x.clone() }
}

impl RealSet {
    /// Convert this measurement to an affine variable. Two calls create
    /// independent variables even on the same input. Exact singleton
    /// measurements use no symbol.
    ///
    /// # Errors
    ///
    /// Returns `Limit` for nonzero decimal inputs with an adjusted exponent
    /// magnitude or trimmed scale above 4096, or for ratios over the bit cap.
    pub fn affine(&self) -> Result<Affine, RealError> {
        let (center, radius) = match self {
            Self::Empty => return Ok(Affine { form: None }),
            Self::Interval(x) => {
                let (lo, hi) = x.as_bounds();
                let a = input(lo)?;
                let b = input(hi)?;
                let two = Q::from_integer(2);
                ((&a + &b) / &two, (b - a) / two)
            }
            Self::Ball(b) => (input(b.center())?, input(b.radius())?),
        };
        let mut f = Form::new(center)?;
        f.remainder(radius)?;
        Ok(Affine { form: Some(f) })
    }
}

impl Form {
    /// Start with an exact center.
    fn new(center: Q) -> Result<Self, RealError> {
        check(&center)?;
        Ok(Self {
            center,
            terms: Vec::new(),
        })
    }

    /// Append a nonzero coefficient, retaining the current symbol.
    fn append(&mut self, id: &Rc<()>, coefficient: Q) -> Result<(), RealError> {
        if coefficient != Q::ZERO {
            if self.terms.len() >= Affine::MAX_SYMBOLS {
                return Err(RealError::Limit);
            }
            check(&coefficient)?;
            self.terms.push((id.clone(), coefficient));
        }
        Ok(())
    }

    /// Add a symmetric uncertainty independent of all existing symbols.
    fn remainder(&mut self, r: Q) -> Result<(), RealError> {
        if r == Q::ZERO {
            return Ok(());
        }
        self.append(&Rc::new(()), r)
    }

    /// List each noise symbol once with its two coefficients. Temporary
    /// storage can hold twice the symbol limit before any cancellation.
    fn align<'a>(&'a self, rhs: &'a Self) -> Vec<(&'a Rc<()>, Q, Q)> {
        let mut pairs: Vec<_> = self
            .terms
            .iter()
            .map(|(id, a)| (id, a.clone(), Q::ZERO))
            .collect();
        for (id, b) in &rhs.terms {
            if let Some((_, _, slot)) = pairs.iter_mut().find(|(key, _, _)| Rc::ptr_eq(key, id)) {
                slot.clone_from(b);
            } else {
                pairs.push((id, Q::ZERO, b.clone()));
            }
        }
        pairs
    }
}

impl Affine {
    /// Maximum independent symbols in an input or result.
    pub const MAX_SYMBOLS: usize = 64;
    /// Maximum bits in either part of each stored ratio. Temporary
    /// products, sums and exact bounds can exceed this size.
    pub const MAX_BITS: usize = 4096;

    /// A fixed rational with no uncertainty.
    ///
    /// # Errors
    ///
    /// Rejects a numerator magnitude or denominator beyond [`Self::MAX_BITS`].
    pub fn constant(value: Q) -> Result<Self, RealError> {
        Ok(Self {
            form: Some(Form::new(value)?),
        })
    }

    /// Number of nonzero noise coefficients. Empty and constant forms
    /// both need zero symbols.
    pub fn symbols(&self) -> usize {
        self.form.as_ref().map_or(0, |f| f.terms.len())
    }

    /// Combine coefficients with matching identities.
    fn linear(&self, rhs: &Self, subtract: bool) -> Result<Self, RealError> {
        let (Some(x), Some(y)) = (&self.form, &rhs.form) else {
            return Ok(Self { form: None });
        };
        let combine = |a: &Q, b: &Q| if subtract { a - b } else { a + b };
        let mut out = Form::new(combine(&x.center, &y.center))?;
        for (id, a, b) in x.align(y) {
            out.append(id, combine(&a, &b))?;
        }
        Ok(Self { form: Some(out) })
    }

    /// Add while retaining common dependencies.
    ///
    /// # Errors
    ///
    /// Returns `Limit` if the resulting form exceeds a storage limit.
    pub fn add(&self, rhs: &Self) -> Result<Self, RealError> {
        self.linear(rhs, false)
    }

    /// Subtract. A repeated variable or computed expression cancels exactly.
    ///
    /// # Errors
    ///
    /// Returns `Limit` if the resulting form exceeds a storage limit.
    pub fn sub(&self, rhs: &Self) -> Result<Self, RealError> {
        self.linear(rhs, true)
    }

    /// Multiply using a centered bound for each square and combine both
    /// occurrences of every mixed product before bounding its magnitude.
    ///
    /// # Errors
    ///
    /// Returns `Limit` if the resulting form exceeds a storage limit.
    pub fn mul(&self, rhs: &Self) -> Result<Self, RealError> {
        let (Some(x), Some(y)) = (&self.form, &rhs.form) else {
            return Ok(Self { form: None });
        };
        let pairs = x.align(y);
        let mut center = &x.center * &y.center;
        let mut radius = Q::ZERO;
        let two = Q::from_integer(2);
        for (i, (_, a, b)) in pairs.iter().enumerate() {
            // εᵢ² is in [0,1]. Shift its midpoint into the center.
            let half = a * b / &two;
            center += &half;
            radius += magnitude(&half);
            // εᵢ εⱼ is in [−1,1] for i ≠ j.
            for (_, c, d) in pairs.iter().take(i) {
                radius += magnitude(&(a * d + b * c));
            }
        }
        let mut out = Form::new(center)?;
        for (id, a, b) in pairs {
            out.append(id, a * &y.center + b * &x.center)?;
        }
        out.remainder(radius)?;
        Ok(Self { form: Some(out) })
    }

    /// Exact endpoints of the affine enclosure, or None for the empty set.
    pub fn exact_bounds(&self) -> Option<(Q, Q)> {
        let f = self.form.as_ref()?;
        let r: Q = f.terms.iter().map(|(_, a)| magnitude(a)).sum();
        Some((&f.center - &r, &f.center + r))
    }

    /// Round both exact endpoints outward at the requested significant precision.
    ///
    /// # Errors
    ///
    /// Rejects an invalid precision or unrepresentable bounds.
    pub fn bounds_at(&self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = Context::new(precision).map_err(|_| RealError::Limit)?;
        let Some((a, b)) = self.exact_bounds() else {
            return Ok(SetImage::Empty);
        };
        let (lo, _) = Bounds::from_rational(&a, &mut cx)?.into_bounds();
        let (_, hi) = Bounds::from_rational(&b, &mut cx)?.into_bounds();
        Ok(SetImage::Defined(Bounds::new(lo, hi)?))
    }
}
