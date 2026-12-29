//! An explicit basis for a real extension of degree four.

use alloc::{vec, vec::Vec};
use core::cmp::Ordering;

use super::{Context, ConversionError, Decimal, Interval, QuadraticSurd, Rational as Q};

/// Exact real value `a + b√d + c√e + f√(de)` in a biquadratic field.
///
/// Both generators must be positive, with `d`, `e` and `de` all nonsquares.
/// Thus the four coefficients are unique in the selected basis. Equality
/// works across bases. Binary operations express the right operand in the
/// left operand's basis, so an independent third radical can give
/// [`ConversionError::Inexact`]. The size limit applies to each stored
/// rational and polynomial coefficient. Intermediate rationals can be larger.
///
/// ```
/// use numkit::{Biquadratic, Rational as Q};
/// let r = Q::from_integer;
/// let x = Biquadratic::new([r(2), r(3)], [r(0),r(1),r(1),r(0)])?;
/// assert_eq!(x.minimal_polynomial()?, [1,0,-10,0,1].map(r));
/// assert!(x.isolates(&r(3), &r(4))?);
/// let reciprocal = x.checked_recip()?;
/// assert_eq!(reciprocal.coefficients(), &[0,-1,1,0].map(r));
/// # Ok::<(),numkit::ConversionError>(())
/// ```
#[derive(Clone, Debug)]
#[must_use]
pub struct Biquadratic {
    /// Positive radicands for the two generators.
    basis: [Q; 2],
    /// Coefficients in the order 1, √d, √e, √(de).
    terms: [Q; 4],
}

/// Pair representing x + y√d.
type Pair = [Q; 2];

/// Product in the first quadratic extension.
fn product([x, y]: &Pair, [z, w]: &Pair, d: &Q) -> Pair {
    [x * z + y * w * d, x * w + y * z]
}

/// Sign without approximating either square root. For opposite signs,
/// compare the squares of the two magnitudes.
fn sign([x, y]: &Pair, d: &Q) -> Ordering {
    let a = x.cmp(&Q::ZERO);
    let b = y.cmp(&Q::ZERO);
    if a == Ordering::Equal {
        return b;
    }
    if b == Ordering::Equal || a == b {
        return a;
    }
    match (x * x).cmp(&(y * y * d)) {
        Ordering::Greater => a,
        Ordering::Less => b,
        Ordering::Equal => Ordering::Equal,
    }
}

/// x² - e y², in the first quadratic extension.
fn norm(x: &Pair, y: &Pair, d: &Q, e: &Q) -> Pair {
    let [a, b] = product(x, x, d);
    let [c, f] = product(y, y, d);
    [a - c * e, b - f * e]
}

/// Bound storage after rational reduction.
fn check(values: &[Q]) -> Result<(), ConversionError> {
    for value in values {
        if value.numerator_limbs().len() > Biquadratic::MAX_BITS / 64
            || value.denominator_limbs().len() > Biquadratic::MAX_BITS / 64
        {
            return Err(ConversionError::Range);
        }
    }
    Ok(())
}

impl Biquadratic {
    /// Maximum bit length of either part of each stored rational.
    pub const MAX_BITS: usize = 4096;

    /// Create a value with basis `[d,e]` and coefficients `[a,b,c,f]`.
    ///
    /// # Errors
    ///
    /// Nonpositive, square or dependent generators give `Invalid`.
    /// Oversized coefficients or radicands give `Range`.
    pub fn new(basis: [Q; 2], terms: [Q; 4]) -> Result<Self, ConversionError> {
        check(&basis)?;
        check(&terms)?;
        let [d, e] = &basis;
        if d <= &Q::ZERO
            || e <= &Q::ZERO
            || d.sqrt_exact().is_ok()
            || e.sqrt_exact().is_ok()
            || (d * e).sqrt_exact().is_ok()
        {
            return Err(ConversionError::Invalid);
        }
        Ok(Self { basis, terms })
    }

    /// Sum two quadratic surds with independent irrational parts.
    /// For dependent radicals, use [`QuadraticSurd::checked_add`].
    ///
    /// # Errors
    ///
    /// Returns `Invalid` for rational or dependent inputs and `Range`
    /// if the stored parts exceed [`Self::MAX_BITS`].
    pub fn sum_surds(x: &QuadraticSurd, y: &QuadraticSurd) -> Result<Self, ConversionError> {
        let (a, d, s) = x.parts();
        let (b, e, t) = y.parts();
        let unit = |negative| if negative { -Q::ONE } else { Q::ONE };
        check(&[a.clone(), b.clone()])?;
        Self::new([d.clone(), e.clone()], [a + b, unit(s), unit(t), Q::ZERO])
    }

    /// The two positive radicands.
    pub const fn basis(&self) -> &[Q; 2] {
        &self.basis
    }

    /// Coefficients in increasing basis index, starting with the rational part.
    pub const fn coefficients(&self) -> &[Q; 4] {
        &self.terms
    }

    /// Keep a previously validated basis.
    fn with_terms(&self, terms: [Q; 4]) -> Result<Self, ConversionError> {
        check(&terms)?;
        Ok(Self {
            basis: self.basis.clone(),
            terms,
        })
    }

    /// Each nonzero radical must belong to one of the three square classes.
    fn convert(&self, rhs: &Self) -> Result<[Q; 4], ConversionError> {
        if self.basis == rhs.basis {
            return Ok(rhs.terms.clone());
        }
        let [d, e] = &self.basis;
        let [j, k] = &rhs.basis;
        let [a, b, c, f] = &rhs.terms;
        let mut result = [a.clone(), Q::ZERO, Q::ZERO, Q::ZERO];
        let de = d * e;
        for (u, r) in [(b, j), (c, k), (f, &(j * k))] {
            if u == &Q::ZERO {
                continue;
            }
            let mut found = false;
            for (slot, base) in result.iter_mut().skip(1).zip([d, e, &de]) {
                if let Ok(scale) = r.checked_div(base)?.sqrt_exact() {
                    *slot = u * scale;
                    found = true;
                    break;
                }
            }
            if !found {
                return Err(ConversionError::Inexact);
            }
        }
        Ok(result)
    }

    /// Add in the receiver's basis.
    ///
    /// # Errors
    ///
    /// Returns `Inexact` outside this field or `Range` for oversized results.
    pub fn checked_add(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let [a, b, c, f] = &self.terms;
        let [u, v, w, z] = self.convert(rhs)?;
        self.with_terms([a + u, b + v, c + w, f + z])
    }

    /// Subtract in the receiver's basis.
    ///
    /// # Errors
    ///
    /// Returns `Inexact` outside this field or `Range` for oversized results.
    pub fn checked_sub(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let [a, b, c, f] = &self.terms;
        let [u, v, w, z] = self.convert(rhs)?;
        self.with_terms([a - u, b - v, c - w, f - z])
    }

    /// Split the value into x + y√e.
    fn split(&self) -> (Pair, Pair) {
        let [a, b, c, f] = self.terms.clone();
        ([a, b], [c, f])
    }

    /// Multiply x + y√e by u + v√e.
    fn times(&self, [a, b, c, f]: [Q; 4]) -> Result<Self, ConversionError> {
        let [d, e] = &self.basis;
        let (x, y) = self.split();
        let (u, v) = ([a, b], [c, f]);
        let [p, q] = product(&x, &u, d);
        let [r, s] = product(&y, &v, d);
        let [m, n] = product(&x, &v, d);
        let [i, j] = product(&y, &u, d);
        self.with_terms([p + r * e, q + s * e, m + i, n + j])
    }

    /// Multiply in the receiver's basis.
    ///
    /// # Errors
    ///
    /// Returns `Inexact` outside this field or `Range` for oversized results.
    pub fn checked_mul(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.times(self.convert(rhs)?)
    }

    /// Invert by taking the norm in each of two quadratic extensions.
    fn inverse(&self) -> Result<[Q; 4], ConversionError> {
        let [d, e] = &self.basis;
        let (x, y) = self.split();
        let [a, b] = norm(&x, &y, d, e);
        let den = (&a * &a - &b * &b * d).checked_recip()?;
        let factor = [a * &den, -b * den];
        let [p, q] = product(&x, &factor, d);
        let [r, s] = product(&y, &factor, d);
        Ok([p, q, -r, -s])
    }

    /// Reciprocal in the same field.
    ///
    /// # Errors
    ///
    /// Returns `DivisionByZero` at zero or `Range` for oversized results.
    pub fn checked_recip(&self) -> Result<Self, ConversionError> {
        self.with_terms(self.inverse()?)
    }

    /// Divide in the receiver's basis.
    ///
    /// # Errors
    ///
    /// Rejects zero divisors, operands outside this field and oversized results.
    pub fn checked_div(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let other = Self {
            basis: self.basis.clone(),
            terms: self.convert(rhs)?,
        };
        self.times(other.inverse()?)
    }

    /// Sign by a second comparison of squared magnitudes.
    fn compare(&self, [a, b, c, f]: [Q; 4]) -> Ordering {
        let [d, e] = &self.basis;
        let (x, y) = self.split();
        let left = [&x[0] - a, &x[1] - b];
        let right = [&y[0] - c, &y[1] - f];
        let u = sign(&left, d);
        let v = sign(&right, d);
        if u == Ordering::Equal {
            return v;
        }
        if v == Ordering::Equal || u == v {
            return u;
        }
        match sign(&norm(&left, &right, d, e), d) {
            Ordering::Greater => u,
            Ordering::Less => v,
            Ordering::Equal => Ordering::Equal,
        }
    }

    /// Compare exactly with a rational cut, which need not be stored
    /// as a field element.
    pub(crate) fn cmp_rational(&self, q: &Q) -> Ordering {
        self.compare([q.clone(), Q::ZERO, Q::ZERO, Q::ZERO])
    }

    /// Compare without a floating-point approximation.
    ///
    /// # Errors
    ///
    /// Returns `Inexact` if the right operand is outside this field.
    pub fn checked_cmp(&self, rhs: &Self) -> Result<Ordering, ConversionError> {
        Ok(self.compare(self.convert(rhs)?))
    }

    /// Monic minimal polynomial in descending powers, matching the order
    /// used by [`crate::Polynomial`]. Its degree is one
    /// for rational values, two for one radical, and four otherwise.
    ///
    /// # Errors
    ///
    /// Returns `Range` if a coefficient exceeds [`Self::MAX_BITS`].
    pub fn minimal_polynomial(&self) -> Result<Vec<Q>, ConversionError> {
        let [a, b, c, f] = &self.terms;
        let [d, e] = &self.basis;
        let two = Q::from_integer(2);
        let four = Q::from_integer(4);
        let h = b * b * d;
        let k = c * c * e;
        let m = f * f * d * e;
        let n = [b, c, f].into_iter().filter(|x| **x != Q::ZERO).count();
        let coefficients = if n == 0 {
            vec![Q::ONE, -a]
        } else if n == 1 {
            vec![Q::ONE, -a * two, a * a - h - k - m]
        } else {
            // Eliminate √e, then √d. The polynomial is
            // (t² - 2at + A)² - 4d(bt + B)²
            // with A = a² + b²d - c²e - f²de and B = ecf - ab.
            let p = a * a + h - k - m;
            let q = e * c * f - a * b;
            let l = -a * &two;
            let r = &four * d;
            vec![
                Q::ONE,
                &two * &l,
                &l * &l + &two * &p - &r * b * b,
                &two * (&l * &p - &r * b * &q),
                &p * &p - &r * &q * &q,
            ]
        };
        check(&coefficients)?;
        Ok(coefficients)
    }

    /// Test whether the open rational interval `(lo,hi)` contains this
    /// value and no other root of its minimal polynomial. The other real
    /// roots are exactly the distinct conjugates under generator sign flips.
    ///
    /// # Errors
    ///
    /// Requires `lo < hi` and bounds within [`Self::MAX_BITS`].
    pub fn isolates(&self, lo: &Q, hi: &Q) -> Result<bool, ConversionError> {
        if lo >= hi {
            return Err(ConversionError::Invalid);
        }
        check(core::slice::from_ref(lo))?;
        check(core::slice::from_ref(hi))?;
        let inside = |x: &Self| {
            x.cmp_rational(lo) == Ordering::Greater && x.cmp_rational(hi) == Ordering::Less
        };
        if !inside(self) {
            return Ok(false);
        }
        let [a, b, c, f] = &self.terms;
        for terms in [
            [a.clone(), -b, c.clone(), -f],
            [a.clone(), b.clone(), -c, -f],
            [a.clone(), -b, -c, f.clone()],
        ] {
            if terms != self.terms
                && inside(&Self {
                    basis: self.basis.clone(),
                    terms,
                })
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Outward decimal bounds. Increase the working precision near cancellation.
    ///
    /// # Errors
    ///
    /// Propagates failures to represent intermediate intervals in the context.
    pub fn enclose(&self, cx: &mut Context) -> Result<Interval<Decimal>, ConversionError> {
        let [a, b, c, f] = &self.terms;
        let [d, e] = &self.basis;
        let mut out = Interval::from_rational(a, cx)?;
        for (u, r) in [(b, d), (c, e), (f, &(d * e))] {
            if u != &Q::ZERO {
                let root = Interval::from_rational(r, cx)?.sqrt_with(cx)?;
                let coefficient = Interval::from_rational(u, cx)?;
                out = out.add_with(&coefficient.mul_with(&root, cx)?, cx)?;
            }
        }
        Ok(out)
    }
}

impl PartialEq for Biquadratic {
    fn eq(&self, other: &Self) -> bool {
        self.convert(other).is_ok_and(|rhs| self.terms == rhs)
    }
}

impl Eq for Biquadratic {}
