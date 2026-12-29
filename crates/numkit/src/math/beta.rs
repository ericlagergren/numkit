//! Regularized incomplete beta probabilities. Parameter order is x, a, b.

use super::certified_exp::{Rational, rational_power};
use crate::{BigUint, Coeff, Context, Decimal, Operand, Status, coeff::fits};

mod distributions;
mod inverse;

/// Integer shapes give a binomial tail. Keep the common denominator as a
/// decimal exponent and sum positive terms for the requested tail.
fn binomial(x: &Decimal, a: &Decimal, b: &Decimal, upper: bool, work: usize) -> Option<Decimal> {
    if !a.is_integer() || !b.is_integer() {
        return None;
    }
    let a = usize::try_from(a).ok()?;
    let n = a.checked_add(usize::try_from(b).ok()?)?.checked_sub(1)?;
    let x = x.trim();
    let scale = usize::try_from(-x.exp).ok()?;
    let places = scale.checked_mul(n)?;
    // The sums fit in `places` digits. Reserve space for 10^scale
    // and for multiplying a binomial term by n-j before dividing.
    let digits = places.checked_add((n.ilog10() + 1) as usize)?;
    if places > work || scale == 0 || !fits(digits as u64) {
        return None;
    }
    let m = x.coefficient();
    let rest = crate::coeff::ten(scale) - &m;
    let mut sum = BigUint::ZERO;
    let mut term = num_traits::pow(rest.clone(), n);
    for j in 0..=n {
        if (j < a) == upper {
            sum += &term;
        }
        if j == n || upper && j + 1 == a {
            break;
        }
        term /= &rest;
        term *= &m;
        term *= n - j;
        term /= j + 1;
    }
    let mut coefficient = Coeff::from(sum);
    let stripped = coefficient.strip(places);
    Some(Decimal::raw(
        false,
        coefficient,
        -((places - stripped) as i64),
    ))
}

/// Recognize a compact terminating power using the exact decimal factors
/// of the base. This does not align x with the unit at exponent zero.
fn exact_power(x: &Decimal, a: &Decimal, work: usize) -> Option<Decimal> {
    let (m, d) = if a.is_integer() {
        (u64::try_from(a).ok()?, 1)
    } else {
        let a = a.trim();
        // The denominator is at least 2^k after removing trailing zeros
        // from a decimal with k fractional places.
        if a.exp < -63 || a.adjusted() > 19 {
            return None;
        }
        let (m, d) = a.to_ratio().ok()?;
        (m.try_into().ok()?, d.try_into().ok()?)
    };
    match rational_power(work, x, m, d, false) {
        Rational::Exact(power) => Some(power),
        _ => None,
    }
}

/// With integral b the series terminates after a change of variables:
/// I_x(a,b) = x^a sum_{j=0}^{b-1} (a)_j (1-x)^j / j!.
/// Test x^a for an exact rational power before using logarithms.
/// Multiply by (b-1)! first so every intermediate division is exact.
fn power_polynomial(
    x: &Decimal,
    a: &Decimal,
    b: &Decimal,
    upper: bool,
    work: usize,
) -> Option<Decimal> {
    let flip = a.is_integer();
    let (a, b) = if flip { (b, a) } else { (a, b) };
    if !b.is_integer() || a.is_integer() {
        return None;
    }
    let n = usize::try_from(b).ok()?;
    let shape = a.trim();
    let x = &x.trim();
    let scale = usize::try_from(-x.exp).ok()?;
    let count_digits = (n.ilog10() + 1) as usize;
    let degree = n - 1;
    let factorial = degree.checked_mul(count_digits)?;
    // The stored coefficient of (a+j)(1-x) uses at most one sum
    // carry beyond the larger addend in a+j, plus both decimal scales.
    let factor = usize::try_from(
        (shape.adjusted() + 1)
            .max(count_digits as i64)
            .checked_sub(shape.exp)?,
    )
    .ok()?;
    let factor = factor.checked_add(scale)?.checked_add(1)?;
    // Include the factorial, an addition carry for the sum of n terms,
    // and up to four places per factorial digit in a terminating quotient.
    let polynomial = degree
        .checked_mul(factor)?
        .checked_add(factorial.checked_mul(5)?)?
        .checked_add(count_digits)?;
    let digits = polynomial.max(scale.checked_add(1)?);
    if shape.exp < -63 || digits > work || !fits(digits as u64) {
        return None;
    }
    let mut exact = Context::UNLIMITED;
    let rest = exact.sub(&Decimal::ONE, x);
    let (z, other) = if flip { (&rest, x) } else { (x, &rest) };
    let power = exact_power(z, &shape, work)?;
    let span = usize::try_from(power.exp.unsigned_abs())
        .ok()?
        .max(power.precision());
    let digits = polynomial.checked_add(span)?.checked_add(1)?;
    if digits > work || !fits(digits as u64) {
        return None;
    }
    let mut den = Decimal::ONE;
    for j in 2..n {
        den = exact.mul(&den, &Decimal::from(j));
    }
    let mut term = den.clone();
    let mut sum = term.clone();
    for j in 1..n {
        let shape = exact.add(&shape, &Decimal::from(j - 1));
        term = exact.mul(&term, &shape);
        term = exact.mul(&term, other);
        term = exact.div(&term, &Decimal::from(j));
        sum = exact.add(&sum, &term);
    }
    let num = exact.mul(&power, &sum);
    let mut p = exact.div(&num, &den);
    if upper != flip {
        p = exact.sub(&Decimal::ONE, &p);
    }
    (p.is_finite() && !exact.status().contains(Status::INEXACT)).then(|| p.trim())
}

/// One modified Lentz update with unit partial denominators. Reject a
/// zero divisor instead of substituting an arbitrary small number.
fn update(
    cx: &mut Context,
    c: &mut Decimal,
    d: &mut Decimal,
    f: &mut Decimal,
    term: &Decimal,
) -> Option<bool> {
    let v = cx.fma(term, d, &Decimal::ONE);
    if v.is_zero() || c.is_zero() {
        return None;
    }
    *d = cx.div(&Decimal::ONE, &v);
    let ratio = cx.div(term, c);
    *c = cx.add(&Decimal::ONE, &ratio);
    let delta = cx.mul(c, d);
    *f = cx.mul(f, &delta);
    if !f.is_finite() || f.is_zero() {
        return None;
    }
    let error = cx.sub(&delta, &Decimal::ONE);
    Some(error.is_zero() || error.adjusted() < 12 - cx.p as i64)
}

/// Reciprocal of the incomplete beta continued fraction (DLMF 8.17.22).
fn fraction(
    cx: &mut Context,
    x: &Decimal,
    a: &Decimal,
    b: &Decimal,
    sum: &Decimal,
) -> Option<Decimal> {
    let mut c = Decimal::ONE;
    let first = cx.mul(sum, x);
    let a1 = cx.add(a, &Decimal::ONE);
    let ratio = cx.div(&first, &a1);
    // First reciprocal denominator, 1 / (1 - (a+b)x / (a+1)).
    let den = cx.sub(&Decimal::ONE, &ratio);
    if den <= Decimal::ZERO {
        return None;
    }
    let mut d = cx.div(&Decimal::ONE, &den);
    let mut f = d.clone();
    let mut previous = false;
    for j in 1..=usize::MAX / 2 {
        let k = Decimal::from(j);
        let mid = cx.add(a, &Decimal::from(2 * j));
        let left = cx.sub(&mid, &Decimal::ONE);
        let right = cx.add(&mid, &Decimal::ONE);

        let diff = cx.sub(b, &k);
        if diff.is_zero() {
            return Some(f);
        }
        let t = cx.mul(&k, &diff);
        let top = cx.mul(&t, x);
        let bottom = cx.mul(&left, &mid);
        let even = cx.div(&top, &bottom);
        let small_even = update(cx, &mut c, &mut d, &mut f, &even)?;

        let ak = cx.add(a, &k);
        let sk = cx.add(sum, &k);
        let t = cx.mul(&ak, &sk);
        let top = cx.mul(&t, x);
        let bottom = cx.mul(&mid, &right);
        let odd = -cx.div(&top, &bottom);
        let small_odd = update(cx, &mut c, &mut d, &mut f, &odd)?;
        if previous && small_even && small_odd {
            return Some(f);
        }
        previous = small_even && small_odd;
    }
    None
}

/// Logarithm of the reciprocal beta function. Inverse searches reuse
/// this normalization across all points at a given working precision.
fn normalization(cx: &mut Context, sum: &Decimal, a: &Decimal, b: &Decimal) -> Decimal {
    let mut log = cx.log_gamma(sum).0;
    for shape in [a, b] {
        let term = cx.log_gamma(shape).0;
        log = cx.sub(&log, &term);
    }
    log
}

/// Return the favorable log probability, its continued-fraction factor
/// and whether reflection selected the upper tail.
fn direct(
    cx: &mut Context,
    x: &Decimal,
    a: &Decimal,
    b: &Decimal,
    sum: &Decimal,
    cached: Option<&Decimal>,
) -> Option<(Decimal, Decimal, bool)> {
    let left = cx.add(a, &Decimal::ONE);
    let right = cx.add(sum, &Decimal::from(2));
    let flip = *x > cx.div(&left, &right);
    let reflected;
    let (t, u, v) = if flip {
        reflected = cx.sub(&Decimal::ONE, x);
        (&reflected, b, a)
    } else {
        (x, a, b)
    };
    let f = fraction(cx, t, u, v, sum)?;
    if f <= Decimal::ZERO {
        return None;
    }

    let mut log = cached
        .cloned()
        .unwrap_or_else(|| normalization(cx, sum, u, v));
    let ln_t = cx.ln(t);
    log = cx.fma(u, &ln_t, &log);
    let ln_rest = cx.ln_1p(&-t);
    log = cx.fma(v, &ln_rest, &log);
    let ratio = cx.div(&f, u);
    let factor = cx.ln(&ratio);
    log = cx.add(&log, &factor);
    if !log.is_finite() || log >= Decimal::ZERO {
        return None;
    }

    Some((log, ratio, flip))
}

impl Context {
    /// Regularized incomplete beta I_x(a,b), in argument order `(x, a, b)`.
    /// Requires finite 0 ≤ x ≤ 1 and finite positive shapes a and b.
    /// Invalid inputs signal [`Status::INVALID_OPERATION`]. NaNs propagate.
    ///
    /// Endpoints, the uniform distribution, the symmetry center, small
    /// integer shapes and some rational powers have exact paths. Other
    /// cases use a positive series with a geometric remainder bound.
    /// Unrepresentable work signals [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(6)?;
    /// let half = Decimal::new(5, 1);
    /// let p = cx.regularized_beta(&half, &Decimal::from(2), &Decimal::from(3));
    /// assert_eq!(p, Decimal::new(6875, 4));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn regularized_beta(
        &mut self,
        x: &impl Operand,
        a: &impl Operand,
        b: &impl Operand,
    ) -> Decimal {
        self.beta_probability(&x.as_decimal(), &a.as_decimal(), &b.as_decimal(), false)
    }

    /// Upper tail 1 − I_x(a,b), in argument order `(x, a, b)`.
    /// Evaluate before rounding the lower tail. The domain, accuracy
    /// and limits are those of [`Self::regularized_beta`].
    pub fn regularized_beta_complement(
        &mut self,
        x: &impl Operand,
        a: &impl Operand,
        b: &impl Operand,
    ) -> Decimal {
        self.beta_probability(&x.as_decimal(), &a.as_decimal(), &b.as_decimal(), true)
    }

    /// Check domains and exact cases before refining the bounds.
    fn beta_probability(&mut self, x: &Decimal, a: &Decimal, b: &Decimal, upper: bool) -> Decimal {
        if let Some(nan) = self.nan(&[x, a, b]) {
            return nan;
        }
        if !x.is_finite()
            || *x < Decimal::ZERO
            || *x > Decimal::ONE
            || [a, b]
                .iter()
                .any(|v| !v.is_finite() || v.neg || v.is_zero())
        {
            return self.invalid();
        }
        if x.is_zero() || *x == Decimal::ONE {
            return self.round(&if x.is_zero() == upper {
                Decimal::ONE
            } else {
                Decimal::ZERO
            });
        }
        if *a == Decimal::ONE && *b == Decimal::ONE {
            return if upper {
                self.sub(&Decimal::ONE, x)
            } else {
                self.round(x)
            };
        }
        if a == b && *x == Decimal::new(5, 1) {
            return self.round(&Decimal::new(5, 1));
        }
        if *b == Decimal::ONE {
            let x = x.trim();
            if let Some(value) = exact_power(&x, a, self.p.saturating_add(24)) {
                if upper {
                    return self.sub(&Decimal::ONE, &value);
                }
                if self.exact && value.exp < self.etiny() {
                    return self.limit();
                }
                return self.round(&value);
            }
            if !upper {
                return if self.exact {
                    self.limit()
                } else {
                    self.pow(&x, a)
                };
            }
        }
        let exact = |p| binomial(x, a, b, upper, p).or_else(|| power_polynomial(x, a, b, upper, p));
        if let Some(z) = exact(self.p.saturating_add(24)) {
            return self.round(&z);
        }
        if self.exact {
            return self.limit();
        }
        self.refine_positive(true, |c| {
            if let Some(z) = exact(c.p) {
                return crate::Interval::singleton(z);
            }
            super::probability::beta(c, x, a, b, upper)
        })
    }
}
