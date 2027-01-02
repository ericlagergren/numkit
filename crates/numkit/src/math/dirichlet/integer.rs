//! L-values at bounded integer orders for real and quartic characters.

mod quartic;

use alloc::vec::Vec;

use crate::{
    BigUint, Context, ConversionError, Decimal, Interval, Rational, Status, cancel, discrete,
    math::hurwitz,
};

/// A real character is zero off the units and a homomorphism on
/// them. Check every entry before multiplying any two signed values.
pub(super) fn valid(chi: &[i8]) -> bool {
    let q = chi.len();
    if q == 0 {
        return false;
    }
    for (a, &value) in chi.iter().enumerate() {
        let unit = cancel::word(a as u64, q as u64) == 1;
        if !matches!(value, -1..=1) || unit != (value != 0) {
            return false;
        }
    }
    for (a, &u) in chi.iter().enumerate() {
        for (b, &v) in chi.iter().enumerate() {
            if chi.get(a * b % q) != Some(&(u * v)) {
                return false;
            }
        }
    }
    true
}

/// Positive representatives of the units. The sole class modulo one
/// has representative 1 even though it occupies index zero.
pub(super) fn units(chi: &[i8]) -> impl Iterator<Item = (u32, i8)> {
    chi.iter().enumerate().filter_map(|(index, &sign)| {
        let a = if index == 0 { chi.len() } else { index };
        (sign != 0).then_some((a as u32, sign))
    })
}

/// L(1−n,χ) = −Σ χ(a) q^n B_n(a/q)/(nq). The coefficient
/// of a^(n−k) is binomial(n,k) q^k B_k before the final division.
pub(super) fn continued(n: u32, chi: &[i8]) -> Result<Rational, ConversionError> {
    let q = chi.len() as u32;
    let mut weight = Rational::ONE;
    let mut polynomial = Vec::with_capacity(n as usize + 1);
    for k in 0..=n {
        polynomial.push(&weight * discrete::bernoulli(k)?);
        weight *= Rational::new(i128::from((n - k) * q), u128::from(k + 1))?;
    }
    let mut total = Rational::ZERO;
    for (a, sign) in units(chi) {
        let x = Rational::from_integer(i128::from(a));
        let mut value = Rational::ZERO;
        for coefficient in &polynomial {
            value *= &x;
            value += coefficient;
        }
        if sign > 0 {
            total += value;
        } else {
            total -= value;
        }
    }
    Ok(total * Rational::new(-1, u128::from(n * q))?)
}

/// Sum the signed residue progressions before dividing by q^s. At
/// order one a nonprincipal character cancels the common pole exactly.
fn bounds(order: u32, chi: &[i8], p: usize) -> Result<Interval<Decimal>, ConversionError> {
    let mut cx = Context {
        p,
        ..Context::DEFAULT
    };
    let q = Interval::singleton(Decimal::from(chi.len()))?;
    let mut sum = Interval::singleton(Decimal::ZERO)?;
    for (a, value) in units(chi) {
        let shift = Interval::singleton(Decimal::from(a))?.div_with(&q, &mut cx)?;
        let term = hurwitz::progression(&mut cx, order, &shift)?;
        sum = if value > 0 {
            sum.add_with(&term, &mut cx)?
        } else {
            sum.sub_with(&term, &mut cx)?
        };
    }
    let scale = Decimal::from(BigUint::from(chi.len()).pow(order));
    sum.div_with(&Interval::singleton(scale)?, &mut cx)
}

impl Context {
    /// Evaluate the Dirichlet L-function for a real character at an
    /// integer order. Supply the full table χ(0), …, χ(q−1), including
    /// zero on every nonunit. Modulus one uses `[1]`.
    ///
    /// The supported range is −32 through 64 with 1 ≤ q ≤ 32. Invalid
    /// or empty tables in the size budget signal [`Status::INVALID_OPERATION`].
    /// At order one a principal character gives positive infinity with
    /// [`Status::DIVISION_BY_ZERO`]. Nonpositive orders round an exact
    /// rational continuation through [`Rational::to_decimal`].
    ///
    /// Other positive orders require finite precision and room for
    /// Hurwitz refinement. Unsupported sizes, orders, precision and unresolved
    /// rounding return quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(24)?;
    /// let chi = [0, 1, 0, -1];
    /// assert_eq!(cx.dirichlet_l_integer(2, &chi), cx.catalan());
    /// assert_eq!(cx.dirichlet_l_integer(0, &chi), Decimal::new(5, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn dirichlet_l_integer(&mut self, order: i32, chi: &[i8]) -> Decimal {
        if chi.len() > 32 {
            return self.limit();
        }
        if !valid(chi) {
            return self.invalid();
        }
        if !(-32..=64).contains(&order) {
            return self.limit();
        }
        if order == 1 && !chi.contains(&-1) {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        self.dirichlet_component(order, chi)
    }

    /// One nonempty signed residue sum with a checked modulus and
    /// order. At order one the coefficients must sum to zero.
    fn dirichlet_component(&mut self, order: i32, chi: &[i8]) -> Decimal {
        if order <= 0 {
            return match continued(order.unsigned_abs() + 1, chi) {
                Ok(x) => x.to_decimal(self),
                Err(_) => self.limit(),
            };
        }
        self.refine_hurwitz(|p| bounds(order as u32, chi, p))
    }
}
