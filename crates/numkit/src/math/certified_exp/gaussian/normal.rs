//! Certified standard normal probabilities and density.

use super::{
    Endpoints, PLACES, argument, positive, project, quotient, restore, root_pi, scaled_exp,
    square_floor,
};
use crate::{Context, Decimal, Small};

/// Reflection chooses one of the two probabilities before any arithmetic.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Quantity {
    /// P(Z > |x|).
    SmallTail,
    /// P(Z ≤ |x|).
    LargeTail,
    /// The even density φ(x).
    Density,
}

/// Select the probability without negating a potentially long input.
const fn probability(x: &Decimal, upper: bool) -> Quantity {
    if x.neg ^ upper {
        Quantity::SmallTail
    } else {
        Quantity::LargeTail
    }
}

/// Divide both endpoints by √2 on the w-place grid, using the upper
/// denominator for the lower endpoint and vice versa.
fn over_root_two(m: &Endpoints, w: usize) -> Endpoints {
    let lo = Small(2).scale(2 * w).sqrt().0;
    let hi = lo.add(&Small(1));
    (
        quotient(&m.0.scale(w), &hi, false, false),
        quotient(&m.1.scale(w), &lo, false, true),
    )
}

/// Keep the full coefficient and exponent when halving erfc. Even
/// the unhalved probability can be outside the destination range.
fn half(x: Decimal) -> Decimal {
    Decimal::raw(x.neg, x.coeff.mul(&Small(5)), x.exp - 1)
}

/// Enclose exp(−z)/√(2π), including z = 0 at the mode.
fn density(z: Endpoints, w: usize) -> Option<(Decimal, Decimal)> {
    let (a, b) = root_pi(w, 2)?;
    let unit = Small(1).scale(2 * w);
    let lo = quotient(&unit, &b, false, false);
    let hi = quotient(&unit, &a, false, true);
    Some((
        scaled_exp(z.1, lo, 0, w, false)?,
        scaled_exp(z.0, hi, 0, w, true)?,
    ))
}

/// Enclose u=|x|/√2 and z=x²/2 separately. This keeps the uncertainty
/// in √2 out of the exponential, especially in small probabilities.
fn attempt(cx: &mut Context, x: &Decimal, q: Quantity, w: usize) -> Option<Decimal> {
    // A stored zero may have an arbitrarily large positive exponent.
    if x.is_zero() {
        let (lo, hi) = density((Small(0), Small(0)), w)?;
        return project(cx, lo, hi);
    }
    let s = x.adjusted().min(0);
    let (m, square) = argument(x, w, s);
    let z = (
        quotient(&square.0, &Small(2), false, false),
        quotient(&square.1, &Small(2), false, true),
    );
    if q == Quantity::Density {
        let (lo, hi) = density(z, w)?;
        return project(cx, lo, hi);
    }
    let floor = square_floor(&z, w)?;
    let large = q == Quantity::LargeTail;
    if large && floor >= 3 * (cx.p as u64 + 2) {
        // 0 < 1 − Φ(|x|) < exp(−z) < 10^(−p−2).
        return Some(cx.near(&Decimal::ONE, true));
    }
    let u = over_root_two(&m, w);
    let (values, tail) = positive(&u, z, s, w, floor)?;
    let (lo, hi) = restore(values, tail, large, true, w)?;
    project(cx, half(lo), half(hi))
}

impl Context {
    /// Correctly round the standard normal CDF Φ(x) = P(Z ≤ x) in
    /// the caller's mode. See [`Self::normal_cdf_certified_with_limit`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let x = Decimal::from(10);
    /// assert_eq!(cx.normal_cdf_certified(&x), Decimal::ONE);
    /// assert_eq!(cx.normal_sf_certified(&x).to_string(), "7.6198530E-24");
    /// assert_eq!(cx.normal_pdf_certified(&x).to_string(), "7.6945986E-23");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn normal_cdf_certified(&mut self, x: &Decimal) -> Decimal {
        self.normal_cdf_certified_with_limit(x, PLACES)
    }

    /// As [`Self::normal_cdf_certified`] with working decimal places
    /// limited to `min(max_precision, 4096)`. Integer scratch can use
    /// three times that width plus guards. NaNs, infinities and signed
    /// zeros bypass this budget. Other inputs require finite destination
    /// precision within budget. If rounding or conditions are unresolved,
    /// return a quiet NaN and add only [`crate::Status::INSUFFICIENT_STORAGE`].
    pub fn normal_cdf_certified_with_limit(
        &mut self,
        x: &Decimal,
        max_precision: usize,
    ) -> Decimal {
        self.certified_normal(x, probability(x, false), max_precision)
    }

    /// Correctly round the standard normal survival probability P(Z > x).
    /// Evaluate a small tail directly. See [`Self::normal_sf_certified_with_limit`].
    pub fn normal_sf_certified(&mut self, x: &Decimal) -> Decimal {
        self.normal_sf_certified_with_limit(x, PLACES)
    }

    /// As [`Self::normal_sf_certified`] with the same 4,096-place limit
    /// and exhaustion rules as [`Self::normal_cdf_certified_with_limit`].
    pub fn normal_sf_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_normal(x, probability(x, true), max_precision)
    }

    /// Correctly round the standard normal density exp(−x²/2)/√(2π).
    /// See [`Self::normal_pdf_certified_with_limit`].
    pub fn normal_pdf_certified(&mut self, x: &Decimal) -> Decimal {
        self.normal_pdf_certified_with_limit(x, PLACES)
    }

    /// As [`Self::normal_pdf_certified`] with the 4,096-place limit and
    /// exhaustion rules of [`Self::normal_cdf_certified_with_limit`].
    /// The density requires a finite budgeted precision for **all**
    /// finite arguments, including signed zeros.
    pub fn normal_pdf_certified_with_limit(
        &mut self,
        x: &Decimal,
        max_precision: usize,
    ) -> Decimal {
        self.certified_normal(x, Quantity::Density, max_precision)
    }

    /// Handle exact and open-cell cases before the refinement loop.
    fn certified_normal(&mut self, x: &Decimal, q: Quantity, max_precision: usize) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        let large = q == Quantity::LargeTail;
        if x.is_infinite() {
            return self.round(&Decimal::from(u8::from(large)));
        }
        let half = Decimal::new(5, 1);
        if q != Quantity::Density && x.is_zero() {
            return self.round(&half);
        }
        let limit = max_precision.min(PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        if q != Quantity::Density && x.adjusted() < -(self.p as i64) - 2 {
            // 0 < |Φ(x) − 1/2| < |x|. Keep the side even if 1/2
            // is a rounding midpoint in the destination context.
            return self.near(&half, !large);
        }
        if x.cmp_mag(&Decimal::new(3, -9)).is_ge() {
            // Both positive tails and density are below exp(−4.5·10¹⁸).
            return if large {
                self.near(&Decimal::ONE, true)
            } else {
                self.extreme(false, false)
            };
        }
        let mut w = (self.p + 24).min(limit);
        loop {
            if let Some(answer) = attempt(self, x, q, w) {
                return answer;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
