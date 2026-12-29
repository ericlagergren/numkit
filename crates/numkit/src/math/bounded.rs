//! Fixed work limits of the gamma, Gaussian and related functions.

use super::Work;
use crate::{Context, Decimal, Status};

/// Largest workspace, in decimal places including guard digits.
pub(crate) const MATH_PLACES: usize = 100_000;

impl Context {
    /// Workspace for precision, cancellation, argument reduction and guard
    /// digits.
    pub(super) fn math_work(&mut self, extra: usize) -> Option<Work> {
        // The extra places compensate for cancellation and
        // argument reduction. The 32 guard places are a working
        // margin, not an error bound for the final digit.
        let places = self.p.saturating_add(extra).saturating_add(32);
        if places > MATH_PLACES || self.exact {
            self.flags |= Status::INSUFFICIENT_STORAGE;
            None
        } else {
            Some(Work::new(places))
        }
    }

    /// Whether the guard digits decide the rounding of an approximation.
    ///
    /// Working errors stay far below 10^12 units of the last place. Digits
    /// within that distance of a representable value or a midpoint leave
    /// the direction open.
    pub(super) fn certain(&self, v: &Decimal) -> bool {
        self.decided(v, false)
    }

    /// The same test. A result rounded to nearest depends only on its
    /// distance from a midpoint.
    pub(super) fn decided(&self, v: &Decimal, nearest: bool) -> bool {
        if !v.is_finite() || v.is_zero() {
            return true;
        }
        let digits = v.precision() as i64;
        let cut = (digits - self.p as i64).max(self.etiny() - v.exp);
        if !(14..=digits).contains(&cut) {
            return true;
        }
        self.resolved(v, 0, nearest)
    }
}
