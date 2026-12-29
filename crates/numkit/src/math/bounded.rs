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

    /// Take a second, much longer approximation as exact if it still lies on
    /// a representable value or a midpoint. Otherwise its truncation error
    /// would select the direction. This is not a proof of exactness.
    pub(super) fn settle(&self, v: Decimal) -> Decimal {
        if self.certain(&v) {
            return v;
        }
        // The error bound in `certain` covers at most 13 digits. Round the
        // digits alone. With an exponent beyond every context they would
        // become an infinity or zero, and the conditions would be lost.
        let mut nearest = Self {
            p: v.precision().saturating_sub(13).max(1),
            ..Self::DEFAULT
        };
        let e = v.exp;
        let mut z = nearest.round(&Decimal { exp: 0, ..v });
        z.exp += e;
        z
    }

    /// Extra places for a second evaluation within the workspace limit.
    pub(super) fn retry(&self, extra: usize, args: &[&Decimal]) -> usize {
        let mut more = 2 * (extra + self.p) + 64;
        for x in args {
            if x.is_finite() {
                let zeros = usize::try_from(-x.adjusted()).unwrap_or(0);
                more = more
                    .saturating_add(x.precision())
                    .saturating_add(zeros.saturating_mul(3));
            }
        }
        more.min(MATH_PLACES.saturating_sub(self.p + 32)).max(extra)
    }
}
