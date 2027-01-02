//! Certify Gaussian inverses by proving a bracket with forward bounds.

use core::cmp::Ordering;

use super::{argument, grid_fits, next_width, positive, project, restore, root_two, square_floor};
use crate::{Context, Decimal, Small, Status};

/// A seed of d places needs a 2(d+48) place forward verification.
const MAX_SEED: usize = Context::MAX_PRECISION / 2 - 48;

/// Check the verification grid before allocating a seed or running probes.
fn forward_width(digits: usize) -> Option<usize> {
    let w = digits.checked_add(48)?.checked_mul(2)?;
    grid_fits(w).then_some(w)
}

/// Map a caller's argument to a positive inverse error function.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Inverse {
    /// erf⁻¹
    Erf,
    /// erfc⁻¹
    Erfc,
    /// Φ⁻¹
    Normal,
}

/// Solve for y > 0, then restore the scale and sign at the very end.
struct Target {
    /// Exact positive distance, no larger than 1/2.
    value: Decimal,
    /// Solve erfc(y) = value. Otherwise solve erf(y) = value.
    tail: bool,
    /// Multiply y by √2 before rounding.
    normal: bool,
    /// Negate before rounding.
    negative: bool,
}

/// Subtract only neighboring constants with unlimited precision. These
/// differences cannot expand the coefficient by a large exponent gap.
/// Scaling the normal distance by two can add one input digit.
fn reduce(x: &Decimal, op: Inverse) -> Option<Target> {
    let mut exact = Context::UNLIMITED;
    let half = Decimal::new(5, 1);
    let normal = op == Inverse::Normal;
    let (mut value, tail, negative) = match op {
        Inverse::Erf => {
            let a = x.abs();
            if a > half {
                (exact.sub(&Decimal::ONE, &a), true, x.neg)
            } else {
                (a, false, x.neg)
            }
        }
        Inverse::Erfc | Inverse::Normal => {
            let (end, center, switch) = if normal {
                (Decimal::ONE, half, Decimal::new(25, 2))
            } else {
                (Decimal::from(2), Decimal::ONE, half)
            };
            let reflected = *x > center;
            let q = if reflected {
                exact.sub(&end, x)
            } else {
                x.clone()
            };
            let tail = q <= switch;
            let d = if tail { q } else { exact.sub(&center, &q) };
            (d, tail, reflected ^ normal)
        }
    };
    if !value.is_finite() || value <= Decimal::ZERO || exact.status().contains(Status::INEXACT) {
        return None;
    }
    if normal {
        value.coeff = value.coeff.add(&value.coeff);
    }
    Some(Target {
        value,
        tail,
        normal,
        negative,
    })
}

impl Target {
    /// The guarded inverse sees a bounded prefix and a private context.
    /// Neither the seed's accuracy nor its flags enter the certificate.
    fn candidates(&self, digits: usize) -> Option<(Decimal, Decimal)> {
        let skip = self.value.precision().saturating_sub(digits);
        let head = Decimal::raw(
            false,
            self.value.coeff.discard(skip as i64, false).0,
            self.value.exp + skip as i64,
        );
        let mut work = Context::new(digits).ok()?;
        // The seed input was truncated to digits. Discard the solver's
        // internal guard digits before choosing probes around that cell.
        let seed = work.gaussian_seed(head, self.tail)?;
        let y = work.round(&seed);
        if !y.is_finite() || y <= Decimal::ZERO {
            return None;
        }
        // Drop at most eight guard digits and probe on either side
        // of the entire discarded cell. A miss costs only a retry.
        let cut = y.precision().saturating_sub(2).min(8) as i64;
        let m = y.coeff.discard(cut, false).0;
        if m <= Small(1) {
            return None;
        }
        let e = y.exp + cut;
        let lo = Decimal::raw(false, m.sub(&Small(1)), e);
        let hi = Decimal::raw(false, m.add(&Small(2)), e);
        // Keep the probes in the supported forward range even if the
        // seed is poor. The small erfc target requires erf(y) ≥ 1/2.
        if self.tail {
            if lo < Decimal::new(1, 1) || hi >= Decimal::new(2, -9) {
                return None;
            }
        } else if hi > Decimal::from(2) {
            return None;
        }
        Some((lo, hi))
    }

    /// Strict separation proves the side of a probe for this exact
    /// target. For decreasing erfc the two inequalities are reversed.
    fn separated(&self, probe: &Decimal, lower: bool, w: usize) -> Option<bool> {
        let s = probe.adjusted().min(0);
        let (m, z) = argument(probe, w, s);
        let square = square_floor(&z, w)?;
        let (values, direct) = positive(&m, z, s, w, square)?;
        let (lo, hi) = restore(values, direct, false, self.tail, w)?;
        Some(if lower ^ self.tail {
            hi < self.value
        } else {
            lo > self.value
        })
    }

    /// Verify both endpoints independently, then enclose the requested
    /// signed value before any destination rounding.
    fn bracket(&self, digits: usize, w: usize) -> Option<(Decimal, Decimal)> {
        let (mut lo, mut hi) = self.candidates(digits)?;
        if !self.separated(&lo, true, w)? || !self.separated(&hi, false, w)? {
            return None;
        }
        if self.normal {
            let (a, b) = root_two(w);
            lo = Decimal::raw(false, lo.coeff.mul(&a), lo.exp - w as i64);
            hi = Decimal::raw(false, hi.coeff.mul(&b), hi.exp - w as i64);
        }
        if self.negative {
            (lo, hi) = (-hi, -lo);
        }
        Some((lo, hi))
    }
}

/// The endpoints have an infinite inverse with division by zero.
const fn pole(cx: &mut Context, negative: bool) -> Decimal {
    cx.raise(Status::DIVISION_BY_ZERO);
    Decimal::INFINITY.with_sign(negative)
}

/// Handle the domain, poles and exact center before any work limit.
fn special(cx: &mut Context, x: &Decimal, op: Inverse) -> Option<Decimal> {
    if let Some(n) = cx.nan(&[x]) {
        return Some(n);
    }
    if op == Inverse::Erf {
        return match x.cmp_mag(&Decimal::ONE) {
            Ordering::Greater => Some(cx.invalid()),
            Ordering::Equal => Some(pole(cx, x.neg)),
            Ordering::Less if x.is_zero() => Some(cx.round(x)),
            Ordering::Less => None,
        };
    }
    let normal = op == Inverse::Normal;
    let end = Decimal::from(if normal { 1 } else { 2 });
    let center = if normal {
        Decimal::new(5, 1)
    } else {
        Decimal::ONE
    };
    if *x < Decimal::ZERO || *x > end {
        Some(cx.invalid())
    } else if x.is_zero() {
        Some(pole(cx, normal))
    } else if *x == end {
        Some(pole(cx, !normal))
    } else if *x == center {
        Some(cx.round(&Decimal::ZERO))
    } else {
        None
    }
}

impl Context {
    /// Maximum seed width for a pair of directed Gaussian forward checks.
    #[cfg(feature = "stats")]
    pub(crate) const MAX_GAUSSIAN_SEED: usize = MAX_SEED;

    /// One verified inverse bracket for a probability strictly below 1/2.
    /// An inconclusive seed or either failed forward test requires refinement.
    #[cfg(feature = "stats")]
    pub(crate) fn lower_normal_bracket(p: &Decimal, digits: usize) -> Option<(Decimal, Decimal)> {
        if digits == 0 || !(p > &Decimal::ZERO && p < &Decimal::new(5, 1)) {
            return None;
        }
        let w = forward_width(digits)?;
        reduce(p, Inverse::Normal)?.bracket(digits, w)
    }

    /// Correctly round erf⁻¹(x) on [−1, 1]. Preserve signed zero and
    /// return signed infinity with division by zero at the endpoints.
    /// Nontrivial inputs require a finite destination precision. Each trial
    /// uses a private seed and two forward checks at twice its width plus
    /// guard digits. Exact complements can use the full input width plus
    /// one digit. If the workspace runs out before the bracket decides the
    /// answer and its flags, return a quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let half = Decimal::new(5, 1);
    /// assert_eq!(cx.erf_inv_certified(&half).to_string(), "0.47693628");
    /// assert_eq!(cx.erfc_inv_certified(&half).to_string(), "0.47693628");
    /// assert_eq!(cx.normal_inv_certified(&half), Decimal::ZERO);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn erf_inv_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_inverse(x, Inverse::Erf)
    }

    /// Correctly round erfc⁻¹(x) on [0, 2]. The endpoints 0 and 2
    /// signal division by zero and give +∞ and −∞ respectively.
    /// See [`Self::erf_inv_certified`] for refinement and workspace behavior.
    pub fn erfc_inv_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_inverse(x, Inverse::Erfc)
    }

    /// Correctly round the standard normal quantile Φ⁻¹(p) on [0, 1].
    /// The endpoints 0 and 1 signal division by zero and give −∞ and
    /// +∞ respectively. See [`Self::erf_inv_certified`] for refinement
    /// and workspace behavior.
    pub fn normal_inv_certified(&mut self, p: &Decimal) -> Decimal {
        self.certified_inverse(p, Inverse::Normal)
    }

    /// Keep the private estimate and forward endpoint checks on matching
    /// working grids. Retry at higher precision while the grids fit.
    fn certified_inverse(&mut self, x: &Decimal, op: Inverse) -> Decimal {
        if let Some(y) = special(self, x, op) {
            return y;
        }
        if !self.refinable() {
            return self.limit();
        }
        let Some(target) = reduce(x, op) else {
            return self.limit();
        };
        if !target.tail && target.value.adjusted() < self.etiny() - 2 {
            // For d ≤ 1/2, erf(2d) > d by integrating 1−t² ≤ exp(−t²).
            // Thus 0 < y < 2d and even √2 y lies in the first half-step.
            return self.extreme(target.negative, false);
        }
        let mut digits = self.p.saturating_add(16).min(MAX_SEED);
        while let Some(w) = forward_width(digits) {
            if let Some((lo, hi)) = target.bracket(digits, w)
                && let Some(answer) = project(self, lo, hi)
            {
                return answer;
            }
            let Some(next) = next_width(digits, MAX_SEED) else {
                break;
            };
            digits = next;
        }
        self.limit()
    }
}

#[cfg(test)]
mod tests {
    use super::forward_width;

    #[test]
    /// Widths that cannot be represented stop before any allocation.
    fn unrepresentable_forward_widths() {
        assert_eq!(forward_width(16), Some(128));
        assert_eq!(forward_width(usize::MAX), None);
        assert_eq!(forward_width(usize::MAX - 48), None);
    }

    #[cfg(feature = "stats")]
    #[test]
    /// A bracket needs a seed digit and a probability inside (0, 1/2).
    fn bracket_domain() {
        use crate::{Context, Decimal};
        let p = Decimal::new(3, 1);
        assert!(Context::lower_normal_bracket(&p, 20).is_some());
        assert!(Context::lower_normal_bracket(&p, 0).is_none());
        assert!(Context::lower_normal_bracket(&p, usize::MAX).is_none());
        for edge in [Decimal::ZERO, Decimal::new(5, 1)] {
            assert!(Context::lower_normal_bracket(&edge, 20).is_none());
        }
    }
}
