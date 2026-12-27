//! Invert a small beta tail in the logarithm of the distance to the
//! nearer endpoint. The sign bracket is numerical, not a proof.

use core::mem;

use super::{binomial, direct, normalization};
use crate::{Context, Decimal, DecimalOperand, Rounding, Status};

/// The interval on which the endpoint distance is searched ends at 1/2.
const HALF: Decimal = Decimal::new(5, 1);

/// Shape-dependent work shared by every trial in a pass.
struct Search<'a> {
    /// First shape in the current orientation.
    a: &'a Decimal,
    /// Second shape in the current orientation.
    b: &'a Decimal,
    /// Shape sum, unchanged by reflection.
    sum: Decimal,
    /// Logarithm of the reciprocal beta function.
    norm: Decimal,
    /// Logarithm of the smaller target probability.
    target: Decimal,
    /// Whether to match the upper tail in the current orientation.
    upper: bool,
}

/// Sign of the increasing residual and optional Newton correction.
struct Trial {
    /// The trial is below the root in the current orientation.
    below: bool,
    /// Correction to subtract from ln(x). None asks for bisection.
    step: Option<Decimal>,
}

impl Trial {
    /// Correct the endpoint distance to first order in a small logarithmic
    /// step, then reflect only if the original answer lies above 1/2.
    fn finish(self, cx: &mut Context, x: &Decimal, reflect: bool) -> Option<Decimal> {
        let distance = cx.fma(&-self.step?, x, x);
        if distance.adjusted() < -1_000_000 {
            return None;
        }
        Some(if reflect {
            cx.sub(&Decimal::ONE, &distance)
        } else {
            distance
        })
    }

    /// A small logarithmic step gives a small relative change in x.
    fn close(&self, cx: &Context) -> bool {
        self.step
            .as_ref()
            .is_some_and(|s| s.is_zero() || s.adjusted() < 34 - cx.p as i64)
    }
}

impl Search<'_> {
    /// For a direct tail H, the continued fraction gives
    /// H / (x density(x)) = (1-x) F/u. For the other tail multiply
    /// this by (1-H)/H. Thus no separate density evaluation is needed.
    fn trial(&self, cx: &mut Context, x: &Decimal) -> Option<Trial> {
        let (mut log, mut ratio, flip) =
            direct(cx, x, self.a, self.b, &self.sum, Some(&self.norm))?;
        if flip != self.upper {
            // Here 1-H exceeds 1/2, hence the target. A Newton step
            // would divide by a potentially vanishing H.
            if log < -Decimal::ONE {
                return Some(Trial {
                    below: self.upper,
                    step: None,
                });
            }
            let tail = -cx.exp_m1(&log);
            let h = cx.sub(&Decimal::ONE, &tail);
            ratio = cx.mul_div(&ratio, &tail, &h);
            log = cx.ln(&tail);
        }
        let delta = if self.upper {
            cx.sub(&self.target, &log)
        } else {
            cx.sub(&log, &self.target)
        };
        let rest = cx.sub(&Decimal::ONE, x);
        let inverse = cx.mul(&ratio, &rest);
        let step = cx.mul(&delta, &inverse);
        if !step.is_finite() || !inverse.is_finite() || inverse <= Decimal::ZERO {
            return None;
        }
        Some(Trial {
            below: delta < Decimal::ZERO,
            step: Some(step),
        })
    }
}

/// Search x in (0,1/2], exchanging the shapes if the original quantile
/// lies above 1/2. Only the final subtraction can lose the endpoint distance.
fn solve(cx: &mut Context, p: &Decimal, a: &Decimal, b: &Decimal, upper: bool) -> Option<Decimal> {
    let sum = cx.add(a, b);
    let mut search = Search {
        a,
        b,
        norm: normalization(cx, &sum, a, b),
        sum,
        target: cx.ln(p),
        upper,
    };
    let center = search.trial(cx, &HALF)?;
    if center.close(cx) {
        return center.finish(cx, &HALF, false);
    }
    let reflect = center.below;
    if reflect {
        mem::swap(&mut search.a, &mut search.b);
        search.upper = !search.upper;
    }
    let mut hi = cx.ln(&HALF);
    let mut lo = hi.clone();
    // Doubling the magnitude of the log coordinate reaches 10^-1000000
    // within 22 probes. Retain the last two points of opposite sign.
    let mut bracketed = false;
    for _ in 0..22 {
        lo = cx.add(&hi, &hi);
        let x = cx.exp(&lo);
        let trial = search.trial(cx, &x)?;
        if trial.close(cx) {
            return trial.finish(cx, &x, reflect);
        }
        if trial.below {
            bracketed = true;
            break;
        }
        hi = lo.clone();
    }
    if !bracketed {
        return None;
    }

    let midpoint =
        |cx: &mut Context, lo: &Decimal, hi: &Decimal| cx.mul_add_mul(lo, &HALF, hi, &HALF);
    let mut z = midpoint(cx, &lo, &hi);
    for _ in 0..80 {
        let x = cx.exp(&z);
        let trial = search.trial(cx, &x)?;
        if trial.close(cx) {
            return trial.finish(cx, &x, reflect);
        }
        if trial.below {
            lo = z.clone();
        } else {
            hi = z.clone();
        }
        z = trial
            .step
            .map(|step| cx.sub(&z, &step))
            .filter(|next| *next > lo && *next < hi)
            .unwrap_or_else(|| midpoint(cx, &lo, &hi));
    }
    None
}

impl Context {
    /// Quantile x satisfying `I_x(a,b) = p`, in argument order `(p, a, b)`.
    /// Requires finite positive shapes and a finite probability in `[0, 1]`.
    /// Invalid inputs signal [`Status::INVALID_OPERATION`]. NaNs propagate.
    /// Zero and one map to the corresponding endpoints.
    ///
    /// Guarded results use two bracketed Newton searches and signal
    /// inexact and rounded. Correct rounding is not guaranteed. The
    /// searches require precision at most 128 digits, inputs of at most
    /// 256 digits, shapes in `[1e-16, 1e7)` and a smaller probability and
    /// endpoint distance of at least `1e-1000000`. Failed convergence or
    /// disagreement gives NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(20)?;
    /// let x = cx.regularized_beta_inv(&Decimal::new(6875, 4), &Decimal::from(2), &Decimal::from(3));
    /// assert_eq!(x, Decimal::new(5, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn regularized_beta_inv(
        &mut self,
        p: &impl DecimalOperand,
        a: &impl DecimalOperand,
        b: &impl DecimalOperand,
    ) -> Decimal {
        self.inverse_beta(&p.as_decimal(), &a.as_decimal(), &b.as_decimal(), false)
    }

    /// Quantile x satisfying `1 − I_x(a,b) = q`. Supply the upper tail
    /// directly, even when subtracting it from one would round to one.
    /// Zero maps to one and one maps to zero. Domain and work limits
    /// follow [`Self::regularized_beta_inv`].
    pub fn regularized_beta_complement_inv(
        &mut self,
        q: &impl DecimalOperand,
        a: &impl DecimalOperand,
        b: &impl DecimalOperand,
    ) -> Decimal {
        self.inverse_beta(&q.as_decimal(), &a.as_decimal(), &b.as_decimal(), true)
    }

    /// Keep the caller's rounding mode and exponent bounds out of the search.
    pub(super) fn inverse_beta(
        &mut self,
        p: &Decimal,
        a: &Decimal,
        b: &Decimal,
        upper: bool,
    ) -> Decimal {
        if let Some(nan) = self.nan(&[p, a, b]) {
            return nan;
        }
        if !p.is_finite()
            || *p < Decimal::ZERO
            || *p > Decimal::ONE
            || [a, b]
                .iter()
                .any(|v| !v.is_finite() || v.neg || v.is_zero())
        {
            return self.invalid();
        }
        if p.is_zero() || *p == Decimal::ONE {
            return self.round(&if p.is_zero() == upper {
                Decimal::ONE
            } else {
                Decimal::ZERO
            });
        }
        if *a == Decimal::ONE && *b == Decimal::ONE {
            return if upper {
                self.sub(&Decimal::ONE, p)
            } else {
                self.round(p)
            };
        }
        if a == b && *p == HALF {
            return self.round(&HALF);
        }
        if [p, a, b].iter().any(|v| v.precision() > 256) {
            return self.limit();
        }
        // Invert the square-root identities without an iterative solve.
        if p.exp >= -4096
            && ((*a == HALF && *b == Decimal::ONE) || (*a == Decimal::ONE && *b == HALF))
        {
            let reflected = *b == HALF;
            let mut exact = Self::UNLIMITED;
            let q = if upper != reflected {
                exact.sub(&Decimal::ONE, p)
            } else {
                p.clone()
            };
            let square = exact.mul(&q, &q);
            return if reflected {
                self.sub(&Decimal::ONE, &square)
            } else {
                self.round(&square)
            };
        }
        if self.exact
            || self.p > 128
            || p.adjusted() < -1_000_000
            || [a, b].iter().any(|v| !(-16..=6).contains(&v.adjusted()))
        {
            return self.limit();
        }
        let other;
        let (small, tail) = if *p > HALF {
            other = { Self::UNLIMITED }.sub(&Decimal::ONE, p);
            (&other, !upper)
        } else {
            (p, upper)
        };
        let mut previous = None;
        for extra in [56, 80] {
            let mut cx = Self {
                p: self.p + extra,
                ..Self::DEFAULT
            };
            let Some(x) = solve(&mut cx, small, a, b, tail) else {
                return self.limit();
            };
            if cx.status().intersects(
                Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION | Status::OVERFLOW,
            ) || !x.is_finite()
                || x <= Decimal::ZERO
                || x > Decimal::ONE
            {
                return self.limit();
            }
            // An exact binomial evaluation can recognize a grid point
            // or tie without relying on the side of a rounded iterate.
            let candidate = Self {
                p: self.p + 1,
                ..Self::DEFAULT
            }
            .round(&x)
            .trim();
            if candidate < Decimal::ONE && binomial(&candidate, a, b, upper).as_ref() == Some(p) {
                return self.round(&candidate);
            }
            let mut work = *self;
            work.clear_status();
            let near_one = x == Decimal::ONE
                || (x.adjusted() == -1
                    && cx.sub(&Decimal::ONE, &x).adjusted() < -(self.p as i64) - 3);
            let gap = cx.sub(&HALF, &x);
            let result = if near_one {
                work.near(&Decimal::ONE, true)
            } else if a == b && (gap.is_zero() || gap.adjusted() < -(self.p as i64) - 3) {
                // Symmetry determines the side even if p rounded to 1/2
                // in both logarithm evaluations.
                work.near(&HALF, !tail)
            } else {
                // Near an exactly representable quantile the low digits
                // can approach zero from either side. Only a midpoint can
                // then change nearest rounding. Directed modes still need
                // the original test on both grid points and midpoints.
                let nearest = matches!(
                    work.rounding,
                    Rounding::HalfEven
                        | Rounding::HalfUp
                        | Rounding::HalfDown
                        | Rounding::HalfFloor
                        | Rounding::HalfCeiling
                );
                if previous.is_some() && (x == HALF || !work.decided(&x, nearest)) {
                    return self.limit();
                }
                work.approximate(x, false)
            };
            if let Some((other, flags)) = previous {
                if !result.total_cmp(&other).is_eq() || work.status() != flags {
                    return self.limit();
                }
                self.raise(flags);
                return result;
            }
            previous = Some((result, work.status()));
        }
        self.limit()
    }
}
