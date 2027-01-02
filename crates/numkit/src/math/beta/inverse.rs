//! Invert a small beta tail in the logarithm of the distance to the
//! nearer endpoint. Check proposals against independent forward bounds.

use core::mem;

use super::{binomial, direct, normalization};
use crate::{Context, Decimal, Operand};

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
        if !distance.is_finite() || distance.neg {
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
    let mut lo;
    // Each doubling moves toward zero until a bracket or the
    // representable endpoint is reached.
    loop {
        lo = cx.add(&hi, &hi);
        let x = cx.exp(&lo);
        if x.is_zero() || !x.is_finite() {
            return None;
        }
        let trial = search.trial(cx, &x)?;
        if trial.close(cx) {
            return trial.finish(cx, &x, reflect);
        }
        if trial.below {
            break;
        }
        hi = lo.clone();
    }

    let midpoint =
        |cx: &mut Context, lo: &Decimal, hi: &Decimal| cx.mul_add_mul(lo, &HALF, hi, &HALF);
    let mut z = midpoint(cx, &lo, &hi);
    for _ in 0..cx.p * 4 + i64::BITS as usize {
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
    /// Invalid inputs signal [`crate::Status::INVALID_OPERATION`]. NaNs propagate.
    /// Zero and one map to the corresponding endpoints.
    ///
    /// A bracketed Newton search proposes a candidate. Directed
    /// forward enclosures verify both sides. Failed convergence or
    /// disagreement gives NaN with [`crate::Status::INSUFFICIENT_STORAGE`].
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
        p: &impl Operand,
        a: &impl Operand,
        b: &impl Operand,
    ) -> Decimal {
        self.inverse_beta(&p.as_decimal(), &a.as_decimal(), &b.as_decimal(), false)
    }

    /// Quantile x satisfying `1 − I_x(a,b) = q`. Supply the upper tail
    /// directly, even when subtracting it from one would round to one.
    /// Zero maps to one and one maps to zero. Domain and work limits
    /// follow [`Self::regularized_beta_inv`].
    pub fn regularized_beta_complement_inv(
        &mut self,
        q: &impl Operand,
        a: &impl Operand,
        b: &impl Operand,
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
        // Invert the square-root identities without an iterative solve.
        if (*a == HALF && *b == Decimal::ONE) || (*a == Decimal::ONE && *b == HALF) {
            return match (*b == HALF, upper) {
                (false, false) => self.mul(p, p),
                (true, true) => self.fma(&-p.clone(), p, &Decimal::ONE),
                (true, false) => {
                    let twice = { Self::UNLIMITED }.add(p, p);
                    self.fma(&-p.clone(), p, &twice)
                }
                (false, true) => {
                    // 0 < 1 - (1-p)² < 2p. Avoid aligning a remote
                    // exponent when the open side of one suffices.
                    if !self.exact && p.adjusted() < -(self.p as i64 + 4) {
                        return self.near(&Decimal::ONE, true);
                    }
                    let gap = { Self::UNLIMITED }.sub(&Decimal::ONE, p);
                    if !gap.is_finite() {
                        return self.limit();
                    }
                    self.mul(&gap, &gap)
                }
            };
        }
        if !upper && *b == Decimal::ONE {
            let mut exact = Self::UNLIMITED;
            let y = exact.div(&Decimal::ONE, a);
            if y.is_finite() {
                return self.pow(p, &y);
            }
        }
        if !self.refinable() {
            return self.limit();
        }
        let target = self.p;
        self.refine_positive(true, |c| c.beta_bracket(p, a, b, upper, target))
    }

    /// One verified pass shared with distributions that transform the
    /// root. Avoid deciding a rounded intermediate on the way to odds.
    pub(super) fn beta_bracket(
        &mut self,
        p: &Decimal,
        a: &Decimal,
        b: &Decimal,
        upper: bool,
        target: usize,
    ) -> Result<crate::Interval<Decimal>, crate::ConversionError> {
        let c = self;
        let other;
        let (small, tail) = if *p > HALF {
            other = { Self::UNLIMITED }.sub(&Decimal::ONE, p);
            (&other, !upper)
        } else {
            (p, upper)
        };
        use crate::ConversionError;
        let mut cx = Self::new(c.p + 48).map_err(|_| ConversionError::Range)?;
        let x = solve(&mut cx, small, a, b, tail).ok_or(ConversionError::Range)?;
        let candidate = Self {
            p: target + 1,
            ..Self::DEFAULT
        }
        .round(&x)
        .trim();
        if candidate < Decimal::ONE
            && !candidate.is_zero()
            && binomial(&candidate, a, b, upper, c.p)
                .or_else(|| super::power_polynomial(&candidate, a, b, upper, c.p))
                .as_ref()
                == Some(p)
        {
            return crate::Interval::singleton(candidate);
        }
        super::super::probability::verify(c, &x, small, tail, true, |c, z| {
            super::super::probability::beta(c, z, a, b, tail)
        })
    }
}
