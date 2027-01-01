//! Incomplete Legendre elliptic integrals on a bounded real domain.

use crate::{Context, ConversionError, Decimal, Interval, Operand, Status};

/// Directed endpoints for a partial sum or coefficient.
type Bounds = Interval<Decimal>;
/// Private result, including arithmetic or work limits.
type Evaluation = Result<Bounds, ConversionError>;

/// The three weight functions after the substitution t = sin θ.
enum Kind<'a> {
    /// 1/sqrt(1−m t²).
    First,
    /// sqrt(1−m t²).
    Second,
    /// 1/((1−n t²) sqrt(1−m t²)).
    Third(&'a Decimal),
}

/// Exact small integer.
fn point(n: u128) -> Evaluation {
    Bounds::singleton(Decimal::from(n))
}

/// Directed sine on (0,1], using the first omitted alternating term.
fn sine(x: &Bounds, c: &mut Context) -> Evaluation {
    let square = x.square_with(c)?;
    let mut term = x.clone();
    let mut sum = x.clone();
    let cutoff = x.as_bounds().1.adjusted() - c.p as i64 + 8;
    for j in 1..=2 * c.p as u128 {
        term = term
            .mul_with(&square, c)?
            .div_with(&point(2 * j * (2 * j + 1))?, c)?;
        let done = term.as_bounds().1.adjusted() < cutoff;
        if done {
            term = term.hull(point(0)?);
        }
        sum = if j % 2 == 1 {
            sum.sub_with(&term, c)?
        } else {
            sum.add_with(&term, c)?
        };
        if done {
            return Ok(sum);
        }
    }
    Err(ConversionError::Range)
}

/// Bound the sign of the difference from the amplitude. For the third
/// kind twice the logarithmic derivative in z=sin²θ is increasing, with
/// the sign of m+2n−3mnz. Either endpoint may establish a strict side.
fn tighten(
    result: Bounds,
    angle: &Bounds,
    m: &Bounds,
    n: Option<&Bounds>,
    second: bool,
    q: &Bounds,
    c: &mut Context,
) -> Evaluation {
    let (a, b) = angle.as_bounds();
    let (lo, hi) = result.into_bounds();
    let (above, below) = if let Some(n) = n {
        let start = n.mul_add_with(&point(2)?, m, c)?;
        let product = m.mul_with(n, c)?.mul_with(q, c)?.mul_with(&point(3)?, c)?;
        let end = start.sub_with(&product, c)?;
        (
            *start.as_bounds().0 >= Decimal::ZERO,
            *end.as_bounds().1 <= Decimal::ZERO,
        )
    } else {
        let negative = m.as_bounds().1.is_sign_negative();
        (negative == second, negative != second)
    };
    let lo = if above && lo < *a { a.clone() } else { lo };
    let hi = if below && hi > *b { b.clone() } else { hi };
    Bounds::new(lo, hi)
}

/// Sum powers of q = sin²(|φ|), strictly below 3/4. At every order
/// the integrated coefficient has magnitude at most one.
fn bounds(x: &Decimal, parameter: &Decimal, kind: &Kind<'_>, p: usize) -> Evaluation {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let angle = Bounds::singleton(x.abs())?.round_with(c)?;
    let u = sine(&angle, c)?;
    let second = matches!(kind, Kind::Second);
    if second && *parameter == Decimal::ONE {
        return Ok(u);
    }
    let q = u.square_with(c)?;
    let m = Bounds::singleton(parameter.clone())?.round_with(c)?;
    let n = if let Kind::Third(value) = kind {
        Some(Bounds::singleton((*value).clone())?.round_with(c)?)
    } else {
        None
    };
    let one = point(1)?;
    let gap = if parameter.neg {
        one.add_with(&m, c)?
    } else {
        one.sub_with(&m, c)?
    };
    let mut older = point(0)?;
    let mut first = one.clone();
    let mut e = one.clone();
    let mut third = one.clone();
    let mut power = one.clone();
    let mut sum = one;
    for k in 1..=10 * p as u128 {
        power = power.mul_with(&q, c)?;
        let upper = power.as_bounds().1;
        if upper.adjusted() < -(p as i64) + 8 {
            let tail = point(4)?.mul_with(&power, c)?.into_bounds().1;
            let sum = sum.add_with(&Bounds::new(-&tail, tail)?, c)?;
            let result = u.mul_with(&sum, c)?;
            return tighten(result, &angle, &m, n.as_ref(), second, &q, c);
        }
        let degree = point(2 * k)?;
        let previous = point(2 * k - 2)?;
        // Use the nonnegative recurrence on each side of m=0.
        let next = if parameter.neg {
            let a = first.mul_with(&gap, c)?.mul_with(&point(2 * k - 1)?, c)?;
            let b = older.mul_with(&m, c)?.mul_with(&previous, c)?;
            let next = a.sub_with(&b, c)?.div_with(&degree, c)?;
            if second {
                e = next.sub_with(&m.mul_with(&first, c)?, c)?;
            }
            next
        } else {
            let a = first.mul_with(&gap, c)?;
            e = e.mul_add_with(&previous, &a, c)?.div_with(&degree, c)?;
            m.mul_add_with(&first, &e, c)?
        };
        older = first;
        first = next;
        let coefficient = if let Some(n) = &n {
            third = third.mul_add_with(n, &first, c)?;
            &third
        } else if second {
            &e
        } else {
            &first
        };
        let term = power
            .mul_with(coefficient, c)?
            .div_with(&point(2 * k + 1)?, c)?;
        sum = sum.add_with(&term, c)?;
    }
    Err(ConversionError::Range)
}

impl Context {
    /// Legendre's incomplete first-kind elliptic integral F(φ|m).
    /// Integrate 1/√(1−m sin²θ) from 0 to φ radians, using parameter
    /// m (the squared modulus). Preserve the sign of zero.
    ///
    /// The supported real range is |φ| ≤ 1, |m| ≤ 1 and, for the
    /// third kind, |n| ≤ 1. Infinite inputs signal invalid operation.
    /// Exceeded limits or unresolved rounding return quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// let half = Decimal::new(5, 1);
    /// assert_eq!(c.elliptic_f(&half, &Decimal::ZERO), half);
    /// assert_eq!(c.elliptic_e_inc(&half, &Decimal::ONE).to_string(), "0.4794255386");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn elliptic_f(&mut self, phi: &impl Operand, m: &impl Operand) -> Decimal {
        self.legendre(&phi.as_decimal(), &m.as_decimal(), Kind::First)
    }

    /// Legendre's incomplete second-kind integral E(φ|m). Integrate
    /// √(1−m sin²θ) from 0 to φ radians. Same limits as [`Self::elliptic_f`].
    pub fn elliptic_e_inc(&mut self, phi: &impl Operand, m: &impl Operand) -> Decimal {
        self.legendre(&phi.as_decimal(), &m.as_decimal(), Kind::Second)
    }

    /// Legendre's incomplete third-kind integral Π(n;φ|m). Divide the
    /// first-kind integrand by 1−n sin²θ, using characteristic n.
    /// Same limits as [`Self::elliptic_f`].
    pub fn elliptic_pi_inc(
        &mut self,
        n: &impl Operand,
        phi: &impl Operand,
        m: &impl Operand,
    ) -> Decimal {
        self.legendre(
            &phi.as_decimal(),
            &m.as_decimal(),
            Kind::Third(&n.as_decimal()),
        )
    }

    /// Enclose the positive amplitude and apply odd symmetry before rounding.
    fn legendre(&mut self, x: &Decimal, m: &Decimal, kind: Kind<'_>) -> Decimal {
        let n = if let Kind::Third(n) = kind {
            n
        } else {
            &Decimal::ZERO
        };
        if let Some(nan) = self.nan(&[n, x, m]) {
            return nan;
        }
        if !x.is_finite() || !m.is_finite() || !n.is_finite() {
            return self.invalid();
        }
        if x.abs() > Decimal::ONE || m.abs() > Decimal::ONE || n.abs() > Decimal::ONE {
            return self.limit();
        }
        if x.is_zero() || (m.is_zero() && n.is_zero()) {
            return self.round(x);
        }
        if self.exact {
            return self.limit();
        }
        // Near zero the magnitude is below 2|x|, with the same sign.
        // Project below the destination grid before a scratch operation
        // can enclose the nonzero argument by an interval touching zero.
        if x.adjusted() < self.etiny() - 2 {
            return self.signal_underflow(x.neg);
        }
        let Some(mut p) = self.places(0) else {
            return self.limit();
        };
        loop {
            let Ok(interval) = bounds(x, m, &kind, p) else {
                return self.limit();
            };
            if !interval.contains_zero() {
                let (lo, hi) = interval.into_bounds();
                let (lo, hi) = if x.neg { (-hi, -lo) } else { (lo, hi) };
                let round = |v, upper| {
                    let mut scratch = *self;
                    scratch.clear_status();
                    let z = scratch.near(v, upper);
                    (z, scratch.status())
                };
                let (a, flags) = round(&lo, false);
                let (b, other) = round(&hi, true);
                if (a <= lo || a >= hi)
                    && a.total_cmp(&b).is_eq()
                    && flags == other
                    && flags.contains(Status::INEXACT)
                {
                    self.raise(flags);
                    return a;
                }
            }
            let Some(next) = crate::math::finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }
}
