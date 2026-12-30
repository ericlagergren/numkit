//! Real Airy functions from the two independent Taylor solutions of y′′=xy.

use crate::{Context, Decimal, Operand, Rounding, Small, Status};

/// Maximum number of paired recurrence steps in one attempt.
const STEPS: u32 = u32::MAX / 3 - 1;

/// One side of the positive term magnitudes. Signs are applied to the
/// running sum after the interval for each term is known.
struct Side {
    /// Scratch context with one fixed rounding direction.
    c: Context,
    /// Bound on |x|³.
    cube: Decimal,
    /// Magnitude of the term of degree 3k.
    a: Decimal,
    /// Magnitude of the term of degree 3k+1.
    b: Decimal,
    /// Bound on the signed partial sum.
    sum: Decimal,
}

impl Side {
    /// Multiply the initial derivative magnitude by |x|.
    fn new(mut c: Context, x: &Decimal, a: Decimal, derivative: Decimal) -> Self {
        let x = c.round(x);
        let b = c.mul(&derivative, &x);
        let square = c.mul(&x, &x);
        let cube = c.mul(&square, &x);
        Self {
            c,
            cube,
            a,
            b,
            sum: Decimal::ZERO,
        }
    }

    /// Update a coefficient of degree j from degree j−3 using j(j−1).
    fn advance(&mut self, j: u32) {
        self.a = self.c.mul_div(
            &self.a,
            &self.cube,
            &Decimal::from(u64::from(j) * u64::from(j - 1)),
        );
        self.b = self.c.mul_div(
            &self.b,
            &self.cube,
            &Decimal::from(u64::from(j) * u64::from(j + 1)),
        );
    }

    /// Include both terms, using the opposite endpoint for subtraction.
    fn include(&mut self, other: &Self, negative: bool, derivative_negative: bool) {
        self.sum = if negative {
            self.c.sub(&self.sum, &other.a)
        } else {
            self.c.add(&self.sum, &self.a)
        };
        self.sum = if derivative_negative {
            self.c.sub(&self.sum, &other.b)
        } else {
            self.c.add(&self.sum, &self.b)
        };
    }
}

/// Initial magnitudes from the gamma values at one and two thirds.
/// The checked-in decimals are strict lower bounds from tools/airy.py.
fn initial(bi: bool) -> Option<(Decimal, Decimal)> {
    let line = include_str!("airy_constants.txt")
        .lines()
        .nth(usize::from(bi))?;
    let (a, b) = line.split_once(' ')?;
    Some((a.parse().ok()?, b.parse().ok()?))
}

/// Recompute the initial value and derivative magnitude when the
/// tabulation is too short. Gamma decreases over both argument brackets.
fn initial_gamma(
    bi: bool,
    mut down: Context,
    mut up: Context,
) -> Option<(Decimal, Decimal, Decimal, Decimal)> {
    // Ai(0) = 3^(-2/3)/Γ(2/3), |Ai'(0)| = 3^(-1/3)/Γ(1/3).
    // Both Bi magnitudes include a further factor sqrt(3).
    let three = Decimal::from(3);
    let (lo, hi) = if bi {
        (
            down.sqrt_round(&three, down.rounding),
            up.sqrt_round(&three, up.rounding),
        )
    } else {
        (Decimal::ONE, Decimal::ONE)
    };
    let magnitude = |n: i32, num: &Decimal, mut quotient: Context, mut divisor: Context| {
        let u = quotient.div(&Decimal::from(n), &three);
        let root = divisor.nth_root(&three, 3);
        let power = divisor.powi(&root, n);
        let gamma = divisor.gamma(&u);
        let den = divisor.mul(&power, &gamma);
        quotient.div(num, &den)
    };
    let values = (
        magnitude(2, &lo, down, up),
        magnitude(1, &lo, down, up),
        magnitude(2, &hi, up, down),
        magnitude(1, &hi, up, down),
    );
    [&values.0, &values.1, &values.2, &values.3]
        .iter()
        .all(|x| x.is_finite())
        .then_some(values)
}

/// Enclose both Taylor series at precision p. Do not round the signed
/// argument until after determining the signs of the two starting terms.
fn bounds(
    x: &Decimal,
    bi: bool,
    p: usize,
    initial: &(Decimal, Decimal),
) -> Option<(Decimal, Decimal)> {
    let c = Context {
        p,
        ..Context::DEFAULT
    };
    let mut down = c.with_rounding(Rounding::Floor);
    let mut up = c.with_rounding(Rounding::Ceiling);
    let (a, b, h, k) = if p < initial.0.precision().min(initial.1.precision()) {
        let a = down.round(&initial.0);
        let b = down.round(&initial.1);
        let h = up.next_plus(&a);
        let k = up.next_plus(&b);
        (a, b, h, k)
    } else {
        initial_gamma(bi, down, up)?
    };
    if x.is_zero() {
        return Some((a, h));
    }
    if x.adjusted() < -(p as i64 + 2) {
        // Initial magnitudes are < 1, and both series have ratios
        // below 1/2 here. The displacement is bounded by 4|x|.
        let radius = Decimal::raw(false, Small(1), -(p as i64));
        return Some((down.sub(&a, &radius), up.add(&h, &radius)));
    }
    let v = x.abs();
    let mut lo = Side::new(down, &v, a, b);
    let mut hi = Side::new(up, &v, h, k);
    let twice = Decimal::from(2);
    let twice_cube = hi.c.mul(&hi.cube, &twice);
    for j in 0..STEPS {
        let negative = x.neg && j % 2 == 1;
        let derivative_negative = negative ^ x.neg ^ !bi;
        lo.include(&hi, negative, derivative_negative);
        hi.include(&lo, negative, derivative_negative);
        let degree = 3 * (j + 1);
        lo.advance(degree);
        hi.advance(degree);
        if hi.a.adjusted().max(hi.b.adjusted()) < -(p as i64)
            && Decimal::from(u64::from(degree) * u64::from(degree - 1)) >= twice_cube
        {
            // Every later ratio is even smaller. Bound each remaining
            // tail by twice its first omitted magnitude.
            let next = hi.c.add(&hi.a, &hi.b);
            let tail = hi.c.mul(&next, &twice);
            return Some((lo.c.sub(&lo.sum, &tail), hi.c.add(&hi.sum, &tail)));
        }
    }
    None
}

/// Try Taylor fallback once the working precision is large enough
/// for its ratios to halve within p steps. For a distant argument
/// whose phase needs refinement this avoids a huge Taylor expansion.
/// This test only selects the algorithm. The actual tail is enclosed.
fn can_expand(x: &Decimal, p: usize) -> bool {
    let j = 3 * p.min(STEPS as usize) as u64;
    let mut down = Context::DEFAULT.with_rounding(Rounding::Floor);
    let square = down.mul(x, x);
    let cube = down.mul(&square, x);
    cube <= Decimal::from(j * (j - 1) / 2)
}

/// Numerator and denominator of the shared asymptotic recurrence.
/// Even when the Taylor degree fits u32, the factors and their product
/// can outgrow u32 and u64 respectively.
fn factors(k: u32) -> (Decimal, Decimal) {
    let n = u128::from(k);
    (
        Decimal::from((6 * n + 1) * (6 * n + 5)),
        Decimal::from(48 * (n + 1)),
    )
}

mod negative;
mod positive;
mod roots;

impl Context {
    /// Real Airy function Ai(x), the solution of y′′=xy that decays
    /// at positive infinity. Both infinite limits are zero.
    ///
    /// Finite arguments require finite precision. Large negative
    /// arguments require enough digits to resolve an oscillatory phase.
    /// For large positive x see also [`Self::airy_ai_scaled`].
    /// Exceeding a work limit or failing to resolve cancellation or
    /// rounding returns a quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.airy_ai(&Decimal::ZERO).to_string(), "0.3550280539");
    /// assert_eq!(cx.airy_bi(&Decimal::ZERO).to_string(), "0.6149266274");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn airy_ai(&mut self, x: &impl Operand) -> Decimal {
        self.airy(&x.as_decimal(), false)
    }

    /// Real Airy function Bi(x). The limit at negative infinity is zero
    /// and at positive infinity is positive infinity. Finite arguments
    /// require x ≤ 32 and finite precision. Unresolved
    /// rounding or exceeded limits give [`Status::INSUFFICIENT_STORAGE`].
    pub fn airy_bi(&mut self, x: &impl Operand) -> Decimal {
        self.airy(&x.as_decimal(), true)
    }

    /// Retry after cancellation, including near a zero or for Ai(x)
    /// where the individual series can be much larger than their sum.
    fn airy(&mut self, x: &Decimal, bi: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return if bi && !x.neg {
                Decimal::INFINITY
            } else {
                self.round(&Decimal::ZERO)
            };
        }
        if !bi && *x > Decimal::from(32) {
            return self.positive_ai(x, false);
        }
        let Some(mut p) = self.places(16) else {
            return self.limit();
        };
        if *x > Decimal::from(32) {
            return self.limit();
        }
        let oscillating = *x < Decimal::from(-32);
        let magnitude = x.abs();
        if oscillating && magnitude.adjusted() >= Self::MAX_PRECISION as i64 {
            return self.limit();
        }
        let Some(data) = initial(bi) else {
            return self.limit();
        };
        loop {
            if oscillating
                && let Ok(range) = negative::enclose(&magnitude, bi, p)
                && let Some(y) = self.airy_decision(range.into_bounds())
            {
                return y;
            }
            if !oscillating || can_expand(&magnitude, p) {
                let Some(range) = bounds(x, bi, p, &data) else {
                    return self.limit();
                };
                if let Some(y) = self.airy_decision(range) {
                    return y;
                }
            }
            let Some(next) = super::finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }

    /// Accept only an unambiguous representation and inexact conditions.
    fn airy_decision(&mut self, (lo, hi): (Decimal, Decimal)) -> Option<Decimal> {
        let mut out = *self;
        out.clear_status();
        let a = out.round(&lo);
        let flags = out.clear_status();
        let b = out.round(&hi);
        if flags.contains(Status::INEXACT)
            && flags == out.status()
            && a.total_cmp(&b).is_eq()
            && (a < lo || a > hi)
        {
            self.raise(flags);
            return Some(a);
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, Rounding, bounds, initial, initial_gamma};

    #[test]
    fn bi_initial_derivative_encloses_tabulation() -> Result<(), Box<dyn std::error::Error>> {
        // A nearest-rounded sqrt(3) puts the lower endpoint above Bi′(0)
        // at this working precision.
        let c = Context::new(198)?;
        let (_, lo, _, hi) = initial_gamma(
            true,
            c.with_rounding(Rounding::Floor),
            c.with_rounding(Rounding::Ceiling),
        )
        .ok_or("recomputed Bi initial data")?;
        let (_, reference) = initial(true).ok_or("tabulated Bi initial data")?;
        let next = Context::new(reference.precision())?.next_plus(&reference);
        assert!(lo <= reference, "lower endpoint {lo}");
        assert!(next <= hi, "upper endpoint {hi}");
        Ok(())
    }

    #[test]
    fn taylor_recomputes_initial_values_and_slopes() -> Result<(), Box<dyn std::error::Error>> {
        const PLACES: usize = 32;
        let step = Decimal::new(1, 12);
        let tiny = Decimal::new(1, 36);
        let mut exact = Context::UNLIMITED;
        let error = exact.mul(&step, &step);
        let mut coarse = Context::new(8)?.with_rounding(Rounding::Floor);
        let mut target = Context::new(16)?;
        for bi in [false, true] {
            let (value, derivative) = initial(bi).ok_or("missing Airy initial data")?;
            let short = (coarse.round(&value), coarse.round(&derivative));
            let (lo, hi) = bounds(&Decimal::ZERO, bi, PLACES, &short).ok_or("Airy at zero")?;
            let expected = target.round(&value);
            assert!(lo < value && value < hi, "Bi={bi}");
            assert_eq!(target.round(&lo), expected);
            assert_eq!(target.round(&hi), expected);

            let x = step.clone().with_sign(!bi);
            let (left, right) = bounds(&x, bi, PLACES, &short).ok_or("Airy at displacement")?;
            // Move in the direction of the derivative so the secant gives
            // its magnitude. The remaining Taylor terms are bounded by
            // step³ because the quadratic coefficient is zero and both
            // starting magnitudes are below one.
            let left = exact.sub(&left, &hi);
            let right = exact.sub(&right, &lo);
            let left = exact.div(&left, &step);
            let right = exact.div(&right, &step);
            let left = exact.sub(&left, &error);
            let right = exact.add(&right, &error);
            let slope = target.round(&derivative);
            assert!(left < derivative && derivative < right, "Bi={bi}");
            assert_eq!(target.round(&left), slope);
            assert_eq!(target.round(&right), slope);

            let (left, right) = bounds(&tiny, bi, PLACES, &short).ok_or("Airy at tiny argument")?;
            assert!(left < lo && hi < right, "Bi={bi}");
            assert_eq!(target.round(&left), expected);
            assert_eq!(target.round(&right), expected);
        }
        Ok(())
    }
}
