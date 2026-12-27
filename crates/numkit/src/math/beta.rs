//! Regularized incomplete beta probabilities. Parameter order is x, a, b.

use crate::{BigUint, Coeff, Context, Decimal, DecimalOperand, Rounding, Status};

mod distributions;
mod inverse;

/// Integer shapes give a binomial tail. Keep the common denominator as a
/// decimal exponent and sum positive terms for the requested tail.
fn binomial(x: &Decimal, a: &Decimal, b: &Decimal, upper: bool) -> Option<Decimal> {
    if !a.is_integer() || !b.is_integer() || a.adjusted() > 1 || b.adjusted() > 1 {
        return None;
    }
    let a = u32::try_from(a).ok()?;
    let n = a + u32::try_from(b).ok()? - 1;
    if n > 64 || -x.exp > 4096 / i64::from(n) {
        return None;
    }
    let scale = -x.exp as u32;
    let m = x.coefficient();
    let rest = BigUint::from(10u8).pow(scale) - &m;
    let mut sum = BigUint::ZERO;
    let mut choose = 1u128;
    for j in 0..=n {
        if (j < a) == upper {
            sum += m.pow(j) * rest.pow(n - j) * choose;
        }
        // At most 2^64 * 64 before the exact division.
        choose = choose * u128::from(n - j) / u128::from(j + 1);
    }
    let mut coefficient = Coeff::from(sum);
    let places = (scale * n) as usize;
    let stripped = coefficient.strip(places);
    Some(Decimal::raw(
        false,
        coefficient,
        -((places - stripped) as i64),
    ))
}

/// At shapes (1/2, 1) the lower probability is sqrt(x).
/// Test the mirrored identity in a scratch exact context as well.
fn square(x: &Decimal, a: &Decimal, b: &Decimal, upper: bool) -> Option<Decimal> {
    let half = Decimal::new(5, 1);
    let flip = *a == Decimal::ONE && *b == half;
    if x.exp < -4096 || !(flip || (*a == half && *b == Decimal::ONE)) {
        return None;
    }
    let mut exact = Context::UNLIMITED;
    let reflected;
    let t = if flip {
        reflected = exact.sub(&Decimal::ONE, x);
        &reflected
    } else {
        x
    };
    let root = exact.sqrt(t);
    if !root.is_finite() {
        return None;
    }
    Some(if upper != flip {
        exact.sub(&Decimal::ONE, &root)
    } else {
        root
    })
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
    for j in 1..=1024 {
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

/// Evaluate the favorable tail in log space. A negative logarithm close
/// to zero needs exp_m1 for the opposite tail.
fn estimate(p: usize, x: &Decimal, a: &Decimal, b: &Decimal, upper: bool) -> Option<Decimal> {
    let mut cx = Context::new(p).ok()?;
    let sum = cx.add(a, b);
    let (log, _, flip) = direct(&mut cx, x, a, b, &sum, None)?;
    let result = if upper != flip {
        -cx.exp_m1(&log)
    } else {
        cx.exp(&log)
    };
    if !result.is_finite()
        || result <= Decimal::ZERO
        || result > Decimal::ONE
        || cx
            .status()
            .intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION | Status::OVERFLOW)
    {
        return None;
    }
    Some(result)
}

/// Whether an approximation is far enough from every rounding boundary.
/// Near an exactly representable answer the low digits can approach zero
/// from either side. Only a midpoint can then change nearest rounding.
/// Directed modes need to test both grid points and midpoints.
fn separated(cx: &Context, z: &Decimal) -> bool {
    let nearest = matches!(
        cx.rounding,
        Rounding::HalfEven
            | Rounding::HalfUp
            | Rounding::HalfDown
            | Rounding::HalfFloor
            | Rounding::HalfCeiling
    );
    cx.decided(z, nearest)
}

impl Context {
    /// Regularized incomplete beta I_x(a,b), in argument order `(x, a, b)`.
    /// Requires finite 0 ≤ x ≤ 1 and finite positive shapes a and b.
    /// Invalid inputs signal [`Status::INVALID_OPERATION`]. NaNs propagate.
    ///
    /// Endpoints, the uniform distribution, the symmetry center, small
    /// integer shapes and some perfect squares have exact paths. Other
    /// cases use guarded arithmetic and signal inexact and rounded even
    /// for unrecognized exact answers. They have no correct-rounding
    /// guarantee. They require finite precision
    /// up to 128 digits, inputs up to 256 digits, 10^-16 ≤ a,b < 10^7 and
    /// x ≥ 10^-1000000. Each pass uses at most 1024 continued-fraction pairs.
    /// Exhaustion or disagreement gives a quiet NaN and
    /// [`Status::INSUFFICIENT_STORAGE`].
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
        x: &impl DecimalOperand,
        a: &impl DecimalOperand,
        b: &impl DecimalOperand,
    ) -> Decimal {
        self.beta_probability(&x.as_decimal(), &a.as_decimal(), &b.as_decimal(), false)
    }

    /// Upper tail 1 − I_x(a,b), in argument order `(x, a, b)`.
    /// Evaluate before rounding the lower tail. The domain, accuracy
    /// and limits are those of [`Self::regularized_beta`].
    pub fn regularized_beta_complement(
        &mut self,
        x: &impl DecimalOperand,
        a: &impl DecimalOperand,
        b: &impl DecimalOperand,
    ) -> Decimal {
        self.beta_probability(&x.as_decimal(), &a.as_decimal(), &b.as_decimal(), true)
    }

    /// Check domains and exact cases before using guard digits.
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
        if [x, a, b].iter().any(|v| v.precision() > 256) {
            return self.limit();
        }
        if let Some(z) = binomial(x, a, b, upper).or_else(|| square(x, a, b, upper)) {
            return self.round(&z);
        }
        if self.exact
            || self.p > 128
            || x.adjusted() < -1_000_000
            || [a, b].iter().any(|v| !(-16..=6).contains(&v.adjusted()))
        {
            return self.limit();
        }

        let mut previous = None;
        for extra in [48, 72] {
            let Some(z) = estimate(self.p + extra, x, a, b, upper) else {
                return self.limit();
            };
            let mut work = *self;
            work.clear_status();
            // Both tails are strictly below one. Even if a scratch
            // subtraction rounds to one, preserve this direction.
            let mut exact = Self::UNLIMITED;
            let near_one = z == Decimal::ONE
                || (z.adjusted() == -1
                    && exact.sub(&Decimal::ONE, &z).adjusted() < -(self.p as i64) - 3);
            let value = if near_one {
                work.near(&Decimal::ONE, true)
            } else {
                // Agreement can still land on the wrong side of a
                // rounding boundary. Reject a close second approximation.
                if previous.is_some() && !separated(&work, &z) {
                    return self.limit();
                }
                work.approximate(z, false)
            };
            if let Some((other, flags)) = previous {
                if !value.total_cmp(&other).is_eq() || work.status() != flags {
                    return self.limit();
                }
                self.raise(flags);
                return value;
            }
            previous = Some((value, work.status()));
        }
        self.limit()
    }
}
