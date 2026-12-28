//! Positive zeros of integer-order Bessel J on the scalar series domain.

use super::{Context, Decimal, Status, series};

/// Abscissa and a signed approximation used for secant proposals.
struct Sample {
    /// Strictly positive point on [1,64].
    x: Decimal,
    /// The sign is certified. The magnitude only guides interpolation.
    y: Decimal,
}

/// Require the entire directed J enclosure to be on one side of zero.
/// Undo the positive power-of-ten scaling for interpolation.
fn sample(x: Decimal, m: u32, mut p: usize) -> Option<Sample> {
    loop {
        let (lo, hi, _) = series(&x, m, false, p)?;
        if lo > Decimal::ZERO || hi < Decimal::ZERO {
            let mut y = if lo > Decimal::ZERO { lo } else { hi };
            y.exp += x.adjusted() * i64::from(m);
            return Some(Sample { x, y });
        }
        if p == 192 {
            return None;
        }
        p = (2 * p).min(192);
    }
}

/// Right ends of the cells, including the shorter final cell [63,64].
fn grid() -> impl Iterator<Item = i32> {
    (3..=63).step_by(2).chain([64])
}

/// Count sign changes in cells of width at most two. Positive zeros
/// are simple and their separation on [1,64] exceeds two.
fn isolate(m: u32, mut k: u32) -> Option<(Sample, Sample)> {
    let mut left = sample(Decimal::ONE, m, 40)?;
    for x in grid() {
        let right = sample(Decimal::from(x), m, 40)?;
        if left.y.neg != right.y.neg {
            k -= 1;
            if k == 0 {
                return Some((left, right));
            }
        }
        left = right;
    }
    None
}

/// Use the last two samples to propose a point strictly inside the
/// bracket. If a proposal rounds to a boundary, try the adjacent point.
fn secant(c: &mut Context, a: &Sample, b: &Sample, lo: &Decimal, hi: &Decimal) -> Option<Decimal> {
    let dy = c.sub(&b.y, &a.y);
    if dy.is_zero() {
        return None;
    }
    let dx = c.sub(&b.x, &a.x);
    let step = c.mul_div(&b.y, &dx, &dy);
    let mut x = c.sub(&b.x, &step);
    if x == *lo {
        x = c.next_plus(lo);
    } else if x == *hi {
        x = c.next_minus(hi);
    }
    (x > *lo && x < *hi).then_some(x)
}

/// Agree on value, quantum and flags. Exclude a representable value
/// strictly inside the bracket since it might be the exact zero.
fn rounded(cx: &Context, lo: &Decimal, hi: &Decimal) -> Option<(Decimal, Status)> {
    let mut c = *cx;
    c.clear_status();
    let x = c.round(lo);
    let flags = c.clear_status();
    let y = c.round(hi);
    (flags.contains(Status::INEXACT)
        && flags == c.status()
        && x.total_cmp(&y).is_eq()
        && (x <= *lo || x >= *hi))
        .then_some((x, flags))
}

/// Secant proposals are optional. Only a certified sign moves a bound.
fn refine(cx: &Context, m: u32, k: u32) -> Option<(Decimal, Status)> {
    let (mut a, mut b) = isolate(m, k)?;
    let (mut lo, mut hi) = (a.x.clone(), b.x.clone());
    let left_negative = a.y.neg;
    let mut c = Context {
        p: cx.p + 12,
        ..Context::DEFAULT
    };
    for i in 0..176 {
        let proposal = if i < 16 {
            secant(&mut c, &a, &b, &lo, &hi)
        } else {
            None
        };
        let x = proposal.unwrap_or_else(|| {
            let sum = c.add(&lo, &hi);
            c.div(&sum, &Decimal::from(2))
        });
        if x <= lo || x >= hi {
            return None;
        }
        let next = sample(x, m, cx.p + 52)?;
        if next.y.neg == left_negative {
            lo = next.x.clone();
        } else {
            hi = next.x.clone();
        }
        if let Some(result) = rounded(cx, &lo, &hi) {
            return Some(result);
        }
        a = b;
        b = next;
    }
    None
}

impl Context {
    /// The kth strictly positive zero of [`Self::bessel_j`] of order n.
    /// Indices start at one. Zero at the origin is always excluded.
    /// Negative orders have the same positive zeros as positive orders.
    ///
    /// Requires |n| ≤ 8, 1 ≤ k ≤ 16 and 1 through 34 requested digits.
    /// Index zero signals [`Status::INVALID_OPERATION`]. Unsupported
    /// sizes, unresolved signs or rounding and exhausted work return
    /// quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::Context;
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.bessel_j_zero(0, 1).to_string(), "2.404825558");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn bessel_j_zero(&mut self, n: i32, k: u32) -> Decimal {
        if k == 0 {
            return self.invalid();
        }
        let m = n.unsigned_abs();
        if m > 8 || k > 16 || self.p > 34 || self.exact {
            return self.limit();
        }
        let Some((y, flags)) = refine(self, m, k) else {
            return self.limit();
        };
        self.raise(flags);
        y
    }
}

#[cfg(test)]
mod tests {
    use super::{Decimal, grid, sample};

    #[test]
    fn full_sign_grid() -> Result<(), &'static str> {
        let mut total = 0;
        for m in 0..=8 {
            let mut previous = sample(Decimal::ONE, m, 40).ok_or("first sign")?;
            assert!(!previous.y.neg);
            let mut count = 0;
            for x in grid() {
                let right = sample(Decimal::from(x), m, 40).ok_or("grid sign")?;
                let change = previous.y.neg != right.y.neg;
                if x == 64 {
                    assert_eq!(change, m % 2 == 1);
                }
                count += u32::from(change);
                previous = right;
            }
            assert_eq!(previous.x, Decimal::from(64));
            assert_eq!(count, 20 - m / 2);
            total += count;
        }
        assert_eq!(total, 164);
        Ok(())
    }
}
