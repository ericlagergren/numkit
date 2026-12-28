//! Implicit Francis QR on an unrounded Hessenberg reduction.
use core::ops::Index;

use super::{
    Context, Decimal, Error as Failure, Rational as Q, Reduction, Reflection, check, failure,
    finish, prepare,
};
use crate::{RealSchur, SchurError as Error};

pub(crate) mod spectrum;

fn exact(x: &Decimal) -> Result<Q, Failure> {
    x.to_rational().map_err(|_| Failure::Limit)
}

fn round(x: &Q, cx: &mut Context) -> Result<Decimal, Failure> {
    check(x.to_decimal(cx), cx).map_err(failure)
}

fn abs(x: &Q) -> Q {
    if x < &Q::ZERO { -x } else { x.clone() }
}

// A principal 2×2 block of the working Hessenberg matrix. Exact
// ratios retain cancellation in the discriminant and shift polynomial.
struct Pair {
    a: Q,
    b: Q,
    c: Q,
    d: Q,
}

impl Pair {
    fn read(r: &Reduction, i: usize) -> Result<Self, Failure> {
        let k = i * r.n + i;
        Ok(Self {
            a: exact(&r.h[k])?,
            b: exact(&r.h[k + 1])?,
            c: exact(&r.h[k + r.n])?,
            d: exact(&r.h[k + r.n + 1])?,
        })
    }

    fn discriminant(&self) -> Q {
        let difference = &self.a - &self.d;
        &difference * &difference + Q::from_integer(4) * &self.b * &self.c
    }

    // Ahues–Tisseur product check. Exact rational products let us
    // cancel the shared scaling denominator without overflow or a
    // machine underflow floor. A tiny c can still matter for large b.
    fn negligible(&self, tolerance: &Q) -> bool {
        abs(&self.c) <= tolerance * (abs(&self.a) + abs(&self.d))
            && abs(&self.b) * abs(&self.c) <= tolerance * abs(&self.d) * abs(&(&self.a - &self.d))
    }

    // For a real eigenvalue λ take the eigenvector (λ−d,c).
    // Choose the sign of the square root to add magnitudes in λ−d.
    fn real_reflector(
        &self,
        start: usize,
        discriminant: &Q,
        cx: &mut Context,
    ) -> Result<Reflection, Failure> {
        let difference = &self.a - &self.d;
        let delta = round(&difference, cx)?;
        let square = round(discriminant, cx)?;
        let root = check(cx.sqrt(&square), cx)
            .map_err(failure)?
            .with_sign(difference < Q::ZERO);
        let sum = check(cx.add(&delta, &root), cx).map_err(failure)?;
        let first = check(cx.div(&sum, &Decimal::from(2)), cx).map_err(failure)?;
        let v = vec![first, round(&self.c, cx)?];
        Ok(Reflection::new(start, v, cx).map_err(failure)?.0)
    }

    // Coefficients of t² − trace t + determinant. After every ten
    // sweeps without a split try an exceptional repeated real shift.
    fn shifts(&self, streak: usize) -> (Q, Q) {
        if streak.is_multiple_of(10) {
            let offset = Q::from_integer(3) * abs(&self.c) / Q::from_integer(4);
            let mu = if streak.is_multiple_of(20) {
                &self.d - offset
            } else {
                &self.d + offset
            };
            (&mu + &mu, &mu * &mu)
        } else {
            (&self.a + &self.d, &self.a * &self.d - &self.b * &self.c)
        }
    }
}

fn transform(
    r: &mut Reduction,
    f: &Reflection,
    first: usize,
    cx: &mut Context,
) -> Result<(), Failure> {
    f.apply(&mut r.h, r.n, first, cx).map_err(failure)?;
    f.apply_right(&mut r.h, r.n, cx).map_err(failure)?;
    f.apply_right(&mut r.q, r.n, cx).map_err(failure)
}

fn sweep(
    r: &mut Reduction,
    start: usize,
    end: usize,
    streak: usize,
    cx: &mut Context,
) -> Result<(), Failure> {
    // First column of the shift polynomial evaluated on the active
    // block. Its last component is a product of nonzero subdiagonals.
    let (trace, determinant) = Pair::read(r, end - 2)?.shifts(streak);
    let Pair { a, b, c, d } = Pair::read(r, start)?;
    let next = exact(&r.h[(start + 2) * r.n + start + 1])?;
    let v = vec![
        round(&(&a * &a + &b * &c - &trace * &a + determinant), cx)?,
        round(&(&c * (&a + &d - trace)), cx)?,
        round(&(&c * next), cx)?,
    ];
    let (f, _) = Reflection::new(start, v, cx).map_err(failure)?;
    transform(r, &f, start, cx)?;

    // Each similarity removes the previous bulge, with at most two
    // extra entries under the subdiagonal of the next column.
    for i in start + 1..end - 1 {
        let last = (i + 2).min(end - 1);
        let k = i * r.n + i - 1;
        if (1..=last - i).all(|j| r.h[k + j * r.n].is_zero()) {
            continue;
        }
        let v = (0..=last - i)
            .map(|j| core::mem::replace(&mut r.h[k + j * r.n], Decimal::ZERO))
            .collect();
        let (f, diagonal) = Reflection::new(i, v, cx).map_err(failure)?;
        r.h[k] = diagonal;
        transform(r, &f, i, cx)?;
    }
    Ok(())
}

fn iterate(
    r: &mut Reduction,
    tolerance: &Q,
    max_steps: usize,
    cx: &mut Context,
) -> Result<(usize, Vec<usize>), Error> {
    let mut end = r.n;
    let mut steps = 0;
    let mut streak = 0;
    let mut pairs = Vec::new();
    'active: while end != 0 {
        let mut start = end - 1;
        while start > 0 && !r.h[start * r.n + start - 1].is_zero() {
            start -= 1;
        }
        match end - start {
            1 => {
                end = start;
                streak = 0;
            }
            2 => {
                // Classify an isolated pair before considering any
                // tolerance-based split, even for a tiny subdiagonal.
                let pair = Pair::read(r, start)?;
                let discriminant = pair.discriminant();
                if discriminant < Q::ZERO {
                    pairs.push(start);
                } else {
                    if steps == max_steps {
                        return Err(Error::NoConvergence { steps, start, end });
                    }
                    let f = pair.real_reflector(start, &discriminant, cx)?;
                    transform(r, &f, start, cx)?;
                    r.h[(start + 1) * r.n + start] = Decimal::ZERO;
                    steps += 1;
                }
                end = start;
                streak = 0;
            }
            _ => {
                if tolerance != &Q::ZERO {
                    for i in (start + 1..end).rev() {
                        if Pair::read(r, i - 1)?.negligible(tolerance) {
                            r.h[i * r.n + i - 1] = Decimal::ZERO;
                            streak = 0;
                            continue 'active;
                        }
                    }
                }
                if steps == max_steps {
                    return Err(Error::NoConvergence { steps, start, end });
                }
                streak += 1;
                sweep(r, start, end, streak, cx)?;
                steps += 1;
            }
        }
    }
    Ok((steps, pairs))
}

pub(crate) fn compute<M>(
    shape: (usize, usize),
    matrix: &impl Index<(usize, usize), Output = Decimal>,
    tolerance: &Decimal,
    max_steps: usize,
    cx: &mut Context,
    wrap: impl Fn(usize, Vec<Decimal>) -> Result<M, Failure>,
) -> Result<RealSchur<M>, Error> {
    if shape.0.max(shape.1) > 16 || max_steps > 512 {
        return Err(Failure::Limit.into());
    }
    if !tolerance.is_finite() || tolerance < &Decimal::ZERO || tolerance >= &Decimal::ONE {
        return Err(Error::InvalidTolerance);
    }
    if !tolerance.is_zero()
        && (tolerance.precision() > 512 || tolerance.adjusted().unsigned_abs() > 512)
    {
        return Err(Failure::Limit.into());
    }
    let tolerance = exact(tolerance)?;
    let mut r = prepare(shape, matrix, cx)?;
    let mut work = Context::new(cx.precision() + 16).map_err(|_| Failure::Limit)?;
    let result = iterate(&mut r, &tolerance, max_steps, &mut work);
    cx.raise(work.status());
    let (steps, pairs) = result?;
    let (max_residual, max_orthogonality_error) = finish(r.n, &r.a, &mut r.q, &mut r.h, cx)?;
    for &start in &pairs {
        if Pair::read(&r, start)?.discriminant() >= Q::ZERO {
            return Err(Error::UnresolvedPair { start });
        }
    }
    Ok(RealSchur {
        t: wrap(r.n, r.h)?,
        q: wrap(r.n, r.q)?,
        steps,
        complex_pairs: pairs.len(),
        max_residual,
        max_orthogonality_error,
    })
}
