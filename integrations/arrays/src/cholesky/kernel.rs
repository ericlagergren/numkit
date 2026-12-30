//! Exact Schur complements, followed by decimal roots and substitution.

use core::ops::Index;

use numkit::{Context, Decimal, DecimalDot, Rational, Rounding, Status};

use super::{CholeskyError as Error, SolveError};

fn input(x: &Decimal) -> Result<(), Error> {
    if !x.is_finite() {
        return Err(Error::NonFinite);
    }
    Ok(())
}

pub(super) fn bounded(x: Rational) -> Result<Rational, Error> {
    Ok(x)
}

// Keep only the lower triangle. At step k the active column is v and
// d = v[k]. The entries below it contribute v[i] v[j] / d to the trailing
// block. Once consumed, store sign(v[i]) v[i]^2 / d for the root step.
fn squares(
    n: usize,
    matrix: &impl Index<(usize, usize), Output = Decimal>,
) -> Result<Vec<Vec<Rational>>, Error> {
    for i in 0..n {
        for j in 0..n {
            input(&matrix[(i, j)])?;
        }
    }
    let mut a = Vec::new();
    a.try_reserve_exact(n).map_err(|_| Error::Limit)?;
    for i in 0..n {
        let mut row = Vec::new();
        row.try_reserve_exact(i + 1).map_err(|_| Error::Limit)?;
        for j in 0..=i {
            let x = &matrix[(i, j)];
            if *x != matrix[(j, i)] {
                return Err(Error::NotSymmetric { row: i, column: j });
            }
            row.push(if x.is_zero() {
                Rational::ZERO
            } else {
                bounded(x.to_rational().map_err(|_| Error::Limit)?)?
            });
        }
        a.push(row);
    }
    for k in 0..n {
        let (head, tail) = a.split_at_mut(k + 1);
        let d = &head[k][k];
        if d <= &Rational::ZERO {
            return Err(Error::NotPositiveDefinite { column: k });
        }
        let column: Vec<_> = tail.iter().map(|row| row[k].clone()).collect();
        for row in tail {
            if row[k] == Rational::ZERO {
                continue;
            }
            let multiplier = bounded(&row[k] / d)?;
            for (entry, v) in row[k + 1..].iter_mut().zip(&column) {
                *entry = bounded(&*entry - &multiplier * v)?;
            }
            let magnitude = if multiplier < Rational::ZERO {
                -multiplier
            } else {
                multiplier
            };
            row[k] = bounded(magnitude * &row[k])?;
        }
    }
    Ok(a)
}

// Preserve sticky flags but do not let earlier conditions look like a
// new arithmetic failure. The caller decides when to check deferred traps.
fn operation<T>(
    cx: &mut Context,
    f: impl FnOnce(&mut Context) -> Result<T, Error>,
) -> Result<T, Error> {
    let mut work = *cx;
    work.clear_status();
    let result = f(&mut work);
    cx.raise(work.status());
    result
}

fn check(x: Decimal, cx: &Context) -> Result<Decimal, Error> {
    if !x.is_finite() || cx.status().intersects(Status::UNDERFLOW | Status::OVERFLOW) {
        return Err(Error::Arithmetic(cx.status()));
    }
    Ok(x)
}

// A p-digit root rounding boundary or midpoint has a square with at most
// 2p+2 significant decimal digits. Keep two more places and use ZeroFiveUp
// so an inexact radicand cannot land on a boundary by rounding to a tail of
// zeros. This also avoids applying the caller's exponent limits before sqrt.
// When `allow_guard_saturation` is false (used by `DecimalCholesky` with
// `Rounding::ZeroFiveUp`), reject guard `OVERFLOW`/`UNDERFLOW` because
// `ZeroFiveUp` saturates to finite `max_finite` / `10^etiny`.
pub(super) fn root(
    x: &Rational,
    guard: &mut Context,
    cx: &mut Context,
    allow_guard_saturation: bool,
) -> Result<Decimal, Error> {
    if x == &Rational::ZERO {
        return Ok(Decimal::ZERO);
    }
    let negative = x < &Rational::ZERO;
    let mode = match (negative, cx.rounding) {
        (true, Rounding::Ceiling) => Rounding::Floor,
        (true, Rounding::Floor) => Rounding::Ceiling,
        (true, Rounding::HalfCeiling) => Rounding::HalfFloor,
        (true, Rounding::HalfFloor) => Rounding::HalfCeiling,
        (_, mode) => mode,
    };
    guard.clear_status();
    let square = x.to_decimal(guard).abs();
    let status = guard.status();
    if !square.is_finite()
        || (!allow_guard_saturation && status.intersects(Status::OVERFLOW | Status::UNDERFLOW))
    {
        cx.raise(status);
        return if status.contains(Status::INSUFFICIENT_STORAGE) {
            Err(Error::Limit)
        } else {
            Err(Error::Arithmetic(cx.status()))
        };
    }
    let value = cx.sqrt_round(&square, mode).with_sign(negative);
    check(value, cx)
}

pub(super) fn factor(
    (rows, columns): (usize, usize),
    matrix: &impl Index<(usize, usize), Output = Decimal>,
    cx: &mut Context,
) -> Result<Vec<Decimal>, Error> {
    if rows != columns {
        return Err(Error::Shape(SolveError::NonSquare { rows, columns }));
    }
    let len = rows.checked_mul(rows).ok_or(Error::Limit)?;
    let squares = squares(rows, matrix)?;
    let guard_precision = cx
        .precision()
        .checked_mul(2)
        .and_then(|p| p.checked_add(4))
        .ok_or(Error::Limit)?;
    let mut guard = Context::new(guard_precision)
        .map_err(|_| Error::Limit)?
        .with_rounding(Rounding::ZeroFiveUp);
    operation(cx, |work| {
        let mut lower = Vec::new();
        lower.try_reserve_exact(len).map_err(|_| Error::Limit)?;
        lower.resize(len, Decimal::ZERO);
        for (i, row) in squares.iter().enumerate() {
            for (j, square) in row.iter().enumerate() {
                lower[i * rows + j] = root(square, &mut guard, work, false)?;
            }
        }
        Ok(lower)
    })
}

pub(super) fn solve<'a>(
    n: usize,
    lower: &impl Index<(usize, usize), Output = Decimal>,
    rhs: impl ExactSizeIterator<Item = &'a Decimal>,
    cx: &mut Context,
) -> Result<Vec<Decimal>, Error> {
    if rhs.len() != n {
        return Err(Error::Shape(SolveError::Length {
            expected: n,
            actual: rhs.len(),
        }));
    }
    let mut x = Vec::new();
    x.try_reserve_exact(n).map_err(|_| Error::Limit)?;
    for value in rhs {
        input(value)?;
        x.push(if value.is_zero() {
            Decimal::ZERO
        } else {
            value.clone()
        });
    }
    operation(cx, |work| {
        for transpose in [false, true] {
            for step in 0..n {
                let i = if transpose { n - 1 - step } else { step };
                let known = if transpose { i + 1..n } else { 0..i };
                let mut residual = DecimalDot::new();
                residual
                    .add_product(&Decimal::ONE, &x[i])
                    .map_err(|_| Error::Limit)?;
                for j in known {
                    let pos = if transpose { (j, i) } else { (i, j) };
                    residual
                        .add_product(&-&lower[pos], &x[j])
                        .map_err(|_| Error::Limit)?;
                }
                let sum = check(residual.finish_round(work), work)?;
                x[i] = check(work.div(&sum, &lower[(i, i)]), work)?;
            }
        }
        Ok(x)
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
mod tests {
    use super::{Context, Decimal, Error, Rational, Rounding, Status, root};

    #[test]
    fn root_checks_guard_overflow_and_underflow_only_when_strict() {
        let big = Rational::from_integer(1_000);
        let tiny = Rational::new(1, 1_000_000_000_000).unwrap();
        let mut guard = Context::new(8)
            .unwrap()
            .with_exponents(-1, 1)
            .unwrap()
            .with_rounding(Rounding::ZeroFiveUp);
        for (value, flag) in [(&big, Status::OVERFLOW), (&tiny, Status::UNDERFLOW)] {
            let mut cx = Context::new(2).unwrap();
            let err = root(value, &mut guard, &mut cx, false).unwrap_err();
            assert!(
                matches!(err, Error::Arithmetic(flags) if flags.contains(flag)),
                "expected {flag:?}, got {err:?}"
            );
            assert!(cx.status().contains(flag));
        }
        // Outward rounding (`verified.rs`) keeps finite guard saturation.
        let mut floor = guard.with_rounding(Rounding::Floor);
        let mut down = Context::new(2).unwrap().with_rounding(Rounding::Floor);
        assert_eq!(
            root(&big, &mut floor, &mut down, true).unwrap(),
            Decimal::new(99, 1)
        );
        assert_eq!(
            root(&tiny, &mut floor, &mut down, true).unwrap(),
            Decimal::ZERO
        );
        let mut ceiling = guard.with_rounding(Rounding::Ceiling);
        let mut up = Context::new(2).unwrap().with_rounding(Rounding::Ceiling);
        assert_eq!(
            root(&tiny, &mut ceiling, &mut up, true).unwrap(),
            Decimal::new(1, 4)
        );
        assert!(matches!(
            root(&big, &mut ceiling, &mut up, true),
            Err(Error::Arithmetic(flags)) if flags.contains(Status::OVERFLOW)
        ));
    }
}
