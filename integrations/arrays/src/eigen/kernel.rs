//! Shared row-major symmetric eigensolver.

use core::ops::Index;

use numkit::DecimalDot;

use super::{Context, Decimal, EigenError as Error, Eigenpairs, SolveError, Status};
use crate::dot::use_paired_rotation;

pub(super) fn input(x: &Decimal) -> Result<Decimal, Error> {
    if !x.is_finite() {
        return Err(Error::NonFinite);
    }
    if x.is_zero() {
        return Ok(Decimal::ZERO);
    }
    Ok(x.clone())
}

fn check(x: Decimal, cx: &Context) -> Result<Decimal, Error> {
    if !x.is_finite() || cx.status().intersects(Status::UNDERFLOW | Status::OVERFLOW) {
        return Err(Error::Arithmetic(cx.status()));
    }
    if x.is_zero() {
        return Ok(Decimal::ZERO);
    }
    Ok(x)
}

fn dot() -> DecimalDot {
    DecimalDot::new()
}

fn add(sum: &mut DecimalDot, x: &Decimal, y: &Decimal) -> Result<(), Error> {
    sum.add_product(x, y).map_err(|_| Error::Limit)
}

// G = [[c, s], [-s, c]]. The two columns of the working matrix and
// eigenvectors both use the same right rotation by G.
struct Rotation {
    c: Decimal,
    s: Decimal,
    t: Decimal,
}

impl Rotation {
    fn new(app: &Decimal, aqq: &Decimal, apq: &Decimal, cx: &mut Context) -> Result<Self, Error> {
        // Solve apq t² + (aqq - app) t - apq = 0 for the small root.
        // The sign choice avoids subtracting nearly equal magnitudes.
        let d = check(cx.sub(aqq, app), cx)?;
        let b = check(cx.add(apq, apq), cx)?;
        let h = check(cx.hypot(&d, &b), cx)?.with_sign(d.is_sign_negative());
        let denominator = check(cx.add(&d, &h), cx)?;
        let t = check(cx.div(&b, &denominator), cx)?;
        let norm = check(cx.hypot(&Decimal::ONE, &t), cx)?;
        let c = check(cx.div(&Decimal::ONE, &norm), cx)?;
        let s = check(cx.mul(&t, &c), cx)?;
        Ok(Self { c, s, t })
    }

    fn pair(
        &self,
        x: &Decimal,
        y: &Decimal,
        cx: &mut Context,
    ) -> Result<(Decimal, Decimal), Error> {
        if use_paired_rotation(cx, &self.c, &self.s, x, y) {
            return Ok((
                check(cx.mul_sub_mul(&self.c, x, &self.s, y), cx)?,
                check(cx.mul_add_mul(&self.s, x, &self.c, y), cx)?,
            ));
        }
        let mut left = dot();
        add(&mut left, &self.c, x)?;
        add(&mut left, &-&self.s, y)?;
        let mut right = dot();
        add(&mut right, &self.s, x)?;
        add(&mut right, &self.c, y)?;
        Ok((
            check(left.finish_round(cx), cx)?,
            check(right.finish_round(cx), cx)?,
        ))
    }
}

struct Jacobi {
    n: usize,
    a: Vec<Decimal>,
    v: Vec<Decimal>,
    rotations: usize,
}

impl Jacobi {
    fn new(n: usize, original: &[Decimal]) -> Result<Self, Error> {
        let len = original.len();
        let mut v = Vec::new();
        v.try_reserve_exact(len).map_err(|_| Error::Limit)?;
        v.resize(len, Decimal::ZERO);
        for i in 0..n {
            v[i * n + i] = Decimal::ONE;
        }
        let mut a = Vec::new();
        a.try_reserve_exact(len).map_err(|_| Error::Limit)?;
        a.extend_from_slice(original);
        Ok(Self {
            n,
            a,
            v,
            rotations: 0,
        })
    }

    fn rotate(&mut self, p: usize, q: usize, cx: &mut Context) -> Result<(), Error> {
        let n = self.n;
        let a = &mut self.a;
        let g = Rotation::new(&a[p * n + p], &a[q * n + q], &a[p * n + q], cx)?;
        // Update the active block of Gᵀ A G, then mirror every pair
        // outside this block to keep exact storage symmetry.
        a[p * n + p] = check(cx.fma(&-&g.t, &a[p * n + q], &a[p * n + p]), cx)?;
        a[q * n + q] = check(cx.fma(&g.t, &a[p * n + q], &a[q * n + q]), cx)?;
        a[p * n + q] = Decimal::ZERO;
        a[q * n + p] = Decimal::ZERO;
        for i in 0..n {
            if i != p && i != q {
                let (x, y) = g.pair(&a[i * n + p], &a[i * n + q], cx)?;
                a[i * n + p] = x.clone();
                a[p * n + i] = x;
                a[i * n + q] = y.clone();
                a[q * n + i] = y;
            }
            let row = &mut self.v[i * n..(i + 1) * n];
            (row[p], row[q]) = g.pair(&row[p], &row[q], cx)?;
        }
        self.rotations += 1;
        Ok(())
    }

    fn iterate(
        &mut self,
        tolerance: &Decimal,
        max_sweeps: usize,
        cx: &mut Context,
    ) -> Result<(usize, Decimal), Error> {
        let mut sweeps = 0;
        loop {
            let mut largest = Decimal::ZERO;
            for p in 0..self.n {
                for q in p + 1..self.n {
                    let x = self.a[p * self.n + q].abs();
                    if x > largest {
                        largest = x;
                    }
                }
            }
            if largest <= *tolerance {
                return Ok((sweeps, largest));
            }
            if sweeps == max_sweeps {
                return Err(Error::NoConvergence {
                    sweeps,
                    max_off_diagonal: largest,
                });
            }
            for p in 0..self.n {
                for q in p + 1..self.n {
                    if self.a[p * self.n + q].abs() > *tolerance {
                        self.rotate(p, q, cx)?;
                    }
                }
            }
            sweeps += 1;
        }
    }

    fn sorted(&self, cx: &mut Context) -> Result<(Vec<Decimal>, Vec<Decimal>), Error> {
        let n = self.n;
        let mut order = Vec::new();
        order.try_reserve_exact(n).map_err(|_| Error::Limit)?;
        order.extend(0..n);
        // Preserve the original order of equal eigenvalues without sort scratch space.
        order.sort_unstable_by(|&i, &j| {
            self.a[i * n + i]
                .total_cmp(&self.a[j * n + j])
                .then_with(|| i.cmp(&j))
        });
        let mut values = Vec::new();
        values.try_reserve_exact(n).map_err(|_| Error::Limit)?;
        let len = self.v.len();
        let mut vectors = Vec::new();
        vectors.try_reserve_exact(len).map_err(|_| Error::Limit)?;
        vectors.resize(len, Decimal::ZERO);
        for (column, &j) in order.iter().enumerate() {
            values.push(check(cx.round(&self.a[j * n + j]), cx)?);
            for i in 0..n {
                vectors[i * n + column] = check(cx.round(&self.v[i * n + j]), cx)?;
            }
        }
        Ok((values, vectors))
    }
}

fn diagnostics(a: &[Decimal], d: &[Decimal], v: &[Decimal]) -> Result<(Decimal, Decimal), Error> {
    let n = d.len();
    let mut exact = Context::UNLIMITED;
    let mut residual = Decimal::ZERO;
    let mut orthogonality = Decimal::ZERO;
    for i in 0..n {
        for j in 0..n {
            let mut r = dot();
            let mut o = dot();
            for k in 0..n {
                add(&mut r, &a[i * n + k], &v[k * n + j])?;
                add(&mut o, &v[k * n + i], &v[k * n + j])?;
            }
            add(&mut r, &-&v[i * n + j], &d[j])?;
            if i == j {
                add(&mut o, &-Decimal::ONE, &Decimal::ONE)?;
            }
            let r = r.finish_round(&mut exact).abs();
            let o = o.finish_round(&mut exact).abs();
            if !r.is_finite() || !o.is_finite() || exact.status().contains(Status::INEXACT) {
                return Err(Error::Limit);
            }
            if r > residual {
                residual = r;
            }
            if o > orthogonality {
                orthogonality = o;
            }
        }
    }
    Ok((residual, orthogonality))
}

pub(super) fn parameters(
    (rows, columns): (usize, usize),
    tolerance: &Decimal,
    _max_sweeps: usize,
    _cx: &Context,
) -> Result<Decimal, Error> {
    if rows != columns {
        return Err(Error::Shape(SolveError::NonSquare { rows, columns }));
    }
    if !tolerance.is_finite() || tolerance < &Decimal::ZERO {
        return Err(Error::InvalidTolerance);
    }
    input(tolerance)
}

pub(super) fn compute<M>(
    (rows, columns): (usize, usize),
    matrix: &impl Index<(usize, usize), Output = Decimal>,
    tolerance: &Decimal,
    max_sweeps: usize,
    cx: &mut Context,
    wrap: impl FnOnce(Vec<Decimal>) -> Result<M, Error>,
) -> Result<Eigenpairs<M>, Error> {
    let tolerance = parameters((rows, columns), tolerance, max_sweeps, cx)?;
    let len = rows.checked_mul(columns).ok_or(Error::Limit)?;
    let mut a = Vec::new();
    a.try_reserve_exact(len).map_err(|_| Error::Limit)?;
    for i in 0..rows {
        for j in 0..columns {
            let x = input(&matrix[(i, j)])?;
            if j < i && x != a[j * columns + i] {
                return Err(Error::NotSymmetric { row: i, column: j });
            }
            a.push(x);
        }
    }
    solve(rows, &a, &tolerance, max_sweeps, cx, wrap)
}

// Both callers supply a validated symmetric row-major matrix.
pub(super) fn solve<M>(
    rows: usize,
    a: &[Decimal],
    tolerance: &Decimal,
    max_sweeps: usize,
    cx: &mut Context,
    wrap: impl FnOnce(Vec<Decimal>) -> Result<M, Error>,
) -> Result<Eigenpairs<M>, Error> {
    let guard_precision = cx.precision().checked_add(12).ok_or(Error::Limit)?;
    let mut guard = Context::new(guard_precision).map_err(|_| Error::Limit)?;
    let mut state = Jacobi::new(rows, a)?;
    let result = state.iterate(tolerance, max_sweeps, &mut guard);
    cx.raise(guard.status());
    let (sweeps, max_off_diagonal) = result?;
    // Ignore prior sticky flags when detecting new arithmetic failures.
    let mut finalizer = *cx;
    finalizer.clear_status();
    finalizer.raise(guard.status());
    let result = state.sorted(&mut finalizer);
    cx.raise(finalizer.status());
    let (values, vectors) = result?;
    let (max_residual, max_orthogonality_error) = diagnostics(a, &values, &vectors)?;
    Ok(Eigenpairs {
        values,
        vectors: wrap(vectors)?,
        sweeps,
        rotations: state.rotations,
        max_off_diagonal,
        max_residual,
        max_orthogonality_error,
    })
}

#[cfg(test)]
mod tests {
    use numkit::Rounding;

    use super::{Context, Decimal, Error, Rotation, Status, add, check, dot};
    use crate::dot::use_paired_rotation;

    /// Reference both outputs and their checks against the streamed update.
    fn streamed(
        rotation: &Rotation,
        x: &Decimal,
        y: &Decimal,
        cx: &mut Context,
    ) -> Result<(Decimal, Decimal), Error> {
        let mut left = dot();
        add(&mut left, &rotation.c, x)?;
        add(&mut left, &-&rotation.s, y)?;
        let mut right = dot();
        add(&mut right, &rotation.s, x)?;
        add(&mut right, &rotation.c, y)?;
        Ok((
            check(left.finish_round(cx), cx)?,
            check(right.finish_round(cx), cx)?,
        ))
    }

    /// Exercise promoted pairs, cancellation, and the streaming boundaries.
    #[test]
    fn paired_rotation_preserves_quantum_and_conditions() -> Result<(), Box<dyn core::error::Error>>
    {
        let c: Decimal = "0.70710678118654752440084436210484903928483593768847".parse()?;
        let rotation = Rotation {
            s: c.clone(),
            c,
            t: Decimal::ONE,
        };
        let standard = Context::new(50)?;
        let cases = [
            (&rotation.c + &Decimal::new(1, 1), -&rotation.c, true),
            (rotation.c.clone(), rotation.c.clone(), true),
            (&rotation.c + &Decimal::new(1, 50), rotation.c.clone(), true),
            (Decimal::new(0, 100).with_sign(true), Decimal::ONE, false),
            (Decimal::new(1, 130), Decimal::ONE, false),
            ("9".repeat(70).parse()?, Decimal::ONE, true),
            ("9".repeat(71).parse()?, Decimal::ONE, false),
        ];
        for (x, y, paired) in cases {
            assert_eq!(
                use_paired_rotation(&standard, &rotation.c, &rotation.s, &x, &y),
                paired,
                "x={x}, y={y}"
            );
            for mut cx in [standard, standard.with_rounding(Rounding::Floor)] {
                cx.raise(Status::DIVISION_BY_ZERO);
                let mut reference = cx;
                let (left, right) = streamed(&rotation, &x, &y, &mut reference)?;
                let (actual_left, actual_right) = rotation.pair(&x, &y, &mut cx)?;
                assert!(actual_left.total_cmp(&left).is_eq());
                assert!(actual_right.total_cmp(&right).is_eq());
                assert_eq!(cx.status(), reference.status());
            }
        }

        // The left result overflows. The unneeded right result would be subnormal.
        let mut narrow = standard.with_exponents(-7, 7)?;
        let x = "1234567890.00000000000000000000000000000".parse()?;
        let y = "-1234567890.00000000000000000000000000001".parse()?;
        assert!(use_paired_rotation(
            &narrow,
            &rotation.c,
            &rotation.s,
            &x,
            &y
        ));
        let mut reference = narrow;
        assert_eq!(
            rotation.pair(&x, &y, &mut narrow),
            streamed(&rotation, &x, &y, &mut reference)
        );
        assert!(narrow.status().contains(Status::OVERFLOW));
        assert!(
            !narrow
                .status()
                .intersects(Status::SUBNORMAL | Status::UNDERFLOW)
        );
        assert_eq!(narrow.status(), reference.status());
        Ok(())
    }
}
