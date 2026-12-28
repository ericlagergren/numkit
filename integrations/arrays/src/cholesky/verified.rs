//! Cholesky enclosures for symmetric families with exact rational pivot tests.
use numkit::Rational;

use super::CholeskyError;

/// Positive definiteness and factor enclosures for a symmetric family.
///
/// Pivot pairs are inclusive lower and upper bounds on the unrooted
/// diagonal of the active Schur complement. All earlier pivots are
/// strictly positive throughout the family.
#[derive(Debug, Clone, PartialEq)]
#[must_use]
pub enum CholeskyVerification<M> {
    /// Every matrix is positive definite.
    Certified {
        /// Entrywise enclosures of the unique lower triangular factors
        /// with positive diagonal. The upper triangle is exactly zero.
        lower: M,
        /// Exact rational pivot bounds in elimination order.
        pivots: Vec<(Rational, Rational)>,
    },
    /// Every matrix fails positive definiteness.
    NonPositive {
        /// First zero-based column without a strictly positive pivot.
        column: usize,
        /// Rational pivot bounds with nonpositive upper endpoint.
        pivot: (Rational, Rational),
    },
    /// The first unproved pivot may or may not be positive.
    Unresolved {
        /// First zero-based column whose strict positivity is unproved.
        column: usize,
        /// Rational pivot bounds containing zero and positive values.
        pivot: (Rational, Rational),
    },
}

/// Bound the Cholesky factors of symmetric `Interval<Decimal>` matrices.
pub trait VerifiedCholesky {
    /// Owned lower triangular interval matrix in the input library.
    type Output;

    /// Check all pivots using rational interval arithmetic and enclose
    /// the factors with outward decimal rounding to `precision` digits.
    /// Mirrored entries must be equal intervals and share one choice.
    /// An empty square matrix gives an empty certificate.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare or asymmetric matrices, order above 16 and
    /// precision outside 1..=1024. Each nonzero input endpoint requires
    /// at most 1,024 coefficient digits, adjusted exponent below 1,024
    /// and scale at most 1,024. [`CholeskyError::Limit`] also reports
    /// any stored Schur endpoint whose reduced numerator or denominator
    /// exceeds 8,192 bits. Arithmetic errors propagate.
    fn verified_cholesky(
        &self,
        precision: usize,
    ) -> Result<CholeskyVerification<Self::Output>, CholeskyError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod implementation {
    use core::ops::Index;

    use numkit::{Context, Decimal, Interval, Rational as Q, Rounding, Status};

    use super::{CholeskyError as Error, CholeskyVerification as Outcome, VerifiedCholesky};
    use crate::{
        SolveError,
        cholesky::kernel::{bounded, root},
        solve::verification_endpoint,
    };

    type Entry = Interval<Decimal>;

    #[derive(Clone)]
    struct Bounds {
        lo: Q,
        hi: Q,
    }

    impl Bounds {
        fn input(x: &Entry) -> Result<Self, Error> {
            let (a, b) = x.as_bounds();
            let lo = verification_endpoint(a).map_err(|_| Error::Limit)?;
            let hi = verification_endpoint(b).map_err(|_| Error::Limit)?;
            Ok(Self { lo, hi })
        }

        fn pair(&self) -> (Q, Q) {
            (self.lo.clone(), self.hi.clone())
        }

        fn product(&self, b: &Self) -> Self {
            let mut lo = &self.lo * &b.lo;
            let mut hi = lo.clone();
            for (x, y) in [(&self.lo, &b.hi), (&self.hi, &b.lo), (&self.hi, &b.hi)] {
                let v = x * y;
                if v < lo {
                    lo = v;
                } else if v > hi {
                    hi = v;
                }
            }
            Self { lo, hi }
        }

        fn square(&self) -> Self {
            let l = &self.lo * &self.lo;
            let h = &self.hi * &self.hi;
            if self.lo >= Q::ZERO {
                Self { lo: l, hi: h }
            } else if self.hi <= Q::ZERO {
                Self { lo: h, hi: l }
            } else {
                Self {
                    lo: Q::ZERO,
                    hi: l.max(h),
                }
            }
        }

        // d is strictly positive. Each extremum uses the denominator
        // endpoint selected by the sign of its numerator.
        fn divide(self, d: &Self) -> Self {
            let low = if self.lo < Q::ZERO { &d.lo } else { &d.hi };
            let high = if self.hi < Q::ZERO { &d.hi } else { &d.lo };
            Self {
                lo: self.lo / low,
                hi: self.hi / high,
            }
        }

        // sign(t)t² is increasing even when the range crosses zero.
        fn signed_square(&self) -> Self {
            let value = |t: &Q| if t < &Q::ZERO { -(t * t) } else { t * t };
            Self {
                lo: value(&self.lo),
                hi: value(&self.hi),
            }
        }
    }

    fn enclose<M>(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Entry>,
        precision: usize,
        output: impl FnOnce(Vec<Entry>) -> Result<M, Error>,
    ) -> Result<Outcome<M>, Error> {
        if rows != columns {
            return Err(Error::Shape(SolveError::NonSquare { rows, columns }));
        }
        if rows > 16 || !(1..=1024).contains(&precision) {
            return Err(Error::Limit);
        }
        let n = rows;
        let mut a = Vec::with_capacity(n);
        for i in 0..n {
            let mut row = Vec::with_capacity(i + 1);
            for j in 0..n {
                let entry = Bounds::input(&matrix[(i, j)])?;
                if j < i && matrix[(i, j)] != matrix[(j, i)] {
                    return Err(Error::NotSymmetric { row: i, column: j });
                }
                if j <= i {
                    row.push(entry);
                }
            }
            a.push(row);
        }
        let mut pivots = Vec::with_capacity(n);
        for k in 0..n {
            let (head, tail) = a.split_at_mut(k + 1);
            let d = &head[k][k];
            if d.hi <= Q::ZERO {
                return Ok(Outcome::NonPositive {
                    column: k,
                    pivot: d.pair(),
                });
            }
            if d.lo <= Q::ZERO {
                return Ok(Outcome::Unresolved {
                    column: k,
                    pivot: d.pair(),
                });
            }
            pivots.push(d.pair());
            // C − vvᵀ/d, keeping the old column for the final factor.
            // On the diagonal both occurrences of vᵢ are the same value.
            let v: Vec<_> = tail.iter().map(|row| row[k].clone()).collect();
            for (i, row) in tail.iter_mut().enumerate() {
                for (j, c) in row[k + 1..].iter_mut().enumerate() {
                    let product = if i == j {
                        v[i].square()
                    } else {
                        v[i].product(&v[j])
                    };
                    let delta = product.divide(d);
                    c.lo = bounded(&c.lo - delta.hi)?;
                    c.hi = bounded(&c.hi - delta.lo)?;
                }
            }
        }

        let lower = render(a, precision)?;
        Ok(Outcome::Certified {
            lower: output(lower)?,
            pivots,
        })
    }

    fn render(a: Vec<Vec<Bounds>>, precision: usize) -> Result<Vec<Entry>, Error> {
        // Only the final factors need decimal arithmetic. For Lᵢₖ = vᵢ/√d,
        // its signed square is vᵢ|vᵢ|/d. Round both that argument and its
        // signed root outward. The guard fits every p-digit boundary squared.
        let cx = Context::new(precision).map_err(|_| Error::Limit)?;
        let guard = Context::new(2 * precision + 4).map_err(|_| Error::Limit)?;
        let mut down = cx.with_rounding(Rounding::Floor);
        let mut up = cx.with_rounding(Rounding::Ceiling);
        let mut floor = guard.with_rounding(Rounding::Floor);
        let mut ceiling = guard.with_rounding(Rounding::Ceiling);
        let n = a.len();
        let invalid = |_| Error::Arithmetic(Status::INVALID_OPERATION);
        let mut lower = vec![Entry::singleton(Decimal::ZERO).map_err(invalid)?; n * n];
        for (i, row) in a.iter().enumerate() {
            for (j, v) in row.iter().enumerate() {
                let square = if i == j {
                    v.clone()
                } else {
                    v.signed_square().divide(&a[j][j])
                };
                let lo = root(&square.lo, &mut floor, &mut down)?;
                let hi = root(&square.hi, &mut ceiling, &mut up)?;
                lower[i * n + j] = Entry::new(lo, hi).map_err(invalid)?;
            }
        }
        Ok(lower)
    }

    #[cfg(feature = "ndarray")]
    impl<S: ndarray::Data<Elem = Entry>> VerifiedCholesky for ndarray::ArrayBase<S, ndarray::Ix2> {
        type Output = ndarray::Array2<Entry>;

        fn verified_cholesky(&self, precision: usize) -> Result<Outcome<Self::Output>, Error> {
            enclose(self.dim(), self, precision, |entries| {
                ndarray::Array2::from_shape_vec(self.dim(), entries).map_err(|_| Error::Limit)
            })
        }
    }

    #[cfg(feature = "nalgebra")]
    impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Entry, R, C>> VerifiedCholesky
        for nalgebra::Matrix<Entry, R, C, S>
    {
        type Output = nalgebra::DMatrix<Entry>;

        fn verified_cholesky(&self, precision: usize) -> Result<Outcome<Self::Output>, Error> {
            enclose(self.shape(), self, precision, |entries| {
                Ok(nalgebra::DMatrix::from_row_iterator(
                    self.nrows(),
                    self.ncols(),
                    entries,
                ))
            })
        }
    }
}
