//! Cholesky enclosures for symmetric and Hermitian families with exact rational pivot tests.
use numkit::Rational;

use super::CholeskyError;

/// Positive definiteness and factor enclosures for a symmetric or Hermitian family.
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
    /// Rejects nonsquare or asymmetric matrices and precision outside
    /// `1..=Context::MAX_PRECISION`. Overflow, capacity errors and
    /// arithmetic errors propagate.
    fn verified_cholesky(
        &self,
        precision: usize,
    ) -> Result<CholeskyVerification<Self::Output>, CholeskyError>;
}

/// Bound the Cholesky factors of Hermitian `Complex<Interval<Decimal>>` matrices.
pub trait VerifiedComplexCholesky {
    /// Owned lower triangular matrix of complex interval entries.
    type Output;

    /// Certify A = L L* for every assignment. Mirrored boxes must be
    /// conjugates and share one choice. Every imaginary diagonal interval
    /// must be exactly zero. The factor has positive real diagonal entries.
    /// Only the final output uses `precision` significant digits.
    ///
    /// # Errors
    ///
    /// A violation of Hermitian symmetry gives [`CholeskyError::NotSymmetric`].
    /// The shape, precision and capacity checks of
    /// [`VerifiedCholesky::verified_cholesky`] apply to both components.
    fn verified_complex_cholesky(
        &self,
        precision: usize,
    ) -> Result<CholeskyVerification<Self::Output>, CholeskyError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod implementation {
    use core::ops::Index;

    use numkit::{Complex, Context, Decimal, Interval, Rational as Q, Rounding, Status};

    use super::{
        CholeskyError as Error, CholeskyVerification as Outcome, VerifiedCholesky,
        VerifiedComplexCholesky,
    };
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

    trait Coefficient: Clone {
        type Entry: Clone;
        fn read(a: &Self::Entry, b: &Self::Entry, i: usize, j: usize) -> Result<Self, Error>;
        fn pivot(&self) -> &Bounds;
        fn reduce(&mut self, x: &Self, y: &Self, d: &Bounds, diagonal: bool) -> Result<(), Error>;
        fn render(
            &self,
            f: impl FnMut(&Bounds) -> Result<Entry, Error>,
        ) -> Result<Self::Entry, Error>;
        fn zero(z: Entry) -> Self::Entry;
    }

    impl Bounds {
        fn subtract(&mut self, delta: Self) -> Result<(), Error> {
            self.lo = bounded(&self.lo - delta.hi)?;
            self.hi = bounded(&self.hi - delta.lo)?;
            Ok(())
        }
    }

    impl Coefficient for Bounds {
        type Entry = Entry;
        fn read(a: &Entry, b: &Entry, i: usize, j: usize) -> Result<Self, Error> {
            let x = Self::input(a)?;
            if j < i && a != b {
                return Err(Error::NotSymmetric { row: i, column: j });
            }
            Ok(x)
        }
        fn pivot(&self) -> &Self {
            self
        }
        fn reduce(&mut self, x: &Self, y: &Self, d: &Self, diagonal: bool) -> Result<(), Error> {
            let product = if diagonal { x.square() } else { x.product(y) };
            self.subtract(product.divide(d))
        }
        fn render(&self, mut f: impl FnMut(&Self) -> Result<Entry, Error>) -> Result<Entry, Error> {
            f(self)
        }
        fn zero(z: Entry) -> Entry {
            z
        }
    }

    impl Coefficient for Complex<Bounds> {
        type Entry = Complex<Entry>;
        fn read(a: &Self::Entry, b: &Self::Entry, i: usize, j: usize) -> Result<Self, Error> {
            let re = Bounds::read(&a.re, &b.re, i, j)?;
            let im = Bounds::input(&a.im)?;
            let (lo, hi) = a.im.as_bounds();
            let (other_lo, other_hi) = b.im.as_bounds();
            if (i == j && (!lo.is_zero() || !hi.is_zero()))
                || (j < i && (*lo != -other_hi || *hi != -other_lo))
            {
                return Err(Error::NotSymmetric { row: i, column: j });
            }
            Ok(Complex::new(re, im))
        }

        fn pivot(&self) -> &Bounds {
            &self.re
        }

        fn reduce(&mut self, x: &Self, y: &Self, d: &Bounds, diagonal: bool) -> Result<(), Error> {
            // Each occurrence of one diagonal component represents the
            // same value. Subtract |x|²/d and leave the imaginary zero.
            let (ac, bd) = if diagonal {
                (x.re.square(), x.im.square())
            } else {
                (x.re.product(&y.re), x.im.product(&y.im))
            };
            let re = Bounds {
                lo: ac.lo + bd.lo,
                hi: ac.hi + bd.hi,
            };
            self.re.subtract(re.divide(d))?;
            if !diagonal {
                // Im(x conj(y)) = Im(x) Re(y) − Re(x) Im(y).
                let bc = x.im.product(&y.re);
                let ad = x.re.product(&y.im);
                let im = Bounds {
                    lo: bc.lo - ad.hi,
                    hi: bc.hi - ad.lo,
                };
                self.im.subtract(im.divide(d))?;
            }
            Ok(())
        }

        fn render(
            &self,
            mut f: impl FnMut(&Bounds) -> Result<Entry, Error>,
        ) -> Result<Self::Entry, Error> {
            Ok(Complex::new(f(&self.re)?, f(&self.im)?))
        }

        fn zero(z: Entry) -> Self::Entry {
            Complex::new(z.clone(), z)
        }
    }

    fn enclose<T: Coefficient, M>(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = T::Entry>,
        precision: usize,
        output: impl FnOnce(Vec<T::Entry>) -> Result<M, Error>,
    ) -> Result<Outcome<M>, Error> {
        if rows != columns {
            return Err(Error::Shape(SolveError::NonSquare { rows, columns }));
        }
        if precision == 0 || precision > Context::MAX_PRECISION {
            return Err(Error::Limit);
        }
        let n = rows;
        let mut a = Vec::new();
        a.try_reserve_exact(n).map_err(|_| Error::Limit)?;
        for i in 0..n {
            let mut row = Vec::new();
            row.try_reserve_exact(i + 1).map_err(|_| Error::Limit)?;
            for j in 0..n {
                let entry = T::read(&matrix[(i, j)], &matrix[(j, i)], i, j)?;
                if j <= i {
                    row.push(entry);
                }
            }
            a.push(row);
        }
        let mut pivots = Vec::new();
        pivots.try_reserve_exact(n).map_err(|_| Error::Limit)?;
        for k in 0..n {
            let (head, tail) = a.split_at_mut(k + 1);
            let d = head[k][k].pivot();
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
            // C − vv*/d, keeping the old column for the final factor.
            // On the diagonal both occurrences of vᵢ are the same value.
            let v: Vec<_> = tail.iter().map(|row| row[k].clone()).collect();
            for (i, row) in tail.iter_mut().enumerate() {
                for (j, c) in row[k + 1..].iter_mut().enumerate() {
                    c.reduce(&v[i], &v[j], d, i == j)?;
                }
            }
        }

        let lower = render(a, precision)?;
        Ok(Outcome::Certified {
            lower: output(lower)?,
            pivots,
        })
    }

    fn render<T: Coefficient>(a: Vec<Vec<T>>, precision: usize) -> Result<Vec<T::Entry>, Error> {
        // Only the final factors need decimal arithmetic. For Lᵢₖ = vᵢ/√d,
        // its signed square is vᵢ|vᵢ|/d. Round both that argument and its
        // signed root outward. The guard fits every p-digit boundary squared.
        let cx = Context::new(precision).map_err(|_| Error::Limit)?;
        let guard_precision = precision
            .checked_mul(2)
            .and_then(|p| p.checked_add(4))
            .ok_or(Error::Limit)?;
        let guard = Context::new(guard_precision).map_err(|_| Error::Limit)?;
        let mut down = cx.with_rounding(Rounding::Floor);
        let mut up = cx.with_rounding(Rounding::Ceiling);
        let mut floor = guard.with_rounding(Rounding::Floor);
        let mut ceiling = guard.with_rounding(Rounding::Ceiling);
        let n = a.len();
        let len = n.checked_mul(n).ok_or(Error::Limit)?;
        let invalid = |_| Error::Arithmetic(Status::INVALID_OPERATION);
        let mut lower = Vec::new();
        lower.try_reserve_exact(len).map_err(|_| Error::Limit)?;
        lower.resize(
            len,
            T::zero(Entry::singleton(Decimal::ZERO).map_err(invalid)?),
        );
        for (i, row) in a.iter().enumerate() {
            for (j, v) in row.iter().enumerate() {
                lower[i * n + j] = v.render(|v| {
                    let square = if i == j {
                        v.clone()
                    } else {
                        v.signed_square().divide(a[j][j].pivot())
                    };
                    // Outward rounding (`Floor`/`Ceiling`) keeps finite guard
                    // saturation on overflow/underflow enclosure-sound.
                    let lo = root(&square.lo, &mut floor, &mut down, true)?;
                    let hi = root(&square.hi, &mut ceiling, &mut up, true)?;
                    Entry::new(lo, hi).map_err(invalid)
                })?;
            }
        }
        Ok(lower)
    }

    #[cfg(feature = "ndarray")]
    impl<S: ndarray::Data<Elem = Entry>> VerifiedCholesky for ndarray::ArrayBase<S, ndarray::Ix2> {
        type Output = ndarray::Array2<Entry>;

        fn verified_cholesky(&self, precision: usize) -> Result<Outcome<Self::Output>, Error> {
            enclose::<Bounds, _>(self.dim(), self, precision, |entries| {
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
            enclose::<Bounds, _>(self.shape(), self, precision, |entries| {
                Ok(nalgebra::DMatrix::from_row_iterator(
                    self.nrows(),
                    self.ncols(),
                    entries,
                ))
            })
        }
    }

    #[cfg(feature = "ndarray")]
    impl<S: ndarray::Data<Elem = Complex<Entry>>> VerifiedComplexCholesky
        for ndarray::ArrayBase<S, ndarray::Ix2>
    {
        type Output = ndarray::Array2<Complex<Entry>>;

        fn verified_complex_cholesky(
            &self,
            precision: usize,
        ) -> Result<Outcome<Self::Output>, Error> {
            enclose::<Complex<Bounds>, _>(self.dim(), self, precision, |entries| {
                ndarray::Array2::from_shape_vec(self.dim(), entries).map_err(|_| Error::Limit)
            })
        }
    }

    #[cfg(feature = "nalgebra")]
    impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Complex<Entry>, R, C>>
        VerifiedComplexCholesky for nalgebra::Matrix<Complex<Entry>, R, C, S>
    {
        type Output = nalgebra::DMatrix<Complex<Entry>>;

        fn verified_complex_cholesky(
            &self,
            precision: usize,
        ) -> Result<Outcome<Self::Output>, Error> {
            enclose::<Complex<Bounds>, _>(self.shape(), self, precision, |entries| {
                Ok(nalgebra::DMatrix::from_row_iterator(
                    self.nrows(),
                    self.ncols(),
                    entries,
                ))
            })
        }
    }
}
