//! Hermitian inertia through exact interleaved real coordinates.
use super::{Decimal, InertiaBounds, InertiaError};

/// Shifted inertia for Hermitian matrices of `Complex<Interval<Decimal>>`.
pub trait VerifiedHermitianInertia {
    /// Bound eigenvalue counts below, at and above the real shift.
    /// Every diagonal imaginary interval must be exactly zero.
    /// Mirrored boxes must be conjugates and share a conjugate pair of
    /// values. The remaining choices vary independently. Multiplicities
    /// refer to the complex matrix. For point inputs all counts are exact.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare matrices and nonfinite shifts.
    /// Returns [`InertiaError::NotSymmetric`] on violations of Hermitian
    /// symmetry. Exact arithmetic errors propagate.
    fn verified_hermitian_inertia(&self, shift: &Decimal) -> Result<InertiaBounds, InertiaError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::{Index, RangeInclusive};

    use numkit::{Complex, Interval, Rational as Q};

    use super::{Decimal, InertiaBounds, InertiaError, VerifiedHermitianInertia};
    use crate::{
        SolveError, VerificationError, inertia::kernel::compare_shifted,
        solve::verification_endpoint,
    };

    type Entry = Complex<Interval<Decimal>>;
    type Outcome = Result<InertiaBounds, InertiaError>;

    fn axis(x: &Interval<Decimal>, half: &Q) -> Result<(Q, Q), VerificationError> {
        let (lo, hi) = x.as_bounds();
        let (lo, hi) = (verification_endpoint(lo)?, verification_endpoint(hi)?);
        Ok(((&lo + &hi) * half, (hi - lo) * half))
    }

    fn conjugates(a: &Entry, b: &Entry) -> bool {
        let (lo, hi) = a.im.as_bounds();
        let (other_lo, other_hi) = b.im.as_bounds();
        a.re == b.re && *lo == -other_hi && *hi == -other_lo
    }

    // Keep integers whose doubled counts lie in the real interval.
    fn paired(bounds: RangeInclusive<usize>) -> RangeInclusive<usize> {
        bounds.start().div_ceil(2)..=bounds.end() / 2
    }

    fn verify(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Entry>,
        shift: &Decimal,
    ) -> Outcome {
        if rows != columns {
            return Err(VerificationError::System(SolveError::NonSquare { rows, columns }).into());
        }
        if !shift.is_finite() {
            return Err(InertiaError::NonFiniteShift);
        }
        let n = rows.checked_mul(2).ok_or(VerificationError::Limit)?;
        let len = n.checked_mul(n).ok_or(VerificationError::Limit)?;
        let shift = verification_endpoint(shift)?;
        let half = Q::new(1, 2).map_err(VerificationError::from)?;
        let mut mid = Vec::new();
        mid.try_reserve_exact(len)
            .map_err(|_| VerificationError::Limit)?;
        mid.resize(len, Q::ZERO);
        let mut radii = Vec::new();
        radii
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        radii.resize(n, Q::ZERO);
        for i in 0..rows {
            let row = 2 * i;
            for j in 0..columns {
                let z = &matrix[(i, j)];
                let (re, r) = axis(&z.re, &half)?;
                let (im, s) = axis(&z.im, &half)?;
                if (i == j && (im != Q::ZERO || s != Q::ZERO))
                    || (i > j && !conjugates(z, &matrix[(j, i)]))
                {
                    return Err(InertiaError::NotSymmetric { row: i, column: j });
                }

                // The real block [[a,−b],[b,a]] for a + ib contributes
                // the same sum of the two coordinate radii to each row.
                let k = row * n + 2 * j;
                mid[k] = re.clone();
                mid[k + 1] = -&im;
                mid[k + n] = im;
                mid[k + n + 1] = re;
                radii[row] += r + s;
            }
            radii[row + 1] = radii[row].clone();
            mid[row * (n + 1)] -= &shift;
            mid[(row + 1) * (n + 1)] -= &shift;
        }

        // The unitary spectral decomposition realifies to an orthogonal
        // decomposition, with every real eigenvalue appearing twice.
        let counts = compare_shifted(mid, &radii)?;
        Ok(InertiaBounds {
            negative: paired(counts.negative),
            zero: paired(counts.zero),
            positive: paired(counts.positive),
        })
    }

    #[cfg(feature = "ndarray")]
    impl<S: ndarray::Data<Elem = Entry>> VerifiedHermitianInertia
        for ndarray::ArrayBase<S, ndarray::Ix2>
    {
        fn verified_hermitian_inertia(&self, shift: &Decimal) -> Outcome {
            verify(self.dim(), self, shift)
        }
    }

    #[cfg(feature = "nalgebra")]
    impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Entry, R, C>>
        VerifiedHermitianInertia for nalgebra::Matrix<Entry, R, C, S>
    {
        fn verified_hermitian_inertia(&self, shift: &Decimal) -> Outcome {
            verify(self.shape(), self, shift)
        }
    }

    #[cfg(test)]
    mod tests {
        use super::paired;

        #[test]
        fn only_even_real_counts_correspond_to_complex_multiplicities() {
            assert_eq!(paired(0..=0), 0..=0);
            assert_eq!(paired(2..=6), 1..=3);
            assert_eq!(paired(1..=7), 1..=3);
            assert_eq!(paired(3..=5), 2..=2);
        }
    }
}
