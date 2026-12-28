//! Extract exact real parts and outward imaginary endpoints from T.
use core::ops::Index;

use numkit::{Complex, Interval, Rounding};

use super::{Context, Decimal, Error, Failure, Pair, Q, RealSchur, exact};
use crate::SchurSpectrum;

type Rectangle = Complex<Interval<Decimal>>;

fn point(x: Decimal) -> Result<Interval<Decimal>, Failure> {
    Interval::singleton(x).map_err(|_| Failure::Limit)
}

fn roots(
    n: usize,
    t: &impl Index<(usize, usize), Output = Decimal>,
    cx: &mut Context,
) -> Result<Vec<Rectangle>, Failure> {
    let mut out = Vec::with_capacity(n);
    let mut i = 0;
    while i < n {
        let j = i + 1;
        if j == n || t[(j, i)].is_zero() {
            out.push(Complex::new(
                point(t[(i, i)].clone())?,
                point(Decimal::ZERO)?,
            ));
            i = j;
            continue;
        }
        let block = Pair {
            a: exact(&t[(i, i)])?,
            b: exact(&t[(i, j)])?,
            c: exact(&t[(j, i)])?,
            d: exact(&t[(j, j)])?,
        };
        // Both quantities terminate: entries are finite decimals and
        // the only extra denominators introduced here are 2 and 4.
        let center = (&block.a + &block.d) / Q::from_integer(2);
        let square = -block.discriminant() / Q::from_integer(4);
        let re = point(center.to_decimal_exact().map_err(|_| Failure::Limit)?)?;
        let radicand = square.to_decimal_exact().map_err(|_| Failure::Limit)?;
        let lo = cx.sqrt_round(&radicand, Rounding::Floor);
        let hi = cx.sqrt_round(&radicand, Rounding::Ceiling);
        let (lower, upper) = (exact(&lo)?, exact(&hi)?);
        if lower <= Q::ZERO || &lower * &lower > square || &upper * &upper < square {
            return Err(Failure::Limit);
        }
        let negative = Interval::new(-&hi, -&lo).map_err(|_| Failure::Limit)?;
        let positive = Interval::new(lo, hi).map_err(|_| Failure::Limit)?;
        out.push(Complex::new(re.clone(), positive));
        out.push(Complex::new(re, negative));
        i += 2;
    }
    Ok(out)
}

// ||A − QTQ⁻¹||_F ≤ ||AQ − QT||_F ||Q⁻¹||₂.
// The Schur check gives ||QᵀQ − I||₂ ≤ n e < 1, hence
// σ_min(Q)² ≥ 1 − n e. The empty matrix has zero error.
pub(crate) fn extract<M: Index<(usize, usize), Output = Decimal>>(
    n: usize,
    schur: RealSchur<M>,
    cx: &mut Context,
) -> Result<SchurSpectrum<M>, Error> {
    let order = Q::from_integer(n as i128);
    let radius = &order * exact(&schur.max_residual)?;
    let gap = Q::ONE - order * exact(&schur.max_orthogonality_error)?;
    if gap <= Q::ZERO {
        return Err(Failure::UnresolvedBasis.into());
    }
    let backward_error_squared_upper = &radius * &radius / gap;
    let mut work = Context::new(cx.precision()).map_err(|_| Failure::Limit)?;
    let result = roots(n, &schur.t, &mut work);
    cx.raise(work.status());
    Ok(SchurSpectrum {
        schur,
        eigenvalues: result?,
        backward_error_squared_upper,
    })
}
