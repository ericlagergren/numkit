//! Shift a positive argument into the range of a short Stirling expansion.
//! Reflection, exact inputs and work limits stay in the Context implementation.
#![expect(
    clippy::indexing_slicing,
    reason = "orders are generated with the table"
)]
use super::{
    Approx, Arg, Real, log10_e, some,
    stirling_table::{ORDER, STIRLING},
};

/// Stirling's remainder on the positive real axis has magnitude no
/// larger than the first omitted term. The generated schedule bounds
/// this by 2^(24-64N) in log Gamma, independently of arithmetic errors.
const fn correction<const N: usize>(z: Real<N>, mut terms: usize) -> Option<Real<N>> {
    let r = z.recip();
    let square = r.times(r);
    terms -= 1;
    let mut c = Real::table(&STIRLING[terms].0, STIRLING[terms].1 as i64);
    while terms > 0 {
        terms -= 1;
        let a = Real::table(&STIRLING[terms].0, STIRLING[terms].1 as i64);
        c = a.minus(square.times(c));
        if c.err >= 1 << 55 {
            return None;
        }
    }
    c = c.times(r);
    if c.e < -28 || c.e > 0 || c.err >= 1 << 55 {
        return None;
    }
    c.err += 1 << (24 - c.e);
    Some(c)
}

impl<const N: usize> Approx<N> {
    /// Keep the rising factorial separate to avoid subtracting two
    /// nearly equal logarithms near Gamma(1) and Gamma(2).
    pub(super) const fn gamma(arg: Arg) -> Option<Self> {
        let mut z = some!(arg.real::<N>());
        if arg.neg || z.e < -90 || z.e > 14 || z.err > 1024 {
            return None;
        }
        let (minimum, terms) = match N {
            2 => ORDER[0],
            3 => ORDER[1],
            5 => ORDER[2],
            _ => return None,
        };
        let mut product = Real::ONE;
        let mut error = 0;
        let mut shift = 0;
        // Stop a full unit beyond the minimum to cover input and addition
        // errors. All binary exponents stay below 15 in the argument.
        while z.e <= 0 || z.m[N - 1] >> (64 - z.e) <= minimum {
            // Propagate the product's relative error in log space. Each
            // multiply has relative error <= 2*err*2^-64N against the
            // computed prefix times the exact factor. Summing log errors
            // and converting back costs at most a factor four more.
            product.err = 0;
            product = product.times(z);
            if product.e > 110 {
                product = product.times(some!(Real::ten(-32)));
                shift += 32;
            }
            error += product.err;
            if error >= 1 << 48 {
                return None;
            }
            z = z.plus(Real::ONE);
        }
        product.err = 8 * error;
        let main = z.minus(Real::ONE.scale(-1)).times(z.ln(0).1).minus(z);
        let log = main.plus(some!(correction(z, terms)));
        let (m, e) = some!(log.times(log10_e()).exp10(false));
        let root = const { Self::pi().scale(1).sqrt() };
        Some(Self::new(false, m.times(root).over(product), e - shift))
    }
}
