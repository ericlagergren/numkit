//! Complex L-values for characters whose order divides four.

use alloc::vec::Vec;

use crate::{Complex, Context, Decimal, cancel};

/// Check the alphabet before multiplication, including for extreme
/// i8 values. The caller has already bounded the table length.
fn valid(chi: &[Complex<i8>]) -> bool {
    let q = chi.len();
    for (a, z) in chi.iter().enumerate() {
        let unit = cancel::word(a as u64, q as u64) == 1;
        match (z.re, z.im) {
            (0, 0) if !unit => {}
            (1 | -1, 0) | (0, 1 | -1) if unit => {}
            _ => return false,
        }
    }
    for (a, u) in chi.iter().enumerate() {
        for (b, v) in chi.iter().enumerate() {
            let product = Complex::new(u.re * v.re - u.im * v.im, u.re * v.im + u.im * v.re);
            if chi.get(a * b % q) != Some(&product) {
                return false;
            }
        }
    }
    q != 0
}

/// As for the Hankel functions, propagate a failed coordinate to both.
fn failed(nan: Decimal) -> Complex<Decimal> {
    Complex::new(nan.clone(), nan)
}

impl Context {
    /// Evaluate an integer-order Dirichlet L-value for a character
    /// with values 0, ±1 and ±i. Supply χ(0), …, χ(q−1) for 1 ≤ q ≤ 32.
    /// Real tables use [`Self::dirichlet_l_integer`] with imaginary
    /// part +0, including the principal pole (+∞, +0) at one.
    ///
    /// Orders −32 through 0 round exact rational components. Positive
    /// orders through 64 require finite precision and room for Hurwitz
    /// refinement except at the principal pole.
    /// Components round separately in the requested mode. Exact zeros
    /// are positive and underflow retains the component sign.
    ///
    /// Invalid tables signal [`crate::Status::INVALID_OPERATION`].
    /// Exceeding a limit or failing to resolve rounding signals
    /// [`crate::Status::INSUFFICIENT_STORAGE`]. Either failure gives two
    /// quiet NaNs, as does a repeating result in an exact context.
    ///
    /// ```
    /// use numkit::{Complex, Context, Decimal};
    /// let z = Complex::new;
    /// let chi = [z(0, 0), z(1, 0), z(0, 1), z(0, -1), z(-1, 0)];
    /// let mut cx = Context::UNLIMITED;
    /// let y = cx.dirichlet_l_quartic_integer(0, &chi);
    /// assert_eq!(y, Complex::new(Decimal::new(6, 1), Decimal::new(2, 1)));
    /// ```
    pub fn dirichlet_l_quartic_integer(
        &mut self,
        order: i32,
        chi: &[Complex<i8>],
    ) -> Complex<Decimal> {
        if chi.len() > 32 {
            return failed(self.limit());
        }
        let real: Vec<_> = chi.iter().map(|z| z.re).collect();
        if chi.iter().all(|z| z.im == 0) {
            let x = self.dirichlet_l_integer(order, &real);
            return if x.is_nan() {
                failed(x)
            } else {
                Complex::new(x, Decimal::ZERO)
            };
        }
        if !valid(chi) {
            return failed(self.invalid());
        }
        if !(-32..=64).contains(&order) {
            return failed(self.limit());
        }
        // Multiplication by a unit with value ±i permutes the units,
        // so both coordinate sums vanish. Each has nonempty support.
        let x = self.dirichlet_component(order, &real);
        if x.is_nan() {
            return failed(x);
        }
        let imaginary: Vec<_> = chi.iter().map(|z| z.im).collect();
        let y = self.dirichlet_component(order, &imaginary);
        if y.is_nan() {
            return failed(y);
        }
        Complex::new(x, y)
    }
}
