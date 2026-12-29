//! Integer-order Hankel functions on the positive real axis.

use crate::{Complex, Context, Decimal, Operand, Rounding};

/// R_mode(−y) = −R_reflected(mode)(y). The two directed tie rules
/// also depend on the sign, including when the result is a signed zero.
const fn reflected(mode: Rounding) -> Rounding {
    match mode {
        Rounding::Ceiling => Rounding::Floor,
        Rounding::Floor => Rounding::Ceiling,
        Rounding::HalfCeiling => Rounding::HalfFloor,
        Rounding::HalfFloor => Rounding::HalfCeiling,
        other => other,
    }
}

impl Context {
    /// Integer-order Hankel function Hₙ⁽¹⁾(x) = Jₙ(x) + i Yₙ(x).
    ///
    /// Each component uses the context's rounding mode. For positive
    /// finite x the limits are x ≥ 10⁻¹⁰⁰⁰ with adjusted exponent at
    /// most 1,572,864, |n| ≤ 64 and 1 through 256 digits, as for [`Self::bessel_y`]. Unresolved rounding or
    /// exceeded limits give two NaNs with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// Both signs of zero use the right-hand limit with division by zero.
    /// Positive infinity gives signed zeros. Negative nonzero arguments
    /// signal invalid operation. NaNs propagate to both components.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// let h = cx.hankel_1(0, &Decimal::ONE);
    /// assert_eq!(h.re.to_string(), "0.7651976866");
    /// assert_eq!(h.im.to_string(), "0.08825696422");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn hankel_1(&mut self, n: i32, x: &impl Operand) -> Complex<Decimal> {
        self.hankel(n, &x.as_decimal(), false)
    }

    /// Integer-order Hankel function Hₙ⁽²⁾(x) = Jₙ(x) − i Yₙ(x).
    ///
    /// Round the signed imaginary component in the requested direction.
    /// Conjugating an already rounded [`Self::hankel_1`] may give a
    /// different result. The domain and limits match [`Self::hankel_1`].
    pub fn hankel_2(&mut self, n: i32, x: &impl Operand) -> Complex<Decimal> {
        self.hankel(n, &x.as_decimal(), true)
    }

    /// Evaluate Y first since it has the stricter limits. At either
    /// zero, J must also use the limit from the positive side.
    fn hankel(&mut self, n: i32, x: &Decimal, second: bool) -> Complex<Decimal> {
        let x = if x.is_zero() { &Decimal::ZERO } else { x };
        let mut imaginary = *self;
        imaginary.clear_status();
        if second {
            imaginary.rounding = reflected(self.rounding);
        }
        let y = imaginary.bessel_y(n, x);
        self.raise(imaginary.status());
        if y.is_nan() {
            return Complex::new(y.clone(), y);
        }
        let j = self.bessel_j(n, x);
        if j.is_nan() {
            return Complex::new(j.clone(), j);
        }
        Complex::new(j, if second { -y } else { y })
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, Rounding, reflected};

    // Exact halfway inputs test the sign-sensitive tie rules separately
    // from the transcendental reference cases.
    #[test]
    fn hankel_signed_ties() -> Result<(), crate::InvalidContext> {
        for mode in [Rounding::HalfFloor, Rounding::HalfCeiling] {
            let mut c = Context::new(2)?.with_rounding(mode);
            for x in [Decimal::new(125, 2), Decimal::new(-125, 2)] {
                assert_eq!(c.round(&-&x), -c.with_rounding(reflected(mode)).round(&x));
            }
        }
        Ok(())
    }
}
