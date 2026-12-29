//! Decimal roots, powers, elementary functions and norms.
use crate::{Context, Decimal, Operand, Rounding, Small, coeff::fits};

mod stable;

impl Context {
    /// Square root with explicit directed rounding. The ordinary
    /// GDA square root always uses nearest-even.
    pub fn sqrt_round(&mut self, x: &impl Operand, mode: Rounding) -> Decimal {
        self.sqrt_with(&x.as_decimal(), mode)
    }

    /// Real cube root. An integer guard digit plus the remainder of
    /// the cube distinguish exact ties from values just above them.
    pub fn cbrt(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if let Some(z) = self.nan(&[&x]) {
            return z;
        }
        if x.is_infinite() {
            return x.into_owned();
        }
        let e = x.exp.div_euclid(3);
        if x.is_zero() {
            return self.finish(Decimal::raw(x.neg, Small(0), e), false);
        }
        let mut m = x.coeff.scale(x.exp.rem_euclid(3) as usize);
        let mut e = e;
        let mut tail = false;
        // As for a square root, a boundary has a cube of at most 3p+3 digits.
        if !self.exact
            && let Some((head, cut, lost)) = m.leading(3 * self.p + 8, 3)
        {
            (m, tail) = (head, lost);
            e += (cut / 3) as i64;
        }
        let shift = if self.exact {
            0
        } else {
            (self.p + 1).saturating_sub(m.digits().div_ceil(3))
        };
        // A perfect cube already has the preferred exponent. Test before
        // appending three zeroes per extra root digit. Never certify a truncated radicand as exact.
        if shift != 0 && !tail {
            if let Small(v) = m {
                let root = num_integer::Roots::cbrt(&v);
                if root.pow(3) == v {
                    return self.finish(Decimal::raw(x.neg, Small(root), e), false);
                }
            } else if shift >= m.digits().div_ceil(3) {
                // Only pay for an extra large root when padding would
                // at least double the size of the radicand.
                let n = m.big();
                let root = n.cbrt();
                if root.pow(3) == n {
                    return self.finish(Decimal::raw(x.neg, root.into(), e), false);
                }
            }
        }
        if !fits(3 * shift as u64) {
            return self.limit();
        }
        m = m.scale(shift * 3);
        let n = m.big();
        let q = n.cbrt();
        let sticky = tail || q.pow(3) != n;
        if self.exact && sticky {
            return self.invalid();
        }
        let mut z = Decimal::raw(x.neg, q.into(), e - shift as i64);
        if !sticky {
            z.exp += z.coeff.strip(shift) as i64;
        }
        self.finish(z, sticky)
    }

    /// Exponentiation with an exact signed integer exponent.
    pub fn powi(&mut self, x: &impl Operand, n: i32) -> Decimal {
        self.pow(x, &Decimal::from(n))
    }

    /// Two raised to a decimal exponent.
    pub fn exp2(&mut self, x: &impl Operand) -> Decimal {
        self.pow(&Decimal::from(2), x)
    }

    /// Logarithm to base two.
    pub fn log2(&mut self, x: &impl Operand) -> Decimal {
        self.log_base_certified(&x.as_decimal(), &Decimal::from(2))
    }

    /// Natural exponential minus one, preserving signed zero.
    pub fn exp_m1(&mut self, x: &impl Operand) -> Decimal {
        self.exp_m1_certified(&x.as_decimal())
    }

    /// Natural logarithm of one plus x, including tiny arguments.
    pub fn ln_1p(&mut self, x: &impl Operand) -> Decimal {
        self.ln_1p_certified(&x.as_decimal())
    }

    /// Hyperbolic sine.
    pub fn sinh(&mut self, x: &impl Operand) -> Decimal {
        self.sinh_certified(&x.as_decimal())
    }

    /// Hyperbolic cosine.
    pub fn cosh(&mut self, x: &impl Operand) -> Decimal {
        self.cosh_certified(&x.as_decimal())
    }

    /// Hyperbolic tangent. Evaluate with a nonpositive exponential
    /// argument to avoid dividing two overflowing exponentials.
    pub fn tanh(&mut self, x: &impl Operand) -> Decimal {
        self.tanh_certified(&x.as_decimal())
    }

    /// Inverse hyperbolic sine.
    /// See [`Self::asinh_certified`] for a directed rounding check.
    pub fn asinh(&mut self, x: &impl Operand) -> Decimal {
        self.asinh_certified(&x.as_decimal())
    }

    /// Inverse hyperbolic cosine, defined for x >= 1.
    /// See [`Self::acosh_certified`] for a directed rounding check.
    pub fn acosh(&mut self, x: &impl Operand) -> Decimal {
        self.acosh_certified(&x.as_decimal())
    }

    /// Inverse hyperbolic tangent, with poles at ±1.
    /// See [`Self::atanh_certified`] for a directed rounding check.
    pub fn atanh(&mut self, x: &impl Operand) -> Decimal {
        self.atanh_certified(&x.as_decimal())
    }

    /// Sine of pi times x with exact reduction of half-turns.
    pub fn sin_pi(&mut self, x: &impl Operand) -> Decimal {
        self.sin_pi_certified(&x.as_decimal())
    }

    /// Cosine of pi times x with exact reduction of half-turns.
    pub fn cos_pi(&mut self, x: &impl Operand) -> Decimal {
        self.cos_pi_certified(&x.as_decimal())
    }

    /// Logarithm with finite positive base other than one. Use the
    /// context's rounding mode for every base, including ten. The GDA
    /// operation [`Self::log10`] separately specifies nearest-even.
    pub fn log_base(&mut self, x: &impl Operand, base: &impl Operand) -> Decimal {
        self.log_base_certified(&x.as_decimal(), &base.as_decimal())
    }

    /// Three-dimensional norm, rounded once in the direction of
    /// [`Context::rounding`]. Square the unsigned coefficients exactly,
    /// bounding the alignment for very distant terms by a guard window.
    pub fn hypot3(&mut self, x: &impl Operand, y: &impl Operand, z: &impl Operand) -> Decimal {
        let (a, b, c) = (x.as_decimal(), y.as_decimal(), z.as_decimal());
        let args = [a.as_ref(), b.as_ref(), c.as_ref()];
        if args.iter().any(|x| x.is_signaling()) {
            return self.nan(&args).unwrap_or(Decimal::NAN);
        }
        if args.iter().any(|x| x.is_infinite()) {
            return Decimal::INFINITY;
        }
        if let Some(n) = self.nan(&args) {
            return n;
        }
        let Some(high) = args
            .iter()
            .filter(|x| !x.is_zero())
            .map(|x| x.adjusted())
            .max()
        else {
            return Decimal::ZERO;
        };
        let mut e = high;
        let mut width = self.p;
        for x in args {
            if !x.is_zero() {
                e = e.min(x.exp);
                width = width.saturating_add(x.precision());
            }
        }
        if self.exact {
            if !fits(2 * high.abs_diff(e)) {
                return self.limit();
            }
        } else {
            e = e.max(high - 2 * width as i64 - 8);
        }
        let mut sum = Small(0);
        for x in args {
            if x.is_zero() {
                continue;
            }
            let square = x.coeff.square();
            let shift = 2 * (x.exp - e);
            let term = if shift >= 0 {
                square.scale(shift as usize)
            } else {
                let (q, lost, _) = square.discard(-shift, false);
                if lost { q.add(&Small(1)) } else { q }
            };
            sum = sum.add(&term);
        }
        self.sqrt_round(&Decimal::raw(false, sum, 2 * e), self.rounding)
    }

    /// Encode the direction of a correction smaller than the last
    /// input digit and all guard digits. Preserve directed rounding.
    pub(super) fn near(&mut self, x: &Decimal, negative: bool) -> Decimal {
        let e = x.exp.min(x.adjusted() - self.p as i64) - 5;
        self.add(x, &Decimal::raw(negative, Small(1), e))
    }
}
