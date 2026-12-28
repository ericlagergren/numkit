//! Continuous laws reducible to the regularized incomplete beta integral.

use super::{Context, Decimal, DecimalOperand, Status, normalization};

mod fisher;

/// Half, including the symmetry point of Student's t.
const HALF: Decimal = Decimal::new(5, 1);

/// Choice of support, parameter transformation and density.
#[derive(Clone, Copy, PartialEq)]
enum Law {
    /// Shape parameters a and b.
    Beta,
    /// Standard Student's t with ν degrees of freedom.
    Student,
    /// Fisher's F with numerator and denominator degrees of freedom.
    Fisher,
}

/// Tail selection is kept separate from the sign of the variate.
#[derive(Clone, Copy, PartialEq)]
enum Op {
    /// Probability density.
    Pdf,
    /// Cumulative probability.
    Cdf,
    /// Survival probability.
    Sf,
    /// Lower quantile.
    Inv,
    /// Upper quantile.
    Isf,
}

/// Keep identical argument order for densities, tails and quantiles.
macro_rules! methods{
    ($beta:ident,$t:ident,$f:ident,$x:ident,$op:ident,$doc:literal)=>{
        #[doc=concat!($doc," for the beta distribution with positive shapes a and b.")]
        pub fn $beta(&mut self,$x:&impl DecimalOperand,a:&impl DecimalOperand,b:&impl DecimalOperand)->Decimal{
            self.beta_law(Law::Beta,Op::$op,&$x.as_decimal(),&a.as_decimal(),&b.as_decimal())
        }
        #[doc=concat!($doc," for the standard Student t distribution with positive degrees of freedom.")]
        pub fn $t(&mut self,$x:&impl DecimalOperand,df:&impl DecimalOperand)->Decimal{
            self.beta_law(Law::Student,Op::$op,&$x.as_decimal(),&df.as_decimal(),&Decimal::ONE)
        }
        #[doc=concat!($doc," for the F distribution with positive numerator and denominator degrees of freedom.")]
        pub fn $f(&mut self,$x:&impl DecimalOperand,df1:&impl DecimalOperand,df2:&impl DecimalOperand)->Decimal{
            self.beta_law(Law::Fisher,Op::$op,&$x.as_decimal(),&df1.as_decimal(),&df2.as_decimal())
        }
    }
}

/// The beta, Student t and Fisher F distributions use direct lower and upper
/// beta tails. Parameters must be positive and finite. The beta law has
/// support from zero to one, t covers the real line and F is nonnegative.
/// Densities at finite endpoints use one-sided limits. Infinite densities
/// and infinite quantiles signal [`Status::DIVISION_BY_ZERO`].
///
/// Beta probabilities and quantiles inherit the limits of
/// [`Self::regularized_beta`] and [`Self::regularized_beta_inv`].
/// Other nontrivial results use guarded approximations up to 96 digits.
/// When both F degrees are even integers summing to at most 130,
/// estimates close to a rounding boundary receive exact polynomial
/// comparisons. An exact match rounds directly in the caller's context.
/// A parameter or work limit signals [`Status::INSUFFICIENT_STORAGE`].
///
/// ```
/// use numkit::{Context,Decimal};
/// let mut cx=Context::new(18)?;
/// let a=Decimal::from(2);
/// let x=Decimal::new(5,1);
/// assert_eq!(cx.student_t_cdf(&Decimal::ZERO,&a),x);
/// assert_eq!(cx.beta_inv(&x,&a,&a),x);
/// assert_eq!(cx.f_sf(&Decimal::ONE,&a,&a),x);
/// # Ok::<(),numkit::InvalidContext>(())
/// ```
impl Context {
    methods!(
        beta_pdf,
        student_t_pdf,
        f_pdf,
        x,
        Pdf,
        "Probability density"
    );
    methods!(
        beta_cdf,
        student_t_cdf,
        f_cdf,
        x,
        Cdf,
        "Lower cumulative probability"
    );
    methods!(beta_sf, student_t_sf, f_sf, x, Sf, "Survival probability");
    methods!(
        beta_inv,
        student_t_inv,
        f_inv,
        p,
        Inv,
        "Lower-tail quantile"
    );
    methods!(
        beta_isf,
        student_t_isf,
        f_isf,
        q,
        Isf,
        "Inverse survival probability"
    );

    /// Validate before clipping the support. Avoid logarithms at endpoints.
    fn beta_law(&mut self, law: Law, op: Op, x: &Decimal, d: &Decimal, e: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, d, e]) {
            return n;
        }
        if [d, e]
            .iter()
            .any(|v| !v.is_finite() || **v <= Decimal::ZERO)
        {
            return self.invalid();
        }
        let inverse = matches!(op, Op::Inv | Op::Isf);
        let upper = matches!(op, Op::Sf | Op::Isf);
        if inverse {
            if x < &Decimal::ZERO || x > &Decimal::ONE {
                return self.invalid();
            }
            if law == Law::Beta {
                return self.inverse_beta(x, d, e, upper);
            }
            if x.is_zero() || x == &Decimal::ONE {
                let positive = x.is_zero() == upper;
                if law == Law::Fisher && !positive {
                    return self.round(&Decimal::ZERO);
                }
                self.raise(Status::DIVISION_BY_ZERO);
                return if positive {
                    Decimal::INFINITY
                } else {
                    -Decimal::INFINITY
                };
            }
            if x == &HALF {
                if law == Law::Student {
                    return self.round(&Decimal::ZERO);
                }
                if d == e {
                    return self.round(&Decimal::ONE);
                }
            }
        } else {
            let lower = law != Law::Student && x <= &Decimal::ZERO;
            let right = law == Law::Beta && x >= &Decimal::ONE;
            if x.is_infinite() || lower || right {
                if op == Op::Pdf {
                    if law != Law::Student
                        && (x.is_zero() || (law == Law::Beta && x == &Decimal::ONE))
                    {
                        let (shape, limit) = if law == Law::Fisher {
                            (d, Decimal::from(2))
                        } else if x.is_zero() {
                            (d, Decimal::ONE)
                        } else {
                            (e, Decimal::ONE)
                        };
                        if shape < &limit {
                            self.raise(Status::DIVISION_BY_ZERO);
                            return Decimal::INFINITY;
                        }
                        if shape == &limit {
                            if law == Law::Fisher {
                                return self.round(&Decimal::ONE);
                            }
                            return self.round(if x.is_zero() { e } else { d });
                        }
                    }
                    return self.round(&Decimal::ZERO);
                }
                let at_left = lower || x.is_sign_negative();
                return self.round(&if at_left == upper {
                    Decimal::ONE
                } else {
                    Decimal::ZERO
                });
            }
            if law == Law::Beta && op != Op::Pdf {
                return self.beta_probability(x, d, e, upper);
            }
            if op != Op::Pdf
                && ((law == Law::Student && x.is_zero())
                    || (law == Law::Fisher && x == &Decimal::ONE && d == e))
            {
                return self.round(&HALF);
            }
            if law == Law::Beta && *d == Decimal::ONE && *e == Decimal::ONE {
                return self.round(&Decimal::ONE);
            }
        }
        if self.exact
            || self.p > 96
            || [d, e]
                .iter()
                .any(|v| !(-12..=5).contains(&v.adjusted()) || v.precision() > 128)
            || x.precision() > 256
            || (!x.is_zero() && x.adjusted().unsigned_abs() > 400_000)
        {
            return self.limit();
        }
        if law == Law::Fisher && *d == Decimal::from(2) && d == e {
            return self.fisher_two(op, x);
        }
        if law == Law::Fisher
            && d == e
            && let Some(y) = fisher::central(self, op, x)
        {
            return y;
        }
        let mut work = Self {
            p: self.p + 32,
            ..Self::DEFAULT
        };
        let mut exact = Self::UNLIMITED;
        let (a, b) = if law == Law::Beta {
            (d.clone(), e.clone())
        } else {
            (exact.mul(d, &HALF), exact.mul(e, &HALF))
        };
        let value = if inverse {
            quantile(&mut work, law, x, [&a, &b], [d, e], upper)
        } else if op == Op::Pdf {
            density(&mut work, law, x, &a, &b, d, e)
        } else {
            probability(&mut work, law, x, [&a, &b], [d, e], upper)
        };
        if !value.is_finite()
            || work
                .status()
                .intersects(Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE)
        {
            return self.limit();
        }
        if law == Law::Fisher
            && let Some(y) = fisher::resolve(self, op, x, d, e, &value)
        {
            return y;
        }
        if matches!(op, Op::Cdf | Op::Sf) {
            if value == Decimal::ONE {
                return self.near(&Decimal::ONE, true);
            }
            if value == HALF && law == Law::Student {
                return self.near(&HALF, x.is_sign_negative() != upper);
            }
        }
        if value.is_zero() {
            return self.limit();
        }
        self.approximate(value, false)
    }

    /// For F(2,2) the beta coordinate is uniform. Keep the one-sided
    /// corrections in x/(1+x) and its inverses through the final division.
    fn fisher_two(&mut self, op: Op, x: &Decimal) -> Decimal {
        let one = Decimal::ONE;
        // An adjusted exponent of magnitude ≤1024 needs ≤1281 digits for
        // 1±x and 2562 for its square. For larger gaps, round the sum
        // away from its leading term so a tiny correction cannot vanish.
        // The leading terms are 1, x, 1/x or 1/x². With at most 256
        // input digits their reduced denominators (apart from powers of
        // ten) have at most 512 digits. A correction below 10^-1023
        // relative cannot cross any distinct 96-digit grid point or tie.
        let mut up = Self {
            p: 1282,
            rounding: crate::Rounding::Ceiling,
            ..Self::DEFAULT
        };
        let mut down = up.with_rounding(crate::Rounding::Floor);
        match op {
            Op::Inv => self.div(x, &down.sub(&one, x)),
            Op::Isf => self.div(&down.sub(&one, x), x),
            Op::Cdf => self.div(x, &up.add(&one, x)),
            Op::Sf => self.div(&one, &up.add(&one, x)),
            Op::Pdf => {
                let sum = up.add(&one, x);
                let square = { Self::UNLIMITED }.mul(&sum, &sum);
                self.div(&one, &square)
            }
        }
    }
}

/// The beta argument and its complement as unnormalized positive weights.
fn weights(w: &mut Context, law: Law, x: &Decimal, d: &Decimal, e: &Decimal) -> (Decimal, Decimal) {
    match law {
        Law::Student => (d.clone(), w.mul(x, x)),
        Law::Fisher => (w.mul(d, x), e.clone()),
        Law::Beta => (x.clone(), w.sub(&Decimal::ONE, x)),
    }
}

/// Evaluate only the smaller argument. Symmetry then chooses the direct
/// beta tail, avoiding a subtraction of a rounded probability from one.
fn probability(
    w: &mut Context,
    law: Law,
    x: &Decimal,
    [a, b]: [&Decimal; 2],
    [d, e]: [&Decimal; 2],
    upper: bool,
) -> Decimal {
    let (u, v) = weights(w, law, x, d, e);
    let sum = w.add(&u, &v);
    let tail = law == Law::Fisher && upper;
    let p = if u <= v {
        let z = w.div(&u, &sum);
        w.beta_probability(&z, a, b, tail)
    } else {
        let z = w.div(&v, &sum);
        w.beta_probability(&z, b, a, !tail)
    };
    if law == Law::Fisher {
        return p;
    }
    let small = w.mul(&p, &HALF);
    if x.is_sign_negative() != upper {
        small
    } else {
        w.sub(&Decimal::ONE, &small)
    }
}

/// Invert in the original probability tail. If the beta root is closer
/// to one, solve again for its complementary coordinate before forming
/// the odds. Both approaches keep the small coordinate significant.
fn quantile(
    w: &mut Context,
    law: Law,
    x: &Decimal,
    [a, b]: [&Decimal; 2],
    [d, e]: [&Decimal; 2],
    upper: bool,
) -> Decimal {
    let mut exact = Context::UNLIMITED;
    let (p, tail) = if law == Law::Student {
        let small = if x > &HALF {
            exact.sub(&Decimal::ONE, x)
        } else {
            x.clone()
        };
        (exact.add(&small, &small), false)
    } else {
        (x.clone(), upper)
    };
    let u = w.inverse_beta(&p, a, b, tail);
    if !u.is_finite() {
        return Decimal::NAN;
    }
    let v = if u > HALF {
        w.inverse_beta(&p, b, a, !tail)
    } else {
        w.sub(&Decimal::ONE, &u)
    };
    if !v.is_finite() || u.is_zero() || v.is_zero() {
        return Decimal::NAN;
    }
    if law == Law::Student {
        let num = w.mul(&v, d);
        let square = w.div(&num, &u);
        let magnitude = w.sqrt(&square);
        if (x < &HALF) != upper {
            -magnitude
        } else {
            magnitude
        }
    } else {
        let num = w.mul(&u, e);
        let den = w.mul(&v, d);
        w.div(&num, &den)
    }
}

/// Log densities share log(1/B(a,b)) and use the original variate
/// to compute the log of a small beta coordinate.
fn density(
    w: &mut Context,
    law: Law,
    x: &Decimal,
    a: &Decimal,
    b: &Decimal,
    d: &Decimal,
    e: &Decimal,
) -> Decimal {
    let sum = w.add(a, b);
    let norm = normalization(w, &sum, a, b);
    let log = match law {
        Law::Beta => {
            let l = w.ln(x);
            let r = w.ln_1p(&-x);
            let left = w.sub(a, &Decimal::ONE);
            let right = w.sub(b, &Decimal::ONE);
            let t = w.fma(&left, &l, &norm);
            w.fma(&right, &r, &t)
        }
        Law::Student => {
            let l = w.ln(d);
            let base = w.fma(&-HALF, &l, &norm);
            let square = w.mul(x, x);
            let ratio = w.div(&square, d);
            let t = w.ln_1p(&ratio);
            w.fma(&-sum, &t, &base)
        }
        Law::Fisher => {
            let (u, v) = weights(w, law, x, d, e);
            let total = w.add(&u, &v);
            let l = w.div(&u, &total);
            let r = w.div(&v, &total);
            let ln_l = w.ln(&l);
            let ln_r = w.ln(&r);
            let ln_x = w.ln(x);
            let base = w.sub(&norm, &ln_x);
            let t = w.fma(a, &ln_l, &base);
            w.fma(b, &ln_r, &t)
        }
    };
    w.exp(&log)
}
