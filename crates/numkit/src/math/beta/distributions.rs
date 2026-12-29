//! Continuous laws reducible to the regularized incomplete beta integral.

use super::{Context, Decimal, Operand, Status};
use crate::{ConversionError, Interval, Rounding, Small};

mod fisher;

/// Directed evaluation of a transformed beta law.
type Bounds = Interval<Decimal>;
/// One precision pass.
type Pass = Result<Bounds, ConversionError>;

/// Lift an exact input into the directed calculation.
fn point(x: &Decimal) -> Pass {
    Bounds::singleton(x.clone())
}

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
        pub fn $beta(&mut self,$x:&impl Operand,a:&impl Operand,b:&impl Operand)->Decimal{
            self.beta_law(Law::Beta,Op::$op,&$x.as_decimal(),&a.as_decimal(),&b.as_decimal())
        }
        #[doc=concat!($doc," for the standard Student t distribution with positive degrees of freedom.")]
        pub fn $t(&mut self,$x:&impl Operand,df:&impl Operand)->Decimal{
            self.beta_law(Law::Student,Op::$op,&$x.as_decimal(),&df.as_decimal(),&Decimal::ONE)
        }
        #[doc=concat!($doc," for the F distribution with positive numerator and denominator degrees of freedom.")]
        pub fn $f(&mut self,$x:&impl Operand,df1:&impl Operand,df2:&impl Operand)->Decimal{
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
/// Transformations and scale factors are enclosed through final rounding.
/// For small even F degrees, exact polynomial comparisons can resolve a
/// grid point or midpoint without waiting for a strict separation.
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
        if !self.refinable() {
            return self.limit();
        }
        if law == Law::Fisher && *d == Decimal::from(2) && d == e {
            return self.fisher_two(op, x);
        }
        // The derivative bounds used by central depend on the degree.
        // Outside their proved range keep the general enclosure.
        if law == Law::Fisher
            && d == e
            && (-12..=5).contains(&d.adjusted())
            && let Some(y) = fisher::central(self, op, x)
        {
            return y;
        }
        if law == Law::Student && *d == Decimal::ONE {
            let (zero, one) = (Decimal::ZERO, Decimal::ONE);
            return match op {
                Op::Cdf => self.cauchy_cdf(x, &zero, &one),
                Op::Sf => self.cauchy_sf(x, &zero, &one),
                Op::Pdf => self.cauchy_pdf(x, &zero, &one),
                Op::Inv => self.cauchy_inv(x, &zero, &one),
                Op::Isf => self.cauchy_isf(x, &zero, &one),
            };
        }
        let mut exact = Self::UNLIMITED;
        let (a, b) = if law == Law::Beta {
            (d.clone(), e.clone())
        } else {
            (exact.mul(d, &HALF), exact.mul(e, &HALF))
        };
        if !a.is_finite() || !b.is_finite() || a.is_zero() || b.is_zero() {
            return self.limit();
        }
        self.project_with_cut(
            !inverse || law != Law::Student,
            matches!(op, Op::Cdf | Op::Sf),
            |out, estimate| {
                if law == Law::Fisher {
                    fisher::resolve(out, op, x, d, e, estimate)
                } else {
                    None
                }
            },
            |c| {
                if inverse {
                    quantile(c, law, x, [&a, &b], [d, e], upper)
                } else if op == Op::Pdf {
                    density(c, law, x, [&a, &b], [d, e])
                } else {
                    probability(c, law, x, [&a, &b], [d, e], upper)
                }
            },
        )
    }

    /// For F(2,2) the beta coordinate is uniform. Keep the one-sided
    /// corrections in x/(1+x) and its inverses through the final division.
    fn fisher_two(&mut self, op: Op, x: &Decimal) -> Decimal {
        let one = Decimal::ONE;
        // For a large gap the leading term is 1, x, 1/x or 1/x².
        // After removing powers of ten the denominator has at most
        // twice the input digits. A distinct p-place boundary is at
        // least one half-grid unit divided by this denominator away.
        // Retain more than that span and preserve the correction side.
        let Some(p) = (x.precision() + self.p + 4)
            .checked_mul(4)
            .filter(|&n| n <= Self::MAX_PRECISION)
        else {
            return self.limit();
        };
        let mut up = Self {
            p,
            rounding: Rounding::Ceiling,
            ..Self::DEFAULT
        };
        let mut down = up.with_rounding(Rounding::Floor);
        match op {
            Op::Inv => self.div(x, &down.sub(&one, x)),
            Op::Isf => self.div(&down.sub(&one, x), x),
            Op::Cdf | Op::Sf | Op::Pdf => {
                // Give the denominator a unit-scale leading term. Its
                // square stays finite even when (1+x)^2 would overflow.
                // Carry the removed scale into the final division.
                let scale = x.adjusted().max(0);
                let scaled_one = Decimal::raw(false, Small(1), -scale);
                let mut scaled_x = x.clone();
                scaled_x.exp -= scale;
                let sum = up.add(&scaled_one, &scaled_x);
                match op {
                    Op::Cdf => self.div(&scaled_x, &sum),
                    Op::Sf => self.div(&scaled_one, &sum),
                    _ => {
                        let square = { Self::UNLIMITED }.mul(&sum, &sum);
                        self.div(&Decimal::raw(false, Small(1), -2 * scale), &square)
                    }
                }
            }
        }
    }
}

/// Positive beta coordinate and its complement from the same exact inputs.
fn coordinates(
    c: &mut Context,
    law: Law,
    x: &Decimal,
    d: &Decimal,
    e: &Decimal,
) -> Result<(Bounds, Bounds), ConversionError> {
    let (u, v) = match law {
        Law::Student => (point(d)?, point(x)?.square_with(c)?),
        Law::Fisher => {
            // Both coordinates share the same denominator. Remove
            // enough scale to leave a carry digit in dx+e.
            let scale = ((d.adjusted() + x.adjusted() + 2).max(e.adjusted() + 1) - c.emax).max(0);
            let mut x = x.clone();
            let mut e = e.clone();
            x.exp -= scale;
            e.exp -= scale;
            (point(d)?.mul_with(&point(&x)?, c)?, point(&e)?)
        }
        Law::Beta => return Ok((point(x)?, point(&Decimal::ONE)?.sub_with(&point(x)?, c)?)),
    };
    let sum = u.add_with(&v, c)?;
    Ok((u.div_with(&sum, c)?, v.div_with(&sum, c)?))
}

/// Use the smaller coordinate to retain the direct tail.
fn probability(
    c: &mut Context,
    law: Law,
    x: &Decimal,
    [a, b]: [&Decimal; 2],
    [d, e]: [&Decimal; 2],
    upper: bool,
) -> Pass {
    let (u, v) = coordinates(c, law, x, d, e)?;
    if law == Law::Fisher
        && let Some((m, n)) = fisher::shapes(a, b)
    {
        return fisher::tail(c, &u, &v, m, n, upper);
    }
    let tail = law == Law::Fisher && upper;
    let (z, a, b, tail) = if u.as_bounds().1 <= v.as_bounds().1 {
        (u, a, b, tail)
    } else {
        (v, b, a, !tail)
    };
    let (l, h) = z.as_bounds();
    let (left, right) = if tail { (h, l) } else { (l, h) };
    let p = Bounds::new(
        c.with_rounding(Rounding::Floor)
            .beta_probability(left, a, b, tail),
        c.with_rounding(Rounding::Ceiling)
            .beta_probability(right, a, b, tail),
    )?;
    if law == Law::Fisher {
        return Ok(p);
    }
    let small = p.mul_with(&point(&HALF)?, c)?;
    if x.is_sign_negative() != upper {
        Ok(small)
    } else {
        point(&Decimal::ONE)?.sub_with(&small, c)
    }
}

/// Enclose the beta root and complementary coordinate before forming odds.
fn quantile(
    c: &mut Context,
    law: Law,
    x: &Decimal,
    [a, b]: [&Decimal; 2],
    [d, e]: [&Decimal; 2],
    upper: bool,
) -> Pass {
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
    let mut root = |a: &Decimal, b: &Decimal, tail| {
        if *a == Decimal::ONE || *b == Decimal::ONE || (a == b && p == HALF) {
            return Bounds::new(
                c.with_rounding(Rounding::Floor)
                    .inverse_beta(&p, a, b, tail),
                c.with_rounding(Rounding::Ceiling)
                    .inverse_beta(&p, a, b, tail),
            );
        }
        c.beta_bracket(&p, a, b, tail, c.p / 2)
    };
    let u = root(a, b, tail)?;
    let v = if u.as_bounds().1 > &HALF {
        root(b, a, !tail)?
    } else {
        point(&Decimal::ONE)?.sub_with(&u, c)?
    };
    if law == Law::Student {
        let magnitude = v.mul_with(&point(d)?, c)?.div_with(&u, c)?.sqrt_with(c)?;
        if (x < &HALF) != upper {
            magnitude.try_neg()
        } else {
            Ok(magnitude)
        }
    } else {
        u.mul_with(&point(e)?, c)?
            .div_with(&v.mul_with(&point(d)?, c)?, c)
    }
}

/// Use B(n,b)^(-1) = b (b+1) ... (b+n-1)/(n-1)! when affordable.
/// This settles exact polynomial densities without taking logarithms.
fn normalization(
    c: &mut Context,
    a: &Decimal,
    b: &Decimal,
) -> Result<(Bounds, Bounds), ConversionError> {
    let (a, b) = if a.is_integer() { (a, b) } else { (b, a) };
    let mut denominator = point(&Decimal::ONE)?;
    if a.is_integer()
        && let Ok(n) = usize::try_from(a)
        && n <= c.p
    {
        let mut numerator = point(b)?;
        for j in 1..n {
            let k = point(&Decimal::from(j))?;
            numerator = numerator.mul_with(&point(b)?.add_with(&k, c)?, c)?;
            denominator = denominator.mul_with(&k, c)?;
        }
        Ok((numerator, denominator))
    } else {
        let value = super::super::probability::beta_normalization(c, a, b)?.exp_with(c)?;
        Ok((value, denominator))
    }
}

/// Powers are monotone in a positive base for each fixed exponent.
fn power(c: &Context, base: &Bounds, exponent: &Decimal) -> Pass {
    if exponent.is_zero() {
        return point(&Decimal::ONE);
    }
    let (l, h) = base.as_bounds();
    let (left, right) = if exponent.neg { (h, l) } else { (l, h) };
    Bounds::new(
        c.with_rounding(Rounding::Floor).pow(left, exponent),
        c.with_rounding(Rounding::Ceiling).pow(right, exponent),
    )
}

/// Keep the Jacobian in the same enclosure as the density.
fn density(
    c: &mut Context,
    law: Law,
    x: &Decimal,
    [a, b]: [&Decimal; 2],
    [d, e]: [&Decimal; 2],
) -> Pass {
    let (mut numerator, mut denominator) = normalization(c, a, b)?;
    let mut exact = Context::UNLIMITED;
    if law == Law::Student
        && let Ok(n) = u64::try_from(a)
        && 2 * i128::from(x.adjusted()).abs().max(20) * (i128::from(n) + 1)
            < i128::from(crate::MAX_EXPONENT)
    {
        // For even degrees the powers of d and d+x² are integral
        // after extracting one square root. Independent roots of
        // d/(d+x²) and d can obscure an exact density.
        let d = point(d)?;
        let sum = d.add_with(&point(x)?.square_with(c)?, c)?;
        numerator = numerator.mul_with(&power(c, &d, a)?, c)?;
        denominator = denominator
            .mul_with(&power(c, &sum, a)?, c)?
            .mul_with(&sum.sqrt_with(c)?, c)?;
        return numerator.div_with(&denominator, c);
    }
    let (u, v) = coordinates(c, law, x, d, e)?;
    match law {
        Law::Beta => {
            for (base, shape) in [(&u, a), (&v, b)] {
                let exponent = exact.sub(shape, &Decimal::ONE);
                if exponent.is_sign_negative() {
                    // Defer the reciprocal so other rational factors
                    // can cancel it before any quotient needs rounding.
                    denominator = denominator.mul_with(&power(c, base, &-exponent)?, c)?;
                } else {
                    numerator = numerator.mul_with(&power(c, base, &exponent)?, c)?;
                }
            }
        }
        Law::Student => {
            let sum = exact.add(a, b);
            numerator = numerator.mul_with(&power(c, &u, &sum)?, c)?;
            denominator = denominator.mul_with(&point(d)?.sqrt_with(c)?, c)?;
        }
        Law::Fisher => {
            if fisher::shapes(a, b).is_some() {
                // Use u/x = (d/e)v before taking powers. This avoids
                // underflow before dividing by a small x and overflow
                // in the denominator for a large x. Keep d and e in
                // separate products so their ratio never rounds alone.
                let left = exact.sub(a, &Decimal::ONE);
                let right = exact.add(b, &Decimal::ONE);
                numerator = numerator
                    .mul_with(&power(c, &u, &left)?, c)?
                    .mul_with(&power(c, &v, &right)?, c)?
                    .mul_with(&point(d)?, c)?;
                denominator = denominator.mul_with(&point(e)?, c)?;
            } else {
                numerator = numerator
                    .mul_with(&power(c, &u, a)?, c)?
                    .mul_with(&power(c, &v, b)?, c)?;
                denominator = denominator.mul_with(&point(x)?, c)?;
            }
        }
    }
    numerator.div_with(&denominator, c)
}
