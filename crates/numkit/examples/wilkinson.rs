//! Prove how many real roots a polynomial has before and after a tiny change.
use std::cmp::Ordering;

use numkit::{Context, Rational, RationalPolynomial};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// A Sturm chain for the distinct roots of a polynomial.
struct Sturm(Vec<RationalPolynomial>);

impl Sturm {
    fn new(p: &RationalPolynomial) -> Result<Self> {
        // Drop repeated factors, which leaves the same set of roots.
        let factors = p.square_free_factorization().ok_or("zero polynomial")?;
        let mut base = RationalPolynomial::new([Rational::ONE]);
        for (factor, _) in &factors.factors {
            base = &base * factor;
        }
        let mut next = base.derivative();
        let mut chain = vec![base];
        // Euclid's algorithm with every remainder negated. Dividing by a
        // positive number keeps the signs and shortens the coefficients.
        while !next.is_zero() {
            let remainder = chain[chain.len() - 1].checked_div_rem(&next)?.1;
            chain.push(next);
            next = -remainder;
            if let Some(lead) = next.coefficients().first().cloned() {
                let size = if lead < Rational::ZERO { -lead } else { lead };
                next = next.checked_div(&RationalPolynomial::new([size]))?;
            }
        }
        Ok(Self(chain))
    }

    /// Count sign changes along the chain, skipping zeros.
    fn variations(&self, sign: impl Fn(&RationalPolynomial) -> Ordering) -> usize {
        let mut signs: Vec<_> = self.0.iter().map(sign).collect();
        signs.retain(|s| s.is_ne());
        signs.windows(2).filter(|s| s[0] != s[1]).count()
    }

    fn at(&self, x: &Rational) -> usize {
        self.variations(|p| p.evaluate(x).cmp(&Rational::ZERO))
    }

    /// The sign at −∞ follows from the leading coefficient and the degree.
    fn start(&self) -> usize {
        self.variations(|p| {
            let sign = p.coefficients().first().cmp(&Some(&Rational::ZERO));
            match p.degree() {
                Some(d) if d % 2 == 1 => sign.reverse(),
                _ => sign,
            }
        })
    }

    /// Exact number of distinct roots less than or equal to x.
    fn count_through(&self, x: &Rational) -> usize {
        self.start() - self.at(x)
    }

    /// Exact number of distinct real roots.
    fn count(&self) -> usize {
        self.start() - self.variations(|p| p.coefficients().first().cmp(&Some(&Rational::ZERO)))
    }

    /// Halve an interval (lo, hi] around the k-th smallest root, from one.
    fn locate(
        &self,
        k: usize,
        mut lo: Rational,
        mut hi: Rational,
        halvings: u32,
    ) -> Result<Rational> {
        if self.count_through(&lo) >= k || self.count_through(&hi) < k {
            return Err("root outside the search range".into());
        }
        let half = Rational::new(1, 2)?;
        for _ in 0..halvings {
            let middle = (&lo + &hi) * &half;
            if self.count_through(&middle) < k {
                lo = middle;
            } else {
                hi = middle;
            }
        }
        Ok(hi)
    }
}

/// (x − 1)(x − 2)⋯(x − 20)
pub(crate) fn wilkinson() -> RationalPolynomial {
    (1..=20).fold(RationalPolynomial::new([Rational::ONE]), |p, root| {
        &p * &RationalPolynomial::new([Rational::ONE, Rational::from_integer(-root)])
    })
}

/// Subtract 2⁻²³ from the coefficient of x¹⁹, which is −210.
pub(crate) fn perturbed() -> Result<RationalPolynomial> {
    let mut coefficients = wilkinson().into_coefficients();
    coefficients[1] -= Rational::new(1, 1 << 23)?;
    Ok(RationalPolynomial::new(coefficients))
}

fn main() -> Result<()> {
    let original = Sturm::new(&wilkinson())?;
    let changed = Sturm::new(&perturbed()?)?;
    println!(
        "Real roots before: {}, after: {}",
        original.count(),
        changed.count()
    );

    let mut cx = Context::new(30)?;
    for k in 1..=changed.count() {
        let root = changed.locate(k, Rational::ZERO, Rational::from_integer(32), 40)?;
        let root = root.to_decimal(&mut cx);
        println!("{}", cx.quantize(&root, 9));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use numkit::{Decimal, Interval, IsolationStop, Polynomial};

    use super::{Context, Rational, RationalPolynomial, Result, Sturm, perturbed, wilkinson};

    #[test]
    fn decimal_isolation_agrees_with_sturm() -> Result<()> {
        let domain = Interval::new(Decimal::ZERO, 21.into())?;
        for (p, count) in [(wilkinson(), 20), (perturbed()?, 10)] {
            let sturm = Sturm::new(&p)?;
            let mut cx = Context::UNLIMITED;
            let c: Vec<_> = p
                .coefficients()
                .iter()
                .map(|a| a.to_decimal(&mut cx))
                .collect();
            let poly = Polynomial::new(&c);
            let cover = poly.isolate_roots(domain.clone(), 64)?;
            assert_eq!(RationalPolynomial::try_from(poly)?, p);
            assert_eq!(cover.stop, IsolationStop::Complete);
            assert!(cover.unresolved.is_empty());
            assert_eq!(cover.simple.len(), count);
            let mut ranks = Vec::new();
            for bracket in cover.simple {
                let (lo, hi) = bracket.as_bounds();
                let lo = lo.to_rational()?;
                let hi = hi.to_rational()?;
                let first =
                    sturm.count_through(&lo) + usize::from(p.evaluate(&lo) != Rational::ZERO);
                assert_eq!(first, sturm.count_through(&hi));
                ranks.push(first);
            }
            ranks.sort_unstable();
            assert_eq!(ranks, (1..=count).collect::<Vec<_>>());
        }
        Ok(())
    }

    #[test]
    fn squared_wilkinson_has_no_simple_roots() -> Result<()> {
        let p = wilkinson();
        let square = &p * &p;
        let mut cx = Context::UNLIMITED;
        let c: Vec<_> = square
            .coefficients()
            .iter()
            .map(|a| a.to_decimal(&mut cx))
            .collect();
        let domain = Interval::new(Decimal::ZERO, 21.into())?;
        let cover = Polynomial::new(&c).isolate_roots(domain, 128)?;
        assert_eq!(cover.stop, IsolationStop::Limit);
        assert_eq!(cover.splits, 128);
        assert!(cover.simple.is_empty());
        assert_eq!(cover.unresolved.len(), 20);
        for k in 1..=20 {
            assert_eq!(
                cover
                    .unresolved
                    .iter()
                    .filter(|x| x.contains(k.into()))
                    .count(),
                1
            );
        }
        Ok(())
    }

    #[test]
    fn every_original_root_is_real() -> Result<()> {
        let sturm = Sturm::new(&wilkinson())?;
        assert_eq!(sturm.count(), 20);
        for k in 0..=21 {
            // Roots on the boundary count.
            let x = Rational::from_integer(k);
            assert_eq!(sturm.count_through(&x), k.min(20) as usize);
        }
        Ok(())
    }

    #[test]
    fn half_the_roots_leave_the_real_line() -> Result<()> {
        let sturm = Sturm::new(&perturbed()?)?;
        assert_eq!(sturm.count(), 10);
        // Independent roots from mpmath at 60 digits.
        let expected = [
            "1.000000000",
            "2.000000000",
            "3.000000000",
            "4.000000000",
            "4.999999928",
            "6.000006944",
            "6.999697234",
            "8.007267603",
            "8.917250249",
            "20.846908101",
        ];
        for (k, root) in expected.iter().enumerate() {
            let found = sturm.locate(k + 1, Rational::ZERO, Rational::from_integer(32), 40)?;
            let mut cx = Context::new(30)?;
            let found = found.to_decimal(&mut cx);
            assert_eq!(cx.quantize(&found, 9), root.parse()?);
        }
        Ok(())
    }

    #[test]
    fn repeated_roots_count_once() -> Result<()> {
        let p = wilkinson();
        assert_eq!(Sturm::new(&(&p * &p))?.count(), 20);
        // x² + 1 has no real roots, and a constant has none at all.
        let p = [1, 0, 1].map(Rational::from_integer);
        assert_eq!(Sturm::new(&RationalPolynomial::new(p))?.count(), 0);
        assert_eq!(
            Sturm::new(&RationalPolynomial::new([Rational::ONE]))?.count(),
            0
        );
        assert!(Sturm::new(&RationalPolynomial::ZERO).is_err());
        Ok(())
    }
}
