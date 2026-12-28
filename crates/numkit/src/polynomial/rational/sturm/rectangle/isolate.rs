//! Breadth-first isolation inside a certified root-free contour.

use alloc::{collections::VecDeque, vec::Vec};

use super::{Complex, ConversionError, Rational, RationalPolynomial, RectangleRootCount, Z};

/// One nonempty open rectangle of a [`RectangleIsolation`]. All four
/// edges, including shared edges and corners, are free of roots.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RootRectangle {
    /// Bottom left corner.
    pub lower: Complex<Rational>,
    /// Top right corner.
    pub upper: Complex<Rational>,
    /// Number of distinct roots in this region.
    pub distinct: usize,
    /// Number of roots including multiplicities.
    pub with_multiplicity: usize,
}

impl RootRectangle {
    /// A single distinct root with both side lengths within the target.
    fn ready(&self, width: &Rational) -> bool {
        self.distinct == 1
            && &self.upper.re - &self.lower.re <= *width
            && &self.upper.im - &self.lower.im <= *width
    }
}

/// Exact coverage of the roots inside a rectangle with root-free edges.
/// Distinct and multiplicity-weighted counts are exact even when the
/// split budget expires before all roots meet the requested width.
#[must_use]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RectangleIsolation {
    /// Pairwise disjoint open rectangles. Each root lies in exactly one.
    pub regions: Vec<RootRectangle>,
    /// Target for both side lengths of each isolating rectangle.
    pub max_width: Rational,
    /// Total candidate lines tried, including those through roots.
    pub attempts: u32,
}

impl RectangleIsolation {
    /// Whether each distinct root lies in its own rectangle with both
    /// side lengths at most [`Self::max_width`].
    pub fn is_complete(&self) -> bool {
        self.regions.iter().all(|r| r.ready(&self.max_width))
    }
}

/// The original polynomial and, only for repeated roots, its radical.
struct Search<'a> {
    /// Used for multiplicity-weighted counts.
    polynomial: &'a RationalPolynomial,
    /// Used for distinct counts when a multiplicity can exceed one.
    radical: Option<RationalPolynomial>,
    /// Upper bound on the number of parallel lines containing roots.
    degree: u32,
}

impl Search<'_> {
    /// Count the roots, or reject an edge through a root. If the weighted
    /// count is zero or one, the distinct count already follows.
    fn region(&self, lower: Z, upper: Z) -> Result<Option<RootRectangle>, ConversionError> {
        let RectangleRootCount::Certified(total) =
            self.polynomial.count_roots_in_rectangle(&lower, &upper)?
        else {
            return Ok(None);
        };
        let mut distinct = total;
        if total > 1
            && let Some(radical) = &self.radical
        {
            let RectangleRootCount::Certified(n) =
                radical.count_roots_in_rectangle(&lower, &upper)?
            else {
                return Ok(None);
            };
            distinct = n;
        }
        Ok(Some(RootRectangle {
            lower,
            upper,
            distinct,
            with_multiplicity: total,
        }))
    }

    /// Split the longest side, preferring the real axis on a tie. A
    /// degree-d polynomial cannot meet d+1 different parallel lines,
    /// so one of the candidate cuts in [1/2, 3/4] must be root-free.
    fn split(
        &self,
        region: &RootRectangle,
        attempts: &mut u32,
        limit: u32,
    ) -> Result<Option<(RootRectangle, RootRectangle)>, ConversionError> {
        let dx = &region.upper.re - &region.lower.re;
        let dy = &region.upper.im - &region.lower.im;
        for i in 0..=self.degree {
            if *attempts == limit {
                break;
            }
            *attempts += 1;
            let t = Rational::new(i128::from(2 * self.degree + i), u128::from(4 * self.degree))?;
            let mut a = region.upper.clone();
            let mut b = region.lower.clone();
            if dx >= dy {
                b.re += &dx * t;
                a.re = b.re.clone();
            } else {
                b.im += &dy * t;
                a.im = b.im.clone();
            }
            let Some(first) = self.region(region.lower.clone(), a)? else {
                continue;
            };
            // The only new edge is shared. The second contour is also
            // root-free, and the counts of the two children must add.
            let second = RootRectangle {
                lower: b,
                upper: region.upper.clone(),
                distinct: region.distinct - first.distinct,
                with_multiplicity: region.with_multiplicity - first.with_multiplicity,
            };
            return Ok(Some((first, second)));
        }
        Ok(None)
    }
}

impl RationalPolynomial {
    /// Cover every complex root in an open rectangle from bottom left to
    /// top right by disjoint open rectangles. Returns `Ok(None)` if a root
    /// lies on the initial contour, including for the zero polynomial.
    /// Otherwise [`RectangleIsolation::regions`] preserves every root with
    /// exact counts, even for a zero budget. [`RectangleIsolation::is_complete`]
    /// requires one distinct root per region and both sides at most `max_width`.
    ///
    /// The global budget counts every attempted line, including rejected
    /// cuts through roots. The initial contour and each attempt need at
    /// most two exact rectangle counts. The search also uses one polynomial
    /// gcd and at most one division to remove multiplicities. Limits apply
    /// to inputs. Intermediate coefficients can need many more bits.
    ///
    /// ```
    /// use numkit::{Complex, Rational as Q, RationalPolynomial as P};
    ///
    /// let p = P::new([Q::ONE, Q::ZERO, Q::ONE]); // ±i
    /// let hi = Complex::new(Q::from_integer(2), Q::from_integer(2));
    /// let report = p.isolate_roots_in_rectangle(&-hi.clone(), &hi, &Q::ONE, 32)?.unwrap();
    /// assert!(report.is_complete());
    /// assert_eq!(report.regions.len(), 2);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`ConversionError::Invalid`] reports non-increasing corners on
    /// either axis or a nonpositive width. [`ConversionError::Range`]
    /// reports degree above 16, more than 128 attempts requested, or
    /// more than 256 bits in a reduced numerator or denominator of a
    /// coefficient, corner coordinate or width.
    pub fn isolate_roots_in_rectangle(
        &self,
        lower: &Complex<Rational>,
        upper: &Complex<Rational>,
        max_width: &Rational,
        max_attempts: u32,
    ) -> Result<Option<RectangleIsolation>, ConversionError> {
        let degree = self.degree().unwrap_or(0);
        if degree > 16 || max_attempts > 128 {
            return Err(ConversionError::Range);
        }
        for x in [&lower.re, &lower.im, &upper.re, &upper.im, max_width]
            .into_iter()
            .chain(self.coefficients())
        {
            x.check_bits(256)?;
        }
        if lower.re >= upper.re || lower.im >= upper.im || *max_width <= Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        let mut report = RectangleIsolation {
            regions: Vec::new(),
            max_width: max_width.clone(),
            attempts: 0,
        };
        if degree == 0 {
            return Ok((!self.is_zero()).then_some(report));
        }
        let gcd = self.gcd(&self.derivative());
        let search = Search {
            polynomial: self,
            radical: if gcd.degree() == Some(0) {
                None
            } else {
                Some(self.checked_div(&gcd)?)
            },
            degree: degree as u32,
        };
        let Some(initial) = search.region(lower.clone(), upper.clone())? else {
            return Ok(None);
        };
        let mut pending = VecDeque::from([initial]);
        while let Some(region) = pending.pop_front() {
            if region.distinct == 0 {
                continue;
            }
            if !region.ready(max_width)
                && let Some((a, b)) = search.split(&region, &mut report.attempts, max_attempts)?
            {
                pending.push_back(a);
                pending.push_back(b);
            } else {
                report.regions.push(region);
            }
        }
        Ok(Some(report))
    }
}
