//! Exact Gershgorin certificates from distinct complex root estimates.

use alloc::{vec, vec::Vec};

use num_integer::Integer;

use super::Report;
use crate::{BigUint, Complex, ConversionError, Decimal, Polynomial, Rational, RationalPolynomial};

/// Points, polynomial values and corrections in the exact computation.
type Z = Complex<Rational>;

/// One closed disk in a [`RootCover`]. Only the union of a connected
/// component has a certified count. An individual disk can be empty of roots.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RootDisk {
    /// The estimate minus its exact simultaneous Durand–Kerner correction.
    center: Z,
    /// Squared modulus of that correction times the squared off-diagonal count.
    radius_sqr: Rational,
}

impl RootDisk {
    /// Exact center, in the original coordinates of the polynomial.
    pub const fn center(&self) -> &Complex<Rational> {
        &self.center
    }

    /// Exact squared radius. A zero radius denotes a singleton.
    pub const fn radius_sqr(&self) -> &Rational {
        &self.radius_sqr
    }

    /// Whether the given point belongs to this disk, including its boundary.
    pub fn contains(&self, point: &Complex<Rational>) -> bool {
        (&self.center - point).norm_sqr() <= self.radius_sqr
    }

    /// Compare the center distance with r + s, squaring only after
    /// checking the sign of the difference d² − r² − s².
    fn intersects(&self, other: &Self) -> bool {
        let gap = (&self.center - &other.center).norm_sqr() - &self.radius_sqr - &other.radius_sqr;
        gap <= Rational::ZERO
            || &gap * &gap <= Rational::from_integer(4) * &self.radius_sqr * &other.radius_sqr
    }
}

/// A complete cover of the complex roots of a real polynomial with one
/// disk per estimate. Each connected component of k disks contains
/// exactly k roots, counting multiplicities. Touching disks belong to
/// the same component. A single-disk component isolates a simple root.
#[must_use]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RootCover {
    /// Disks in estimate order.
    disks: Vec<RootDisk>,
    /// Disk indices grouped by connected component.
    components: Vec<Vec<usize>>,
}

impl RootCover {
    /// One disk for each input estimate, in the same order.
    pub const fn disks(&self) -> &[RootDisk] {
        self.disks.as_slice()
    }

    /// Sorted zero-based disk indices within each component. The groups
    /// are ordered by first index. A nonzero constant has no groups.
    pub const fn components(&self) -> &[Vec<usize>] {
        self.components.as_slice()
    }
}

/// Traverse the intersection graph without materializing its edges.
/// Remove each vertex when discovered and visit the smallest unused
/// index first at each restart.
fn components(disks: &[RootDisk]) -> Vec<Vec<usize>> {
    let mut unused: Vec<_> = disks.iter().enumerate().rev().collect();
    let mut groups = Vec::new();
    while let Some(seed) = unused.pop() {
        let mut pending = vec![seed];
        let mut group = Vec::new();
        while let Some((i, disk)) = pending.pop() {
            group.push(i);
            pending.extend(unused.extract_if(.., |(_, other)| disk.intersects(other)));
        }
        group.sort_unstable();
        groups.push(group);
    }
    groups
}

/// Check the size before converting decimal inputs or constructing disks.
fn validate(degree: Option<usize>, count: usize) -> Result<(), ConversionError> {
    let degree = degree.ok_or(ConversionError::Invalid)?;
    if degree > 16 {
        return Err(ConversionError::Range);
    }
    if count != degree {
        return Err(ConversionError::Invalid);
    }
    Ok(())
}

/// Row i of diag(z) − w 1ᵀ has diagonal zᵢ − wᵢ and n−1 entries −wᵢ.
/// The interpolation identity P(x)/a₀ = ∏(x−zⱼ) + ∑ wᵢ ∏_{j≠i}(x−zⱼ)
/// identifies the matrix's characteristic polynomial by the determinant
/// lemma. The Gershgorin component theorem now gives the cluster counts.
fn row_disk(
    lead: &Rational,
    rest: &[Rational],
    estimates: &[Z],
    i: usize,
    z: &Z,
) -> Result<RootDisk, ConversionError> {
    let mut denominator = Z::new(lead.clone(), Rational::ZERO);
    for (j, other) in estimates.iter().enumerate() {
        if j != i {
            if z == other {
                return Err(ConversionError::Invalid);
            }
            denominator *= z - other;
        }
    }
    let mut value = Z::new(lead.clone(), Rational::ZERO);
    for a in rest {
        value *= z;
        value.re += a;
    }
    let correction = value.checked_div(&denominator)?;
    let others = (estimates.len() - 1) as i128;
    Ok(RootDisk {
        center: z - &correction,
        radius_sqr: Rational::from_integer(others * others) * correction.norm_sqr(),
    })
}

impl RationalPolynomial {
    /// Certify root clusters from one distinct estimate per degree, in any
    /// order. The estimates need not be close to actual roots. For poor
    /// estimates the certificate may give one large connected component.
    /// A nonzero constant with no estimates gives an empty cover.
    ///
    /// For each estimate zᵢ, compute wᵢ = P(zᵢ)/(a₀ ∏_{j≠i}(zᵢ − zⱼ))
    /// exactly, where a₀ is the leading coefficient. The disk has center
    /// zᵢ − wᵢ and radius (n − 1)|wᵢ| for degree n. Each connected group
    /// contains as many roots as disks, including multiplicities. Uses
    /// quadratic rational work and linear storage in the number of estimates.
    /// Intermediate numbers can need substantially more bits than the inputs.
    ///
    /// ```
    /// use numkit::{Complex, Rational as Q, RationalPolynomial as P};
    ///
    /// let p = P::new([Q::ONE, Q::ZERO, Q::from_integer(-2)]);
    /// let z = Complex::new(Q::new(3, 2)?, Q::ZERO);
    /// let cover = p.certify_root_estimates(&[-&z, z])?;
    /// assert_eq!(cover.components(), &[vec![0], vec![1]]);
    /// assert_eq!(cover.disks()[1].center().re, Q::new(17, 12)?);
    /// assert_eq!(*cover.disks()[1].radius_sqr(), Q::new(1, 144)?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`ConversionError::Invalid`] reports the zero polynomial, repeated
    /// estimates or a count different from the degree. [`ConversionError::Range`]
    /// reports degree above 16 or more than 1,024 bits in a reduced numerator
    /// or denominator of any coefficient or coordinate. The least common
    /// denominator across all coefficients and coordinates must separately
    /// fit in 1,024 bits.
    pub fn certify_root_estimates(
        &self,
        estimates: &[Complex<Rational>],
    ) -> Result<RootCover, ConversionError> {
        validate(self.degree(), estimates.len())?;
        let mut common = BigUint::ONE;
        for x in self
            .coefficients()
            .iter()
            .chain(estimates.iter().flat_map(|z| [&z.re, &z.im]))
        {
            x.check_bits(1024)?;
            common = common.lcm(&x.denominator());
            if common.bits() > 1024 {
                return Err(ConversionError::Range);
            }
        }
        let (lead, rest) = self
            .coefficients()
            .split_first()
            .ok_or(ConversionError::Invalid)?;
        let disks = estimates
            .iter()
            .enumerate()
            .map(|(i, z)| row_disk(lead, rest, estimates, i, z))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(RootCover {
            components: components(&disks),
            disks,
        })
    }
}

/// Preflight the decimal expansion before constructing a rational.
/// All denominators then divide 10³⁰⁸, which fits in 1,024 bits.
fn exact(x: &Decimal) -> Result<Rational, ConversionError> {
    if !x.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if !x.is_zero() && (x.precision() > 308 || x.adjusted() >= 308 || x.exponent() < -308) {
        return Err(ConversionError::Range);
    }
    x.to_rational()
}

impl Report {
    /// Certify all complex roots of the supplied polynomial using only
    /// [`Self::roots`] as estimates. Pass the original coefficients to
    /// certify a solve. This proof applies to the **supplied** polynomial
    /// even if it differs from the one used for iteration. It recomputes
    /// the corrections exactly, independent of the reported residuals,
    /// method and stopping reason, even after zero sweeps.
    ///
    /// ```
    /// use numkit::{Decimal as D, Polynomial, complex_roots::Method};
    ///
    /// let c = [D::ONE, D::ZERO, D::ONE];
    /// let p = Polynomial::new(&c);
    /// let result = p.complex_roots(Method::AberthEhrlich, 32, &D::new(1, 20), 20, None)?;
    /// let cover = result.certify(&p)?;
    /// assert_eq!(cover.components().len(), 2);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for a nonfinite coefficient or
    /// estimate coordinate and [`ConversionError::Invalid`] for a zero polynomial,
    /// a missing or extra estimate or coincident estimates. [`ConversionError::Range`]
    /// reports degree above 16 or a nonzero input with more than 308 coefficient
    /// digits, exponent below −308 or adjusted exponent above 307. All zeros
    /// are accepted regardless of sign or exponent. Leading zeros are ignored.
    pub fn certify(
        &self,
        polynomial: &Polynomial<'_, Decimal>,
    ) -> Result<RootCover, ConversionError> {
        validate(polynomial.degree(), self.roots.len())?;
        let coefficients = polynomial
            .coefficients()
            .iter()
            .skip_while(|x| x.is_zero())
            .map(exact)
            .collect::<Result<Vec<_>, _>>()?;
        let estimates = self
            .roots
            .iter()
            .map(|z| Ok(Z::new(exact(&z.re)?, exact(&z.im)?)))
            .collect::<Result<Vec<_>, ConversionError>>()?;
        RationalPolynomial::new(coefficients).certify_root_estimates(&estimates)
    }
}
