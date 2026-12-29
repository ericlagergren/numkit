//! Isolate simple roots by sign variations or interval monotonicity.

mod descartes;

use alloc::{collections::VecDeque, vec::Vec};
use core::cmp::Ordering;

use self::descartes::Descartes;
use super::exact_sign;
use crate::{Context, ConversionError, Decimal, Interval, Polynomial, Status};

/// Why polynomial isolation ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IsolationStop {
    /// All roots in the domain have been isolated and proved simple.
    Complete,
    /// The split budget ran out. Unresolved regions can include multiple roots.
    Limit,
    /// On a singleton domain, both polynomial and derivative vanished.
    Multiple,
    /// The polynomial vanishes on the entire domain.
    Everywhere,
}

/// A cover of every real root in a requested interval.
#[must_use]
#[derive(Debug, Clone, PartialEq)]
pub struct RootIsolation {
    /// Each interval contains exactly one simple root. Distinct entries
    /// represent distinct roots. An exact endpoint root is a singleton.
    pub simple: Vec<Interval<Decimal>>,
    /// Regions still requiring investigation. These can contain zero, one
    /// or many roots, including even-multiplicity roots without a sign change.
    /// Closed regions can share endpoints, including roots.
    pub unresolved: Vec<Interval<Decimal>>,
    /// Total bisections across the entire search.
    pub splits: u32,
    /// Whether the cover proves isolation of every root.
    pub stop: IsolationStop,
}

impl Polynomial<'_, Decimal> {
    /// Cover all roots on a closed domain, with at most `limit` bisections.
    ///
    /// Descartes' rule of signs certifies zero or one interior root. Exact
    /// endpoint roots are tested separately for simplicity. Multiple roots
    /// remain unresolved. Use [`Self::root`] to narrow a simple bracket.
    /// For singleton domains, degrees above 64 or transforms exceeding a
    /// 16,384-bit coefficient budget, exact interval Horner bounds and
    /// derivative signs provide the certificates instead.
    ///
    /// Inconclusive regions are split breadth first. Both lists are in
    /// discovery order. Only [`IsolationStop::Complete`] certifies a full count.
    ///
    /// At most `2 * limit + 1` regions are tested. Storage grows with the
    /// frontier and exact operand sizes. An empty coefficient slice denotes zero.
    ///
    /// ```
    /// use numkit::{Decimal, Interval, IsolationStop, Polynomial};
    /// let c = [1, 0, -2].map(Decimal::from);
    /// let domain = Interval::new((-2).into(), 2.into())?;
    /// let roots = Polynomial::new(&c).isolate_roots(domain, 8)?;
    /// assert_eq!(roots.stop, IsolationStop::Complete);
    /// assert_eq!(roots.simple.len(), 2);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite coefficients and propagates exact arithmetic limits.
    pub fn isolate_roots(
        &self,
        domain: Interval<Decimal>,
        limit: u32,
    ) -> Result<RootIsolation, ConversionError> {
        let mut c = self.coefficients();
        if c.iter().any(|a| !a.is_finite()) {
            return Err(ConversionError::NonFinite);
        }
        let mut result = RootIsolation {
            simple: Vec::new(),
            unresolved: Vec::new(),
            splits: 0,
            stop: IsolationStop::Complete,
        };
        while let [head, tail @ ..] = c
            && head.is_zero()
        {
            c = tail;
        }
        if c.is_empty() {
            result.stop = IsolationStop::Everywhere;
            result.unresolved.push(domain);
            return Ok(result);
        }
        if c.len() == 1 {
            return Ok(result);
        }
        let initial = Descartes::new(c, &domain);
        let mut pending = VecDeque::from([(domain, initial)]);
        while let Some((x, test)) = pending.pop_front() {
            let decision = match &test {
                Some(q) => q.classify(&x, &mut result)?,
                None => horner(c, &x, &mut result)?,
            };
            match decision {
                Decision::Done => continue,
                Decision::Bracket => {
                    result.simple.push(x);
                    continue;
                }
                Decision::Split => {}
            }
            if x.is_singleton() {
                result.stop = IsolationStop::Multiple;
                result.unresolved.push(x);
            } else if result.splits == limit {
                result.stop = IsolationStop::Limit;
                result.unresolved.push(x);
            } else {
                let (lo, hi) = x.into_bounds();
                let endpoints = [lo, hi];
                let mid = Decimal::mean_exact(&endpoints)?;
                let [lo, hi] = endpoints;
                if mid <= lo || mid >= hi {
                    return Err(ConversionError::Range);
                }
                let (left, right) = test.map(Descartes::split).unwrap_or_default();
                pending.push_back((Interval::new(lo, mid.clone())?, left));
                pending.push_back((Interval::new(mid, hi)?, right));
                result.splits += 1;
            }
        }
        Ok(result)
    }
}

/// Action after recording any certified endpoint roots.
enum Decision {
    /// All roots in the region have been accounted for.
    Done,
    /// The closed region isolates one simple interior root.
    Bracket,
    /// Further subdivision is needed.
    Split,
}

impl RootIsolation {
    /// Emit a singleton once, even at a shared boundary.
    fn endpoint(&mut self, root: &Decimal) -> Result<(), ConversionError> {
        if !self.simple.iter().any(|r| r.as_bounds().0 == root) {
            self.simple.push(Interval::singleton(root.clone())?);
        }
        Ok(())
    }
}

/// Certify exclusion or strict monotonicity using interval arithmetic.
fn horner(
    c: &[Decimal],
    x: &Interval<Decimal>,
    result: &mut RootIsolation,
) -> Result<Decision, ConversionError> {
    let (value, slope) = bounds(c, x)?;
    if !value.contains_zero() {
        return Ok(Decision::Done);
    }
    if slope.contains_zero() {
        return Ok(Decision::Split);
    }
    let (lo, hi) = x.as_bounds();
    let left = exact_sign(c, lo)?;
    let right = exact_sign(c, hi)?;
    if left == Ordering::Equal {
        result.endpoint(lo)?;
    } else if right == Ordering::Equal {
        result.endpoint(hi)?;
    } else if left != right {
        return Ok(Decision::Bracket);
    }
    Ok(Decision::Done)
}

/// If the next partial polynomial is x*p+a, its derivative is x*p'+p.
/// Enclose both over the entire region, including the shared endpoints.
fn bounds(
    c: &[Decimal],
    x: &Interval<Decimal>,
) -> Result<(Interval<Decimal>, Interval<Decimal>), ConversionError> {
    let (lead, tail) = c.split_first().ok_or(ConversionError::Invalid)?;
    let mut cx = Context::UNLIMITED;
    let mut value = Interval::singleton(lead.clone())?;
    let mut slope = Interval::singleton(Decimal::ZERO)?;
    for a in tail {
        slope = slope.mul_add_with(x, &value, &mut cx)?;
        value = value.mul_add_with(x, &Interval::singleton(a.clone())?, &mut cx)?;
    }
    if cx.status().intersects(Status::INEXACT) {
        return Err(ConversionError::Range);
    }
    Ok((value, slope))
}
