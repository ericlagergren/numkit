//! Three arithmetic paths for the same translated determinant.
use core::cmp::Ordering;

use numkit::{ConversionError, QuadDouble, Rational};

type Result<T> = core::result::Result<T, ConversionError>;

pub(super) trait Scalar: Sized {
    fn difference(x: f64, y: f64) -> Result<Self>;
    fn add(&self, rhs: &Self) -> Result<Self>;
    fn sub(&self, rhs: &Self) -> Result<Self>;
    fn mul(&self, rhs: &Self) -> Result<Self>;
}

// Each endpoint comes from one correctly rounded binary64 operation.
// Adjacent representable neighbors enclose its exact value, even at
// underflow. Any nonfinite bound abandons the filter.
pub(super) struct Bounds {
    lo: f64,
    hi: f64,
}

impl Bounds {
    fn outward(lo: f64, hi: f64) -> Result<Self> {
        if !lo.is_finite() || !hi.is_finite() {
            return Err(ConversionError::Range);
        }
        let lo = lo.next_down();
        let hi = hi.next_up();
        if !lo.is_finite() || !hi.is_finite() {
            return Err(ConversionError::Range);
        }
        Ok(Self { lo, hi })
    }

    pub(super) fn strict_sign(&self) -> Option<Ordering> {
        if self.lo > 0.0 {
            Some(Ordering::Greater)
        } else if self.hi < 0.0 {
            Some(Ordering::Less)
        } else {
            None
        }
    }
}

impl Scalar for Bounds {
    fn difference(x: f64, y: f64) -> Result<Self> {
        Self::outward(x - y, x - y)
    }

    fn add(&self, rhs: &Self) -> Result<Self> {
        Self::outward(self.lo + rhs.lo, self.hi + rhs.hi)
    }

    fn sub(&self, rhs: &Self) -> Result<Self> {
        Self::outward(self.lo - rhs.hi, self.hi - rhs.lo)
    }

    fn mul(&self, rhs: &Self) -> Result<Self> {
        // Finite inputs cannot produce a NaN product. An overflow is
        // necessarily an extreme corner and fails the outward check.
        let a = self.lo * rhs.lo;
        let b = self.lo * rhs.hi;
        let c = self.hi * rhs.lo;
        let d = self.hi * rhs.hi;
        Self::outward(a.min(b).min(c.min(d)), a.max(b).max(c.max(d)))
    }
}

impl Scalar for QuadDouble {
    fn difference(x: f64, y: f64) -> Result<Self> {
        Self::from_f64(x)?.try_sub(Self::from_f64(y)?)
    }

    fn add(&self, rhs: &Self) -> Result<Self> {
        self.try_add(*rhs)
    }

    fn sub(&self, rhs: &Self) -> Result<Self> {
        self.try_sub(*rhs)
    }

    fn mul(&self, rhs: &Self) -> Result<Self> {
        self.try_mul(*rhs)
    }
}

impl Scalar for Rational {
    fn difference(x: f64, y: f64) -> Result<Self> {
        Ok(Self::from_f64(x)? - Self::from_f64(y)?)
    }

    fn add(&self, rhs: &Self) -> Result<Self> {
        Ok(self + rhs)
    }

    fn sub(&self, rhs: &Self) -> Result<Self> {
        Ok(self - rhs)
    }

    fn mul(&self, rhs: &Self) -> Result<Self> {
        Ok(self * rhs)
    }
}
