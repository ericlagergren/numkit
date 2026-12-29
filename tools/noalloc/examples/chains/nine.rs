//! Probe only. Nine decimal digits fit in 30 bits, and the product
//! and sum of any two significands fit in a single u64.

use numkit::DecimalUint;

use super::{B, Context, ConversionError, Decimal, Result, midpoint};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Radius {
    c: u32,
    e: i32,
}

impl Radius {
    const ZERO: Self = Self { c: 0, e: 0 };
    // Keep -e representable for the inline Decimal constructor.
    const MIN: i32 = -i32::MAX;

    // Inputs are zero or have nine or ten digits. The largest comes
    // from multiplication and is ceil((10^9 - 1)^2 / 10^8) = 10^10 - 19.
    fn finish(c: u64, e: i64) -> Result<Self> {
        if c == 0 {
            return Ok(Self::ZERO);
        }
        let (c, e) = if c >= 1_000_000_000 {
            (c.div_ceil(10), e + 1)
        } else {
            (c, e)
        };
        if e < i64::from(Self::MIN) {
            return Ok(Self {
                c: 100_000_000,
                e: Self::MIN,
            });
        }
        Ok(Self {
            c: c as u32,
            e: e.try_into().map_err(|_| ConversionError::Range)?,
        })
    }

    // Magnitude of a finite input. As in CompactBall, charge one
    // prefix unit for all omitted base-10^19 words, even if zero.
    fn upper(x: &Decimal) -> Result<Self> {
        let (n, e) = if let Some(n) = x.mantissa() {
            (n, x.exponent())
        } else {
            let words = x.coefficient_limbs();
            let [low @ .., next, hi] = words.as_slice() else {
                return Err(ConversionError::Invalid);
            };
            let prefix = u128::from(*hi) * u128::from(DecimalUint::RADIX) + u128::from(*next);
            (prefix + 1, x.exponent() + 19 * low.len() as i64)
        };
        if n == 0 {
            return Ok(Self::ZERO);
        }
        let shift = i64::from(n.ilog10()) - 8;
        let scale = 10_u128.pow(shift.unsigned_abs() as u32);
        let c = if shift < 0 {
            n * scale
        } else {
            n.div_ceil(scale)
        };
        Self::finish(c as u64, e + shift)
    }

    fn decimal(self) -> Decimal {
        Decimal::new(i128::from(self.c), -self.e)
    }

    fn add(self, other: Self) -> Result<Self> {
        if self.c == 0 {
            return Ok(other);
        }
        if other.c == 0 {
            return Ok(self);
        }
        let (a, b) = if self.e >= other.e {
            (self, other)
        } else {
            (other, self)
        };
        let gap = a.e.abs_diff(b.e);
        let inc = if gap >= 9 {
            1
        } else {
            b.c.div_ceil(10_u32.pow(gap))
        };
        Self::finish(u64::from(a.c + inc), i64::from(a.e))
    }

    fn mul(self, other: Self) -> Result<Self> {
        let product = u64::from(self.c) * u64::from(other.c);
        Self::finish(
            product.div_ceil(100_000_000),
            i64::from(self.e) + i64::from(other.e) + 8,
        )
    }

    fn scale(self, x: &Decimal) -> Result<Self> {
        if self.c == 0 {
            Ok(self)
        } else {
            self.mul(Self::upper(x)?)
        }
    }
}

#[derive(Clone)]
pub(super) struct Ball9 {
    center: Decimal,
    radius: Radius,
}

impl Ball9 {
    pub(super) fn pack(ball: B) -> Result<Self> {
        let (center, radius) = ball.into_parts();
        Ok(Self {
            center,
            radius: Radius::upper(&radius)?,
        })
    }

    pub(super) fn expand(self) -> Result<B> {
        B::new(self.center, self.radius.decimal())
    }

    pub(super) fn product(&self, b: &Self, cx: Context) -> Result<Self> {
        let (center, error) = midpoint(&self.center, &b.center, cx)?;
        let (r, s) = (self.radius, b.radius);
        let radius = s
            .scale(&self.center)?
            .add(r.scale(&b.center)?)?
            .add(r.mul(s)?)?
            .add(Radius::upper(&error)?)?;
        Ok(Self { center, radius })
    }
}

#[cfg(test)]
mod tests {
    use numkit::Rounding;

    use super::{B, Ball9, Context, ConversionError, Decimal, Radius};

    type Test = std::result::Result<(), Box<dyn std::error::Error>>;

    #[test]
    fn directed_cuts_and_range() -> Test {
        assert_eq!(size_of::<Radius>(), 8);
        let mut up = Context::new(9)?.with_rounding(Rounding::Ceiling);
        for x in ["0", "0.1", "1.000000001", "2", "9.99999999", "9.999999999"] {
            let n: Decimal = x.parse()?;
            let a = Radius::upper(&n)?;
            assert_eq!(a.decimal(), up.round(&n));
            for gap in [-410, -9, -8, -1, 0, 1, 8, 9, 450] {
                let b = Radius::upper(&format!("9.99999999e{gap}").parse()?)?;
                assert_eq!(a.add(b)?.decimal(), up.add(&a.decimal(), &b.decimal()));
                assert_eq!(a.mul(b)?.decimal(), up.mul(&a.decimal(), &b.decimal()));
            }
        }
        let min = Radius {
            c: 100_000_000,
            e: Radius::MIN,
        };
        let max = Radius {
            c: 999_999_999,
            e: i32::MAX,
        };
        assert_eq!(min.mul(min)?, min);
        assert_eq!(min.mul(Radius::ZERO)?, Radius::ZERO);
        assert_eq!(max.add(min), Err(ConversionError::Range));
        assert_eq!(max.mul(max), Err(ConversionError::Range));
        Ok(())
    }

    #[test]
    fn promoted_inputs_and_midpoint_error() -> Test {
        let n: Decimal = format!("1.{}1", "0".repeat(500)).parse()?;
        assert_eq!(Radius::upper(&n)?.decimal(), "1.00000001".parse()?);
        let point = |s: &str| -> std::result::Result<Ball9, Box<dyn std::error::Error>> {
            Ok(Ball9::pack(B::new(s.parse()?, Decimal::ZERO)?)?)
        };
        let cx = Context::new(3)?.with_exponents(-2, 2)?;
        let one = point("1")?;
        assert_eq!(one.product(&one, cx)?.radius, Radius::ZERO);
        let tie = point("-1.255")?.product(&one, cx)?.expand()?;
        assert!(tie.contains(&"-1.255".parse()?));
        let tiny = point("1e-4")?.product(&point("0.1")?, cx)?.expand()?;
        assert_eq!(tiny.center(), &Decimal::ZERO);
        assert!(tiny.contains(&"1e-5".parse()?));
        Ok(())
    }
}
