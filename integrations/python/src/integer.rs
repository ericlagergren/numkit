//! Python integers of any size, and the hash shared by Python numbers.
use numkit::{BigInt, BigUint, Decimal, DecimalUint, Rational};
use pyo3::{
    Bound, IntoPyObject, PyAny, PyResult, Python,
    sync::PyOnceLock,
    types::{PyAnyMethods, PyBytes, PyInt},
};

/// Read a magnitude through the arbitrary-size integer protocol. Decimal
/// text is subject to the interpreter's integer-string digit limit.
pub(crate) fn magnitude(value: &Bound<'_, PyAny>) -> PyResult<BigUint> {
    let bits: usize = value.call_method0("bit_length")?.extract()?;
    let bytes = value.call_method1("to_bytes", (bits.div_ceil(8), "little"))?;
    Ok(BigUint::from_bytes_le(bytes.extract()?))
}

/// Import a signed integer exactly.
pub(crate) fn import(value: &Bound<'_, PyAny>) -> PyResult<BigInt> {
    if let Ok(n) = value.extract::<i64>() {
        return Ok(n.into());
    }
    let abs = BigInt::from(magnitude(&value.abs()?)?);
    Ok(if value.lt(0)? { -abs } else { abs })
}

/// Export a signed integer exactly.
pub(crate) fn export<'py>(py: Python<'py>, n: &BigInt) -> PyResult<Bound<'py, PyAny>> {
    if let Ok(n) = i64::try_from(n) {
        return Ok(n.into_pyobject(py)?.into_any());
    }
    let bytes = PyBytes::new(py, &n.magnitude().to_bytes_le());
    let abs = py
        .get_type::<PyInt>()
        .call_method1("from_bytes", (bytes, "little"))?;
    if *n < BigInt::ZERO {
        abs.neg()
    } else {
        Ok(abs)
    }
}

/// The modulus is prime and the infinity hash is used for multiples of it
/// in a denominator. See "Hashing of numeric types" in the Python manual.
struct Hash {
    modulus: u64,
    infinity: u64,
}

static HASH: PyOnceLock<Hash> = PyOnceLock::new();

impl Hash {
    /// Read the parameters of the running interpreter.
    fn get(py: Python<'_>) -> PyResult<&Self> {
        HASH.get_or_try_init(py, || {
            let info = py.import("sys")?.getattr("hash_info")?;
            Ok(Self {
                modulus: info.getattr("modulus")?.extract()?,
                infinity: info.getattr("inf")?.extract()?,
            })
        })
    }

    /// Reduce a 128-bit value.
    const fn reduce(&self, x: u128) -> u64 {
        (x % self.modulus as u128) as u64
    }

    /// Multiply two residues.
    const fn mul(&self, a: u64, b: u64) -> u64 {
        self.reduce(a as u128 * b as u128)
    }

    /// Raise a residue to a power, at most 64 squarings.
    const fn pow(&self, mut x: u64, mut n: u64) -> u64 {
        let mut z = 1;
        while n != 0 {
            if n & 1 != 0 {
                z = self.mul(z, x);
            }
            x = self.mul(x, x);
            n >>= 1;
        }
        z
    }

    /// Invert a nonzero residue.
    const fn invert(&self, x: u64) -> u64 {
        self.pow(x, self.modulus - 2)
    }

    /// Reduce words of the given radix, most significant first.
    fn words(&self, words: impl Iterator<Item = u64>, radix: u128) -> u64 {
        let radix = u128::from(self.reduce(radix));
        words.fold(0, |r, w| self.reduce(u128::from(r) * radix + u128::from(w)))
    }

    /// Apply the sign and avoid the reserved error value.
    const fn finish(magnitude: u64, negative: bool) -> isize {
        let h = magnitude as isize;
        match if negative { -h } else { h } {
            -1 => -2,
            h => h,
        }
    }
}

/// Hash a number that is not a NaN, like an equal int, float or Decimal.
/// The time is linear in the digits and does not depend on the exponent.
pub(crate) fn hash_decimal(py: Python<'_>, x: &Decimal) -> PyResult<isize> {
    let hash = Hash::get(py)?;
    if x.is_infinite() {
        return Ok(Hash::finish(hash.infinity, x.is_sign_negative()));
    }
    let limbs = x.coefficient_limbs();
    let limbs = limbs.as_slice().iter().rev().copied();
    let coeff = hash.words(limbs, DecimalUint::RADIX as u128);
    let ten = if x.exponent() < 0 {
        hash.invert(10)
    } else {
        10
    };
    let scale = hash.pow(ten, x.exponent().unsigned_abs());
    Ok(Hash::finish(hash.mul(coeff, scale), x.is_sign_negative()))
}

/// Hash a fraction like an equal int, Fraction or Decimal.
pub(crate) fn hash_rational(py: Python<'_>, x: &Rational) -> PyResult<isize> {
    let hash = Hash::get(py)?;
    let n = hash.words(x.numerator_limbs().rev(), 1 << 64);
    let d = hash.words(x.denominator_limbs().rev(), 1 << 64);
    let h = if d == 0 {
        hash.infinity
    } else {
        hash.mul(n, hash.invert(d))
    };
    Ok(Hash::finish(h, x.is_sign_negative()))
}
