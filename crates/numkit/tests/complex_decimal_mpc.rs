//! Compare complex decimal cuts and domain errors with GNU MPC.
#![cfg(test)]
#![cfg(feature = "alloc")]

use numkit::{Complex, Context, ConversionError, Decimal as D, Status};

type Z = Complex<D>;
type Output = Result<Z, ConversionError>;

fn evaluate(name: &str, z: &Z, exponent: &[D], cx: &mut Context) -> Output {
    if let [p, q] = exponent {
        assert_eq!(name, "pow");
        let mut real = *cx;
        let result = z.powc_with(&Z::new(p.clone(), q.clone()), cx);
        if q.is_zero() {
            let other = z.powf_with(p, &mut real);
            if let (Ok(a), Ok(b)) = (&result, &other) {
                assert_eq!(a.re.is_sign_negative(), b.re.is_sign_negative());
                assert_eq!(a.im.is_sign_negative(), b.im.is_sign_negative());
            }
            assert_eq!(result, other);
            assert_eq!(cx.status(), real.status());
        }
        return result;
    }
    assert!(exponent.is_empty());
    match name {
        "sin" => z.sin_with(cx),
        "cos" => z.cos_with(cx),
        "tan" => z.tan_with(cx),
        "sinh" => z.sinh_with(cx),
        "cosh" => z.cosh_with(cx),
        "tanh" => z.tanh_with(cx),
        "asin" => z.asin_with(cx),
        "acos" => z.acos_with(cx),
        "atan" => z.atan_with(cx),
        "asinh" => z.asinh_with(cx),
        "acosh" => z.acosh_with(cx),
        "atanh" => z.atanh_with(cx),
        _ => panic!("unknown function {name}"),
    }
}

#[test]
fn mpc_cuts_and_special_values() -> Result<(), Box<dyn std::error::Error>> {
    let (mut matched, mut nonfinite, mut limits, mut poles, mut invalid) = (0, 0, 0, 0, 0);
    for row in include_str!("complex_decimal_mpc.txt").lines() {
        let (name, values) = row.split_once(' ').unwrap();
        let values = values
            .split_ascii_whitespace()
            .map(str::parse::<D>)
            .collect::<Result<Vec<_>, _>>()?;
        let [x, y, exponent @ .., a, b] = values.as_slice() else {
            panic!("missing field in {row}");
        };
        let z = Z::new(x.clone(), y.clone());
        let mut cx = Context::new(34)?;
        cx.raise(Status::CLAMPED);
        let result = evaluate(name, &z, exponent, &mut cx);
        if !x.is_finite() || !y.is_finite() || exponent.iter().any(|v| !v.is_finite()) {
            assert_eq!(result, Err(ConversionError::NonFinite), "{row}");
            nonfinite += 1;
            if a.is_finite() && b.is_finite() {
                limits += 1;
            }
        } else if a.is_infinite() || b.is_infinite() {
            assert!(matches!(name, "atan" | "atanh" | "pow"), "{row}");
            assert_eq!(result, Err(ConversionError::DivisionByZero), "{row}");
            poles += 1;
        } else if let [p, q] = exponent
            && x.is_zero()
            && y.is_zero()
            && (p.is_zero() || !q.is_zero())
        {
            // MPC returns one for 0^0 and zero for 0^(1+i).
            assert_eq!(*a, if q.is_zero() { D::ONE } else { D::ZERO }, "{row}");
            assert!(b.is_zero(), "{row}");
            assert_eq!(result, Err(ConversionError::Invalid), "{row}");
            invalid += 1;
        } else {
            let value = result.unwrap_or_else(|e| panic!("{row} returned {e}"));
            for (v, reference) in [(value.re, a), (value.im, b)] {
                assert_eq!(v, cx.round(reference), "{row}");
                assert_eq!(v.is_sign_negative(), reference.is_sign_negative(), "{row}");
            }
            matched += 1;
            continue;
        }
        assert_eq!(cx.status(), Status::CLAMPED, "{row}");
    }
    assert_eq!(
        (matched, nonfinite, limits, poles, invalid),
        (228, 168, 26, 12, 8)
    );
    Ok(())
}
