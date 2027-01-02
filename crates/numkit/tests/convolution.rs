//! Linear convolution against direct exact Gaussian-integer sums.

use numkit::{
    Bid32, Bid64, Bid128, Complex,
    ConversionError::{Inexact, Invalid, NonFinite, Range},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn checked_lengths_and_workspace() {
    type C = Complex<Bid32>;
    for (n, m, need) in [
        (1, 1, 2),
        (1, 2, 4),
        (2, 2, 8),
        (3, 2, 8),
        (2, 4, 16),
        (11, 6, 32),
        (11, 7, 64),
    ] {
        assert_eq!(C::convolution_scratch_len(n, m), Ok(need));
        assert_eq!(C::convolution_scratch_len(m, n), Ok(need));
    }
    assert_eq!(C::convolution_scratch_len(0, 1), Err(Invalid));
    assert_eq!(C::convolution_scratch_len(1, 0), Err(Invalid));
    assert_eq!(C::convolution_scratch_len(1 << 23, 1), Ok(1 << 24));
    assert_eq!(C::convolution_scratch_len(1 << 23, 2), Err(Inexact));
    for (n, m) in [
        (usize::MAX, 2),
        (usize::MAX, 1),
        (usize::MAX / 2, 1),
        (1usize << (usize::BITS - 6), 1),
    ] {
        assert_eq!(Complex::<Bid128>::convolution_scratch_len(n, m), Err(Range));
    }
}

#[test]
fn preflight_and_overflow() {
    type C = Complex<Bid64>;
    let x = C::new(Bid64::ONE, Bid64::ZERO);
    let i = C::new(Bid64::ZERO, Bid64::ONE);
    let bad = C::new(Bid64::ZERO, Bid64::INFINITY);
    let mut output = [i; 3];
    let mut work = [bad; 10];
    assert_eq!(
        C::try_convolve_with_scratch(&[], &[x], &mut output, &mut work),
        Err(Invalid)
    );
    assert_eq!(
        C::try_convolve_with_scratch(&[x], &[x], &mut output, &mut work),
        Err(Invalid)
    );
    assert_eq!(
        C::try_convolve_with_scratch(&[x, x], &[x, x], &mut output[..2], &mut work),
        Err(Invalid)
    );
    assert_eq!(
        C::try_convolve_with_scratch(&[x, x], &[x, x], &mut output, &mut work[..7]),
        Err(Range)
    );
    for pair in [([x, bad], [i, i]), ([x, x], [i, bad])] {
        assert_eq!(
            C::try_convolve_with_scratch(&pair.0, &pair.1, &mut output, &mut work),
            Err(NonFinite)
        );
        #[cfg(feature = "alloc")]
        assert_eq!(
            C::try_convolve(&pair.0, &pair.1, &mut output),
            Err(NonFinite)
        );
    }
    assert_eq!(work, [bad; 10]);
    assert_eq!(output, [i; 3]);
    // The exact output is zero, but the first forward FFT overflows.
    let large = C::new(Bid64::MAX, Bid64::ZERO);
    let zero = C::new(Bid64::ZERO, Bid64::ZERO);
    assert_eq!(
        C::try_convolve_with_scratch(&[large; 2], &[zero; 2], &mut output, &mut work),
        Err(Range)
    );
    assert_eq!(work[8..], [bad; 2]);
    #[cfg(feature = "alloc")]
    assert_eq!(
        C::try_convolve(&[large; 2], &[zero; 2], &mut output),
        Err(Range)
    );
    // A length-one transform can fail in the product itself.
    assert_eq!(
        C::try_convolve_with_scratch(&[large], &[x + x], &mut output[..1], &mut work),
        Err(Range)
    );
    assert_eq!(output, [i; 3]);
}

#[test]
fn endpoint_impulse_and_cancellation() -> Test {
    type C = Complex<Bid128>;
    let z = C::new(Bid128::ZERO, Bid128::ZERO);
    let x = C::new(Bid128::ONE, Bid128::ZERO);
    let i = C::new(Bid128::ZERO, Bid128::ONE);
    let bad = C::new(Bid128::INFINITY, Bid128::ZERO);
    let mut work = [bad; 10];
    let mut out = [bad; 4];
    C::try_convolve_with_scratch(&[z, z, i], &[i, x], &mut out, &mut work)?;
    assert_eq!(out, [z, z, -x, i]);
    assert_eq!(work[8..], [bad; 2]);
    let eps = C::new("1e-23".parse()?, Bid128::ZERO);
    C::try_convolve_with_scratch(&[x, x], &[x, -x + eps, x], &mut out, &mut work)?;
    assert_eq!(out, [x, eps, eps, x]);
    C::try_convolve_with_scratch(&[i], &[-i], &mut out[..1], &mut work)?;
    assert_eq!(out[0], x);
    Ok(())
}

#[test]
fn direct_sums_all_formats() -> Test {
    use numkit::{Bid96, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256};
    for (n, m) in [
        (1, 6),
        (2, 3),
        (3, 3),
        (3, 6),
        (4, 6),
        (5, 7),
        (7, 11),
        (13, 18),
        (17, 17),
    ] {
        let lhs: Vec<_> = (0..n as i64)
            .map(|j| (j * j % 11 - 4, j * 3 % 7 - 3))
            .collect();
        let rhs: Vec<_> = (0..m as i64)
            .map(|j| (j * 2 % 9 - 4, j * j % 13 - 5))
            .collect();
        let mut direct = vec![(0i64, 0i64); n + m - 1];
        for (i, &(a, b)) in lhs.iter().enumerate() {
            for (j, &(c, d)) in rhs.iter().enumerate() {
                direct[i + j].0 += a * c - b * d;
                direct[i + j].1 += a * d + b * c;
            }
        }
        macro_rules! check {
            ($($ty:ident),+) => {$({
                type C=Complex<$ty>;
                let convert=|&(a,b):&(i64,i64)| -> Result<C,numkit::ConversionError>{
                    Ok(C::new($ty::try_from(a)?,$ty::try_from(b)?))
                };
                let a=lhs.iter().map(convert).collect::<Result<Vec<_>,_>>()?;
                let b=rhs.iter().map(convert).collect::<Result<Vec<_>,_>>()?;
                let sentinel=C::new($ty::INFINITY,$ty::ZERO);
                let mut work=vec![sentinel;C::convolution_scratch_len(n,m)?+1];
                let mut out=vec![sentinel;direct.len()];
                C::try_convolve_with_scratch(&a,&b,&mut out,&mut work)?;
                assert_eq!(work.last(),Some(&sentinel));
                let tol:$ty=format!("1e-{}",$ty::DIGITS-4).parse()?;
                for (v,t) in out.iter().zip(&direct){
                    let expected=convert(t)?;
                    assert!((v.re-expected.re).abs()<tol&&(v.im-expected.im).abs()<tol,
                        "{} {n}x{m} {v:?} vs {expected:?}",stringify!($ty));
                }
                #[cfg(feature = "alloc")]
                {
                    let mut other=vec![sentinel;direct.len()];
                    C::try_convolve(&a,&b,&mut other)?;
                    for (x,y) in out.iter().zip(&other){
                        assert_eq!(x.re.to_bits(),y.re.to_bits());
                        assert_eq!(x.im.to_bits(),y.im.to_bits());
                    }
                }
            })+};
        }
        check!(
            Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
        );
    }
    Ok(())
}
