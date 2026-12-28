//! Normalized IIR signs, delay lines, feedback and failure atomicity.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64,
    ConversionError::{Invalid, NonFinite, Range},
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, Iir, Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status,
};

use super::{MODES, Test, cents};

#[test]
fn observed_samples_and_reset_all_formats() -> Test {
    macro_rules! check {
        ($($ty:ty),+) => {$({
            type T=$ty;
            let b=["1".parse::<T>()?, "2".parse()?];
            let a=["-1".parse::<T>()?];
            let sentinel="17".parse::<T>()?;
            let mut inputs=[sentinel;2];
            let mut outputs=[sentinel;2];
            {
                let mut f=Iir::new(&b,&a,&mut inputs,&mut outputs)?;
                for (input,expected) in [(1,1),(0,3),(0,3),(2,5),(-2,7)]{
                    assert_eq!(f.push(input.to_string().parse()?)?,expected.to_string().parse::<T>()?);
                }
                f.reset();
                assert_eq!(f.push("2".parse()?)?,"2".parse::<T>()?);
            }
            assert_eq!(inputs[1],sentinel);
            assert_eq!(outputs[1],sentinel);
        })+};
    }
    check!(Bid32,Bid64,Bid96,Bid128,Bid256,Dpd32,Dpd64,Dpd96,Dpd128,Dpd256,
        Fixed32<2>,Fixed64<2>,Fixed96<2>,Fixed128<2>,Fixed256<2>,Numeric<8,2>,
        Compact64,Scaled96,Scaled128,Scaled256,DotNetDecimal);
    Ok(())
}

#[test]
fn independently_rounded_output_history() -> Test {
    type T = Fixed64<2>;
    let b = [50, -25, 10, 1];
    let a = [-35, 10];
    let mut seed = 435u32;
    let xs: [i64; 173] = core::array::from_fn(|_| {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        i64::from(seed % 20001) - 10000
    });
    let taps = b.map(T::from_raw);
    let feedback = a.map(T::from_raw);
    for mode in MODES {
        let mut inputs = [T::MIN; 3];
        let mut outputs = [T::MAX; 2];
        let mut f = Iir::new(&taps, &feedback, &mut inputs, &mut outputs)?;
        let mut ys = Vec::new();
        for (k, &x) in xs.iter().enumerate() {
            let forward = b
                .iter()
                .zip(xs[..=k].iter().rev())
                .map(|(u, v)| u * v)
                .sum::<i64>();
            let back = a
                .iter()
                .zip(ys.iter().rev())
                .map(|(u, v)| u * v)
                .sum::<i64>();
            let (y, flags) = cents(forward - back, mode);
            assert_eq!(f.push_round(T::from_raw(x), mode)?, (T::from_raw(y), flags));
            ys.push(y);
        }
    }
    Ok(())
}

#[test]
fn ties_can_sustain_a_cycle() -> Test {
    type T = Fixed64<2>;
    let b = [T::from_raw(100)];
    let a = [T::from_raw(50)];
    let mut outputs = [T::ZERO];
    let mut f = Iir::new(&b, &a, &mut [], &mut outputs)?;
    assert_eq!(f.push(T::from_raw(1))?.raw(), 1);
    // Feedback alternates between +/- 0.005 before rounding.
    for y in [-1, 1, -1, 1] {
        assert_eq!(
            f.push_round(T::ZERO, Rounding::HalfUp)?,
            (T::from_raw(y), Status::INEXACT | Status::ROUNDED)
        );
    }
    assert_eq!(f.push(T::ZERO)?, T::ZERO);
    assert_eq!(f.push_round(T::ZERO, Rounding::HalfUp)?.0, T::ZERO);
    Ok(())
}

#[test]
fn validate_taps_and_both_history_lengths() {
    type T = Bid32;
    let mut inputs = [T::ONE];
    let mut outputs = [T::ONE];
    let taps = [T::ONE, T::ONE];
    assert!(matches!(
        Iir::<T>::new(&[], &[], &mut [], &mut []),
        Err(Invalid)
    ));
    assert!(matches!(
        Iir::new(&taps, &[], &mut [], &mut outputs),
        Err(Range)
    ));
    assert!(matches!(
        Iir::new(&taps, &taps, &mut inputs, &mut outputs),
        Err(Range)
    ));
    assert!(matches!(
        Iir::new(&[T::INFINITY], &[], &mut inputs, &mut outputs),
        Err(NonFinite)
    ));
    assert!(matches!(
        Iir::new(&taps, &[T::NAN], &mut inputs, &mut outputs),
        Err(NonFinite)
    ));
    assert_eq!(inputs, [T::ONE]);
    assert_eq!(outputs, [T::ONE]);
}

#[test]
fn overflow_and_nonfinite_preserve_both_rings() -> Test {
    type T = Fixed32<0>;
    let b = [T::from_raw(2), T::from_raw(1)];
    let a = [T::from_raw(-1)];
    let mut inputs = [T::ZERO];
    let mut outputs = [T::ZERO];
    let mut f = Iir::new(&b, &a, &mut inputs, &mut outputs)?;
    assert_eq!(f.push(T::from_raw(3))?.raw(), 6);
    assert_eq!(f.push(T::MAX), Err(Range));
    assert_eq!(f.push(T::ZERO)?.raw(), 9);

    let b = [Bid32::ONE + Bid32::ONE, Bid32::ONE];
    let a = [-Bid32::ONE];
    let mut inputs = [Bid32::INFINITY];
    let mut outputs = [Bid32::NAN];
    for mode in MODES {
        let mut f = Iir::new(&b, &a, &mut inputs, &mut outputs)?;
        assert_eq!(f.push(Bid32::ONE)?, b[0]);
        assert_eq!(f.push_round(Bid32::MAX, mode), Err(Range));
        assert_eq!(f.push(Bid32::NAN), Err(NonFinite));
        assert_eq!(f.push(Bid32::ZERO)?, "3".parse::<Bid32>()?);

        let mut f = Iir::new(&b, &[], &mut inputs, &mut [])?;
        assert_eq!(f.push_round(Bid32::MAX, mode), Err(Range));
        assert_eq!(f.push(Bid32::ZERO)?, Bid32::ZERO);
    }
    Ok(())
}

#[test]
fn exact_subtraction_even_at_signed_minimum_and_overflow() -> Test {
    type T = Fixed32<0>;
    let one = [T::from_raw(1)];
    let a = [T::MIN];
    let mut outputs = [T::ZERO];
    let mut f = Iir::new(&one, &a, &mut [], &mut outputs)?;
    assert_eq!(f.push(one[0])?, one[0]);
    assert_eq!(f.push(T::from_raw(-1))?, T::MAX);
    let mut f = Iir::new(&one, &one, &mut [], &mut outputs)?;
    assert_eq!(f.push(T::MIN)?, T::MIN);
    assert_eq!(f.push(T::from_raw(-1))?, T::MAX);

    let max = [Bid128::MAX];
    let mut outputs = [Bid128::ZERO];
    let mut f = Iir::new(&max, &max, &mut [], &mut outputs)?;
    assert_eq!(f.push(Bid128::ONE)?, Bid128::MAX);
    // Each individual product overflows here.
    assert_eq!(f.push(Bid128::MAX)?, Bid128::ZERO);
    Ok(())
}

#[test]
fn signed_zero_clamping_and_underflow_commit() -> Test {
    type T = Bid32;
    let mut outputs = [T::NAN];
    let a = [T::ONE];
    for mode in MODES {
        let mut f = Iir::new(&a, &a, &mut [], &mut outputs)?;
        assert_eq!(
            f.push_round(-T::ZERO, mode)?.0.to_bits(),
            (-T::ZERO).to_bits()
        );
        let zero = if mode == Rounding::Floor {
            -T::ZERO
        } else {
            T::ZERO
        };
        assert_eq!(f.push_round(-T::ZERO, mode)?.0.to_bits(), zero.to_bits());
    }
    let b = ["1e1".parse::<T>()?];
    let mut f = Iir::new(&b, &a, &mut [], &mut outputs)?;
    let large = "1e91".parse::<T>()?;
    assert_eq!(
        f.push_round("1e90".parse()?, Rounding::HalfEven)?,
        (large, Status::CLAMPED)
    );
    assert_eq!(f.push(T::ZERO)?, -large);

    let b = ["0.1".parse::<T>()?];
    let mut f = Iir::new(&b, &a, &mut [], &mut outputs)?;
    let (y, status) = f.push_round(T::MIN_POSITIVE_SUBNORMAL, Rounding::Ceiling)?;
    assert_eq!(y, T::MIN_POSITIVE_SUBNORMAL);
    assert!(status.contains(Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT));
    assert_eq!(f.push(T::ZERO)?, -y);
    Ok(())
}

#[test]
fn distant_runtime_scales() -> Test {
    let one = Scaled128::new(1, 0);
    let b = [one, one];
    let a = [one];
    let largest = Scaled128::new(1, i32::MIN);
    let smallest = Scaled128::new(1, i32::MAX);
    for mode in MODES {
        let mut inputs = [one];
        let mut outputs = [one];
        let mut f = Iir::new(&b, &a, &mut inputs, &mut outputs)?;
        // The stored input and output cancel across the entire scale gap.
        assert_eq!(f.push(largest)?, largest);
        let (v, flags) = f.push_round(smallest, mode)?;
        assert_eq!((v.raw(), v.scale(), flags), (1, i32::MAX, Status::EMPTY));
        assert_eq!(f.push_round(largest, mode)?.0, largest);
    }
    Ok(())
}
