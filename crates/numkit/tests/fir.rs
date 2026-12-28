//! Streaming FIR and IIR output, exact reference products and commit semantics.

#[path = "fir/iir.rs"]
mod iir;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64,
    ConversionError::{Invalid, NonFinite, Range},
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExactDot, Fir, Fixed32, Fixed64, Fixed96,
    Fixed128, Fixed256, Numeric, Rounding, Scaled96, Scaled128, Scaled256, SparseDot, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn tap_order_wrap_reset_and_tail_all_formats() -> Test {
    macro_rules! check {
        ($($ty:ty),+) => {$({
            type T=$ty;
            let taps=[ "2".parse::<T>()?, "-1".parse()?, "3".parse()? ];
            let sentinel="17".parse::<T>()?;
            let mut storage=[sentinel;4];
            {
                let mut filter=Fir::new(&taps,&mut storage)?;
                // Each row uses the current sample first. Two explicit
                // trailing zeros flush the remaining contributions.
                for (input,expected) in [(1,2),(2,3),(-3,-5),(4,17),(5,-3),(6,19),(0,9),(0,18)]{
                    assert_eq!(filter.push(input.to_string().parse()?)?,expected.to_string().parse::<T>()?);
                }
                let _=filter.push("7".parse()?)?;
                filter.reset();
                assert_eq!(filter.push("2".parse()?)?,"4".parse::<T>()?);
            }
            assert_eq!(storage[2..],[sentinel;2]);
        })+};
    }
    check!(Bid32,Bid64,Bid96,Bid128,Bid256,Dpd32,Dpd64,Dpd96,Dpd128,Dpd256,
        Fixed32<2>,Fixed64<2>,Fixed96<2>,Fixed128<2>,Fixed256<2>,Numeric<8,2>,
        Compact64,Scaled96,Scaled128,Scaled256,DotNetDecimal);
    Ok(())
}

/// Independent integer rounding of a dot product at scale four
/// into a scale-two destination.
fn cents(n: i64, mode: Rounding) -> (i64, Status) {
    let (q, r) = (n.abs() / 100, n.abs() % 100);
    let mut flags = if n == 0 {
        Status::EMPTY
    } else {
        Status::ROUNDED
    };
    if r == 0 {
        return (n / 100, flags);
    }
    flags |= Status::INEXACT;
    let up = match mode {
        Rounding::Up => true,
        Rounding::Down => false,
        Rounding::Ceiling => n > 0,
        Rounding::Floor => n < 0,
        Rounding::ZeroFiveUp => q % 5 == 0,
        _ if r != 50 => r > 50,
        Rounding::HalfEven => q % 2 == 1,
        Rounding::HalfCeiling => n > 0,
        Rounding::HalfFloor => n < 0,
        Rounding::HalfUp => true,
        Rounding::HalfDown => false,
    };
    (n.signum() * (q + i64::from(up)), flags)
}

#[test]
fn random_fixed_stream_all_modes_and_ties() -> Test {
    type T = Fixed64<2>;
    let mut seed = 435u32;
    let mut next = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        i64::from(seed % 20001) - 10000
    };
    let taps: [i64; 9] = core::array::from_fn(|_| next());
    let values: [i64; 153] = core::array::from_fn(|_| next());
    let coeff = taps.map(T::from_raw);
    for mode in MODES {
        let mut storage = [T::MAX; 8];
        let mut filter = Fir::new(&coeff, &mut storage)?;
        for (k, &x) in values.iter().enumerate() {
            let sum = taps
                .iter()
                .zip(values[..=k].iter().rev())
                .map(|(a, b)| a * b)
                .sum();
            let (expected, flags) = cents(sum, mode);
            assert_eq!(
                filter.push_round(T::from_raw(x), mode)?,
                (T::from_raw(expected), flags)
            );
        }
        let taps = [T::from_raw(50)];
        let mut single = Fir::new(&taps, &mut [])?;
        for x in [-11, -5, -3, -1, 1, 3, 5, 11] {
            let (expected, flags) = cents(x * 50, mode);
            assert_eq!(
                single.push_round(T::from_raw(x), mode)?,
                (T::from_raw(expected), flags)
            );
        }
    }
    Ok(())
}

#[test]
fn state_is_committed_only_on_success() -> Test {
    type T = Fixed32<0>;
    let taps = [T::from_raw(2), T::from_raw(1)];
    assert!(matches!(Fir::<T>::new(&[], &mut []), Err(Invalid)));
    assert!(matches!(Fir::new(&taps, &mut []), Err(Range)));
    let mut ring = [T::ZERO];
    let mut f = Fir::new(&taps, &mut ring)?;
    assert_eq!(f.push(T::from_raw(3))?, T::from_raw(6));
    assert_eq!(f.push(T::MAX), Err(Range));
    assert_eq!(f.push(T::from_raw(1))?, T::from_raw(5));

    let taps = [Scaled128::new(2, 0), Scaled128::new(1, 0)];
    let mut ring = [Scaled128::new(0, 0)];
    let mut f = Fir::new(&taps, &mut ring)?;
    let _ = f.push(Scaled128::new(3, 0))?;
    assert_eq!(f.push(Scaled128::new(i128::MAX, i32::MIN)), Err(Range));
    assert_eq!(f.push(Scaled128::new(1, 0))?, Scaled128::new(5, 0));

    let mut history = [Bid32::NAN];
    assert!(matches!(
        Fir::new(&[Bid32::ONE, Bid32::INFINITY], &mut history),
        Err(NonFinite)
    ));
    let taps = [Bid32::ONE + Bid32::ONE, Bid32::ONE];
    let mut f = Fir::new(&taps, &mut history)?;
    let (value, status) = f.push_round(Bid32::MAX, Rounding::HalfEven)?;
    assert_eq!(value, Bid32::INFINITY);
    assert!(status.contains(Status::OVERFLOW));
    assert_eq!(f.push(Bid32::NAN), Err(NonFinite));
    // Overflow was an IEEE result. Its finite input is now in the ring.
    assert_eq!(f.push(Bid32::ZERO)?, Bid32::MAX);
    Ok(())
}

#[test]
fn observed_terms_and_extreme_cancellation() -> Test {
    for mode in MODES {
        let x = Bid64::ONE;
        let taps = [x, "1e-55".parse()?];
        let mut ring = [Bid64::INFINITY];
        let mut f = Fir::new(&taps, &mut ring)?;
        let (v, status) = f.push_round(-Bid64::ZERO, mode)?;
        assert_eq!(v.to_bits(), (-Bid64::ZERO).to_bits());
        assert_eq!(status, Status::EMPTY);
        let _ = f.push(x)?;
        f.reset();
        assert_eq!(f.push_round(x, mode)?.0.to_bits(), x.to_bits());

        // Both extreme partial products can overflow, their exact sum
        // with the middle term is a tiny subnormal.
        let max = Bid128::MAX;
        let tiny = Bid128::MIN_POSITIVE_SUBNORMAL;
        let taps = [max, Bid128::ONE, -max];
        let mut ring = [Bid128::NAN; 2];
        let mut f = Fir::new(&taps, &mut ring)?;
        let _ = f.push(max)?;
        let _ = f.push(tiny)?;
        let (actual, flags) = f.push_round(max, mode)?;
        assert_eq!(actual.to_bits(), tiny.to_bits());
        assert_eq!(flags, Status::SUBNORMAL);
    }
    Ok(())
}

#[test]
fn full_width_and_sparse_exponents() -> Test {
    macro_rules! check{
        ($($ty:ident),+) => {$({
            type T=$ty;
            let max=T::MAX;
            let tiny=T::MIN_POSITIVE_SUBNORMAL;
            let taps=[max,tiny,-max,T::ONE,max];
            let values=[-max,tiny,-max,T::ONE,-T::ONE,max,max,tiny,max];
            for mode in MODES {
                let mut ring=[T::NAN;4];
                let mut f=Fir::new(&taps,&mut ring)?;
                for (k,&x) in values.iter().enumerate(){
                    let mut dot=SparseDot::<T,64>::new();
                    for (&a,&b) in taps.iter().zip(values[..=k].iter().rev()){
                        dot.add_product(a,b)?;
                    }
                    let (expected,flags)=dot.finish_round(mode);
                    let (actual,status)=f.push_round(x,mode)?;
                    assert_eq!((actual.to_bits(),status),(expected.to_bits(),flags));
                }
            }
        })+};
    }
    check!(Bid256, Dpd256);
    let taps = [Scaled128::new(1, 0); 3];
    let mut ring = [Scaled128::new(0, 0); 2];
    let mut f = Fir::new(&taps, &mut ring)?;
    let largest = Scaled128::new(1, i32::MIN);
    let smallest = Scaled128::new(1, i32::MAX);
    let _ = f.push(largest)?;
    let _ = f.push(smallest)?;
    let (v, flags) = f.push_round(Scaled128::new(-1, i32::MIN), Rounding::Floor)?;
    assert_eq!(
        (v.raw(), v.scale(), flags),
        (smallest.raw(), smallest.scale(), Status::EMPTY)
    );
    Ok(())
}

#[test]
fn exact_dot_reference_through_window_boundaries() -> Test {
    let taps = ["2", "1e-577", "1e575", "1e-576", "-1e576", "-2"]
        .map(str::parse::<Dpd128>)
        .into_iter()
        .collect::<Result<Vec<_>, _>>()?;
    let values = [
        Dpd128::ONE,
        Dpd128::MAX,
        -Dpd128::ONE,
        Dpd128::MIN_POSITIVE_SUBNORMAL,
        Dpd128::ONE,
        Dpd128::ONE,
        Dpd128::ONE,
        Dpd128::ONE,
    ];
    for mode in MODES {
        let mut ring = [Dpd128::ZERO; 5];
        let mut f = Fir::new(&taps, &mut ring)?;
        for (k, &x) in values.iter().enumerate() {
            let mut dot = ExactDot::<Dpd128>::new();
            for (&a, &b) in taps.iter().zip(values[..=k].iter().rev()) {
                dot.add_product(a, b)?;
            }
            let (expected, flags) = dot.finish_round(mode);
            let (actual, status) = f.push_round(x, mode)?;
            assert_eq!((actual.to_bits(), status), (expected.to_bits(), flags));
        }
    }
    Ok(())
}
