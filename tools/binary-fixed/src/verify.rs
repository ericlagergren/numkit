//! Check full raw words, including sub-unit formats and integer endpoints.

use fixed::{
    FixedI64, FixedI128, FixedU64, FixedU128,
    types::extra::{U0, U1, U16, U31, U32, U63, U64, U96, U127, U128},
};
use numkit::{
    ConversionError::{DivisionByZero, Range},
    Rounding::{Down, Floor},
    binary_fixed::{Q64, Q128, UQ64, UQ128},
};

use super::next;

macro_rules! compare {
    ($bits:literal, $q:ident, $fixed:ident, $f:literal, $width:ty, $out:literal, $dest:ty) => {{
        type A = $q<$f>;
        type B = $fixed<$width>;
        type C = $fixed<$dest>;
        let mut state = 0x2_516a_7749_e9ab;
        let mut draw = || {
            let first = u128::from(next(&mut state));
            if $bits == 64 {
                first
            } else {
                (first << 64) | u128::from(next(&mut state))
            }
        };
        let top = 1u128 << ($bits - 1);
        let max = top | (top - 1);
        let edges = [0, 1, 2, 3, top - 1, top, top + 1, max - 1, max];
        let boundary = edges.into_iter().flat_map(|a| edges.map(|b| (a, b)));
        let random = (0..20_000).map(|_| (draw(), draw()));
        for (a, b) in boundary.chain(random) {
            let (x, y) = (A::from_raw(a as _), A::from_raw(b as _));
            let (u, v) = (B::from_bits(a as _), B::from_bits(b as _));
            assert_eq!(
                x.checked_add(y).map(A::raw),
                u.checked_add(v).map(B::to_bits).ok_or(Range)
            );
            assert_eq!(
                x.checked_sub(y).map(A::raw),
                u.checked_sub(v).map(B::to_bits).ok_or(Range)
            );
            assert_eq!(
                x.checked_mul(y, Floor).map(A::raw),
                u.checked_mul(v).map(B::to_bits).ok_or(Range)
            );
            assert_eq!(
                x.checked_div(y, Down).map(A::raw),
                u.checked_div(v)
                    .map(B::to_bits)
                    .ok_or(if b == 0 { DivisionByZero } else { Range })
            );
            assert_eq!(
                x.checked_rescale::<$out>(Floor).map($q::raw),
                u.checked_to_num::<C>().map(C::to_bits).ok_or(Range)
            );
        }
    }};
}

macro_rules! both {
    (64, $($t:tt)*) => {{
        compare!(64, Q64, FixedI64, $($t)*);
        compare!(64, UQ64, FixedU64, $($t)*);
    }};
    (128, $($t:tt)*) => {{
        compare!(128, Q128, FixedI128, $($t)*);
        compare!(128, UQ128, FixedU128, $($t)*);
    }};
}

#[test]
fn words64() {
    both!(64, 0, U0, 64, U64);
    both!(64, 1, U1, 31, U31);
    both!(64, 16, U16, 32, U32);
    both!(64, 31, U31, 1, U1);
    both!(64, 32, U32, 16, U16);
    both!(64, 63, U63, 63, U63);
    both!(64, 64, U64, 0, U0);
}

#[test]
fn words128() {
    both!(128, 0, U0, 128, U128);
    both!(128, 1, U1, 31, U31);
    both!(128, 16, U16, 32, U32);
    both!(128, 31, U31, 1, U1);
    both!(128, 32, U32, 16, U16);
    both!(128, 63, U63, 63, U63);
    both!(128, 64, U64, 0, U0);
    both!(128, 96, U96, 32, U32);
    both!(128, 127, U127, 128, U128);
    both!(128, 128, U128, 0, U0);
}
