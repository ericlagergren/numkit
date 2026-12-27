//! The interval path decides few roundings that the fast kernels leave open.
//! Compare both on operands where either one can decide.

use super::{Answer, Bits256, Exp, Inverse, Layout, Log, Math, Op, Status, Trig, Word, regular};
use crate::interchange::{
    kernel::{K32, K64, K96, K128, K256},
    reference::MODES,
};

/// Small deterministic generator.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    /// Up to p digits with a leading exponent in the given range.
    fn word(&mut self, p: usize, low: i64, high: i64) -> Word {
        let n = 1 + self.next() % p as u64;
        let mut m = Bits256::ZERO;
        for i in 0..n {
            let digit = if i == 0 {
                1 + self.next() % 9
            } else {
                self.next() % 10
            };
            m = m * Bits256::from(10) + Bits256::from(digit);
        }
        let order = low + (self.next() % (high - low + 1) as u64) as i64;
        let neg = self.next().is_multiple_of(2);
        Word::new(neg, m, order + 1 - n as i64)
    }
}

/// Require equal answers unless either path is undecided.
fn agree(fast: Option<Answer>, wide: Answer, what: &dyn Fn() -> String) -> bool {
    let Some(fast) = fast else {
        return false;
    };
    if wide.1.contains(Status::INSUFFICIENT_STORAGE) {
        return false;
    }
    assert!(
        super::same(fast.0, wide.0) && fast.0.neg == wide.0.neg && fast.1 == wide.1,
        "{}: {fast:?} {wide:?}",
        what()
    );
    true
}

fn compare<T: Layout<N>, const N: usize>() {
    let f = Math::<T, N>::NEW;
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15 + T::P as u64);
    let p = T::P as i64;
    let (mut decided, mut total) = (0, 0);
    for (i, &r) in (0..600).zip(MODES.iter().cycle()) {
        let x = rng.word(T::P, -p - 12, if i % 4 == 0 { p + 12 } else { 2 });
        assert!(regular(x));
        for op in [
            Exp::Natural,
            Exp::Binary,
            Exp::Decimal,
            Exp::MinusOne,
            Exp::BinaryMinusOne,
            Exp::DecimalMinusOne,
            Exp::Sinh,
            Exp::Cosh,
        ] {
            let fast = f.attempt(Op::Exp(op, x.arg()), r);
            let wide = f.exp_interval(x, op, r);
            decided += u32::from(agree(fast, wide, &|| format!("{op:?} {x:?} {r:?}")));
            total += 1;
        }
        for op in [
            Log::Natural,
            Log::Binary,
            Log::Decimal,
            Log::PlusOne,
            Log::BinaryPlusOne,
            Log::DecimalPlusOne,
        ] {
            let x = Word {
                neg: x.neg && op.shifted(),
                ..x
            };
            let fast = f.attempt(Op::Log(op, x.arg()), r);
            let wide = f.log_interval(x, op, r);
            decided += u32::from(agree(fast, wide, &|| format!("{op:?} {x:?} {r:?}")));
            total += 1;
        }
        for op in [Trig::Sin, Trig::Cos, Trig::Tan] {
            let fast = f.attempt(Op::HalfTurns(op, x.arg()), r);
            let wide = f.trig_interval::<true>(x, op, r, None);
            decided += u32::from(agree(fast, wide, &|| format!("{op:?} {x:?} {r:?}")));
            total += 1;
        }
        let one = Word::finite(false, 1, 0);
        for op in [Inverse::Asin, Inverse::Acos, Inverse::Atan] {
            let cmp = x.magnitude(one);
            if cmp.is_eq() || cmp.is_gt() && !matches!(op, Inverse::Atan) {
                continue;
            }
            let fast = f.attempt(Op::InverseTurns(op, x.arg()), r);
            let wide = f.inverse_turns_interval(x, op, r);
            decided += u32::from(agree(fast, wide, &|| format!("{op:?} {x:?} {r:?}")));
            total += 1;
        }
        let y = rng.word(T::P, -p - 12, 2);
        if y.magnitude(x).is_ne() {
            let fast = f.attempt(Op::PolarTurns(y.arg(), x.arg()), r);
            let wide = f.polar_turns_interval(y, x, r);
            decided += u32::from(agree(fast, wide, &|| format!("{y:?} {x:?} {r:?}")));
            total += 1;
        }
    }
    assert!(decided > total / 2, "{decided} of {total}");
}

#[test]
fn interval_path_agrees_with_fast_kernels() {
    compare::<K32, _>();
    compare::<K64, _>();
    compare::<K96, _>();
    compare::<K128, _>();
    compare::<K256, _>();
}
