//! Exhaust the branch choices in decimal128's production layout! macro.
//! Model the codecs and arithmetic. Only the routing and power table are real.
//! The reciprocal and portable kernels can either answer or defer.
use core::cell::Cell;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Word {
    left: bool,
    finite: bool,
    coeff: u8,
    dpd: bool,
}

#[derive(Clone, Copy)]
struct Other(Word);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Route {
    Reciprocal(Word, Word, bool),
    Portable(Word, Word),
    Edge(Word, (Word, bool)),
}

#[derive(Clone, Copy)]
struct Mode<'a> {
    attempted: &'a Cell<Option<Route>>,
    answers: bool,
}

impl Mode<'_> {
    fn attempt(self, route: Route) -> Option<Route> {
        assert!(self.attempted.replace(Some(route)).is_none());
        self.answers.then_some(route)
    }
}

mod divide {
    use super::{Mode, Route, Word};

    pub(super) fn quotient(
        a: Word,
        b: Word,
        r: Mode<'_>,
        narrow: bool,
        powers: &[u128; 39],
    ) -> Option<Route> {
        assert_eq!(*powers, core::array::from_fn(|k| 10u128.pow(k as u32)));
        r.attempt(Route::Reciprocal(a, b, narrow))
    }
}

mod kernel {
    use super::{Mode, Route, Word};

    pub(super) type K128 = Word;
    pub(super) fn quotient<T: Into<Word>, U: Into<Word>>(a: T, b: U, r: Mode<'_>) -> Option<Route> {
        r.attempt(Route::Portable(a.into(), b.into()))
    }
}

impl Word {
    fn is_finite(self) -> bool {
        self.finite
    }
    fn fields(self) -> Self {
        self
    }
    fn tagged(self) -> Self {
        self
    }
    fn tag_bits(self) -> (Self, bool) {
        (self, self.dpd)
    }
    fn operand(b: Other) -> Self {
        b.0
    }
    fn raw(b: Other) -> (Self, bool) {
        b.0.tag_bits()
    }
    fn from_bits(bits: Self) -> Self {
        bits
    }
    fn result(z: Route) -> Route {
        z
    }
    fn native(z: Route) -> Route {
        z
    }
    fn edge_quotient(self, b: (Self, bool), _: Mode<'_>) -> Route {
        Route::Edge(self, b)
    }
}

#[test]
fn decimal128_routes() {
    let mut cases = 0;
    // Shadow only the two target queries made by the routing macro.
    for (x86_64, aarch64) in [(true, false), (false, true), (false, false)] {
        macro_rules! cfg {
            (target_arch = "x86_64") => {
                x86_64
            };
            (target_arch = "aarch64") => {
                aarch64
            };
        }
        // Three bits per operand, then the API and whether the kernel answers.
        // Only the const API requires both operands to have the same encoding.
        for mask in 0..=u8::MAX {
            let word = |left, bits: u8| Word {
                left,
                finite: bits & 1 != 0,
                coeff: (bits >> 1) & 1,
                dpd: bits & 4 != 0,
            };
            let (a, b) = (word(true, mask), word(false, mask >> 3));
            let const_api = mask & 64 != 0;
            if const_api && a.dpd != b.dpd {
                continue;
            }
            let attempted = Cell::new(None);
            let r = Mode {
                attempted: &attempted,
                answers: mask & 128 != 0,
            };
            let result = if const_api {
                layout!(same_divide u128, Word, a, b, r)
            } else {
                layout!(divide u128, Word, a, Other(b), r)
            };
            let expected = if const_api && !x86_64 {
                Some(Route::Portable(a, b))
            } else if a.finite && b.finite && b.coeff > 0 {
                Some(Route::Reciprocal(a, b, aarch64))
            } else {
                None
            };
            assert_eq!(attempted.get(), expected, "decimal128 route");
            let fallback = Route::Edge(a, (b, b.dpd));
            assert_eq!(
                result,
                expected.filter(|_| r.answers).unwrap_or(fallback),
                "decimal128 answer"
            );
            cases += 1;
        }
    }
    assert_eq!(cases, 576);
}
