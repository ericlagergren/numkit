//! Compare certified exp and ln on identical dyadic inputs. Match output
//! accuracy against an independent MPFR grid before measuring each width.
#![forbid(unsafe_code)]

use std::{cmp::Ordering, hint::black_box, time::Instant};

use binary_float_lab::{Binary, Context, MAX_WORK_BITS, Round, Rounded};
use num_bigint::BigInt;
use numkit::{Context as DecimalContext, Conversion, Decimal, Rounding, Status};
use rug::{Float, float::Round as MpRound};

const WIDTHS: [u32; 9] = [24, 53, 63, 64, 65, 128, 256, 512, 1024];

#[derive(Clone, Copy, Debug)]
enum Op {
    Exp,
    Ln,
}

impl Op {
    fn inputs(self) -> [(i32, i32); 4] {
        // Exact coefficient and exponent in radix two.
        match self {
            Self::Exp => [(-8, 0), (-1, -3), (1, 0), (7, -1)],
            Self::Ln => [(1, -3), (1023, -10), (2, 0), (17, 0)],
        }
    }

    fn lab(self, cx: Context, x: &Binary) -> Rounded {
        match self {
            Self::Exp => cx.exp(x, MAX_WORK_BITS),
            Self::Ln => cx.ln(x, MAX_WORK_BITS),
        }
        .unwrap()
        .expect("exhausted binary grid")
    }

    fn mpfr(self, bits: u32, x: &Float, mode: MpRound) -> (Float, Ordering) {
        match self {
            Self::Exp => Float::with_val_round(bits, x.exp_ref(), mode),
            Self::Ln => Float::with_val_round(bits, x.ln_ref(), mode),
        }
    }

    fn decimal(self, mut cx: DecimalContext, x: &Decimal) -> (Decimal, Status) {
        let y = match self {
            Self::Exp => cx.exp_certified(x),
            Self::Ln => cx.ln_certified(x),
        };
        (y, cx.status())
    }
}

struct Row {
    x: Binary,
    mp: Float,
    dec: Decimal,
    target: Float,
    lower: Float,
    upper: Float,
}

impl Row {
    fn new(op: Op, bits: u32, (n, e): (i32, i32)) -> Self {
        let cx = Context::new(bits, Round::NearestEven).unwrap();
        let exact = cx.from_parts(&n.into(), e).unwrap();
        assert_eq!(exact.relation, Ordering::Equal);
        let x = exact.value;
        let mp = Float::with_val(64, n) << e;
        let Conversion::Exact(dec) = Decimal::from_f64(mp.to_f64()) else {
            panic!("inexact input")
        };
        assert_eq!(
            Float::with_val(64, Float::parse(dec.to_string()).unwrap()),
            mp
        );

        let (target, relation) = op.mpfr(bits, &mp, MpRound::Nearest);
        let got = op.lab(cx, &x);
        let (a, b) = got.value.to_ratio();
        let (m, k) = target.to_integer_exp().unwrap();
        let m: BigInt = m.to_string().parse().unwrap();
        assert_eq!(
            a << (-k).max(0) as u32,
            (m * BigInt::from(b)) << k.max(0) as u32
        );
        assert_eq!(got.relation, relation);

        let lower = op.mpfr(bits + 96, &mp, MpRound::Down).0;
        let upper = op.mpfr(bits + 96, &mp, MpRound::Up).0;
        Self {
            x,
            mp,
            dec,
            target,
            lower,
            upper,
        }
    }

    // Both sides of the high-precision MPFR enclosure must give exactly
    // the same decimal string under each requested rounding direction.
    fn reference(&self, digits: usize, mode: MpRound) -> String {
        let a = self.lower.to_string_radix_round(10, Some(digits), mode);
        let b = self.upper.to_string_radix_round(10, Some(digits), mode);
        assert_eq!(a, b, "MPFR guard precision insufficient");
        a
    }

    fn same_target(&self, bits: u32, digits: usize) -> bool {
        [MpRound::Down, MpRound::Up].into_iter().all(|mode| {
            let endpoint = Float::parse(self.reference(digits, mode)).unwrap();
            Float::with_val_round(bits, endpoint, MpRound::Nearest).0 == self.target
        })
    }

    fn validate(&self, op: Op, digits: usize) {
        let cx = DecimalContext::new(digits).unwrap();
        for (mode, mp) in [
            (Rounding::HalfEven, MpRound::Nearest),
            (Rounding::Floor, MpRound::Down),
            (Rounding::Ceiling, MpRound::Up),
        ] {
            let (got, status) = op.decimal(cx.with_rounding(mode), &self.dec);
            assert_eq!(status, Status::INEXACT | Status::ROUNDED);
            let expected: Decimal = self.reference(digits, mp).parse().unwrap();
            assert_eq!(got, expected, "{op:?}({}) at {digits} digits", self.dec);
        }
    }
}

fn sample<T>(rows: &[Row], f: impl Fn(&Row) -> T) -> f64 {
    let start = Instant::now();
    let mut count = 0;
    loop {
        for row in rows {
            black_box(f(black_box(row)));
        }
        count += rows.len();
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= 50 {
            return elapsed.as_secs_f64() * 1.0e9 / count as f64;
        }
    }
}

fn measure(op: Op, rows: &[Row], bits: u32, digits: usize) {
    let lab = Context::new(bits, Round::NearestEven).unwrap();
    let decimal = DecimalContext::new(digits)
        .unwrap()
        .with_rounding(Rounding::HalfEven);
    let mut samples = [[0.0; 3]; 9];
    let mut order = [0, 1, 2];
    for row in &mut samples {
        for backend in order {
            row[backend] = match backend {
                0 => sample(rows, |r| op.lab(lab, &r.x)),
                1 => sample(rows, |r| op.mpfr(bits, &r.mp, MpRound::Nearest)),
                _ => sample(rows, |r| op.decimal(decimal, &r.dec)),
            };
        }
        order.rotate_left(1);
    }
    let [a, b, c] = [0, 1, 2].map(|backend| {
        let mut t = samples.map(|row| row[backend]);
        t.sort_unstable_by(f64::total_cmp);
        t[4]
    });
    println!("{bits},{digits},{op:?},{a:.1},{b:.1},{c:.1}");
}

fn run(check_only: bool) {
    if !check_only {
        println!("bits,decimal_digits,operation,lab_ns,rug_mpfr_ns,decimal_ns");
    }
    let mut checked = 0;
    for bits in WIDTHS {
        let cases =
            [Op::Exp, Op::Ln].map(|op| (op, op.inputs().map(|input| Row::new(op, bits, input))));
        // 0.30103 rounds log10(2) upward. Search the same decimal grid
        // for every argument of both operations at this target precision.
        let start = (bits * 30103).div_ceil(100000) as usize;
        let digits = (start..=start + 8)
            .find(|&d| {
                cases
                    .iter()
                    .all(|(_, rows)| rows.iter().all(|row| row.same_target(bits, d)))
            })
            .expect("decimal grid did not resolve the common binary target");
        for (op, rows) in &cases {
            for row in rows {
                row.validate(*op, digits);
                checked += 1;
            }
        }
        if !check_only {
            for (op, rows) in &cases {
                measure(*op, rows, bits, digits);
            }
        }
    }
    eprintln!(
        "Verified {checked} common binary targets and {} decimal results",
        checked * 3
    );
}

fn main() {
    run(std::env::args().any(|arg| arg == "--check"));
}

#[test]
fn common_grid() {
    run(true);
}
