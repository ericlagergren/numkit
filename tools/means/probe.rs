//! Measure prepared means. Checked projections, parsing and output are untimed.

#[cfg(count)]
#[path = "../noalloc/src/counter.rs"]
mod counter;

use std::{
    hint::black_box,
    io::{self, BufRead},
};

use numkit::{Context, Decimal, Fixed128, Fixed256, Rounding, Scaled128, Scaled256, Status};

#[derive(Clone, Copy)]
struct Case<'a> {
    precision: usize,
    gap: i32,
    op: &'a str,
    api: &'a str,
}

struct Row {
    a: i128,
    b: i128,
    coefficient: String,
    scale: i32,
}

fn prepare(text: &[String], case: Case<'_>) -> (Vec<Row>, u64) {
    let mut fingerprint = 0_u64;
    let mut inputs = Vec::new();
    for line in text {
        let cols: Vec<_> = line.split_ascii_whitespace().collect();
        let [p, gap, op, a, b, c, s] = cols[..] else {
            panic!("invalid reference row")
        };
        if p.parse::<usize>().unwrap() != case.precision
            || gap.parse::<i32>().unwrap() != case.gap
            || op != case.op
        {
            continue;
        }
        for byte in line.bytes() {
            fingerprint = fingerprint.rotate_left(5) ^ u64::from(byte);
        }
        inputs.push(Row {
            a: a.parse().unwrap(),
            b: b.parse().unwrap(),
            coefficient: c.to_owned(),
            scale: s.parse().unwrap(),
        });
    }
    assert_eq!(inputs.len(), 64);
    (inputs, fingerprint)
}

#[inline(never)]
fn sample<T>(inputs: &[(T, T)], repeats: usize, op: &mut impl FnMut(&T, &T) -> T) {
    for _ in 0..repeats {
        for (x, y) in black_box(inputs) {
            black_box(op(black_box(x), black_box(y)));
        }
    }
}

fn measure<T>(
    run: usize,
    case: Case<'_>,
    text: &[String],
    make: impl Fn(i128, i32) -> T,
    mut op: impl FnMut(&T, &T) -> T,
    verify: impl Fn(T, &Row),
) {
    let (rows, fingerprint) = prepare(text, case);
    let inputs: Vec<_> = rows
        .iter()
        .map(|r| (make(r.a, 6 + case.gap), make(r.b, 6)))
        .collect();
    for ((a, b), r) in inputs.iter().zip(&rows) {
        verify(op(a, b), r);
    }
    let repeats = if cfg!(count) || case.op == "agm" {
        2
    } else {
        128
    };
    let calls = inputs.len() * repeats;
    let Case {
        precision: p,
        gap,
        op: name,
        api,
    } = case;
    #[cfg(count)]
    {
        use std::sync::atomic::Ordering::Relaxed;
        let live = counter::LIVE.load(Relaxed);
        counter::PEAK.store(live, Relaxed);
        let start = counter::calls();
        sample(&inputs, repeats, &mut op);
        let allocations = counter::calls() - start;
        let bytes = counter::PEAK.load(Relaxed) - live;
        assert_eq!(counter::LIVE.load(Relaxed), live);
        if api != "context" {
            assert_eq!((allocations, bytes), (0, 0));
        }
        println!(
            "count,{run},{p},{gap},{name},{api},{calls},0,{allocations},{bytes},{fingerprint}"
        );
    }
    #[cfg(not(count))]
    {
        let start = std::time::Instant::now();
        sample(&inputs, repeats, &mut op);
        let ns = start.elapsed().as_nanos();
        println!("time,{run},{p},{gap},{name},{api},{calls},{ns},0,0,{fingerprint}");
    }
}

fn words(digits: &str) -> [u64; 4] {
    digits.parse::<Fixed256<0>>().unwrap().raw()
}

fn bench(run: usize, case: Case<'_>, text: &[String]) {
    macro_rules! fixed {
        ($ty:ty,$make:expr,$check:expr) => {
            measure(
                run,
                case,
                text,
                $make,
                |a: &$ty, b: &$ty| {
                    match case.op {
                        "geometric" => a.checked_geometric_mean(*b, Rounding::HalfEven),
                        "harmonic" => a.checked_harmonic_mean(*b, Rounding::HalfEven),
                        "agm" => a.checked_arithmetic_geometric_mean(*b, Rounding::HalfEven),
                        _ => unreachable!(),
                    }
                    .expect("decided")
                },
                $check,
            )
        };
    }
    match (case.api, case.precision) {
        ("fixed", 38) => fixed!(
            Fixed128<37>,
            |m, s| {
                assert_eq!(s, 6);
                Fixed128::<37>::from_raw(m * 10i128.pow(31))
            },
            |v, r| assert_eq!(
                (v.raw(), 37),
                (r.coefficient.parse::<i128>().unwrap(), r.scale)
            )
        ),
        ("fixed", 77) => fixed!(
            Fixed256<76>,
            |m, s| {
                assert_eq!(s, 6);
                Fixed256::<76>::from_raw(words(&format!("{m}{}", "0".repeat(70))))
            },
            |v, r| assert_eq!((v.raw(), 76), (words(&r.coefficient), r.scale))
        ),
        ("scaled", 38) => fixed!(Scaled128, Scaled128::new, |v, r| assert_eq!(
            (v.coefficient(), v.scale()),
            (r.coefficient.parse::<i128>().unwrap(), r.scale)
        )),
        ("scaled", 77) => fixed!(Scaled256, Scaled256::from_i128, |v, r| assert_eq!(
            (v.coefficient(), v.scale()),
            (words(&r.coefficient), r.scale)
        )),
        ("context", p) => {
            let mut cx = Context::new(p).unwrap().with_rounding(Rounding::HalfEven);
            measure(
                run,
                case,
                text,
                Decimal::new,
                |a, b| match case.op {
                    "geometric" => cx.geometric_mean(a, b),
                    "harmonic" => cx.harmonic_mean(a, b),
                    "agm" => cx.arithmetic_geometric_mean(a, b),
                    _ => unreachable!(),
                },
                |v, r| {
                    let expected = format!("{}E-{}", r.coefficient, r.scale)
                        .parse::<Decimal>()
                        .unwrap();
                    assert!(v.total_cmp(&expected).is_eq(), "{v} != {expected}");
                },
            );
            assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
        }
        _ => unreachable!(),
    }
}

fn main() {
    let run = std::env::args().nth(1).unwrap().parse::<usize>().unwrap();
    let text: Vec<_> = io::stdin()
        .lock()
        .lines()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(text.len(), 768);
    let mut cases = Vec::new();
    for precision in [38, 77] {
        for gap in [0, 150] {
            for op in ["geometric", "harmonic", "agm"] {
                for api in ["context", "scaled", "fixed"] {
                    if gap == 0 || api != "fixed" {
                        cases.push(Case {
                            precision,
                            gap,
                            op,
                            api,
                        });
                    }
                }
            }
        }
    }
    let start = run * 7 % cases.len();
    cases.rotate_left(start);
    if run % 2 == 0 {
        cases.reverse();
    }
    for case in cases {
        bench(run, case, &text);
    }
}
