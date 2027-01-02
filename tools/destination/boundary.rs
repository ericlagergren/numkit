//! Standalone coefficient boundary probe. See README.md.
use std::hint::black_box;

use numkit::{Context, Decimal, Scratch};

#[cfg(count)]
mod counting;

fn measure<T>(name: &str, mut f: impl FnMut() -> T) {
    // Warm the destination first. Each observation is a complete cycle.
    black_box(f());
    #[cfg(count)]
    {
        counting::take();
        for _ in 0..1000 {
            black_box(f());
        }
        let calls = counting::take();
        println!("{name},{calls}");
    }
    #[cfg(not(count))]
    {
        let mut n = 256;
        loop {
            let start = std::time::Instant::now();
            for _ in 0..n {
                black_box(f());
            }
            let elapsed = start.elapsed();
            if elapsed.as_millis() >= 8 {
                println!("{name},{:.3}", elapsed.as_secs_f64() * 1e9 / n as f64);
                break;
            }
            n *= 2;
        }
    }
}

fn main() {
    let one = Decimal::ONE;
    let two = Decimal::from(2);
    let edge = Decimal::from(u128::MAX);
    let mut recovered = &edge + &one;
    recovered -= &Decimal::from(3);
    assert_eq!(recovered.mantissa(), Some(u128::MAX - 2));
    let mut ctx = Context::new(60).unwrap();
    for (name, start) in [
        ("small", Decimal::from(12345)),
        ("below", &edge - &two),
        ("recovered", recovered),
        ("u128", edge.clone()),
        ("above", &edge + &two),
        ("57digits", "9".repeat(57).parse().unwrap()),
        ("large", "7".repeat(100).parse().unwrap()),
    ] {
        // Cloning can compact a value. Measure the original storage history.
        let mut x = start;
        let expected = x.clone();
        measure(&format!("assign-{name}"), || {
            x += black_box(&one);
            x -= black_box(&one);
            black_box(&x);
        });
        assert_eq!(x.total_cmp(&expected), std::cmp::Ordering::Equal);
        let start = x;
        measure(&format!("clone-{name}"), || black_box(&start).clone());
        measure(&format!("add-{name}"), || {
            ctx.add(black_box(&start), black_box(&one))
        });
        measure(&format!("mul-{name}"), || {
            ctx.mul(black_box(&start), black_box(&two))
        });
        measure(&format!("div-{name}"), || {
            ctx.div(black_box(&start), black_box(&two))
        });
    }
    // Returning to the overlap differs from dropping below the lower limit.
    let mut x = edge.clone();
    measure("burst", || {
        x += black_box(&one);
        x -= black_box(&two);
        x += black_box(&one);
        black_box(&x);
    });
    assert_eq!(x.mantissa(), Some(u128::MAX));
    let jump = format!("1{}", "0".repeat(57));
    let jump = jump.parse::<Decimal>().unwrap();
    let mut x = edge.clone();
    measure("jump", || {
        x += black_box(&jump);
        x -= black_box(&jump);
        black_box(&x);
    });
    assert_eq!(x.total_cmp(&edge), std::cmp::Ordering::Equal);
    let low = Decimal::from(10u128.pow(38) - 1);
    let mut x = low.clone();
    measure("cross-both", || {
        x += black_box(&jump);
        x -= black_box(&jump);
        black_box(&x);
    });
    assert_eq!(x.total_cmp(&low), std::cmp::Ordering::Equal);

    let mut compact = Context::new(34).unwrap();
    // Fresh operands keep storage history out of the common-path controls.
    let a = Decimal::new(1_234_567_890_123_456, 4);
    let b = Decimal::new(98_765_432_101, 4);
    let c = Decimal::new(137, 2);
    measure("add-fresh", || compact.add(black_box(&a), black_box(&b)));
    measure("sub-fresh", || compact.sub(black_box(&a), black_box(&b)));
    measure("mul-fresh", || compact.mul(black_box(&a), black_box(&b)));
    measure("div-fresh", || compact.div(black_box(&a), black_box(&b)));
    measure("div-exact", || compact.div(black_box(&a), black_box(&two)));
    measure("add-gap", || compact.add(black_box(&a), black_box(&c)));

    let a = "7".repeat(34).parse::<Decimal>().unwrap();
    measure("mul-34", || compact.mul(black_box(&a), black_box(&a)));
    measure("div-34", || compact.div(black_box(&a), black_box(&two)));
    measure("add-34", || compact.add(black_box(&a), black_box(&one)));

    let mut x = edge.clone();
    measure("mul-div", || {
        let product = ctx.mul(black_box(&x), black_box(&two));
        x = ctx.div(black_box(&product), black_box(&two));
        black_box(&x);
    });
    assert_eq!(x.total_cmp(&edge), std::cmp::Ordering::Equal);

    let high = &edge + &one;
    let mut dst = Decimal::ZERO;
    measure("add-sub-into", || {
        black_box(ctx.add_into(&mut dst, black_box(&edge), &one));
        black_box(ctx.sub_into(&mut dst, black_box(&high), &one));
    });
    assert_eq!(dst.total_cmp(&edge), std::cmp::Ordering::Equal);

    // Copying and rounding can cross the boundary even without arithmetic.
    measure("clone-from", || {
        dst.clone_from(black_box(&high));
        black_box(&dst);
        dst.clone_from(black_box(&edge));
        black_box(&dst);
    });
    assert!(dst.total_cmp(&edge).is_eq());
    measure("round-into", || {
        black_box(ctx.round_into(&mut dst, black_box(&high)));
        black_box(ctx.round_into(&mut dst, black_box(&edge)));
    });
    assert!(dst.total_cmp(&edge).is_eq());
    let mut wide = Decimal::ZERO;
    measure("round-separate", || {
        black_box(ctx.round_into(&mut wide, black_box(&high)));
        black_box(ctx.round_into(&mut dst, black_box(&edge)));
    });
    assert!(wide.total_cmp(&high).is_eq());
    assert!(dst.total_cmp(&edge).is_eq());

    let mut shifted = Decimal::from_parts(false, u128::MAX.into(), -6).unwrap();
    let initial = shifted.clone();
    measure("assign-gap", || {
        shifted += black_box(&one);
        shifted -= black_box(&one);
        black_box(&shifted);
    });
    assert!(shifted.total_cmp(&initial).is_eq());
    let mut small = Decimal::from(12345);
    measure("add-remainder", || {
        small += black_box(&jump);
        small %= black_box(&jump);
        black_box(&small);
    });
    assert!(small.total_cmp(&Decimal::from(12345)).is_eq());

    let mut x = edge.clone();
    measure("quantize", || {
        let scaled = ctx.quantize(black_box(&x), 1);
        x = ctx.quantize(black_box(&scaled), 0);
        black_box(&x);
    });
    assert!(x.total_cmp(&edge).is_eq());
    measure("quantize-reduce", || {
        let scaled = ctx.quantize(black_box(&x), 1);
        x = ctx.reduce(black_box(&scaled));
        black_box(&x);
    });
    assert!(x.total_cmp(&edge).is_eq());
    let mut neighbors = Context::new(39).unwrap();
    measure("next-pair", || {
        let next = neighbors.next_plus(black_box(&x));
        x = neighbors.next_minus(black_box(&next));
        black_box(&x);
    });
    assert!(x.total_cmp(&edge).is_eq());

    let mut scratch = Scratch::new();
    let mut product = Decimal::ZERO;
    measure("mul-div-scratch", || {
        ctx.mul_into_with_scratch(&mut product, black_box(&dst), &two, &mut scratch);
        ctx.div_into_with_scratch(&mut dst, black_box(&product), &two, &mut scratch);
        black_box(&dst);
    });
    assert_eq!(dst.total_cmp(&edge), std::cmp::Ordering::Equal);

    // Separate temporary costs from repeated growth of a result buffer.
    for p in [60, 71] {
        let mut ctx = Context::new(p).unwrap();
        measure(&format!("add-sub-separate-{p}"), || {
            ctx.add_into(&mut wide, black_box(&dst), &one);
            ctx.sub_into(&mut dst, black_box(&wide), &one);
            black_box(&dst);
        });
        assert!(wide.total_cmp(&high).is_eq());
        assert!(dst.total_cmp(&edge).is_eq());
        assert!(ctx.status().is_empty());
        measure(&format!("mul-scratch-{p}"), || {
            black_box(ctx.mul_into_with_scratch(
                &mut product,
                black_box(&edge),
                &two,
                &mut scratch,
            ));
        });
        measure(&format!("div-scratch-{p}"), || {
            black_box(ctx.div_into_with_scratch(&mut dst, black_box(&product), &two, &mut scratch));
        });
        assert_eq!(dst.total_cmp(&edge), std::cmp::Ordering::Equal);
    }
}
