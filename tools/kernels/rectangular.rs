// Appended only to a disposable copy of the decimal radix module.
#[cfg(test)]
mod rectangular_probe {
    use std::{hint::black_box, time::Instant};

    use super::{
        BASE, LimbScratch, clear, divide_digit, ntt, product, recursive, school, sub,
        transform_len, update, use_transform, write_planned,
    };

    // Two blocks by three blocks. Evaluate at 0, 1, -1 and infinity.
    fn asymmetric(z: &mut [u64], a: &[u64], b: &[u64], s: &mut [u64]) {
        let h = a.len() / 2;
        let e = h + 1;
        let (odd, s) = s.split_at_mut(2 * e);
        let (even, s) = s.split_at_mut(2 * e);
        let (x, s) = s.split_at_mut(e);
        let (y, s) = s.split_at_mut(e);
        recursive::eval::<1>(x, a, h);
        recursive::eval::<1>(y, b, h);
        product(odd, x, y, s);
        let neg = recursive::eval::<-1>(x, a, h) ^ recursive::eval::<-1>(y, b, h);
        product(even, x, y, s);
        if neg {
            let mut borrow = false;
            for (v, &o) in even.iter_mut().zip(odd.iter()) {
                (*v, borrow) = sub(o, *v, borrow);
            }
            assert!(!borrow);
        } else {
            assert!(!update::<false>(even, odd));
        }
        let mut r = 0;
        for v in even.iter_mut().rev() {
            (*v, r) = divide_digit::<2>(r, *v);
        }
        assert_eq!(r, 0);
        assert!(!update::<true>(odd, even));
        let (lo, rest) = z.split_at_mut(2 * h);
        let (gap, hi) = rest.split_at_mut(h);
        product(lo, &a[..h], &b[..h], s);
        product(hi, &a[h..], &b[2 * h..], s);
        clear(gap);
        assert!(!update::<true>(even, lo));
        assert!(!update::<true>(odd, hi));
        assert!(!update::<false>(&mut z[h..], odd));
        assert!(!update::<false>(&mut z[2 * h..], even));
    }

    #[test]
    fn rectangular_shapes() {
        let mut seed = 917203u64;
        let mut words = |m| {
            (0..m)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    seed % BASE
                })
                .collect::<Vec<_>>()
        };
        for n in [32, 64, 128, 256, 512, 1024, 2048, 4096] {
            let a = words(n);
            let b = words(3 * n / 2);
            let mut z = vec![0; a.len() + b.len()];
            let mut work = LimbScratch::default();
            let mut roots = Vec::new();
            if use_transform(n) {
                roots.resize(3 * transform_len(n), 0);
                ntt::prepare(&mut roots);
            }
            let mut scratch = vec![0; 20 * n];
            let mut expected = z.clone();
            school(&mut expected, &a, &b);
            for i in 0..9 {
                for j in 0..3 {
                    let k = (i + j) % 3;
                    let mut run = || {
                        z.fill(0);
                        let (a, b) = (black_box(&a), black_box(&b));
                        match k {
                            0 => write_planned(&mut z, a, b, &mut work, &roots),
                            1 => school(&mut z, a, b),
                            _ => asymmetric(&mut z, a, b, &mut scratch),
                        }
                        black_box(&z);
                    };
                    run();
                    let reps = (2_000_000 / (n * n)).clamp(1, 2048);
                    let start = Instant::now();
                    for _ in 0..reps {
                        run();
                    }
                    let elapsed = start.elapsed().as_nanos() / reps as u128;
                    assert_eq!(z, expected);
                    std::println!("shape,{n},{k},{elapsed}");
                }
            }
        }
    }
}
