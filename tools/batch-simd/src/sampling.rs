//! Shared alignment, ordering and CSV format for both column drivers.

const PAIRS: usize = 20;
type Samples = [[u128; 4]; PAIRS];

pub fn view<T>(storage: &mut [T], n: usize, shift: usize) -> &mut [T] {
    let start = storage.as_ptr().align_offset(32) + shift;
    let result = &mut storage[start..start + n];
    assert_eq!(result.as_ptr().addr() % 32, shift * size_of::<T>());
    result
}

pub fn trials<F: Copy>(
    methods: [F; 4],
    count: usize,
    mut time: impl FnMut(F, usize) -> u128,
) -> Samples {
    for f in methods {
        time(f, count.div_ceil(8));
    }
    let mut samples = [[0; 4]; PAIRS];
    // Rotate through all four starting positions, reversing every four trials.
    for (trial, row) in samples.iter_mut().enumerate() {
        for j in 0..4 {
            let i = (trial + if trial & 4 == 0 { j } else { 3 - j }) % 4;
            row[i] = time(methods[i], count);
        }
    }
    samples
}

pub fn header() {
    println!("seed,bits,op,n,shift,fail,input,calls,scalar_ns,public_ns,plain_ns,explicit_ns");
}

pub fn write(samples: Samples) {
    for i in 0..4 {
        print!(",{}", samples.map(|row| row[i].to_string()).join(" "));
    }
    println!();
}
