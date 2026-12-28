// node tools/exponent_words.mjs > crates/numkit/tests/exponent_words.txt
// Positive big-endian words: maximum finite, infinity, zero at Etop,
// least subnormal and zero at Etiny. The test sets the sign bit separately.
//
// IEEE 754-2019 section 3.5 defines decimal32, decimal64 and decimal128.
// Apply the same field formulas to numkit's 96- and 256-bit extensions.

for (const width of [32n, 64n, 96n, 128n, 256n]) {
    const precision = 9n * width / 32n - 2n;
    const w = width / 16n + 6n; // exponent bits
    const c = width - 1n - w;
    const max = 10n ** precision - 1n;
    // The two high bits of a finite biased exponent range from 00 to 10.
    const top = (3n << (w - 2n)) - 1n;
    const infinity = 30n << (width - 6n);

    // The long BID form supplies the leading 100 of the coefficient
    // implicitly and moves the exponent down by two places.
    const bidMax = max < (1n << c)
        ? (top << c) | max
        : (3n << (width - 3n)) | (top << (c - 2n)) | (max - (1n << c));
    const bidZero = top << c;

    // DPD combinations 11101 and 10000 pair the exponent prefix 10
    // with leading digit 9 or 0. Each canonical 999 declet is 0011111111.
    const tail = 10n * (precision - 1n) / 3n;
    const lowExponent = ((1n << (w - 2n)) - 1n) << tail;
    const nines = 255n * ((1n << tail) - 1n) / 1023n;
    const dpdMax = (29n << (width - 6n)) | lowExponent | nines;
    const dpdZero = (16n << (width - 6n)) | lowExponent;

    const hex = word => word.toString(16).padStart(Number(width / 4n), "0");
    for (const [tag, largest, zero] of [["Bid", bidMax, bidZero], ["Dpd", dpdMax, dpdZero]]) {
        console.log(tag + width, ...[largest, infinity, zero, 1n, 0n].map(hex));
    }
}
