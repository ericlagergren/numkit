// node tools/rational_wire.mjs > crates/numkit/tests/rational_wire.txt
// Columns: minimum component width in bits, reduced text, Postcard length,
// CBOR byte-string header and shared numkit body. Width 0 means reject.
//
// See SUPPORT.md, Rational serialization. Postcard uses an unsigned varint
// for byte counts. RFC 8949 sections 3 and 4.2.1 give the shortest CBOR head.

const byte = x => x.toString(16).padStart(2, "0");
function octets(n) {
    if (n === 0n) return "";
    const s = n.toString(16);
    return s.length % 2 ? "0" + s : s;
}
const long = n => n.toString(16).padStart(16, "0");

function emit(width, text, body) {
    const size = body.length / 2;
    if (!Number.isInteger(size) || size >= 16384) throw Error("unexpected size");
    const postcard = size < 128 ? byte(size) : byte(128 + size % 128) + byte(size >> 7);
    const cbor = size < 24 ? byte(64 + size)
        : size < 256 ? "58" + byte(size) : "59" + byte(size >> 8) + byte(size % 256);
    console.log(width, text, postcard, cbor, body);
}

function ratio(n, d = 1n) {
    const negative = n < 0n;
    if (negative) n = -n;
    let a = n, b = d;
    while (b) [a, b] = [b, a % b];
    n /= a;
    d /= a;
    const ns = octets(n), count = ns.length / 2;
    const header = byte((negative ? 128 : 0) + Math.min(count, 127));
    const body = header + (count < 127 ? "" : long(count)) + ns + octets(d);
    // Signed numerators include the negative endpoint.
    let bits = d.toString(2).length;
    while (n >= (1n << BigInt(bits - 1)) + BigInt(negative)) ++bits;
    const text = (negative ? "-" : "") + n + (d === 1n ? "" : "/" + d);
    emit(bits, text, body);
}

ratio(0n);
ratio(-6n, 9n);
for (const bits of [32n, 64n, 128n, 256n]) {
    const next = 1n << bits;
    ratio(-(next / 2n), next - 1n);
    ratio(next / 2n, next - 1n);
    ratio(1n, next);
}

// Cross the CBOR 23/24 and 255/256 boundaries using denominator bytes only.
const power = size => 1n << BigInt(8 * (size - 1));
for (const size of [21, 22, 253, 254]) ratio(1n, power(size));
// The body length crosses 127/128 before the numerator needs a long header.
for (const size of [125, 126, 127, 128]) {
    ratio((size % 2 ? 1n : -1n) * (power(size) + 1n), 3n);
}

// Preserve valid outer framing for each noncanonical inner value.
const mag = octets(power(127));
const header = "7f" + long(127);
for (const body of [
    "8001", // negative zero
    "010100", // zero denominator
    "810204", // unreduced -2/4
    "7f" + long(126) + octets(power(126)) + "01", // long form too soon
    "ff" + long(127) + "00" + octets(power(126)) + "01", // padded numerator
    header + mag, // missing denominator
    header + mag + "0001", // padded denominator
    header + mag + "02", // common factor
    "ff" + long(128) + mag + "01", // length consumes the denominator
    "7fffffffffffffffff0101", // u64::MAX length
]) emit(0, "-", body);
