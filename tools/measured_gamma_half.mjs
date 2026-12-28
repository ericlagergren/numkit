// node tools/measured_gamma_half.mjs > crates/numkit/tests/real/gamma_half.txt
// Integrate the alternating exponential series with directed integer
// arithmetic. Inputs are n and x, where the gamma shape is n + 1/2.

const probes = [
    [0, "1e-80"], [0, "0.4999"], [0, "0.5"], [0, "0.5001"], [0, "1"],
    [0, "63.9999"], [0, "64"], [1, "1e-16"], [1, "1.5"], [1, "64"],
    [7, "0.125"], [7, "7.4999"], [7, "7.5"], [7, "7.5001"], [7, "64"],
    [31, "1"], [31, "31.5"], [31, "64"],
    [63, "1e-120"], [63, "1"], [63, "63.4999"], [63, "63.5"], [63, "63.5001"], [63, "64"],
];

const ceil = (x, y) => (x + y - 1n) / y;
const scalePi = 10n ** 240n;

function atanReciprocal(q) {
    let a = 0n;
    let b = 0n;
    let power = q;
    for (let j = 0n; ; j++) {
        const den = (2n * j + 1n) * power;
        const lo = scalePi / den;
        const hi = ceil(scalePi, den);
        if (j % 2n) {
            a -= hi;
            b -= lo;
        } else {
            a += lo;
            b += hi;
        }
        // When lo = 0 this step includes the full alternating remainder.
        if (!lo) return [a, b];
        power *= q * q;
    }
}

const [a5, b5] = atanReciprocal(5n);
const [a239, b239] = atanReciprocal(239n);
const piLo = 16n * a5 - 4n * b239;
const piHi = 16n * b5 - 4n * a239;

function isqrt(n) {
    let x = 1n << BigInt(Math.ceil(n.toString(2).length / 2));
    for (;;) {
        const y = (x + n / x) / 2n;
        if (y >= x) return x;
        x = y;
    }
}

function integrate(shape, t) {
    const n = BigInt(shape);
    const [digits, exponent = "0"] = t.split("e");
    const [integer, fraction = ""] = digits.split(".");
    const scale = fraction.length - Number(exponent);
    const x = BigInt(integer + fraction);
    const d = 10n ** BigInt(scale);
    const places = 256 + (shape + 1) * scale;
    const unit = 10n ** BigInt(places);
    const radicand = unit * unit * x * scalePi;
    const rootLo = isqrt(radicand / (d * piHi));
    const rootHi = isqrt(radicand / (d * piLo)) + 1n;
    // First integral term is 2^(n+1) x^n sqrt(x/pi) / (2n+1)!!.
    let den = d ** n;
    for (let k = 1n; k <= 2n * n + 1n; k += 2n) den *= k;
    const num = 2n * (2n * x) ** n;
    let low = rootLo * num / den;
    let high = ceil(rootHi * num, den);
    let a = low;
    let b = high;
    for (let j = 1n; ; j++) {
        if (j > 2000n) throw new Error("series exhausted");
        const m = 2n * (n + j);
        low = low * x * (m - 1n) / (d * j * (m + 1n));
        high = ceil(high * x * (m - 1n), d * j * (m + 1n));
        if (j * d >= 2n * x && high <= 2n) {
            if (j % 2n) a -= high;
            else b += high;
            break;
        }
        if (j % 2n) {
            a -= high;
            b -= low;
        } else {
            a += low;
            b += high;
        }
    }
    function shorten(lo, hi) {
        if (lo <= 0n || hi < lo || (hi - lo) * 10n ** 110n >= lo) {
            throw new Error("insufficient working precision");
        }
        const power = lo.toString().length - 100;
        const step = 10n ** BigInt(power);
        const e = power - places;
        return [`${lo / step}e${e}`, `${ceil(hi, step)}e${e}`];
    }
    return [...shorten(a, b), ...shorten(unit - b, unit - a)];
}

for (const [n, t] of probes) {
    console.log(n, t, ...integrate(n, t));
}
