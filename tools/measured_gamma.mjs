// node tools/measured_gamma.mjs > crates/numkit/tests/real/gamma.txt
// Enclose the integral of t^(n-1) exp(-t)/(n-1)! by integrating
// the alternating exponential series. Track lower and upper integer
// bounds in units of 10^-places, including cancellation and truncation.

const probes = [
    [1, "1e-80"], [1, "0.5"], [1, "1"], [1, "1.0001"], [1, "10"], [1, "1000"],
    [2, "1e-16"], [2, "1.9999"], [2, "2"], [2, "2.0001"], [2, "50"],
    [7, "0.125"], [7, "6.99"], [7, "7"], [7, "7.01"], [7, "70"],
    [32, "1"], [32, "16"], [32, "32"], [32, "64"],
    [64, "1e-120"], [64, "1"], [64, "63.9999"], [64, "64"], [64, "64.0001"],
    [64, "128"], [64, "1000"],
];

function ratio(t) {
    const [digits, exponent = "0"] = t.split("e");
    const [integer, fraction = ""] = digits.split(".");
    const scale = fraction.length - Number(exponent);
    return [BigInt(integer + fraction), 10n ** BigInt(scale), scale];
}

const ceil = (x, y) => (x + y - 1n) / y;

function integrate(shape, t) {
    const n = BigInt(shape);
    const [x, d, scale] = ratio(t);
    const places = 256 + Number(x / d) + shape * scale;
    const unit = 10n ** BigInt(places);
    let factorial = 1n;
    for (let k = 2n; k <= n; k++) factorial *= k;
    const first = unit * x ** n;
    const divisor = factorial * d ** n;
    let low = first / divisor;
    let high = ceil(first, divisor);
    let a = low;
    let b = high;
    for (let j = 1n; ; j++) {
        if (j > 10000n) throw new Error("series exhausted");
        const num = x * (n + j - 1n);
        const den = d * j * (n + j);
        low = low * num / den;
        high = ceil(high * num, den);
        // From here on the absolute terms decrease. The remainder
        // lies between zero and the signed first omitted term.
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
