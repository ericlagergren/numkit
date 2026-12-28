// node tools/complex_decimal_powers.mjs > crates/numkit/tests/complex_decimal_powers.txt
// Independent principal powers. Evaluate both coordinates with BigInt
// fixed-point series at two scales, then shorten to 100 significant
// digits with 05UP so the tests can round to at most 68 digits.

const inputs = [
    "2 3 0.25 0",
    "-2 3 -0.75 -0",
    "4 -3 0.2 1.3",
    "-4 -3 1.2 -0.8",
    "0.6 0.8 -2.5 3",
    "0.125 -1.5 3.125 0.75",
    "7.5 0.75 -0.3 -3",
    "1 1.25 0 1",
    "2 -0 0.3 2",
    "0 3 -0.125 1.5",
    "0 -3 -0.125 1.5",
    "1 1e-60 0.375 0",
    "-1 1e-60 1.5 0",
    "-1 -1e-60 1.5 0",
    "-1 0 1e-65 0",
    "-1 -0 1e-65 0",
    "0 1 1e-65 0",
    "0 -1 1e-65 0",
];
for (const y of ["0", "-0"]) {
    for (const x of ["-1", "-2"]) {
        inputs.push(`${x} ${y} 0.375 1`, `${x} ${y} -0.375 0`);
    }
    inputs.push(`-1 ${y} 1.${"0".repeat(79)}1 0`);
}
for (const y of ["1", "-1"]) {
    inputs.push(`0 ${y} ${"9".repeat(120)}.125 0.75`);
    inputs.push(`0 ${y} -${"9".repeat(120)}.125 0`);
}

function evaluate(places) {
    const unit = 10n ** BigInt(places);
    function parse(token) {
        const [digits, e = "0"] = token.split("e");
        const [whole, fraction = ""] = digits.split(".");
        return BigInt(whole + fraction) * 10n ** BigInt(places + Number(e) - fraction.length);
    }
    function shorten(x) {
        const a = x < 0n ? -x : x;
        const exp = a.toString().length - 100;
        if (exp < 1) throw new Error("zero or insufficient digits");
        const step = 10n ** BigInt(exp);
        let m = a / step;
        if (a % step && !(m % 5n)) m++;
        return `${x < 0n ? -m : m}e${exp - places}`;
    }
    function sqrt(x) {
        let v = 10n ** BigInt(Math.ceil(x.toString().length / 2));
        for (;;) {
            const next = (v + x / v) / 2n;
            if (next >= v) return v;
            v = next;
        }
    }
    // atan or atanh for arguments of magnitude at most one, using
    // eight half-angle reductions before the odd power series.
    function inverse(x, circular) {
        const sign = circular ? 1n : -1n;
        for (let i = 0; i < 8; i++) {
            x = x * unit / (unit + sqrt(unit * unit + sign * x * x));
        }
        let sum = x;
        for (let n = 3n, t = x; t; n += 2n) {
            t = -sign * t * x * x / unit / unit;
            sum += t / n;
        }
        return 256n * sum;
    }
    const pi = 4n * inverse(unit, true);
    const ln2 = 2n * inverse(unit / 3n, false);
    function angle(x, y) {
        if (x < 0n) return pi - angle(-x, y);
        if (y > x) return pi / 2n - angle(y, x);
        return inverse(y * unit / x, true);
    }
    function log(a, b) {
        if (a < b) return -log(b, a);
        let n = 0n;
        while (a >= 2n * b) {
            b *= 2n;
            n++;
        }
        return n * ln2 + 2n * inverse((a - b) * unit / (a + b), false);
    }
    // Sum directly after reducing the angle to (-2 pi, 2 pi).
    function trig(x, odd) {
        x %= 2n * pi;
        let sum = odd ? x : unit;
        for (let n = odd ? 3n : 2n, t = sum; t; n += 2n) {
            t = -t * x * x / unit / unit / n / (n - 1n);
            sum += t;
        }
        return sum;
    }
    function exp(x) {
        let sum = unit;
        for (let n = 1n, t = unit; t; n++) {
            t = t * x / unit / n;
            sum += t;
        }
        return sum;
    }
    return inputs.map(row => {
        const tokens = row.split(" ");
        const [x, y, p, q] = tokens.map(parse);
        const l = log(x * x + y * y, unit * unit) / 2n;
        const a = angle(x, y < 0n ? -y : y) * (tokens[1].startsWith("-") ? -1n : 1n);
        const r = exp((p * l - q * a) / unit);
        const t = (q * l + p * a) / unit;
        return [row, shorten(r * trig(t, false) / unit), shorten(r * trig(t, true) / unit)].join(" ");
    });
}

const first = evaluate(380);
const second = evaluate(580);
for (let i = 0; i < first.length; i++) {
    if (first[i] !== second[i]) throw new Error(inputs[i]);
    console.log(first[i]);
}
