// Independent high-precision checks for complex Decimal inverses.
// node tools/complex_decimal_sines.mjs > crates/numkit/tests/complex_decimal_sines.txt
// Only BigInt arithmetic is needed for the numerical calculations.

const inputs = [
    ["0.6", "0.8"], ["0.125", "-0.25"], ["-0.75", "1.25"],
    ["3", "-4"], ["-7", "-0.17"], ["-9", "7.25"],
    ["-1", "-1e-120"], ["1", "1e-120"], ["2", "-1e-90"],
    ["0.25", "-1e-80"], ["-1e-80", "0.25"], ["1e-24", "1e-24"],
    ["1.00000000000000000000001", "-1e-33"],
    ["-0.99999999999999999999999", "1e-33"],
    ["2e200", "-3e200"], ["-7e-3", "3e140"],
    ["2e800", "-3e800"], ["-2e800", "3e800"], ["-7e800", "-5e800"], ["3e800", "4e800"],
];
for (const z of ["0", "-0"]) {
    for (const t of ["-2", "-1", "-0.5", "0", "0.5", "1", "2"]) {
        inputs.push([t, z]);
        if (t !== z) inputs.push([z, t]);
    }
}
inputs.push(["-0", "-0"]);

function reference(places, useSquareRoot) {
    const one = 10n ** BigInt(places);
    const square = x => x * x / one;
    const abs = x => x < 0n ? -x : x;
    const hypot = (x, y) => root(square(x) + square(y));

    function read(s) {
        const [x, e = "0"] = s.split("e");
        const decimals = (x.split(".")[1] || "").length;
        return BigInt(x.replace(".", "")) * 10n ** BigInt(places + Number(e) - decimals);
    }

    // Integer Newton iteration, starting above the square root.
    function root(x) {
        if (x < 0n) throw new RangeError("negative radicand");
        if (x === 0n) return x;
        const a = x * one;
        let b = 1n << BigInt(Math.ceil(a.toString(2).length / 2));
        for (;;) {
            const next = (b + a / b) / 2n;
            if (next >= b) return b;
            b = next;
        }
    }

    // atan and atanh by their odd power series on small arguments.
    function series(z, sign) {
        const ratio = sign * square(z);
        let sum = z;
        for (let k = 3n; z !== 0n; k += 2n) {
            z = z * ratio / one;
            sum += z / k;
        }
        return sum;
    }

    const pi = 16n * series(one / 5n, -1n) - 4n * series(one / 239n, -1n);
    function angle(y, x) {
        if (!y) return x < 0n ? pi : 0n;
        if (y < 0n) return -angle(-y, x);
        if (!x) return pi / 2n;
        if (x < 0n) return pi - angle(y, -x);
        if (y > x) return pi / 2n - angle(x, y);
        let a = y * one / x;
        for (let i = 0; i < 5; i++) a = a * one / (one + hypot(one, a));
        return 32n * series(a, -1n);
    }

    function logNear(x) {
        for (let i = 0; i < 6; i++) x = root(x);
        return 128n * series((x - one) * one / (x + one), 1n);
    }

    const log2 = logNear(2n * one);
    function log(x) {
        let k = BigInt(x.toString(2).length - one.toString(2).length);
        if ((x >> k) < one) k--;
        return logNear(x >> k) + k * log2;
    }

    // Retain the side of shorter decimal rounding boundaries.
    function render(x, negativeZero = false) {
        if (!x) return negativeZero ? "-0.0" : "0.0";
        const digits = abs(x).toString();
        const e = digits.length - places - 1;
        let c = digits.slice(0, 100);
        if (/[05]$/.test(c) && /[1-9]/.test(digits.slice(100))) c = String(BigInt(c) + 1n);
        const sign = x < 0n ? "-" : "";
        if (e < -6 || e >= 100) {
            return sign + c[0] + "." + c.slice(1) + "E" + (e > 0 ? "+" : "") + e;
        }
        if (e < 0) return sign + "0." + "0".repeat(-1 - e) + c;
        return sign + c.slice(0, e + 1) + "." + c.slice(e + 1);
    }

    function parts(s, t) {
        const x = read(s), y = read(t), negative = t.startsWith("-");
        let u, b;
        if (useSquareRoot) {
            // u and v are the component magnitudes of sqrt(1-z²).
            const c = one - square(x) + square(y);
            const norm = hypot(c, 2n * x * y / one);
            u = root((norm + c) / 2n);
            const v = root((norm - c) / 2n);
            const a = hypot(y, v);
            b = log(a + hypot(one, a));
        } else {
            // Direct symmetric distances, with room for cancellation.
            const a = (hypot(x + one, y) + hypot(x - one, y)) / 2n;
            u = root(square(a) - square(x));
            b = log(a + root(square(a) - one));
        }
        const theta = angle(u, x);
        return [
            render(angle(x, u), s.startsWith("-")), render(negative ? -b : b, negative),
            render(theta), render(negative ? b : -b, !negative),
            render(b), render(negative ? -theta : theta, negative),
        ];
    }

    return inputs.map(([x, y]) => {
        const [a, b, c, d, e, f] = parts(x, y);
        const [g, h] = parts(y, x);
        return [x, y, a, b, c, d, h, g, e, f].join(" ");
    }).join("\n");
}

const result = reference(830, false);
if (result !== reference(980, true)) throw new Error("inverse reference mismatch");
console.log(result);
