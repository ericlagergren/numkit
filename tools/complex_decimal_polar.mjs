// node tools/complex_decimal_polar.mjs > crates/numkit/tests/complex_decimal_polar.txt
// Each row has independent Cartesian (x, y) and polar (r, angle) inputs.
// All angles are in radians. The bounds here are specific to these inputs.
const rows = [
    "3 4 5 0.9273",
    "-3 4 5 2.2143",
    "-3 -4 5 -2.2143",
    "3 -4 5 -0.9273",
    "1.2 -3.75 7.1 1.57",
    "-2.375 0.875 0.125 3.14",
    "1 1 1 -7",
    "-1 -1 1 7",
    "1 1e-60 2 1e-60",
    "-1 -1e-60 2 -1e-60",
    "1e-90 -2e-90 1e-90 -1.5",
    "-7e120 3e120 2e120 4.75",
];

function values(places) {
    const unit = 10n ** BigInt(places);
    function parse(t) {
        const [digits, e = "0"] = t.split("e");
        const [whole, fraction = ""] = digits.split(".");
        return BigInt(whole + fraction) * 10n ** BigInt(places + Number(e) - fraction.length);
    }
    // Retain 100 significant digits using 05UP for re-rounding.
    function shorten(x) {
        const a = x < 0n ? -x : x;
        const exp = a.toString().length - 100;
        if (exp < 1) throw new Error("insufficient digits");
        const step = 10n ** BigInt(exp);
        let m = a / step;
        if (a % step && !(m % 5n)) m++;
        return `${x < 0n ? -m : m}e${exp - places}`;
    }
    function sqrt(n) {
        let v = 10n ** BigInt(Math.ceil(n.toString().length / 2));
        for (;;) {
            const next = (v + n / v) / 2n;
            if (next >= v) return v;
            v = next;
        }
    }
    // Use half angles to reduce the argument before the atan series.
    function atan(x) {
        for (let i = 0; i < 6; i++) {
            x = x * unit / (unit + sqrt(unit * unit + x * x));
        }
        let sum = x;
        for (let n = 3n, t = x; t; n += 2n) {
            t = -t * x * x / unit / unit;
            sum += t / n;
        }
        return 64n * sum;
    }
    const pi = 4n * atan(unit);
    function argument(x, y) {
        if (y < 0n) return -argument(x, -y);
        if (x < 0n) return pi - argument(-x, y);
        if (y > x) return pi / 2n - argument(y, x);
        return atan(y * unit / x);
    }
    // Direct Taylor series on the small interval [-7, 7].
    function trig(t, odd) {
        let sum = odd ? t : unit;
        for (let n = odd ? 3n : 2n, v = sum; v; n += 2n) {
            v = -v * t * t / unit / unit / n / (n - 1n);
            sum += v;
        }
        return sum;
    }
    return rows.map(row => {
        const [x, y, r, t] = row.split(" ").map(parse);
        const polar = [sqrt(x * x + y * y), argument(x, y)];
        const cartesian = [r * trig(t, false) / unit, r * trig(t, true) / unit];
        return [row, ...polar.map(shorten), ...cartesian.map(shorten)].join(" ");
    });
}

const a = values(360);
const b = values(540);
for (let i = 0; i < a.length; i++) {
    if (a[i] !== b[i]) throw new Error(rows[i]);
    console.log(a[i]);
}
