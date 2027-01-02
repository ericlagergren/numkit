"use strict";

const assert = require("node:assert/strict");
const test = require("node:test");
const {
    exact128, round128, add128, sub128, mul128, div128, fma128, quantize128
} = require("../../../target/node/numkit_wasm.js");

const nearest = "halfEven";
const inexact = ["INEXACT", "ROUNDED"];

test("round-trip the value, sign, quantum and diagnostic digits", () => {
    for (const s of [
        "-0.00", "0E+6111", "1E-6176", "-1.200E+60", "9007199254740993.00",
        "9." + "9".repeat(33) + "E+6144", "Infinity", "-Infinity", "NaN42", "-sNaN17"
    ]) {
        assert.equal(exact128(s), s);
    }
    assert.equal(exact128("+0012.300"), "12.300");
    assert.equal(exact128("1".padStart(65536, "0")), "1");
    assert.equal(exact128("1".padStart(65537, "0")), "1");
    assert.equal(exact128("1".padStart(100_000, "0")), "1");
    assert.deepEqual(round128("1." + "0".repeat(100_000) + "1", nearest), {
        value: "1." + "0".repeat(33), flags: inexact
    });
});

test("reject coercions, syntax errors and unrequested rounding", () => {
    const object = { toString() { throw new Error("unexpected coercion"); } };
    for (const v of [undefined, null, 0.1, NaN, 1n, true, new String("1"), object]) {
        assert.throws(() => exact128(v), TypeError);
        assert.throws(() => add128("1", v, nearest), TypeError);
    }
    for (const s of ["", "1e", "1.2.3", "NaN" + "1".repeat(34), "2\0"]) {
        assert.throws(() => exact128(s), SyntaxError);
        assert.throws(() => round128(s, nearest), SyntaxError);
    }
    for (const s of ["1E+6144", "1." + "0".repeat(34), "1E-6177", "1E+6145"]) {
        assert.throws(() => exact128(s), RangeError);
        assert.throws(() => mul128(s, "1", nearest), RangeError);
    }
    assert.throws(() => div128("1", "2"), TypeError);
    assert.throws(() => div128("1", "2", "bogus"), RangeError);
    assert.throws(() => quantize128("1", "2", nearest), TypeError);
    for (const x of [NaN, Infinity, -1.5, Number.MAX_SAFE_INTEGER + 1]) {
        assert.throws(() => quantize128("1", x, nearest), RangeError);
    }
});

test("exact operations agree with BigInt outside the Number safe range", () => {
    for (let k = 1n; k <= 100n; k++) {
        const a = 9007199254740993n + k;
        const b = 10000000000000137n - k;
        for (const [op, expected] of [[add128, a+b], [sub128, a-b], [mul128, a*b]]) {
            assert.deepEqual(op(String(a), String(b), nearest), {
                value: String(expected), flags: []
            });
        }
    }
});

test("signed halfway cases and scale validation", () => {
    for (const [mode, positive, negative] of [
        ["halfEven", "2", "-2"], ["halfUp", "3", "-3"], ["halfDown", "2", "-2"],
        ["halfCeiling", "3", "-2"], ["halfFloor", "2", "-3"], ["down", "2", "-2"],
        ["up", "3", "-3"], ["ceiling", "3", "-2"], ["floor", "2", "-3"],
        ["zeroFiveUp", "2", "-2"]
    ]) {
        assert.deepEqual(quantize128("2.5", 0, mode), {value: positive, flags: inexact});
        assert.deepEqual(quantize128("-2.5", 0, mode), {value: negative, flags: inexact});
    }
    assert.equal(quantize128("5.01", 0, "zeroFiveUp").value, "6");
    assert.equal(quantize128("150", -2, nearest).value, "2E+2");
    assert.deepEqual(quantize128("1.00", 1, nearest), {value: "1.0", flags: ["ROUNDED"]});
    assert.deepEqual(quantize128("1", Number.MAX_SAFE_INTEGER, nearest), {
        value: "NaN", flags: ["INVALID_OPERATION"]
    });
});

test("directed rounding, subnormals, clamping and overflow", () => {
    const prefix = "0." + "3".repeat(33);
    assert.deepEqual(div128("1", "3", "floor"), {value: prefix + "3", flags: inexact});
    assert.deepEqual(div128("1", "3", "ceiling"), {value: prefix + "4", flags: inexact});
    assert.deepEqual(round128("1E-6176", nearest), {value: "1E-6176", flags: ["SUBNORMAL"]});
    assert.deepEqual(round128("1E-9999", nearest), {
        value: "0E-6176", flags: ["CLAMPED", "INEXACT", "ROUNDED", "SUBNORMAL", "UNDERFLOW"]
    });
    assert.deepEqual(round128("1E+6144", nearest), {
        value: "1." + "0".repeat(33) + "E+6144", flags: ["CLAMPED"]
    });
    assert.deepEqual(round128("1E+6145", nearest), {
        value: "Infinity", flags: ["INEXACT", "OVERFLOW", "ROUNDED"]
    });
});

test("FMA retains a residual lost by an intermediate rounded product", () => {
    const a = "1." + "0".repeat(32) + "1";
    const b = "0." + "9".repeat(33);
    assert.deepEqual(fma128(a, b, "-1", nearest), {value: "-1E-66", flags: []});
    assert.deepEqual(mul128(a, b, nearest), {value: "1." + "0".repeat(33), flags: inexact});
});

test("exceptional arithmetic returns independent plain objects", () => {
    assert.deepEqual(div128("1", "-0", nearest), {value: "-Infinity", flags: ["DIVISION_BY_ZERO"]});
    assert.deepEqual(div128("0", "0", nearest), {
        value: "NaN", flags: ["DIVISION_UNDEFINED", "INVALID_OPERATION"]
    });
    assert.deepEqual(add128("-sNaN42", "1", nearest), {value: "-NaN42", flags: ["INVALID_OPERATION"]});
    const result = add128("1.20", "2.00", nearest);
    assert.deepEqual(result, {value: "3.20", flags: []});
    result.flags.push("ROUNDED");
    assert.deepEqual(JSON.parse(JSON.stringify(add128("1.20", "2.00", nearest))), {
        value: "3.20", flags: []
    });
});

test("round wide integer products without crossing through Number", () => {
    // The first two products are halfway with even and odd retained digits.
    // The next two discard zeros, then the full-width cases discard 34 digits.
    const a = 8n * 10n ** 33n;
    const b = 10n ** 34n - 1n;
    for (const [x, y] of [
        [a + 1n, 5n], [a + 3n, 5n], [a + 1n, 10n], [b, 10n],
        [a + 1n, b], [b, b], [a + 17n, a + 29n],
    ]) {
        const product = x * y;
        const digits = String(product).length;
        const unit = 10n ** BigInt(digits - 34);
        const kept = product / unit;
        const lost = product % unit;
        const above = 2n * lost > unit;
        const tie = 2n * lost === unit;
        for (const sign of [1n, -1n]) {
            const increment = {
                halfEven: above || (tie && kept % 2n !== 0n),
                halfUp: above || tie,
                halfDown: above,
                halfCeiling: above || (tie && sign > 0n),
                halfFloor: above || (tie && sign < 0n),
                down: false,
                up: true,
                ceiling: sign > 0n,
                floor: sign < 0n,
                zeroFiveUp: kept % 5n === 0n,
            };
            for (const [mode, away] of Object.entries(increment)) {
                const s = String(kept + (lost !== 0n && away ? 1n : 0n));
                const prefix = sign < 0n ? "-" : "";
                const value = `${prefix}${s[0]}.${s.slice(1)}E+${digits - 1}`;
                const expected = {value, flags: lost === 0n ? ["ROUNDED"] : inexact};
                const result = mul128(String(sign * x), String(y), mode);
                const restored = JSON.parse(JSON.stringify(result));
                assert.deepEqual(restored, expected, mode + ": " + sign * product);
                assert.equal(exact128(restored.value), value);
                assert.deepEqual(round128(String(sign * product), mode), expected);
            }
        }
    }
});
