"""Compare built Node bindings with Python's decimal128 context."""

import decimal as d
import json
from pathlib import Path
import random
import subprocess

MODES = {
    "halfEven": d.ROUND_HALF_EVEN,
    "halfUp": d.ROUND_HALF_UP,
    "halfDown": d.ROUND_HALF_DOWN,
    "floor": d.ROUND_FLOOR,
    "ceiling": d.ROUND_CEILING,
    "up": d.ROUND_UP,
    "down": d.ROUND_DOWN,
    "zeroFiveUp": d.ROUND_05UP,
}


def number(rng, digits=34):
    coefficient = rng.randrange(10 ** (digits - 1), 10**digits)
    sign = "-" if rng.getrandbits(1) else ""
    return d.Decimal(f"{sign}{coefficient}e{rng.randrange(-60, 40)}")


def cases():
    rng = random.Random(435)
    for mode, rounding in MODES.items():
        cx = d.Context(prec=34, rounding=rounding, Emin=-6143, Emax=6144, clamp=1)
        for i in range(50):
            a, b, c = number(rng), number(rng), number(rng)
            exponent = a.as_tuple().exponent + i % 4 + 1
            for name, args, operation in [
                ("add128", [a, b], cx.add),
                ("sub128", [a, b], cx.subtract),
                ("mul128", [a, b], cx.multiply),
                ("div128", [a, b], cx.divide),
                ("fma128", [a, b, c], cx.fma),
                ("round128", [number(rng, 52)], cx.create_decimal),
                ("quantize128", [a, d.Decimal(f"1e{exponent}")], cx.quantize),
            ]:
                cx.clear_flags()
                value = operation(*args)
                flags = sorted(k.__name__.upper() for k, v in cx.flags.items() if v)
                inputs = list(map(str, args))
                if name == "quantize128":
                    inputs[1] = -exponent
                yield name, [*inputs, mode], str(value), flags


# The finite cases here can set Inexact and Rounded. The Node suite also
# checks exceptional conditions and the two extra signed tie modes.
CHECK = """
const assert = require('node:assert/strict');
const d = require('../../target/node/numkit_wasm.js');
const cases = JSON.parse(require('node:fs').readFileSync(0, 'utf8'));
for (const [fn, args, value, flags] of cases) {
    const result = d[fn](...args);
    result.flags.sort();
    assert.deepEqual(result, {value, flags}, fn + '(' + args.join(', ') + ')');
}
console.log(cases.length, 'decimal context comparisons passed');
"""

if __name__ == "__main__":
    subprocess.run(
        ["node", "-e", CHECK],
        cwd=Path(__file__).resolve().parents[1],
        input=json.dumps(list(cases())),
        text=True,
        check=True,
    )
