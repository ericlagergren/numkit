// Compare the runtime and scalar parsers in one module with one JIT.
import { strict as assert } from "node:assert";
import { readFileSync } from "node:fs";
import { performance } from "node:perf_hooks";

const wasm = readFileSync(process.argv[2]);
const { instance } = await WebAssembly.instantiate(wasm);
const { verify, measure } = instance.exports;
console.error(`${verify()} parser comparisons passed on Node ${process.version}`);

function batch(n, point, simd) {
    const rounds = 100000;
    const start = performance.now();
    const checksum = measure(n, point, rounds, simd);
    const duration = (performance.now() - start) * 1e6 / rounds;
    return { checksum, duration };
}

console.log("bytes,point,scalar_ns,runtime_ns,speedup");
for (const length of [7, 8, 10, 12, 15, 16, 17, 20, 24, 28, 31, 32, 33]) {
    for (const point of [length, length - 3]) {
        const times = [[], []];
        for (let i = 0; i < 11; ++i) {
            const first = i % 2;
            const a = batch(length, point, first);
            const b = batch(length, point, 1 - first);
            assert.equal(a.checksum, b.checksum);
            if (i >= 2) {
                times[first].push(a.duration);
                times[1 - first].push(b.duration);
            }
        }
        const [a, b] = times.map(t => t.sort((x,y) => x-y)[4]);
        console.log([length, point === length ? "none" : point, a.toFixed(1),
            b.toFixed(1), (a/b).toFixed(2)].join(","));
    }
}
