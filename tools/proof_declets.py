"""Require the DPD const checks to catch table and canonicalization faults."""
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


PROOF = Path("proofs/declets.rs")
TABLES = Path("crates/numkit/src/dpd/encoding.rs")
RUSTC = ["rustc", "-D", "warnings", "--edition", "2024", "--crate-type", "lib",
         "--emit=metadata=-", str(PROOF)]


def reject(root, path, old, new, assertion):
    source = path.read_text()
    if source.count(old) != 1:
        raise ValueError(f"{path}: no unique mutation site for {old!r}")
    (root / path).write_text(source.replace(old, new))
    result = subprocess.run(RUSTC + ["--error-format=json"], cwd=root,
                            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    (root / path).write_text(source)
    diagnostics = [json.loads(line) for line in result.stderr.splitlines()]
    errors = [d for d in diagnostics if d["level"] == "error"]
    expected = f"evaluation panicked: assertion failed: {assertion}"
    if (result.returncode != 1 or len(errors) != 2
            or errors[1]["message"] != "aborting due to 1 previous error"
            or errors[0]["message"] != expected or errors[0]["code"]["code"] != "E0080"
            or [s["file_name"] for s in errors[0]["spans"] if s["is_primary"]] != [str(PROOF)]):
        raise ValueError(f"Expected E0080 for {assertion}, got {result.stderr}")
    print(f"DPD rejected {old!r} -> {new!r} at {assertion}")


def main():
    subprocess.run(RUSTC, check=True, stdout=subprocess.DEVNULL)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for path in (PROOF, TABLES):
            (root / path).parent.mkdir(parents=True)
            shutil.copyfile(path, root / path)
        # Flip the last encoding and the last decoding (a redundant 999).
        reject(root, TABLES, "declet(n as u16);", "declet(n as u16) ^ (n == 999) as u16;",
               "digits(word) as usize == n")
        reject(root, TABLES, "t[v | 768] = n as u16;", "t[v | 768] = (n as u16) ^ (n == 999) as u16;",
               "DECODE[word as usize] == n")
        # Retain one redundant bit in the independent canonicalization rule.
        reject(root, PROOF, "word & 255", "word & 511", "ENCODE[n as usize] == canonical")


if __name__ == "__main__":
    main()
