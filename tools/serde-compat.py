"""Cross-read local JSON and Postcard fixtures against the merge of #438.

Run from the repository root with Python 3.12+, Git, Cargo and Rust 1.94.
Each build uses its own locked dependencies and target directory. The
driver tests committed library sources using the same local probe.
"""
import argparse
import os
import shutil
import subprocess
import tarfile
import tempfile
import tomllib
from pathlib import Path

BASE = 'ed4586daa9e83995b52a2098b523695ab7ad19b6'
PROBE = Path('crates/numkit/tests/serde_compat.rs')
FIXTURE = PROBE.with_suffix('.tsv')

# An example can use the package's locked dev-dependencies. This wrapper
# only exists in the two temporary copies, away from the user's checkout.
DRIVER = '''
//! Emit this revision’s payloads or read the other revision’s payloads.
#[path = "../tests/serde_compat.rs"]
mod probe;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    if let Some(path) = std::env::args_os().nth(1) {
        let peer = std::fs::read_to_string(path)?;
        assert_eq!(probe::exercise(Some(&peer))?, peer);
    } else {
        print!("{}", probe::exercise(None)?);
    }
    Ok(())
}
'''


def build(directory, revision):
    """Build a local committed tree with just the common probe overlaid."""
    archive = directory / 'source.tar'
    subprocess.run(['git', 'archive', '--output', archive, revision], check=True)
    with tarfile.open(archive) as data:
        data.extractall(directory, filter='data')
    archive.unlink()
    shutil.copyfile(PROBE, directory / PROBE)
    example = directory / 'crates/numkit/examples/serde_compat.rs'
    example.write_text(DRIVER)
    manifest = tomllib.loads((directory / 'crates/numkit/Cargo.toml').read_text())
    features = 'apd,apr,serde' if 'apd' in manifest['features'] else 'alloc,serde'
    target = directory / 'target'
    subprocess.run([
        'cargo', '+1.94.0', 'build', '--locked', '-p', 'numkit',
        '--target-dir', target, '--features', features,
        '--example', 'serde_compat',
    ], cwd=directory, check=True)
    binary = 'serde_compat.exe' if os.name == 'nt' else 'serde_compat'
    return target / 'debug/examples' / binary


def probe(root, revision):
    """Keep only the executable while compiling the other version."""
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        binary = build(Path(tmp), revision)
        return shutil.copy2(binary, root / (revision + binary.suffix))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('revision', nargs='?', default='HEAD', help='local commit to compare')
    parser.add_argument('--emit-baseline', type=Path, metavar='NEW_FILE',
                        help='save the historical output to a new file before comparison')
    args = parser.parse_args()
    head = subprocess.check_output([
        'git', 'rev-parse', '--verify', '--end-of-options', args.revision + '^{commit}',
    ], text=True).strip()
    print(f'Comparing {BASE} and {head}', flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        old = probe(root, BASE)
        baseline = root / 'old.tsv'
        candidate = root / 'new.tsv'
        baseline.write_bytes(subprocess.check_output([old]))
        if args.emit_baseline:
            with args.emit_baseline.open('xb') as f:
                f.write(baseline.read_bytes())
        new = probe(root, head)
        candidate.write_bytes(subprocess.check_output([new]))
        subprocess.run([new, baseline], check=True)
        subprocess.run([old, candidate], check=True)
        if baseline.read_bytes() != FIXTURE.read_bytes():
            raise SystemExit('Pinned corpus differs from baseline output')
        count = len(baseline.read_bytes().splitlines())
        print(f'{count} JSON/Postcard pairs matched in both directions')


if __name__ == '__main__':
    main()
