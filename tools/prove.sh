#!/usr/bin/env bash
# Run from the repository root. See proofs/README.md for the pinned tools.
set -euo pipefail
if [[ $# -gt 1 || ( $# -eq 1 && "$1" != --alloc-only && "$1" != --models ) ]]; then
    echo "usage: tools/prove.sh [--alloc-only | --models]" >&2
    exit 2
fi
if [[ -n ${PROOF_BASE:-} ]]; then
    python3 tools/proof_inventory.py preserve --base "$PROOF_BASE"
fi
python3 tools/proof_declets.py
# Each named test must run, even if a later refactor moves or renames it.
checks=(
    interchange::kernel::layout::tests::entries_are_sound
    fixed::scaled::tests::retry_from_original
    interchange::routes::decimal128_routes
)
for check in "${checks[@]}"; do
    cargo test -p numkit --color never --locked --lib "$check" -- --exact |
        grep -Fx "test $check ... ok"
done
python3 -B tools/test_proof_inventory.py
python3 -B tools/test_proof_trust.py
python3 -B tools/proof_trust.py
python3 tools/proof_inventory.py verus
python3 tools/proof_inventory.py lean
lean -DwarningAsError=true --run proofs/Rounding.lean | diff -u proofs/half_even.inc -
python3 tools/proof_inventory.py z3
if [[ "${1:-}" != --models ]]; then
    python3 tools/proof_kani.py alloc
    if [[ "${1:-}" != --alloc-only ]]; then
        python3 tools/proof_kani.py core
    fi
    python3 tools/proof_kani.py mutations ${PROOF_BASE:+--base "$PROOF_BASE"}
fi
