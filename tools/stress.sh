#!/usr/bin/env bash
# Every deviation must pass its independent rule AND match its reviewed row.
set -euo pipefail
mkdir -p target/audit
export TRIAGE_REPORT="$PWD/target/audit/stress.json"
export CHECK_STRESS=1 PROFILE=stress
tools/fuzz.sh 7219 24000
