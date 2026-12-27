#!/usr/bin/env bash
# Compare the entire set of adversarial differences. A match does not
# imply conformance. tools/fuzz.sh itself retains its strict exit status.
set -euo pipefail
mkdir -p target/audit
export TRIAGE_REPORT
TRIAGE_REPORT=$(mktemp "$PWD/target/audit/stress.XXXXXX")
echo "Detailed disagreement report: $TRIAGE_REPORT"
if PROFILE=stress tools/fuzz.sh 7219 24000; then
  echo "Stress run now passes. Review and retire the baseline." >&2
  exit 1
fi
# A build failure, crash, missing oracle or incomplete run has no report.
test -s "$TRIAGE_REPORT"
diff -u crates/numkit/tests/support/stress.tsv "$TRIAGE_REPORT.tsv"
echo "Unresolved differences match the recorded stress run."
