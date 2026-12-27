#!/usr/bin/env bash
# Automake LOG_COMPILER. Associate markers even with a process that aborts.
set -eu
ulimit -c 0
relative=${PWD#"$BUILD_ROOT/"}
name=${relative//\//_}-${1##*/}
export NUMKIT_EVENTS="$BUILD_ROOT/logs/events/$name"
export NUMKIT_TEST_TRACE="$BUILD_ROOT/logs/decimal.txt"
exec timeout -k 5 "${TEST_TIMEOUT:-60}" "$@"
