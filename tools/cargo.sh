#!/usr/bin/env bash
# cargo with a memory cap, one at a time across worktrees: tools/cargo.sh check|test|clippy|... [options]
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/lock.sh; lock build all
command=$1; shift
# the library is compiled twice for the tests, with and without them: one after the other, since both together take more than 5 GB
jobs=4; if [ "$command" = test ]; then jobs=1; fi
capped cargo "$command" -j $jobs "$@"
