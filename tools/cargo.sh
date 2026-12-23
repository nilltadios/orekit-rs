#!/usr/bin/env bash
# cargo with a memory cap, one at a time across worktrees: tools/cargo.sh check|test|clippy|... [options]
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/lock.sh; lock build all
command=$1; shift
capped cargo "$command" -j 4 "$@"
