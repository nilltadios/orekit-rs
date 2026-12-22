#!/usr/bin/env bash
# cargo with a memory cap, one at a time across worktrees: tools/cargo.sh check|test|clippy|... [options]
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/lock.sh; lock build
command=$1; shift
exec systemd-run --user --scope --quiet -p MemoryMax=5G -p MemorySwapMax=2G nice -n 10 cargo "$command" -j 4 "$@"
