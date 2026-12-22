#!/usr/bin/env bash
# Builds the Rust library and the Java bridge (memory-capped).
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
systemd-run --user --scope --quiet -p MemoryMax=5G -p MemorySwapMax=2G nice -n 10 cargo build --release -j 4 "$@"
rm -rf bridge/out && mkdir -p bridge/out
javac -d bridge/out -cp "$OREKIT_CP" $(find bridge/src -name '*.java')
