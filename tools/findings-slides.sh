#!/usr/bin/env bash
# Writes docs/upstream-findings.html, one slide per upstream finding. The Java output it quotes is kept in
# docs/upstream-findings-output.txt. The program that has printed it, UpstreamFindings.java, needs Orekit and was in the former Java bridge (docs/PURE-RUST.md).
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
output=docs/upstream-findings-output.txt
uv run python tools/findings_slides/build.py "$OREKIT_REPO" "$output" docs/upstream-findings.html
