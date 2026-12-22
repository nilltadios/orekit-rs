#!/usr/bin/env bash
# Writes docs/upstream-findings.html, one slide per upstream finding. The Java output it quotes is kept in
# docs/upstream-findings-output.txt; with --run it is produced again first (tools/java.sh UpstreamFindings, about a minute).
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
output=docs/upstream-findings-output.txt
if [[ ${1:-} == --run ]]; then tools/java.sh UpstreamFindings | rg '^F[0-9]' > "$output.new"; mv "$output.new" "$output"; fi
uv run python tools/findings_slides/build.py "$OREKIT_REPO" "$output" docs/upstream-findings.html
