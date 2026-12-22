#!/usr/bin/env bash
# Regenerates src/frames/series.rs, src/frames/tables.rs and src/tides/tables.rs from the Orekit checkout named in tools/env.sh.
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
out=$(mktemp -d)
javac -d "$out" -cp "$OREKIT_CP" bridge/src/org/orekit/rust/{Setup,GenerateSeries,GenerateFrameTables}.java
java -Dorekit.data="$OREKIT_DATA" -cp "$out:$OREKIT_CP" org.orekit.rust.GenerateSeries src/frames/series.rs src/tides/tables.rs
java -Dorekit.data="$OREKIT_DATA" -cp "$out:$OREKIT_CP" org.orekit.rust.GenerateFrameTables src/frames/tables.rs
