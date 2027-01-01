#!/usr/bin/env bash
# Regenerates src/errors/orekit.rs and src/errors/hipparchus.rs, and copies the files with the translations to src/errors/translations, from the Orekit checkout named in tools/env.sh and its Hipparchus.
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
out=$(mktemp -d)
javac -d "$out" -cp "$OREKIT_CP" bridge/src/org/orekit/rust/GenerateMessages.java
java -cp "$out:$OREKIT_CP" org.orekit.rust.GenerateMessages src/errors
