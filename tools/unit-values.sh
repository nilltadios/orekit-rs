#!/usr/bin/env bash
# Values of Orekit itself for unit tests of the library, see tools/UnitValues.java: tools/unit-values.sh
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
. tools/lock.sh; lock java
out=target/unit-values
mkdir -p "$out"
javac -nowarn -d "$out" -cp "$OREKIT_CP" tools/UnitValues.java
java -Xmx1g -cp "$out:$OREKIT_CP" UnitValues
