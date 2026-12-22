#!/usr/bin/env bash
# Shows where finding F15 comes from: runs it with Orekit's BrouwerLyddanePropagator and with a temporary copy in which
# three short-period terms follow Brouwer (1959). Orekit itself is not changed.
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
dir=$(mktemp -d); trap 'rm -rf "$dir"' EXIT
file=src/main/java/org/orekit/propagation/analytical/BrouwerLyddanePropagator.java
sed -e 's/add(w20\.add(epp\.multiply(c2g2f))\.multiply(3 \* oneMci2))/add(w20.add(epp).multiply(c2g2f).multiply(3 * oneMci2))/' \
    -e 's/subtract(eppc2gf\.multiply(3)\.add(eppc2g3f)\.multiply(n2 \* oneMci2))/subtract(c2gf.multiply(3).add(c2g3f).multiply(n2 * oneMci2))/' \
    -e 's/multiply(sfpp)\.multiply(2 \* oneMci2)/multiply(sfpp).multiply(2 * ci2X3M1)/' "$OREKIT_REPO/$file" >"$dir/BrouwerLyddanePropagator.java"
changed=$(diff "$OREKIT_REPO/$file" "$dir/BrouwerLyddanePropagator.java" | rg -c '^>' || true)
[ "$changed" = 3 ] || { echo "expected 3 changed lines, got $changed: Orekit's source has changed"; exit 1; }
javac -nowarn -d "$dir/out" -cp "$OREKIT_CP" "$dir/BrouwerLyddanePropagator.java"
for with in "$dir/none" "$dir/out"; do
  [ "$with" = "$dir/out" ] && echo "--- with the three terms changed" || echo "--- Orekit as it is"
  java --enable-native-access=ALL-UNNAMED -Dorekit.rs.lib="$PWD/target/release/liborekit_rs.so" -Dorekit.data="$OREKIT_DATA" \
    -Dorekit.repo="$OREKIT_REPO" -cp "$with:bridge/out:$OREKIT_CP" org.orekit.rust.UpstreamFindings | rg '^F15'
done
