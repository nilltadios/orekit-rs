#!/usr/bin/env bash
# Records what a comparison with Java asks the library and what it gets, for the tests without Java (docs/PURE-RUST.md): tools/record.sh GeometryParity [args]
# writes tests/tapes/GeometryParity.tape.gz if all bits are Orekit's. TAPE=name gives it another name. Needs the quick or the full build of the library.
# SPOIL=function/place changes that result instead, and says whether the comparison notices; ONLY=n changes only its n-th occurrence, SPOIL=list lists all of them.
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
export OREKIT_RS_PROFILE=${OREKIT_RS_PROFILE:-quick}
main=$1; shift
source=target/tape/src classes=target/tape/classes
if [ "$main" = build ]; then
  rm -rf target/tape/src "$classes"; mkdir -p "$source" "$classes" tests/tapes
  cp bridge/src/org/orekit/rust/*.java "$source"
  # memory that the tape knows about, and what Java reads of the memory of Rust
  sed -i -E 's/Arena\.ofConfined\(\)/Tape.confined()/g; s/Arena\.ofShared\(\)/Tape.shared()/g; s/Arena\.ofAuto\(\)/Tape.auto()/g' $(ls "$source"/*.java | grep -v /Tape.java)
  sed -i -E 's/out\.get\(ADDRESS, (16|32)\)\.reinterpret\(/Tape.view(out.get(ADDRESS, \1), /g; s/kinds\.reinterpret\(/Tape.view(kinds, /' "$source/RustCcsds.java"
  sed -i 's/channel\.map(FileChannel\.MapMode\.READ_ONLY, 0, channel\.size(), arena)/arena.allocateFrom(JAVA_BYTE, Files.readAllBytes(file))/' "$source"/Rust{BodyFrames,Ephemeris}.java
  # functions of Java that Rust calls
  sed -i -E 's/Linker\.nativeLinker\(\)\.upcallStub\(/Tape.stub(/' "$source"/Rust{Guidance,MeanEvents,Tessellation}.java
  sed -i 's/ASKED, arena)/ASKED, arena, 16L * dates, 8L * numbers, 8L * results)/' "$source/RustGuidance.java"
  sed -i 's/RATES, arena)/RATES, arena, 16, 8L * (7 + own), 8L * (7 + own))/' "$source/RustMeanEvents.java"
  sed -i 's/layout), asked.arena)/layout), asked.arena, 48, 24)/' "$source/RustTessellation.java"
  sed -i "s/java.lang.foreign.Tape/Tape/g" "$source"/*.java
  sed -i -E 's/found\.reinterpret\(/Tape.view(found, /' "$source/RustEvents.java"
  sed -i -E 's/rows\.reinterpret\(/Tape.view(rows, /' "$source/RustGeneration.java"
  sed -i -E 's/start\.reinterpret\(size\.get\(JAVA_LONG, 0\), arena, null\)/Tape.view(start, size.get(JAVA_LONG, 0))/; s/text\.reinterpret\(/Tape.view(text, /' "$source/RustGnssFiles.java"
  sed -i -E 's/s\.get\(ADDRESS, 24\)\.reinterpret\(/Tape.view(s.get(ADDRESS, 24), /' "$source/RustUtilities.java"
  javac -nowarn -d "$classes" -cp "$OREKIT_CP" "$source"/*.java 2>&1 | { grep -v '^Picked up\|^Note' || true; }
  exit 0
fi
name=${TAPE:-$main} to=${TAPE_TO:-tests/tapes} dir=target/tape/run-$$
mkdir -p "$dir/pieces"; trap 'rm -rf "$dir"' EXIT
how=(-Dorekit.tape="$PWD/$dir/tape.gz"); [ -n "${SPOIL:-}" ] && how=(-Dorekit.spoil="$SPOIL" -Dorekit.spoil.only="${ONLY:--1}")
status=0
java ${JAVA_OPTS:--Xmx3g} -Dspeed=false -XX:-OmitStackTraceInFastThrow --enable-native-access=ALL-UNNAMED -Dorekit.rs.lib="$PWD/target/$OREKIT_RS_PROFILE/$OREKIT_RS_LIB" "${how[@]}" \
  -Dorekit.data="${TAPE_DATA:-$OREKIT_DATA}" -Dorekit.repo="$OREKIT_REPO" -cp "$classes:$OREKIT_CP" "org.orekit.rust.$main" "$@" 2>&1 | { grep -v '^Picked up' || true; } || status=$?
[ -n "${SPOIL:-}" ] && exit $status
if [ $status = 0 ]; then mkdir -p "$to/pieces"; mv "$dir/tape.gz" "$to/$name.tape.gz"; cp -n "$dir"/pieces/* "$to/pieces/" 2>/dev/null || true; echo "KEPT $name $(stat -c %s "$to/$name.tape.gz") bytes"; else echo "NO TAPE of $name"; exit 1; fi
