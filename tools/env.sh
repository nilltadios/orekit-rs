# Sourced by the other scripts: where Java Orekit and Hipparchus live.
OREKIT_REPO=${OREKIT_REPO:-$HOME/Documents/orekit}
OREKIT_DATA=${OREKIT_DATA:-$HOME/Documents/orekit-data}
hipparchus=$(sed -n 's:.*<orekit.hipparchus.version>\(.*\)</.*:\1:p' "$OREKIT_REPO/pom.xml")
OREKIT_CP=$OREKIT_REPO/target/classes
for jar in "$HOME"/.m2/repository/org/hipparchus/*/"$hipparchus"/*-"$hipparchus".jar; do OREKIT_CP=$OREKIT_CP:$jar; done
OREKIT_RS_LIB=liborekit_rs.so
if [ "$(uname)" = Darwin ]; then
  OREKIT_RS_LIB=liborekit_rs.dylib
  export PATH=/opt/homebrew/opt/openjdk@25/bin:$PATH  # the bridge needs Java 22 or later; brew install openjdk@25
fi
# DataParity makes files whose names are not ASCII; Java can do that only with such a locale
[ "$(locale charmap 2>/dev/null)" = UTF-8 ] || export LC_ALL=C.UTF-8
