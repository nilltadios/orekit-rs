# Sourced by the other scripts: where Java Orekit and Hipparchus live.
OREKIT_REPO=${OREKIT_REPO:-$HOME/Documents/orekit}
OREKIT_DATA=${OREKIT_DATA:-$HOME/Documents/orekit-data}
hipparchus=$(sed -n 's:.*<orekit.hipparchus.version>\(.*\)</.*:\1:p' "$OREKIT_REPO/pom.xml")
OREKIT_CP=$OREKIT_REPO/target/classes
for jar in "$HOME"/.m2/repository/org/hipparchus/*/"$hipparchus"/*-"$hipparchus".jar; do OREKIT_CP=$OREKIT_CP:$jar; done
