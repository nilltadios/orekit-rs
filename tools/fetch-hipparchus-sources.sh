#!/usr/bin/env bash
# Downloads the Hipparchus 5.0 sources this port follows, checks them against Maven Central's
# SHA-1 files, and unpacks them into the given folder.
set -euo pipefail
dest=${1:?usage: fetch-hipparchus-sources.sh <folder>}
for m in core geometry ode; do
  u=https://repo1.maven.org/maven2/org/hipparchus/hipparchus-$m/5.0/hipparchus-$m-5.0-sources.jar
  mkdir -p "$dest/$m"
  # the server now and then answers 404 for files it has
  curl -fsSL --retry 5 --retry-all-errors "$u" -o "$dest/$m.jar"
  echo "$(curl -fsSL --retry 5 --retry-all-errors "$u.sha1" | cut -c1-40)  $dest/$m.jar" | sha1sum -c
  unzip -qo "$dest/$m.jar" -d "$dest/$m"
done
