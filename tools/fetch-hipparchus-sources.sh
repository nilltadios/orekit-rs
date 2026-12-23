#!/usr/bin/env bash
# Downloads the Hipparchus 5.0 sources this port follows, checks them against the SHA-1 sums that Maven Central
# gives for them, and unpacks them into the given folder.
set -euo pipefail
dest=${1:?usage: fetch-hipparchus-sources.sh <folder>}
get() { # module, SHA-1
  mkdir -p "$dest/$1"
  curl -fsSL --retry 5 --retry-all-errors "https://repo1.maven.org/maven2/org/hipparchus/hipparchus-$1/5.0/hipparchus-$1-5.0-sources.jar" -o "$dest/$1.jar"
  echo "$2  $dest/$1.jar" | sha1sum -c
  unzip -qo "$dest/$1.jar" -d "$dest/$1"
}
get core 2f7a0fd8dee9ace031c1a755db12183f8183cffe
get geometry 15b4067105f93a5f4658f0e6dba0b3fe4ca59ea7
get ode c38207cb78966deaabc8267a308a065fa7efaacd
