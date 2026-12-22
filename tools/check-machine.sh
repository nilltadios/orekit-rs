#!/usr/bin/env bash
# Checks that another machine, for instance an ARM Mac, computes the same bits as this one, over SSH.
# Usage: tools/check-machine.sh <ssh host> [threads]. The other machine needs Rust, not Java; everything goes into its
# folder ~/.cache/orekit-rs-check. This machine's results are themselves compared with Java by tools/parity.sh.
set -euo pipefail
cd "$(dirname "$0")/.."
. tools/env.sh
host=$1 threads=${2:-4} there=.cache/orekit-rs-check here=target/machines
remote() { ssh -o BatchMode=yes "$host" "$@"; }
mkdir -p "$here"
gzip -dc "$OREKIT_REPO/src/test/resources/sp3/gbm18432.sp3.Z" > "$here/orbits.sp3"
cp "$OREKIT_REPO/src/test/resources/tle/extrapolationTest-data/SatCode-entry" "$here/tles"
data=(tai-utc.dat fes2004_Cnm-Snm.dat Earth-Orientation-Parameters/IAU-2000/finals2000A.all CSSI-Space-Weather-Data/SpaceWeather-All-v1.2.txt
  DE-440-ephemerides/lnxp1990.440 Potential/eigen-6s.gfc)
remote "mkdir -p $there/source $there/data"
rsync -az --delete --exclude=/target Cargo.toml Cargo.lock src examples "$host:$there/source/"
rsync -azR --files-from=<(printf '%s\n' "${data[@]}") "$OREKIT_DATA/" "$host:$there/data/"
rsync -az "$here/orbits.sp3" "$here/tles" "$host:$there/"
remote "cd $there/source && PATH=\$HOME/.cargo/bin:\$PATH nice cargo build --release --example fingerprint 2>&1 | tail -3"
( . tools/lock.sh; lock build
  systemd-run --user --scope --quiet -p MemoryMax=5G -p MemorySwapMax=2G nice -n 10 cargo build --release -j 4 --example fingerprint 2>&1 | tail -1 )
target/release/examples/fingerprint "$OREKIT_DATA" "$here/tles" "$here/orbits.sp3" "$threads" > "$here/this" 2> "$here/this.times"
remote "cd $there && source/target/release/examples/fingerprint data tles orbits.sp3 $threads 2> times" > "$here/$host"
remote "cat $there/times" > "$here/$host.times"
if diff "$here/this" "$here/$host"; then echo "SAME BITS on $host ($(remote 'uname -sm')): $(wc -l < "$here/this") parts"; else echo "DIFFERENT on $host"; exit 1; fi
