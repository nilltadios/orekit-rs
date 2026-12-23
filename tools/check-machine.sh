#!/usr/bin/env bash
# Checks that another machine, for instance an ARM Mac, computes the same bits as this one, over SSH.
# Usage: tools/check-machine.sh <ssh host> [threads]. The other machine needs Rust, not Java; everything goes into its
# folder ~/.cache/orekit-rs-check. This machine's results are themselves compared with Java by tools/parity.sh.
set -euo pipefail
cd "$(dirname "$0")/.."
unset OREKIT_RS_PROFILE  # always the full build
. tools/env.sh
host=$1 threads=${2:-4} there=.cache/orekit-rs-check here=target/machines
remote() { ssh -o BatchMode=yes "$host" "$@"; }
resources=$OREKIT_REPO/src/test/resources
mkdir -p "$here"/inputs/{navigation,oem,earth,gnss} "$here"/inputs/ccsds/{opm,omm,cdm,tdm,aem,apm,ocm}
gzip -dc "$resources/sp3/gbm18432.sp3.Z" > "$here/inputs/orbits.sp3"
cp "$resources/tle/extrapolationTest-data/SatCode-entry" "$here/inputs/tles"
cp "$resources"/gnss/navigation/*.n "$resources/gnss/navigation/brdc0130.22g" "$here/inputs/navigation/"
cp "$resources"/ccsds/odm/oem/* "$here/inputs/oem/"
for k in opm omm ocm; do cp "$resources/ccsds/odm/$k"/* "$here/inputs/ccsds/$k/"; done
for k in aem apm; do cp "$resources/ccsds/adm/$k"/* "$here/inputs/ccsds/$k/"; done
cp "$resources"/ccsds/cdm/* "$here/inputs/ccsds/cdm/"
cp "$resources"/ccsds/tdm/*/* "$here/inputs/ccsds/tdm/"
cp "$resources"/{earth/IGRF.COF,gpt-grid/gpt3_5.grd,ionex/gpsg0150.19i,oso-blq/complete-format.blq} "$here/inputs/earth/"
for f in ZIMM00CHE_R_20190320000_15M_30S GANP00SVK_R_20151890000_01H_10M; do gzip -dc "$resources/rinex/${f}_MO.crx.gz" > "$here/inputs/gnss/${f:0:4}.crx"; done
cp "$resources"/{rinex/brca083.06o,gnss/clock/igr21101_truncated_300.clk,antex/igs20-small.atx,sinex/ITRF2020-psd-gnss.snx,sinex/SLRF2008_150928_2015.09.28.snx} "$here/inputs/gnss/"
data=(tai-utc.dat fes2004_Cnm-Snm.dat Earth-Orientation-Parameters/IAU-2000/finals2000A.all CSSI-Space-Weather-Data/SpaceWeather-All-v1.2.txt
  DE-440-ephemerides/lnxp1990.440 Potential/eigen-6s.gfc)
remote "mkdir -p $there/source $there/data"
rsync -az --delete --exclude=/target Cargo.toml Cargo.lock src examples "$host:$there/source/"
rsync -azR --files-from=<(printf '%s\n' "${data[@]}") "$OREKIT_DATA/" "$host:$there/data/"
rsync -az --delete "$here/inputs" "$host:$there/"
remote "cd $there/source && PATH=\$HOME/.cargo/bin:\$PATH nice cargo build --release --example fingerprint 2>&1 | tail -3"
( . tools/lock.sh; lock build
  systemd-run --user --scope --quiet -p MemoryMax=5G -p MemorySwapMax=2G nice -n 10 cargo build --release -j 4 --example fingerprint 2>&1 | tail -1 )
target/release/examples/fingerprint "$OREKIT_DATA" "$here/inputs" "$threads" > "$here/this" 2> "$here/this.times"
remote "cd $there && source/target/release/examples/fingerprint data inputs $threads 2> times" > "$here/$host"
remote "cat $there/times" > "$here/$host.times"
if diff "$here/this" "$here/$host"; then echo "SAME BITS on $host ($(remote 'uname -sm')): $(wc -l < "$here/this") parts"; else echo "DIFFERENT on $host"; exit 1; fi
