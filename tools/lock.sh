# Sourced: waits until few enough copies of this repository use the same resource, then holds it until exit.
# Heavy builds and Java runs take turns, so that several worktrees cannot run the machine out of memory:
# one build, and on Linux two Java runs, on the smaller Mac one.
#   lock build|java        lock build all, lock java all: nobody else, for a full build or several Java runs at once
lock() {
  local path="${XDG_RUNTIME_DIR:-/tmp}/orekit-rs-$1" slots=1 since=$SECONDS
  if [ "$(uname)" = Linux ]; then slots=2; fi
  if [ "${2:-}" != all ] && try "$path" $slots; then return; fi
  echo "waiting for another $1 run" >&2
  if [ "${2:-}" = all ]; then
    exec 8>"$path.lock"; take 8
    if [ $slots = 2 ]; then exec 9>"$path-2.lock"; take 9; fi
  elif [ $slots = 1 ]; then take 9
  else until try "$path" $slots; do sleep 1; done; fi
  echo "waited $((SECONDS - since)) s for another $1 run" >&2
}

# Takes a free slot, or fails.
try() {
  exec 9>"$1.lock"
  if take 9 -n; then return; fi
  if [ "$2" = 1 ]; then return 1; fi
  exec 9>"$1-2.lock"
  take 9 -n
}

# Locks an open file, or with -n fails if it is taken. macOS has no flock command.
take() {
  if command -v flock >/dev/null; then flock ${2:-} "$1"
  else perl -e 'use Fcntl ":flock"; open(my $f, ">&=", $ARGV[0]) or die; exit !flock($f, LOCK_EX | (@ARGV > 1 ? LOCK_NB : 0))' -- "$@"; fi
}

# Whether a command can get a memory cap of its own: systemd-run may be there without a session to ask, as in a container.
scopes() { systemd-run --user --scope --quiet true >/dev/null 2>&1; }

# Runs a heavy build at low priority, on Linux with a memory cap: 5 GB, or as many as BUILD_GB says, which tools/build.sh sets to 14 for full builds.
capped() {
  if scopes; then systemd-run --user --scope --quiet -p MemoryMax=${BUILD_GB:-5}G -p MemorySwapMax=2G nice -n 10 "$@"
  else nice -n 10 "$@"; fi
}
