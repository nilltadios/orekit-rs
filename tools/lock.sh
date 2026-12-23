# Sourced: waits until few enough copies of this repository use the same resource, then holds it until exit.
# Heavy builds and Java runs take turns, so that several worktrees cannot run the machine out of memory:
# one build at a time, and two Java runs on Linux (one on the smaller Mac).
#   lock build|java        lock java all: nobody else, for a script that starts several Java runs itself
lock() {
  local path="${XDG_RUNTIME_DIR:-/tmp}/orekit-rs-$1" slots=1 since=$SECONDS
  if [ "$1" = java ] && [ "$(uname)" = Linux ]; then slots=2; fi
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

# Runs a heavy build at low priority, on Linux with a memory cap.
capped() {
  if command -v systemd-run >/dev/null; then systemd-run --user --scope --quiet -p MemoryMax=5G -p MemorySwapMax=2G nice -n 10 "$@"
  else nice -n 10 "$@"; fi
}
