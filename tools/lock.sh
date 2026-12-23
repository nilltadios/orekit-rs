# Sourced: waits until no other copy of this repository is using the same resource, then holds it until exit.
# Heavy builds and Java runs each take turns, so that several worktrees cannot run the machine out of memory.
#   lock build|java
lock() {
  exec 9>"${XDG_RUNTIME_DIR:-/tmp}/orekit-rs-$1.lock"
  take -n && return
  local since=$SECONDS
  echo "waiting for another $1 run" >&2
  take
  echo "waited $((SECONDS - since)) s for another $1 run" >&2
}

# Locks file descriptor 9, or with -n fails if it is taken. macOS has no flock command.
take() {
  if command -v flock >/dev/null; then flock "$@" 9
  else perl -e 'use Fcntl ":flock"; open(my $f, ">&=", 9) or die; exit !flock($f, LOCK_EX | (@ARGV ? LOCK_NB : 0))' -- "$@"; fi
}

# Runs a heavy build at low priority, on Linux with a memory cap.
capped() {
  if command -v systemd-run >/dev/null; then systemd-run --user --scope --quiet -p MemoryMax=5G -p MemorySwapMax=2G nice -n 10 "$@"
  else nice -n 10 "$@"; fi
}
