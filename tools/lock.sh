# Sourced: waits until no other copy of this repository is using the same resource, then holds it until exit.
# Heavy builds and Java runs each take turns, so that several worktrees cannot run the machine out of memory.
#   lock build|java
lock() { exec 9>"${XDG_RUNTIME_DIR:-/tmp}/orekit-rs-$1.lock"; flock 9; }
