# From the Java bridge to pure Rust

The comparisons with Java (`bridge/`) are the proof that the port gives Orekit's bits. They go away only after their questions and Orekit's answers are
recorded, and tests in Rust alone ask the same and compare all bits. This file is the plan and its state.

## How it works

- `tools/record.sh <Comparison> [cases]` runs a comparison of `bridge/` with a recorder (`Tape.java`) between Java and the library. It writes down each call: the
  function, its arguments, all memory that it can reach, what comes back, and what functions of the user answer. The tape is kept only if the comparison
  finds **all bits equal to Orekit's**, so what is on a tape are results that Orekit has given too.
- What a comparison does not look at must not count as Orekit's. `SPOIL=function/place tools/record.sh ...` gives such a result a wrong last bit; if the
  comparison still finds nothing, the result goes to `tests/tapes/unchecked.txt`, and the test leaves it out.
- `tests/replay` plays the tapes: `cargo test --profile quick --test replay`. It calls the public interface of the library through the functions in `tests/replay/ffi`, which
  were `src/ffi` before. They take numbers and memory as they are on the tape and make the types of the library of them. The library itself has no C interface any more, only the build for the bridge
  (`tools/build.sh`, feature `bridge`) still has it.
- Numbers are compared with all their bits, zeros with their signs. Two NaN are the same, as in the comparisons with Java.
- `TAPES=<folder> TAPE=<part of a name>` plays tapes from another folder.
- `tools/add_argument.py` puts a null pointer into the calls on the tapes when a function gets one more argument that may be null, so that Orekit's answers need not be recorded again.

### Tapes

`tests/tapes/<Comparison>.tape.gz`, and `tests/tapes/pieces` for long pieces that several tapes share, such as files with data. Inside of gzip: how many bytes, then by turns new bytes and copies from any
distance (`unpacked` in `tests/replay/tape.rs`, `packed` in `Tape.java`), then marks (`Player::play`). Made with

| | |
|---|---|
| Orekit | 14.1-SNAPSHOT, commit `456fa3608` |
| Hipparchus | 5.0 |
| Data | `tools/make_test_data.py` from the test resources of the same commit of Orekit |

### Data

orekit-data has no licence file and its README names none, so nothing of it is in this repository. `tools/make_test_data.py` makes a folder like it from the test resources of Orekit,
which are under the Apache License 2.0 as Orekit is. Where these end, it repeats earlier days with other dates or invents small numbers by rule: this is good for comparing two programs, not for the real
Earth. The tapes have these files inside, so tests need no folder, no Java and no network.

