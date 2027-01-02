#!/usr/bin/env python3
"""For a function that got one more argument, which may be a null pointer: puts null there in the calls that are recorded already, so that Orekit's answers stay as they are:
tools/add_argument.py <function> <place of the argument, from 0> <how many arguments there were> [tapes, or else all]"""
import glob, os, sys
sys.path.insert(0, os.path.dirname(__file__))
import cut_tape as T

function, place, before = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
for path in sys.argv[4:] or sorted(glob.glob("tests/tapes/*.tape.gz")):
    if function.encode() not in T.unpacked(os.path.dirname(path), os.path.basename(path)): continue
    tape = T.Tape(path)
    calls = [(i, e[1]) for i, e in enumerate(tape.events) if e[0] == "call"]
    old = [c for _, c in calls if c.name == function and len(c.arguments) == before]
    if not old: continue
    for c in old: c.arguments.insert(place, (2,))
    _, given = T.choose(tape, set(), 0)
    w = T.Writer(os.path.dirname(path), os.path.basename(path).split(".")[0].split("-")[0])
    os.environ["NO_SUMS"] = "1"  # tables that are there in full stay so
    T.write(tape, {i for i, _ in calls}, given, w)
    w.o.append(0)
    with open(path, "wb") as out: out.write(T.packed(bytes(w.o)))
    again = [e[1] for e in T.Tape(path).events if e[0] == "call"]
    assert [(c.name, len(c.arguments)) for c in again] == [(c.name, len(c.arguments)) for _, c in calls], path
    print(os.path.basename(path), f"{len(old)} calls of {function}, {len(calls)} in all")
