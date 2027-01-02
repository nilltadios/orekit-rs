#!/usr/bin/env python3
"""Keeps only some items of the calls on a tape that ask for very many at once: tools/thin_tape.py <in.tape.gz> <out.tape.gz> <items.json or -> <test binary>

The file says for each error of tools/change_all.py which bytes of which calls differ with it; these items stay, with some others. The new tape is played: where the items of a function depend on each other,
so that some of them alone give something else, its calls stay whole. With FEW=1 calls with fewer items are thinned too, and more."""
import json, os, random, re, subprocess, sys
sys.path.insert(0, os.path.dirname(__file__))
import cut_tape as T

source, out, items, binary = sys.argv[1:5]
name = os.path.basename(source)[:-len(".tape.gz")]
shown = {}
if items != "-":
    for _, places in json.load(open(items)).get(name, {}).values():
        for f, k, place, byte in places: shown.setdefault((f, k), set()).add((place, byte))
tape = T.Tape(source)
assert len(T.Tape.parts(source)) == 1, "a tape with several parts would lose all but the first"
sizes = [e[1] for e in tape.events if e[0] == "new"]
keep, given = {i for i, e in enumerate(tape.events) if e[0] == "call"}, {}
_, given = T.choose(tape, set(), 0)
whole, told = set(), {}
FEW = "FEW" in os.environ

def fewer(i, c, state):
    counts[c.name] = counts.get(c.name, 0) + 1
    k = counts[c.name]
    direct = {a[1] for a in c.arguments if a[0] == 3}
    if c.name in whole or sum(sizes[r] for r in c.regions) < 40000 or c.answers or direct != set(c.regions) or any(a[0] == 3 and a[2] for a in c.arguments): return None
    if any(checksum for _, checksum, _ in c.changed) or any(state[r][1] or not state[r][2] for r in direct) or c.result[0] in (3, 4, 6): return None
    n = T.small_count(c, direct, sizes) // 2
    if n < (12 if FEW else 200): return None
    parts = {r: sizes[r] // n for r in direct}
    if min(parts.values()) == 0 or max(parts.values()) > (200000 if FEW else 20000): return None
    # eight neighbours each, as some functions take four at once
    blocks, r = set(range(6 if not FEW else 1 if n < 160 else 2)), random.Random(f"{c.name} {k}")
    for place, byte in shown.get((c.name, k), ()):
        if place != "deep": blocks.add(byte // parts[c.arguments[int(place)][1]] // 8)
    wide = sum(parts.values()) * 8
    blocks |= {r.randrange(n // 8) for _ in range(max(8 if not FEW else 2 if n < 160 else 4, min(150, 24000 // wide)))}
    chosen = [b * 8 + j for b in sorted(blocks) for j in range(8) if b * 8 + j < n]
    if FEW and wide > 8 * 2000: chosen = sorted({0, *r.sample(range(n), 5)})
    if len(chosen) * 2 > n: return None
    told[c.name] = told.get(c.name, 0) + 1
    return parts, chosen

folder = os.path.dirname(out)
while True:
    counts = {}; told.clear()
    w = T.Writer(folder, name.split('-')[0]); T.write(tape, keep, given, w, fewer); w.o.append(0)
    content = T.packed(bytes(w.o)); open(out, "wb").write(content)
    r = subprocess.run([binary, "others", "--exact", "--nocapture"], env=dict(os.environ, TAPES=folder, TAPE=name, RUST_MIN_STACK="16777216"), capture_output=True)
    if r.returncode == 0: break
    text = (r.stdout + r.stderr).decode(errors="replace")
    bad = set(re.findall(r"(orekit_rs_\w+), call", text)) & set(told)
    if not bad: bad = set(told)
    if not bad: sys.exit(f"{name} does not play: {text[-400:]}")
    whole |= bad
print(name, os.path.getsize(source), "->", len(content), "bytes;", sum(told.values()), "calls thinned", "whole: " + " ".join(sorted(whole)) if whole else "")
