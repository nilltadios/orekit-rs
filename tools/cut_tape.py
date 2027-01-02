#!/usr/bin/env python3
"""Cuts large tapes (FINGERPRINTS=1 tools/record.sh) down to the calls that are wanted: tools/cut_tape.py <out.tape.gz> <bytes for others> <large tape> <file> [<large tape> <file> ...]

The file has the fingerprints of a call and before it those of the calls that have led to it, a line for each; or # with its number on the tape and its fingerprint. Kept are these calls, some first calls of each function besides, and all that they need: calls that have made or changed what they use, memory, files and answers of the
user's functions. Several tapes become one, one after the other. Long pieces are copied to the folder `pieces` beside the new tape."""
import gzip, hashlib, os, re, shutil, sys

class Bytes:
    def __init__(self, b): self.b, self.i = b, 0
    def byte(self): self.i += 1; return self.b[self.i - 1]
    def take(self, n): self.i += n; return self.b[self.i - n:self.i]
    def number(self):
        n = shift = 0
        while True:
            c = self.b[self.i]; self.i += 1
            n |= (c & 127) << shift; shift += 7
            if c < 128: return n
    def text(self): return self.take(self.number())

def unpacked(folder, path):
    f = Bytes(gzip.open(os.path.join(folder, path)).read())
    base = f.text().decode()
    out = bytearray(unpacked(folder, f"pieces/{base}.gz") if base else b"")
    before = len(out); size = before + f.number()
    while True:
        out += f.take(f.number())
        if len(out) >= size: return bytes(out[before:])
        n, back = f.number(), f.number()
        while n > 0: part = out[len(out) - back:len(out) - back + n] if back >= n else out[len(out) - back:]; out += part; n -= len(part)

def number(n):
    out = bytearray()
    while n > 127: out.append(n & 127 | 128); n >>= 7
    out.append(n)
    return bytes(out)

class Call: pass

class Tape:
    """The first part of a tape, or the one after another: a tape that was cut from several large ones has as many parts, and then an empty one."""
    def __init__(self, path, after=None):
        self.folder = os.path.dirname(path)
        self.t = after.t if after else Bytes(unpacked(self.folder, os.path.basename(path)))
        self.names, self.events, self.used = [], [], None
        self.read()

    @staticmethod
    def parts(path):
        """All parts that have something."""
        out = [Tape(path)]
        while out[-1].t.i < len(out[-1].t.b): out.append(Tape(path, out[-1]))
        return [p for p in out if p.events]

    def reference(self, tag):
        t = self.t
        if tag == 2 or tag == 7: return (tag,)
        if tag == 3: return (3, t.number(), t.number())
        if tag in (4, 6, 9, 5): return (tag, t.number())
        raise ValueError(f"an address of kind {tag}")

    def content(self, n):
        t, tag = self.t, self.t.byte()
        if tag == 0: return bytes(t.take(n))
        if tag == 1: return ("piece", t.text().decode(), n)
        at = t.number(); return bytes(t.b[at:at + n])

    def change(self):
        t, at, pieces = self.t, 0, []
        for _ in range(t.number()):
            at += 8 * t.number(); n = t.number(); pieces.append((at, n, self.content(n)))
        return pieces, self.addresses()

    def addresses(self):
        out = []
        for _ in range(self.t.number()): at = 8 * self.t.number(); out.append((at, self.reference(self.t.byte())))
        return out

    def read(self):
        t, fingerprint, answers = self.t, None, []
        while True:
            m = t.byte()
            if m == 0: return
            if m == 1: self.events.append(("new", t.number()))
            elif m == 2: self.events.append(("set", t.number(), *self.change()))
            elif m == 3: self.events.append(("gone", t.number()))
            elif m == 5: ref = self.reference(t.byte()); size = t.number(); self.events.append(("view", ref, size, *self.change()))
            elif m == 13: ref = self.reference(t.byte()); self.events.append(("sum", ref, t.number(), bytes(t.take(8))))
            elif m == 6:
                for _ in range(t.number()): k = t.number(); q = t.text(); a = t.text(); answers.append((k, q, a, t.number()))
            elif m == 7: whole = t.number(); self.events.append(("stub", whole, [t.number() for _ in range(t.number())]))
            elif m == 9: self.events.append(("folder", t.text()))
            elif m == 10: p = t.text(); n = t.number(); self.events.append(("file", p, n, self.content(n)))
            elif m == 11: self.events.append(("away", t.text()))
            elif m == 12: fingerprint = int.from_bytes(t.take(8), "little")
            elif m == 4:
                c = Call(); c.fingerprint, c.answers, fingerprint, answers = fingerprint, answers, None, []
                f = t.number()
                if f == len(self.names): self.names.append(t.text().decode())
                c.name, c.arguments, start = self.names[f], [], t.i
                for _ in range(t.number()):
                    tag = t.byte()
                    if tag in (0, 10): c.arguments.append((tag, t.number()))
                    elif tag == 1: c.arguments.append((1, bytes(t.take(8))))
                    else: c.arguments.append(self.reference(tag))
                tag = t.byte()
                c.result = (8,) if tag == 8 else (0, t.number()) if tag in (0, 10) else (1, bytes(t.take(8))) if tag == 1 else self.reference(tag)
                c.changed = []
                for _ in range(t.number()):
                    r = t.number()
                    if t.byte() == 1: c.changed.append((r, bytes(t.take(8)), self.addresses()))
                    else: c.changed.append((r, None, self.change()))
                c.size = t.i - start
                self.events.append(("call", c))
            else: raise ValueError(f"a mark {m}")

MUTABLE = set(open("target/tape/mutable.txt").read().split())
# How many of the calls that fit a chain are kept.
BEST = int(os.environ.get("BEST", 1))
# Chosen calls with more memory are left out.
LARGEST = int(os.environ.get("LARGEST", 1 << 40))
# Functions whose results depend on what the object in the first argument was asked before, as interpolated frames do.
ORDERED = os.environ.get("ORDERED")
ENDS = re.compile(r".*_(free|take|close)$")
# Tapes that are there already, with : between them: a call is kept of each kind (a function with its whole numbers) that none of them has.
BESIDES = [p for p in os.environ.get("BESIDES", "").split(":") if p]

def kind(c): return c.name + "".join(f" {a[1]}" for a in c.arguments if a[0] == 0)

def choose(tape, wanted, room):
    """The numbers of the events that are calls to keep."""
    refs, given, writers, changers, handles_in = [], {}, [], {}, []
    # memory with names of files that are not on the tape: a test cannot ask for them
    needs, calls, sizes, outside = {}, [], [], set()
    def reach(first):
        todo, all_, handles = list(first), set(), set()
        while todo:
            r = todo.pop()
            if r[0] == 4: handles.add(r[1])
            if r[0] == 3 and r[1] not in all_: all_.add(r[1]); todo += refs[r[1]].values()
        return all_, handles
    def put(r, pieces, addresses):
        if refs[r]:
            for at, n, _ in pieces:
                for k in [k for k in refs[r] if at <= k < at + n]: del refs[r][k]
        for at, ref in addresses: refs[r][at] = (4, ref[1]) if ref[0] == 6 else ref
    for i, e in enumerate(tape.events):
        if e[0] == "new": refs.append({}); writers.append([]); sizes.append(e[1])
        elif e[0] == "set":
            put(e[1], e[2], e[3])
            if any(not isinstance(d, tuple) and re.search(rb"/(home|root)/", d) for _, _, d in e[2]): outside.add(e[1])
        elif e[0] == "call":
            c = e[1]
            regions, handles = reach(c.arguments)
            c.outside = bool(regions & outside)
            c.regions, c.handles = regions, handles
            # how files are read collects problems, which matter only to who asks for them
            if c.name != "orekit_rs_reading_problems": handles = {h for h in handles if h in given and tape.events[given[h]][1].name != "orekit_rs_reading_new"} | {h for h in handles if h not in given}
            needs[i] = [given[h] for h in c.handles if h in given] + [w for r in regions for w in writers[r]] + [w for h in handles for w in changers.get(h, [])]
            c.outside |= any(tape.events[n][1].outside for n in needs[i])
            c.own = [h[1] for k, h in enumerate(c.arguments) if h[0] == 4 and (f"{c.name}/{k}" in MUTABLE or k == 0 and ORDERED and re.match(ORDERED, c.name))]
            for h in c.own: changers.setdefault(h, []).append(i)
            if c.result[0] == 6: given[c.result[1]] = i
            for r, checksum, rest in c.changed:
                addresses = rest if checksum else rest[1]
                put(r, [] if checksum else rest[0], addresses)
                if checksum: writers[r].append(i)
                for _, ref in addresses:
                    if ref[0] == 6: given[ref[1]] = i
            calls.append(i)
            # what it may take on the tape: its results and all memory that it uses
            c.size += sum(sizes[r] for r in regions)
            c.kind = kind(c)
        elif e[0] == "view":
            for _, ref in e[4]:
                if ref[0] == 6 and e[1][0] == 4 and e[1][1] in given: given[ref[1]] = given[e[1][1]]
    by = {}
    for i in calls: by.setdefault(tape.events[i][1].fingerprint, []).append(i)
    def before(i):
        """All that a call needs, but no more than would be cut anyway."""
        found, todo = {i}, [i]
        while todo and len(found) < 3000:
            for n in needs[todo.pop()]:
                if n not in found: found.add(n); todo.append(n)
        return found
    users = {}
    for i, of in needs.items():
        for n in of: users.setdefault(n, []).append(i)
    keep = set()
    for chain in wanted:
        if chain[0] == "#":
            # a position on the tape: that call, or the last one before it with this fingerprint
            keep.add(next((i for i in reversed(calls[:chain[1]]) if tape.events[i][1].fingerprint == chain[2]), calls[min(chain[1], len(calls)) - 1])); continue
        # many calls may ask the same of different things: the one that has come about most like that, among those that follow from the rarest call of the chain
        same = by.get(chain[-1], [])
        if len(same) > 40:
            rare = min((by[f] for f in chain[:-1] if f in by), key=len, default=same)
            found, todo = set(rare[:40]), list(rare[:40])
            while todo and len(found) < 20000:
                for n in users.get(todo.pop(), ()):
                    if n not in found: found.add(n); todo.append(n)
            same = sorted(set(same) & found)[:400] or same[:40]
        links = set(chain)
        if len(same) > 1: same.sort(key=lambda i: (-len(links & {tape.events[n][1].fingerprint for n in before(i)}), len(before(i)), i))
        keep.update(same[:BEST])
    keep = {i for i in keep if not tape.events[i][1].outside and sum(sizes[r] for r in tape.events[i][1].regions) <= LARGEST}
    # one call of each kind, then more as long as there is room
    kinds, total = {}, 0
    for i in calls: kinds.setdefault(tape.events[i][1].kind, []).append(i)
    order = sorted((k, tape.events[i][1].size, i) for of in kinds.values() for k, i in enumerate(sorted(of[:400], key=lambda i: tape.events[i][1].size)[:40]))
    for _, size, i in order:
        if i in keep or total + size > room or len(needs[i]) > 200 or tape.events[i][1].outside: continue
        total += size; keep.add(i)
    if BESIDES:
        there = {kind(e[1]) for p in BESIDES for e in Tape(p).events if e[0] == "call"}
        for k, of in kinds.items():
            of = [i for i in of if not tape.events[i][1].outside]
            if k not in there and of: keep.add(min(of, key=lambda i: (len(needs[i]) > 200, tape.events[i][1].size)))
            elif k not in there: print("only with files that are not on the tape:", k)
    todo = list(keep)
    while todo:
        for n in needs[todo.pop()]:
            if n not in keep: keep.add(n); todo.append(n)
    # what has been made is also given back
    made = {h for h, i in given.items() if i in keep}
    for i in calls:
        c = tape.events[i][1]
        if ENDS.match(c.name) and c.handles and c.handles <= made and all(n in keep for n in needs[i]): keep.add(i)
    return keep, given

class Writer:
    def __init__(self, folder, name): self.name = name; self.o, self.written, self.folder, self.names = bytearray(), {}, folder, {}
    def content(self, c, source):
        if isinstance(c, tuple):
            self.o += b"\1" + number(len(c[1])) + c[1].encode(); self.copy(c[1], source); return
        h = hashlib.sha256(c).digest() if len(c) >= 256 else None
        if h in self.written and h: self.o += b"\2" + number(self.written[h]); return
        self.o += b"\0"
        if h: self.written[h] = len(self.o)
        self.o += c
    def copy(self, name, source):
        to = f"{self.folder}/pieces/{name}.gz"
        if os.path.exists(to): return
        os.makedirs(os.path.dirname(to), exist_ok=True); shutil.copy(f"{source}/pieces/{name}.gz", to)
        base = Bytes(gzip.open(to).read()).text().decode()
        if base: self.copy(base, source)

def unchecked(name, place):
    """Width of a row and bytes in it that do not count, from tests/tapes/unchecked.txt."""
    for l in open("tests/tapes/unchecked.txt"):
        f = l.split()
        if len(f) == 2 and f[0] in (name, "*") and f[1].split("@")[0] == place and "@" in f[1]: a, b = f[1].split("@")[1].split(":"); return int(a), [int(x) for x in b.split(",")]
    return 1, []

def sum_of(content):
    """As in Tape.java."""
    import struct
    h, mask, words = 0xCBF29CE484222325, (1 << 64) - 1, len(content) // 8
    for w in struct.unpack(f"<{words}Q", content[:8 * words]) + tuple(content[8 * words:]):
        if w & 0x7FF0000000000000 == 0x7FF0000000000000 and w & 0xFFFFFFFFFFFFF: w = 0x7FF8000000000000
        h = (h ^ w) * 0x9E3779B97F4A7C15 & mask; h = (h << 29 | h >> 35) & mask
    return struct.pack("<Q", h)

def small_count(c, parts, sizes):
    """The number of items, as it is on the tape: the largest one that divides all memory of the call."""
    r = [sizes[x] for x in parts]
    fits = [a[1] for a in c.arguments if a[0] == 10 and a[1] % 2 == 0 and a[1] >= 64 and all(s % (a[1] // 2) == 0 for s in r)]
    return max(fits, default=0)

def write(tape, keep, given, w, fewer=None):
    o, regions, count = w.o, {}, 0
    sizes, pending, alive, files, there = [], [], set(), {}, {}
    names, state, named = {}, {}, set()
    def know(r, pieces, addresses):
        """The whole content of a region, for `fewer`."""
        s = state[r]
        for at, n, c in pieces:
            for k in [k for k in s[1] if at <= k < at + n]: del s[1][k]
            s[0][at:at + n] = whole(c) if isinstance(c, tuple) else c
        for at, ref in addresses: s[1][at] = ref
    def reference(r):
        o.append(r[0])
        if r[0] == 3: o.extend(number(regions[r[1]]) + number(r[2]))
        elif r[0] in (4, 5, 6, 9): o.extend(number(r[1]))
    def change(pieces, addresses):
        o.extend(number(len(pieces))); last = 0
        for at, n, c in pieces: o.extend(number((at - last) // 8) + number(n)); w.content(c, tape.folder); last = at
        o.extend(number(len(addresses)))
        for at, r in addresses: o.extend(number(at // 8)); reference(r)
    def later(r, pieces, addresses):
        """Notes what comes to a region without a call on the tape: only the last state matters."""
        old, refs = pending[r]
        for at, n, c in pieces:
            for k in [k for k in refs if at <= k < at + n]: del refs[k]
        old += [(p, "s") for p in pieces]
        for at, ref in addresses: refs[at] = (4, ref[1]) if ref[0] == 6 else ref
    def merged(pieces):
        """The pieces one over the other, so that each byte comes once."""
        out = []
        for (at, n, c), _ in pieces:
            fresh = []
            for a, m, d in out:
                if a + m <= at or a >= at + n: fresh.append((a, m, d)); continue
                if isinstance(d, tuple): d = whole(d)
                if a < at: fresh.append((a, at - a, d[:at - a]))
                if a + m > at + n: fresh.append((at + n, a + m - at - n, d[at + n - a:]))
            fresh.append((at, n, c)); out = fresh
        out = sorted(out, key=lambda p: p[0])
        joined = []
        for a, m, d in out:
            # pieces that touch become one, unless one of them is a file of its own
            if joined and joined[-1][0] + joined[-1][1] == a and not isinstance(d, tuple) and not isinstance(joined[-1][2], tuple) and joined[-1][1] % 8 == 0: x = joined[-1]; joined[-1] = (x[0], x[1] + m, x[2] + d)
            else: joined.append((a, m, d))
        return joined
    def whole(c): return unpacked(tape.folder, f"pieces/{c[1]}.gz")
    def start(name):
        o.append(4)
        if name in names: o.extend(number(names[name]))
        else: names[name] = len(names); o.extend(number(names[name]) + number(len(name)) + name.encode())
    def value(v):
        if v[0] in (0, 10): o.append(v[0]); o.extend(number(v[1]))
        elif v[0] == 1: o.append(1); o.extend(v[1])
        else: reference(v)
    for i, e in enumerate(tape.events):
        if fewer:
            if e[0] == "new": state[len(sizes)] = [bytearray(e[1]), {}, True]
            elif e[0] == "set": know(e[1], e[2], e[3])
            elif e[0] == "gone": state.pop(e[1], None)
            elif e[0] == "call" and i in keep:
                c = e[1]
                small = fewer(i, c, state)
                before = {r: bytes(state[r][0]) for r in c.regions} if small else None
                for r, checksum, rest in c.changed:
                    if checksum: state[r][2] = False
                    else: know(r, *rest)
                if small:
                    parts, items = small
                    def some(b, wide): return b"".join(b[k * wide:(k + 1) * wide] for k in items)
                    new = {}
                    for r, wide in parts.items():
                        o.append(1); o.extend(number(wide * len(items))); new[r] = count; count += 1
                        b = some(before[r], wide)
                        if any(b): o.append(2); o.extend(number(new[r])); change([(0, len(b), b)], [])
                    start(c.name); o.extend(number(len(c.arguments)))
                    for v in c.arguments:
                        if v[0] == 3: o.append(3); o.extend(number(new[v[1]]) + number(0))
                        elif v == (10, small_count(c, parts, sizes)): value((10, 2 * len(items)))
                        else: value(v)
                    value(c.result)
                    after = [(r, some(bytes(state[r][0]), wide)) for r, wide in parts.items() if any(r == x[0] for x in c.changed)]
                    o.extend(number(len(after)))
                    for r, b in after: o.extend(number(new[r])); o.append(0); change([(0, len(b), b)], [])
                    for r in new.values(): o.append(3); o.extend(number(r))
                    for r, checksum, rest in c.changed: later(r, *rest)
                    continue
        if e[0] == "new": sizes.append(e[1]); pending.append(([], {})); alive.add(len(sizes) - 1)
        elif e[0] == "set": later(e[1], e[2], e[3])
        elif e[0] == "gone":
            if e[1] in regions: o.append(3); o.extend(number(regions[e[1]]))
            alive.discard(e[1]); pending[e[1]] = None
        elif e[0] == "stub": o.append(7); o.extend(number(e[1]) + number(len(e[2]))); [o.extend(number(n)) for n in e[2]]
        elif e[0] == "folder": files[e[1]] = None
        elif e[0] == "file": files[e[1]] = (e[2], e[3])
        elif e[0] == "away": files.pop(e[1], None)
        elif e[0] == "view":
            if e[1][0] != 4 or given.get(e[1][1]) not in keep: continue
            if e[2] > 40000 and not e[4] and "NO_SUMS" not in os.environ:
                # a large table of the library is there as a checksum, without the bytes that do not count
                content = bytearray(e[2])
                for at, n, d in e[3]: content[at:at + n] = whole(d) if isinstance(d, tuple) else d
                c = tape.events[given[e[1][1]]][1]; first = next((f"({a[1] >> 1 ^ -(a[1] & 1)})" for a in c.arguments if a[0] == 0), "")
                width, hidden = unchecked(w.name, f"{c.name}{first}/view")
                for b in hidden: content[b::width] = bytes(len(content[b::width]))
                o.append(13); reference(e[1]); o.extend(number(e[2]) + sum_of(content)); continue
            o.append(5); reference(e[1]); o.extend(number(e[2])); change(e[3], e[4])
        elif e[0] == "sum":
            if e[1][0] == 4 and given.get(e[1][1]) in keep: o.append(13); reference(e[1]); o.extend(number(e[2]) + e[3])
        elif i not in keep:
            for r, checksum, rest in e[1].changed:
                if not checksum: later(r, *rest)
        else:
            c = e[1]
            if files or there:
                # only the folders that a call has named so far, not those of other cases that ran at the same time
                for r in c.regions:
                    for (_, _, d), _ in pending[r][0]: named.update(re.findall(rb"/tmp/orekit-rs-tape/00000000/([^/\0]+/[^/\0\n]+)", whole(d) if isinstance(d, tuple) else d))
                for p in sorted((p for p in there if p not in files or (there[p] is None) != (files[p] is None)), reverse=True): o.append(11); o.extend(number(len(p)) + p); del there[p]
                for p in sorted(files):
                    if p in there and there[p] == files[p]: continue
                    if not any(p == n or p.startswith(n + b"/") or n.startswith(p + b"/") for n in named): continue
                    there[p] = f = files[p]
                    if f is None: o.append(9); o.extend(number(len(p)) + p)
                    else: o.append(10); o.extend(number(len(p)) + p + number(f[0])); w.content(f[1], tape.folder)
            for r in sorted(c.regions):
                if r not in regions: regions[r] = count; count += 1; o.append(1); o.extend(number(sizes[r]))
            for r in sorted(c.regions):
                pieces, refs = pending[r]
                if not pieces and not refs: continue
                live = {at: ref for at, ref in refs.items() if ref[0] != 3 or ref[1] in regions}
                o.append(2); o.extend(number(regions[r])); change(merged(pieces), sorted(live.items())); pending[r] = ([], {})
            if c.answers:
                o.append(6); o.extend(number(len(c.answers)))
                for k, q, a, n in c.answers: o.extend(number(k) + number(len(q)) + q + number(len(a)) + a + number(n))
            start(c.name)
            o.extend(number(len(c.arguments)))
            for v in c.arguments: value(v)
            value(c.result)
            o.extend(number(len(c.changed)))
            for r, checksum, rest in c.changed:
                o.extend(number(regions[r]))
                if checksum:
                    o.append(1); o.extend(checksum); o.extend(number(len(rest)))
                    for at, ref in rest: o.extend(number(at // 8)); reference(ref)
                else: o.append(0); change(*rest)
    o.append(0)

def packed(content):
    """As `packed` in Tape.java."""
    out, seen, at, indexed, i, size = bytearray(number(0) + number(len(content))), {}, 0, 0, 0, len(content)
    while i + 32 <= size:
        while indexed + 32 <= i: seen[content[indexed:indexed + 32]] = indexed; indexed += 32
        there = seen.get(content[i:i + 32])
        if there is None: i += 1; continue
        n = 32
        while i + n < size and n < 1 << 20 and content[there + n:there + n + 256] == content[i + n:i + n + 256] and i + n + 256 <= size: n += 256
        while i + n < size and content[there + n] == content[i + n]: n += 1
        out += number(i - at) + content[at:i] + number(n) + number(i - there); i += n; at = i
    out += number(size - at) + content[at:]
    return gzip.compress(bytes(out), 9, mtime=0)

if __name__ == "__main__":
    out, room, rest = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
    w = Writer(os.path.dirname(out) or ".", os.path.basename(out).split(".")[0].split("-")[0])
    report = []
    for path, list_ in zip(rest[::2], rest[1::2]):
        wanted = {("#", int(l.split()[0][1:]), int(l.split()[1], 16)) if l[0] == "#" else tuple(int(x, 16) for x in l.split()) for l in open(list_) if l.strip()} if os.path.exists(list_) else set()
        tape = Tape(path); keep, given = choose(tape, wanted, room if path == rest[0] else 0)
        write(tape, keep, given, w)
        report.append(f"{len(keep)} of {sum(e[0] == 'call' for e in tape.events)} calls")
    w.o.append(0)
    content = packed(bytes(w.o))
    open(out, "wb").write(content)
    print(os.path.basename(out), ", ".join(report), f"{len(content)} bytes")
