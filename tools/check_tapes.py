#!/usr/bin/env python3
"""Finds results on the tapes that the comparisons with Java do not look at: tools/check_tapes.py [--jobs N] [--limit seconds] <Comparison>...

For each kind of result (function and place, see Tape.java) one result somewhere in the run of the quickest comparison that has it gets a wrong last bit. If the comparison does not
notice, all results of the kind do; then other comparisons are tried. What none of them notices belongs into tests/tapes/unchecked.txt, and the tests leave it out. Writes what it
has found to target/tape/checked.txt. PLACES=<file> looks only at those in the file."""
import os, random, re, signal, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

arguments = sys.argv[1:]
def option(name, usual):
    if name not in arguments: return usual
    i = arguments.index(name); value = int(arguments[i + 1]); del arguments[i:i + 2]; return value
JOBS, LIMIT = option("--jobs", 3), option("--limit", 120)
plan = {l.split()[0]: l.split()[2:] for l in open("tests/tapes/list.txt") if l.strip() and l[0] != "#"}

def run(name, args, spoil, only=-1):
    """Whether something differs; stops at the first difference."""
    env = dict(os.environ, SPOIL=spoil, ONLY=str(only))
    p = subprocess.Popen(["tools/record.sh", name] + args, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, start_new_session=True, text=True, errors="replace")
    start, lines, noticed = time.time(), [], False
    import threading
    timer = threading.Timer(LIMIT, lambda: os.killpg(p.pid, signal.SIGKILL)); timer.start()
    for line in p.stdout:
        lines.append(line)
        if spoil != "list" and re.match(r"FAIL.", line): noticed = True; break
    late = time.time() - start >= LIMIT
    try: os.killpg(p.pid, signal.SIGKILL)
    except ProcessLookupError: pass
    status = p.wait(); timer.cancel()
    return ("late" if late and not noticed else noticed or status != 0), lines

def smaller(args):
    """Fewer cases have the same kinds of results."""
    out = args[:]
    for i, a in enumerate(out):
        if a.isdigit() and int(a) > 8: out[i] = str(max(8, int(a) // 6)); break
    return out

def kinds(name):
    args = plan[name]
    for few in (smaller(args), args):
        start = time.time(); failed, lines = run(name, few, "list")
        if not failed: return name, few, time.time() - start, {l.split()[1]: int(l.split()[2]) for l in lines if l.startswith("KIND ")}
    return name, args, None, lines[-2:]

def one(kind):
    r, tried = random.Random(kind), []
    for seconds, name, few, count in sorted(places[kind])[:4]:
        for only in (r.randrange(count), -1):
            noticed, _ = run(name, few, kind, only)
            tried.append(name)
            if noticed is True: return f"{kind} noticed by {name} after {len(tried)} of {len(places[kind])}\n"
    return f"{kind} UNCHECKED by {' '.join(dict.fromkeys(tried))} of {len(places[kind])}\n"

os.makedirs("target/tape", exist_ok=True)
places = {}
with open("target/tape/checked.txt", "a") as log, ThreadPoolExecutor(JOBS) as pool:
    for name, few, seconds, found in pool.map(kinds, arguments or list(plan)):
        if seconds is None: print(name, "fails without an error", found, flush=True); continue
        for k, n in found.items(): places.setdefault(k, []).append((seconds, name, few, n))
    # only these, if there is a list of places
    if os.environ.get("PLACES"): wanted = set(open(os.environ["PLACES"]).read().split()); places = {k: v for k, v in places.items() if k in wanted}
    print(len(places), "places", flush=True)
    for text in pool.map(one, sorted(places)): log.write(text); log.flush(); print(text, end="", flush=True)
