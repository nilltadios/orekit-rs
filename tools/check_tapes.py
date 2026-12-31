#!/usr/bin/env python3
"""Finds results on the tapes that the comparisons with Java do not look at: tools/check_tapes.py [--jobs N] [--limit seconds] <Comparison>...

For each kind of result (function and place, see Tape.java) one result somewhere in the run gets a wrong last bit. If the comparison does not notice, all results of the kind do. If it
still does not notice, the kind goes to tests/tapes/unchecked.txt, and the tests leave it out. Writes what it has found to target/tape/checked.txt."""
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

def one(name):
    args = plan[name]
    for few in (smaller(args), args):
        failed, lines = run(name, few, "list")
        if not failed: break
    if failed: return f"{name} FAILS WITHOUT AN ERROR {lines[-2:]}\n"
    kinds = {l.split()[1]: int(l.split()[2]) for l in lines if l.startswith("KIND ")}
    out, r = "", random.Random(name)
    for kind, count in kinds.items():
        noticed, _ = run(name, few, kind, r.randrange(count))
        how = "one"
        if noticed is not True: noticed, _ = run(name, few, kind); how = "all"
        if noticed is not True and few != args: noticed, _ = run(name, args, kind); how = "all of many"
        out += f"{name} {kind} {count} {'noticed ' + how if noticed is True else 'LATE' if noticed == 'late' else 'UNCHECKED'}\n"
    return out

os.makedirs("target/tape", exist_ok=True)
with open("target/tape/checked.txt", "a") as log, ThreadPoolExecutor(JOBS) as pool:
    for text in pool.map(one, arguments or list(plan)): log.write(text); log.flush(); print(text, end="", flush=True)
