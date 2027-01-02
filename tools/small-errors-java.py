#!/usr/bin/env python3
"""Errors that the recorded answers miss: tries them with the comparisons with Java, and finds the calls that show them. Needs tools/small-errors.py build <results> and tools/record.sh build before.

  tools/small-errors-java.py seek <data> <seeds> [Comparison ...]   records large tapes with other random numbers (seeds as 1-3, or cases for those of tools/check-small-errors.sh), plays the errors
                                             that are still missed with each, and notes the calls that show them
  tools/small-errors-java.py record <data> <seeds> [Comparison ...]   only records them
  tools/small-errors-java.py java [N ...]    runs the comparison with Java with each missed error that has no note, with the cases of tools/check-small-errors.sh
  tools/small-errors-java.py together [N ...]   the same with many errors in one run, one in each function: only where values differ are the halves tried, until single errors are left. First
                                             build with: tools/small-errors-java.py library [N ...]. SEEDS=1-3 gives the random numbers
  tools/small-errors-java.py sizes           finds how many bytes the calls of each noted error take alone
  tools/small-errors-java.py cut <most>      cuts the noted calls that take no more bytes out of the large tapes: new tapes in target/small-errors/new

ONLY_RECORDED=1 tools/small-errors-java.py seek .. leaves out what is not recorded yet.
<data> is a folder of tools/make_test_data.py. Notes are in target/small-errors/shown.json: for each error the large tape and the fingerprints of the calls."""
import collections, fcntl, importlib.util, json, os, re, shutil, signal, subprocess, sys, time, zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
spec = importlib.util.spec_from_file_location("small_errors", os.path.join(os.path.dirname(os.path.abspath(__file__)), "small-errors.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
LARGE, NOTES, MISSED = "target/small-errors/large", "target/small-errors/shown.json", ("missed", "reach", "crash", "endless")

def built():
    """What tools/small-errors.py build has made: the program that plays tapes, the library for Java, and the numbers of the errors in both."""
    return json.load(open("target/small-errors/built.json"))

def notes(): return json.load(open(NOTES)) if os.path.exists(NOTES) else {}
def note(new):
    """Adds notes to those that are there, which another run may have written."""
    with open(NOTES + ".lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        all_ = {**new, **notes()}
        with open(NOTES + ".new", "w") as f: json.dump(all_, f, indent=0)
        os.replace(NOTES + ".new", NOTES)

def record(c, tape, arguments, quota, data, seed):
    """A large tape with fingerprints; whether the comparison finds all bits equal to Orekit's."""
    if os.path.exists(f"{LARGE}/{tape}.tape.gz"): return True
    for a in [a for a in arguments if a.startswith("seed=")]: seed, arguments = a[5:], [x for x in arguments if x != a]
    options, arguments = [a for a in arguments if a.startswith("-D")], [a for a in arguments if not a.startswith("-D")]
    env = dict(os.environ, FINGERPRINTS="1", TAPE=tape, TAPE_TO=LARGE, TAPE_DATA=data, JAVA_OPTS="-Xmx3g" + (f" -Dorekit.seed={seed}" if seed else "") + "".join(" " + o for o in options))
    if quota != "-": env["QUOTA"] = quota
    p = subprocess.Popen(["tools/record.sh", c + "Parity", *arguments], env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, errors="replace", start_new_session=True)
    try: out, err = p.communicate(timeout=int(os.environ.get("LIMIT", 1200)))
    except subprocess.TimeoutExpired: os.killpg(p.pid, signal.SIGKILL); p.wait(); print(f"  {tape}: takes too long", flush=True); return False
    if p.returncode and "TAPE: too long" in out + err and quota != "-" and int(quota) > 500000: return record(c, tape, arguments, str(int(quota) // 4), data, seed)
    if p.returncode:
        lines = [l for l in (out + err).splitlines() if not l.startswith(("TAPE: looks", "PASS"))]
        print(f"  {tape} {' '.join(arguments)}: no tape", *lines[-6:], sep="\n    ", flush=True)
    return not p.returncode

def cases():
    """What tools/check-small-errors.sh runs for each error: the arguments of the comparison."""
    import change_all
    found = {}
    for e in change_all.errors():
        text, options = e[4].split("|", 1)
        if e[5]: options = (options or "-Xmx2g") + " -Dcase=" + e[5]
        found[S.sign(e)] = (text.split(), options)
    return found

# these write into a folder that the recording of every comparison empties
ALONE = ("Data", "DataSet", "DamagedFiles")

def planned(seeds, names, left):
    """The large tapes: comparison, name, arguments, quota, seed. Without seeds the cases of tools/check-small-errors.sh, which are known to show the errors with Java, those for many errors first."""
    all_, plan = S.errors(), {l.split()[0][:-6]: l.split()[1:] for l in open("tests/tapes/list.txt") if l.strip() and l[0] != "#"}
    names = names or sorted({all_[n][0] for n in left} & set(plan))
    os.makedirs(LARGE + "/pieces", exist_ok=True); shutil.copy("tests/tapes/unchecked.txt", LARGE)
    jobs = [(c, f"{c}Parity-s{s}", plan[c][1:], plan[c][0], s) for s in seeds for c in names]
    if not seeds:
        known, some = cases(), collections.Counter()
        for n in sorted(left):
            if all_[n][0] in names and S.sign(all_[n]) in known:
                arguments, options = known[S.sign(all_[n])]
                some[all_[n][0], (*arguments, *re.findall(r"-D\S+", options))] += 1
        for (c, arguments), _ in some.most_common(): jobs.append((c, f"{c}Parity-c{zlib.crc32(repr(arguments).encode()):08x}", list(arguments), os.environ.get("QUOTA", "4000000"), None))
    nothing = set(open(f"{LARGE}/nothing.txt").read().split()) if os.path.exists(f"{LARGE}/nothing.txt") else ()
    return [j for j in jobs if j[1] not in nothing]

def many(what, jobs):
    """Several at once, and then one after the other those that need it."""
    with ThreadPoolExecutor(int(os.environ.get("WORKERS", 3))) as pool: yield from (f.result() for f in as_completed([pool.submit(what, j) for j in jobs if j[0] not in ALONE]))
    yield from map(what, [j for j in jobs if j[0] in ALONE])

def prepare(data, seeds, names):
    """Only records the large tapes."""
    all_, found, shown = S.errors(), S.results(), notes()
    left = {n for n, e in enumerate(all_) if found.get(S.sign(e), ("",))[0] in MISSED and S.sign(e) not in shown}
    def one(job):
        start = time.time(); good = record(*job[:4], data, job[4])
        return job, good, time.time() - start
    for job, good, seconds in many(one, planned(seeds, names, left)):
        print(job[1], *job[2], "recorded" if good else "no tape", f"{os.path.getsize(f'{LARGE}/{job[1]}.tape.gz') / 1e6:.1f} MB" if good else "", f"{seconds:.0f} s", flush=True)

def seek(data, seeds, names):
    """Plays the errors that are still missed with large tapes."""
    all_, found, shown, parts = S.errors(), S.results(), notes(), built()
    left = {n for _, _, some in parts for n in some if found.get(S.sign(all_[n]), ("",))[0] in MISSED and S.sign(all_[n]) not in shown}
    jobs, known = planned(seeds, names, left), cases()
    sought = set(open(f"{LARGE}/sought.txt").read().split()) if os.path.exists(f"{LARGE}/sought.txt") else ()
    jobs = [j for j in jobs if j[1] not in sought]
    if os.environ.get("ONLY_RECORDED"): jobs = [j for j in jobs if os.path.exists(f"{LARGE}/{j[1]}.tape.gz")]
    def one(job):
        c, tape, arguments, quota, seed = job
        if not any(all_[n][0] in (c, "New") for n in left): return tape, {}
        start = time.time()
        if not record(c, tape, arguments, quota, data, seed): return tape, {}
        new, tried, usual = {}, 0, 0
        for binary, _, some in parts:
            status, usual, out = S.play(os.path.abspath(binary), tape, "reach", 1200, LARGE)
            if status != "missed": print(f"  {tape} does not play: {status} {out[-300:]}", flush=True); return tape, {}
            reached = {int(n) for n in re.search(rb"REACHED ?(.*)", out)[1].split()} & left & set(some)
            # those that Java noticed in another way are tried too where that is quick
            case = None if seed else (tuple(a for a in arguments if a[:2] != "-D"), tuple(a for a in arguments if a[:2] == "-D"))
            own = lambda n: all_[n][0] == c and (case is None or S.sign(all_[n]) not in known or case == (tuple(known[S.sign(all_[n])][0]), tuple(re.findall(r"-D\S+", known[S.sign(all_[n])][1]))))
            for n in sorted(n for n in reached if own(n) or usual < 3):
                if n not in left: continue
                tried += 1
                status, _, text = S.play(os.path.abspath(binary), tape, n, max(30, 10 * usual), LARGE)
                chain = re.search(rb"CHOSEN((?: [0-9a-f]{16})+)", text)
                if status == "tape" and chain: new[n] = chain[1].decode().split()
        print(f"{tape} {' '.join(arguments)}: {tried} reached, {len(new)} shown, plays {usual:.0f} s, {time.time() - start:.0f} s", flush=True)
        # what has been looked at is not looked at again; tapes that show something stay for `cut`
        with open(f"{LARGE}/sought.txt", "a") as f: f.write(tape + "\n")
        if not new and not any(v[0] == tape for v in list(shown.values())):
            with open(f"{LARGE}/nothing.txt", "a") as f: f.write(tape + "\n")
            os.remove(f"{LARGE}/{tape}.tape.gz")
        return tape, new
    for tape, new in many(one, jobs):
        for n, chain in new.items():
            if n in left: left.discard(n); shown[S.sign(all_[n])] = [tape, *chain]
        note(shown)
    print(len(shown), "shown,", len(left), "left")

def reaching(numbers):
    """The comparisons whose tapes reach each of these errors, first those that reach the fewest of them, which are made for that part."""
    path, tapes = "target/small-errors/reaching.json", sorted(f[:-8] for f in os.listdir("tests/tapes") if f.endswith(".tape.gz"))
    done = json.load(open(path)) if os.path.exists(path) else {}
    def one(job):
        (binary, _, some), tape = job
        status, _, out = S.play(os.path.abspath(binary), tape, "reach", 1200)
        return tape, [int(n) for l in re.findall(rb"REACHED ?(.*)", out) for n in l.split()]
    jobs = [(p, tape) for p in built() for tape in tapes if p[1] + tape not in done and any(n in p[2] for n in numbers)]
    with ThreadPoolExecutor(int(os.environ.get("WORKERS", 3))) as pool:
        for (p, tape), (_, reached) in zip(jobs, pool.map(one, jobs)): done[p[1] + tape] = reached; json.dump(done, open(path, "w"))
    some = collections.defaultdict(set)
    for p in built():
        for tape in tapes:
            for n in done.get(p[1] + tape, ()): some[tape.split("Parity")[0]].add(n)
    return {n: [c for c, _ in sorted(((c, len(s)) for c, s in some.items() if n in s), key=lambda x: x[1])] for n in numbers}

def java(numbers):
    """Each run alone in its own process with the library that has all errors, one switched on."""
    all_, found, shown, known = S.errors(), S.results(), notes(), cases()
    library = {n: file for _, file, some in built() for n in some}
    path = "target/small-errors/java.json"
    done = json.load(open(path)) if os.path.exists(path) else {}
    wanted = [n for n in (numbers or sorted(library)) if S.sign(all_[n]) not in shown and S.sign(all_[n]) not in done and found[S.sign(all_[n])][0] in MISSED]
    usual, where = {}, reaching([n for n in wanted if all_[n][0] == "New"])
    def run(c, arguments, options, number, limit, file):
        env = dict(os.environ, OREKIT_RS_LOCKED="1", OREKIT_RS_FILE=os.path.abspath(file), OREKIT_RS_PROFILE="quick", JAVA_OPTS=(options or "-Xmx2g") + " -Dspeed=false", JAVA_LIMIT=str(int(limit)), CHANGED=str(number))
        p = subprocess.Popen(["tools/java.sh", c + "Parity", *arguments], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
        last = ""
        for l in p.stdout:
            if l.strip(): last = l.strip()
            if re.match("FAIL.", l): p.kill(); p.wait(); return "java", l.strip()[:200]
        p.wait()
        return {0: "both", 137: "endless", 134: "crash"}.get(p.returncode, "java" if re.search("DIFFER$|FAILED$", last) else "crash"), last[:200]
    def with_(c, arguments, options, n):
        key = (c, *arguments, options, library[n])
        start = time.time()
        if key not in usual:
            usual[key] = (*run(c, arguments, options, 4294967295, 1500, library[n]), time.time() - start)
        status, line, seconds = usual[key]
        if status != "both": return "unusable", f"fails without an error: {line}"
        return run(c, arguments, options, n, max(300, 5 * seconds), library[n])
    def one(n):
        e = all_[n]
        if e[0] != "New": return n, *with_(e[0], *known.get(S.sign(e), ([], "")), n)
        # which comparison would notice a new error is not known: those whose recorded answers reach it, as many as TRY says
        tried = []
        for c in where.get(n, [])[:int(os.environ.get("TRY", 4))]:
            status, line = with_(c, [], "", n)
            if status == "java": return n, status, f"{c}Parity: {line}"
            tried.append((status, c, line))
        good = [c for status, c, _ in tried if status == "both"]
        return n, *(("both", " ".join(good)) if good else (tried[0][0], " ".join(f"{c}: {line}" for _, c, line in tried)[:300]) if tried else ("unreached", ""))
    with ThreadPoolExecutor(int(os.environ.get("WORKERS", 3))) as pool:
        for n, result, line in pool.map(one, wanted):
            done[S.sign(all_[n])] = [result, line]; json.dump(done, open(path, "w"), indent=0)
            print(n, all_[n][0], result, line, flush=True)

TOGETHER = "target/small-errors/together"

def library(numbers):
    """One library for Java with all of these errors."""
    file, fitting, single = S.build(f"{S.FOLDER}/library", numbers, "--lib", "--features", "bridge")
    shutil.copy(file, TOGETHER + ".so"); json.dump(sorted(fitting), open(TOGETHER + "-in.json", "w"))
    print(len(fitting), "errors; not these:", *sorted(single), flush=True)

def layers(numbers):
    """Groups of errors that do not hide each other: no two of them in the same function, or in one inside of another."""
    all_, out = S.errors(), []
    def place(n):
        path, old, new = all_[n][1:4]; text = open(path).read(); where = S.smallest(text, old, new)
        inside = [f for f in S.functions(text) if where and f[0] < where[0] and where[0] + len(where[1]) < f[1]]
        # errors in constants change no function
        return (path, *max(inside)[:2]) if inside else (path, -n, -n)
    for n in numbers:
        p = place(n)
        for layer in out:
            if not any(q[0] == p[0] and q[1] <= p[2] and p[1] <= q[2] for q in layer.values()): layer[n] = p; break
        else: out.append({n: p})
    return [list(layer) for layer in out]

def together(numbers):
    """Results in target/small-errors/together.json: for each error and comparison whether Java noticed it, found all bits equal though it ran ("both"), or never came there ("reach")."""
    import tempfile, threading
    all_, there, path, lock = S.errors(), set(json.load(open(TOGETHER + "-in.json"))), TOGETHER + ".json", threading.Lock()
    done = json.load(open(path)) if os.path.exists(path) else {}
    numbers = [n for n in numbers or sorted(there) if n in there]
    plan, where = {l.split()[0][:-6] for l in open("tests/tapes/list.txt") if l.strip() and l[0] != "#"}, reaching(numbers)
    def run(c, arguments, seed, some, limit):
        options, arguments = [a for a in arguments if a[:2] == "-D"], [a for a in arguments if a[:2] != "-D" and a[:5] != "seed="]
        with tempfile.NamedTemporaryFile("r") as reached:
            env = dict(os.environ, OREKIT_RS_LOCKED="1", OREKIT_RS_FILE=os.path.abspath(TOGETHER + ".so"), OREKIT_RS_PROFILE="quick", JAVA_LIMIT=str(int(limit)), CHANGED="+" + "+".join(map(str, some)),
                REACHED_TO=reached.name, JAVA_OPTS=" ".join(["-Xmx2g -Dspeed=false", *options]) + (f" -Dorekit.seed={seed}" if seed else ""))
            p, start, result = subprocess.Popen(["tools/java.sh", c + "Parity", *arguments], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace"), time.time(), None
            last = ""
            for l in p.stdout:
                if l.strip(): last = l.strip()
                if re.match("FAIL.", l): p.kill(); result = "java"; break
            p.wait()
            result = result or {0: "both", 137: "endless", 134: "crash"}.get(p.returncode, "java" if re.search("DIFFER$|FAILED$", last) else "crash")
            return result, {int(x) for x in reached.read().split()}, last[:200], time.time() - start
    def tell(job, n, result, line=""):
        with lock:
            done.setdefault(S.sign(all_[n]), {})[" ".join([job[0], *job[1], f"seed={job[2]}"])] = [result, line]
            with open(path, "w") as f: json.dump(done, f, indent=0)
        if result not in ("both", "reach"): print(n, all_[n][1], *job, result, line, flush=True)
    def settle(job, some):
        some = [n for n in some if not any(v[0] == "java" for v in done.get(S.sign(all_[n]), {}).values())]
        if not some: return
        result, reached, line, seconds = run(*job, some, LIMIT)
        if result == "java":
            # it may not be an error that differs
            if job not in good: good[job] = run(*job, [], LIMIT)[0]
            if good[job] != "both": print(" ".join([job[0], *job[1]]), "seed", job[2], "differs without an error:", line, flush=True); return
        print(f"{job[0]} {' '.join(job[1])} seed {job[2]}: {len(some)} together, {result}, {len(reached)} reached, {seconds:.0f} s", flush=True)
        if result == "both":
            for n in some: tell(job, n, "both" if n in reached else "reach")
        elif len(some) == 1: tell(job, some[0], result, line)
        else:
            # the cause is among those that ran before the first difference
            first = [n for n in some if n in reached]; rest = [n for n in some if n not in reached]
            if first and rest: settle(job, first); settle(job, rest)
            else: settle(job, some[:len(some) // 2]); settle(job, some[len(some) // 2:])
    def one(job):
        key = " ".join([job[0], *job[1], f"seed={job[2]}"])
        for layer in layers([n for n in wanted[job[:2]] if key not in done.get(S.sign(all_[n]), {})]): settle(job, layer)
    # the cases that showed an error once, now with other random numbers; a new error, for which there is none, goes with the usual cases of the comparisons that reach it
    known, wanted, usual, good, LIMIT = cases(), collections.defaultdict(list), {}, {}, int(os.environ.get("LIMIT", 900))
    for e, (arguments, options) in ((e, known.get(S.sign(e))) for e in all_ if S.sign(e) in known):
        usual.setdefault(e[0], collections.Counter())[(*arguments, *re.findall(r"-D\S+", options))] += 1
    for n in numbers:
        arguments, options = known.get(S.sign(all_[n]), (None, None))
        if arguments is not None: wanted[all_[n][0], (*arguments, *re.findall(r"-D(?!case)\S+", options))].append(n)
        else:
            for c in where.get(n, [])[:int(os.environ.get("TRY", 4))]:
                if c in usual: wanted[c, usual[c].most_common(1)[0][0]].append(n)
    a, b = map(int, os.environ.get("SEEDS", "1-1").split("-"))
    jobs = [(c, arguments, seed) for seed in range(a, b + 1) for c, arguments in sorted(wanted, key=lambda k: -len(wanted[k])) if c in plan and c not in ALONE]
    print(len(jobs), "runs at least", flush=True)
    with ThreadPoolExecutor(int(os.environ.get("WORKERS", 2))) as pool: list(pool.map(one, jobs))

SIZES = "target/small-errors/sizes.json"

def size(name):
    """Notes how long a tape becomes with the calls of each error alone that a large tape shows, in a process of its own because of the memory it takes."""
    import cut_tape as C, fcntl, tempfile
    def length(chain):
        with tempfile.TemporaryDirectory() as to:
            w = C.Writer(to, name.split("-")[0]); keep, given = C.choose(tape, {tuple(int(x, 16) for x in chain)}, 0)
            C.write(tape, keep, given, w); w.o.append(0)
            pieces = os.listdir(to + "/pieces") if os.path.isdir(to + "/pieces") else []
            return len(C.packed(bytes(w.o))) + sum(os.path.getsize(f"{to}/pieces/{f}") for f in pieces if not os.path.exists(f"tests/tapes/pieces/{f}"))
    done = json.load(open(SIZES)) if os.path.exists(SIZES) else {}
    mine = {k: v[1:] for k, v in notes().items() if v[0] == name and k not in done}
    if not mine: return
    tape = C.Tape(f"{LARGE}/{name}.tape.gz")
    new = {k: length(chain) for k, chain in mine.items()}
    with open(SIZES + ".lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        done = {**(json.load(open(SIZES)) if os.path.exists(SIZES) else {}), **new}
        with open(SIZES, "w") as f: json.dump(done, f, indent=0)
    print(name, sorted(new.values()), flush=True)

def sizes():
    done, at = json.load(open(SIZES)) if os.path.exists(SIZES) else {}, lambda name: f"{LARGE}/{name}.tape.gz"
    for name in sorted({v[0] for k, v in notes().items() if k not in done and os.path.exists(at(v[0]))}, key=lambda name: os.path.getsize(at(name))):
        try: p = subprocess.run(["bash", "-c", 'ulimit -v 7000000; exec nice -n 10 "$0" "$1" size "$2"', sys.executable, os.path.abspath(__file__), name], timeout=1200, capture_output=True, text=True)
        except subprocess.TimeoutExpired: print(name, "takes too long", flush=True); continue
        print((p.stdout or p.stderr.strip().split("\n")[-1]).strip()[:300], flush=True)

def cut(most):
    """Errors whose calls alone take more bytes than this are left out, and written down. So are those that the tapes notice already, and those that a unit test notices if they take more than a tenth of this."""
    known = S.results()
    shown, out, long_ = notes(), "target/small-errors/new", json.load(open(SIZES))
    shutil.rmtree(out, ignore_errors=True); os.makedirs(out + "/pieces")
    of, left = collections.defaultdict(lambda: collections.defaultdict(list)), []
    for i, (tape, *chain) in shown.items():
        result = known.get(i, ("",))[0]
        if result == "tape" or result == "unit" and long_.get(i, 1 << 40) > most / 10: continue
        if long_.get(i, 1 << 40) <= most: of[tape.split("-")[0]][tape].append(chain)
        else: left.append([i, tape, long_.get(i)])
    with open("target/small-errors/too-long.json", "w") as f: json.dump(left, f, indent=0)
    print(len(shown) - len(left), "errors,", len(left), "left out")
    for name, tapes in sorted(of.items()):
        k = 2
        while os.path.exists(f"tests/tapes/{name}-{k}.tape.gz"): k += 1
        arguments = []
        for tape, chains in sorted(tapes.items()):
            with open(f"{LARGE}/{tape}.txt", "w") as f: f.writelines(" ".join(c) + "\n" for c in chains)
            arguments += [f"{LARGE}/{tape}.tape.gz", f"{LARGE}/{tape}.txt"]
        if subprocess.run([sys.executable, "tools/cut_tape.py", f"{out}/{name}-{k}.tape.gz", "0", *arguments]).returncode: print(name, "failed", flush=True)

if __name__ == "__main__":
    what, args = sys.argv[1], sys.argv[2:]
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    if what in ("seek", "record"): a, b = ("1-0" if args[1] == "cases" else args[1]).split("-"); {"seek": seek, "record": prepare}[what](os.path.abspath(args[0]), range(int(a), int(b) + 1), args[2:])
    if what == "java": java([int(n) for n in args])
    if what == "library": library([int(n) for n in args])
    if what == "together": together([int(n) for n in args])
    if what == "size": size(args[0])
    if what == "sizes": sizes()
    if what == "cut": cut(int(args[0]))
