#!/usr/bin/env python3
"""Errors that the recorded answers miss: tries them with the comparisons with Java, and finds the calls that show them. Needs tools/small-errors.py build <results> and tools/record.sh build before.

  tools/small-errors-java.py seek <data> <seeds> [Comparison ...]   records large tapes with other random numbers (seeds as 1-3), plays the errors that are still missed with each, and notes the calls that show them
  tools/small-errors-java.py java [N ...]    runs the comparison with Java with each missed error that has no note, with the cases of tools/check-small-errors.sh
  tools/small-errors-java.py cut             cuts the noted calls out of the large tapes: new tapes in target/small-errors/new

<data> is a folder of tools/make_test_data.py. Notes are in target/small-errors/shown.json: for each error the large tape and the fingerprints of the calls."""
import collections, importlib.util, json, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
spec = importlib.util.spec_from_file_location("small_errors", os.path.join(os.path.dirname(os.path.abspath(__file__)), "small-errors.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
LARGE, NOTES, BINARY, MISSED = "target/small-errors/large", "target/small-errors/shown.json", "target/small-errors/replay", ("missed", "reach", "crash", "endless")

def notes(): return json.load(open(NOTES)) if os.path.exists(NOTES) else {}
def note(all_):
    with open(NOTES + ".new", "w") as f: json.dump(all_, f, indent=0)
    os.replace(NOTES + ".new", NOTES)

def record(name, seed, data, quota=None, arguments=None):
    """A large tape with fingerprints; its name if the comparison finds all bits equal to Orekit's."""
    plan = {l.split()[0]: l.split()[1:] for l in open("tests/tapes/list.txt") if l.strip() and l[0] != "#"}[name + "Parity"]
    tape = f"{name}Parity-s{seed}"
    if os.path.exists(f"{LARGE}/{tape}.tape.gz"): return tape
    env = dict(os.environ, FINGERPRINTS="1", TAPE=tape, TAPE_TO=LARGE, TAPE_DATA=data, JAVA_OPTS=f"-Xmx3g -Dorekit.seed={seed}")
    quota = quota or plan[0]
    if quota != "-": env["QUOTA"] = quota
    try: p = subprocess.run(["tools/record.sh", name + "Parity", *(arguments or plan[1:])], env=env, capture_output=True, text=True, errors="replace", timeout=1200)
    except subprocess.TimeoutExpired: return None
    if p.returncode: print(f"  {tape}: no tape: {(p.stdout + p.stderr)[-300:]}", flush=True); return None
    return tape

def seek(data, seeds, names):
    all_, found, shown, built = S.errors(), S.results(), notes(), set(json.load(open("target/small-errors/built.json")))
    left = {n for n in built if found.get(S.sign(all_[n]), ("",))[0] in MISSED and S.sign(all_[n]) not in shown}
    names = names or sorted({all_[n][0] for n in left} - {"Ntrip"})
    os.makedirs(LARGE + "/pieces", exist_ok=True); shutil.copy("tests/tapes/unchecked.txt", LARGE)
    jobs = [(c, s) for s in seeds for c in names]
    def one(job):
        c, s = job
        if not any(all_[n][0] == c for n in left): return job, None, {}
        start, tape = time.time(), record(c, s, data)
        if not tape: return job, None, {}
        status, usual, out = S.play(BINARY, tape, "reach", 1200, LARGE)
        if status != "missed": print(f"  {tape} does not play: {status} {out[-300:]}", flush=True); return job, None, {}
        reached = {int(n) for n in re.search(rb"REACHED ?(.*)", out)[1].split()} & left
        new = {}
        for n in sorted(reached):
            status, _, text = S.play(BINARY, tape, n, max(30, 10 * usual), LARGE)
            chain = re.search(rb"CHOSEN((?: [0-9a-f]{16})+)", text)
            if status == "tape" and chain: new[n] = chain[1].decode().split()
        print(f"{tape}: {len(reached)} reached, {len(new)} shown, {time.time() - start:.0f} s", flush=True)
        if not new: os.remove(f"{LARGE}/{tape}.tape.gz")
        return job, tape, new
    with ThreadPoolExecutor(int(os.environ.get("WORKERS", 3))) as pool:
        for job, tape, new in pool.map(one, jobs):
            for n, chain in new.items():
                if n in left: left.discard(n); shown[S.sign(all_[n])] = [tape, *chain]
            note(shown)
    print(len(shown), "shown,", len(left), "left")

def java(numbers):
    """Each run alone in its own process with the library that has all errors, one switched on."""
    import change_all
    all_, found, shown, built = S.errors(), S.results(), notes(), json.load(open("target/small-errors/built.json"))
    cases = {tuple(e[:4]): (e[4], e[5]) for e in change_all.errors()}
    path = "target/small-errors/java.json"
    done = json.load(open(path)) if os.path.exists(path) else {}
    wanted = [n for n in (numbers or built) if S.sign(all_[n]) not in shown and S.sign(all_[n]) not in done and found[S.sign(all_[n])][0] in MISSED]
    usual = {}
    def run(c, arguments, options, number, limit):
        env = dict(os.environ, OREKIT_RS_LOCKED="1", OREKIT_RS_FILE=os.path.abspath("target/small-errors/bridge.so"), OREKIT_RS_PROFILE="quick", JAVA_OPTS=(options or "-Xmx2g") + " -Dspeed=false", JAVA_LIMIT=str(int(limit)), CHANGED=str(number))
        p = subprocess.Popen(["tools/java.sh", c + "Parity", *arguments], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
        last = ""
        for l in p.stdout:
            if l.strip(): last = l.strip()
            if re.match("FAIL.", l): p.kill(); p.wait(); return "java", l.strip()[:200]
        p.wait()
        return {0: "both", 137: "endless", 134: "crash"}.get(p.returncode, "java" if re.search("DIFFER$|FAILED$", last) else "crash"), last[:200]
    def one(n):
        e = all_[n]; key = tuple(e[:4]); text, only = cases.get(key, ("|", "")); text, options = text.split("|", 1)
        # the single case that the script names comes after the number of cases
        arguments = text.split(" ", 1) if text else []
        if only: arguments = [*(arguments or ["200"])[:1], *arguments[1:], only]
        start = time.time()
        if (e[0], text, only) not in usual:
            usual[e[0], text, only] = (*run(e[0], arguments, options, 4294967295, 3000), time.time() - start)
        status, line, seconds = usual[e[0], text, only]
        if status != "both": return n, "unusable", f"fails without an error: {line}"
        return n, *run(e[0], arguments, options, n, max(300, 5 * seconds))
    with ThreadPoolExecutor(int(os.environ.get("WORKERS", 3))) as pool:
        for n, result, line in pool.map(one, wanted):
            done[S.sign(all_[n])] = [result, line]; json.dump(done, open(path, "w"), indent=0)
            print(n, all_[n][0], result, line, flush=True)

def cut():
    shown, out = notes(), "target/small-errors/new"
    os.makedirs(out + "/pieces", exist_ok=True)
    of = collections.defaultdict(lambda: collections.defaultdict(list))
    for i, (tape, *chain) in shown.items(): of[tape.split("-")[0]][tape].append(chain)
    for name, tapes in sorted(of.items()):
        k = 2
        while os.path.exists(f"tests/tapes/{name}-{k}.tape.gz"): k += 1
        arguments = []
        for tape, chains in sorted(tapes.items()):
            with open(f"{LARGE}/{tape}.txt", "w") as f: f.writelines(" ".join(c) + "\n" for c in chains)
            arguments += [f"{LARGE}/{tape}.tape.gz", f"{LARGE}/{tape}.txt"]
        subprocess.run([sys.executable, "tools/cut_tape.py", f"{out}/{name}-{k}.tape.gz", "0", *arguments], check=True)

if __name__ == "__main__":
    what, args = sys.argv[1], sys.argv[2:]
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    if what == "seek": a, b = args[1].split("-"); seek(os.path.abspath(args[0]), range(int(a), int(b) + 1), args[2:])
    if what == "java": java([int(n) for n in args])
    if what == "cut": cut()
