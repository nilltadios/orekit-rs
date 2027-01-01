#!/usr/bin/env python3
"""Shows whether the recorded comparisons (tests/replay, tests/tapes) notice small errors in the library: tools/small-errors.py [--each N] [Comparison ...]

tools/small-errors.jsonl has the errors, one on a line: the comparison that should notice it, the file, the text that is replaced, which occurs once in it, and the new text. Without names all
are tried, with --each at most so many for each comparison, spread over its list. One after the other would take days of compiling, so a copy of the library gets a copy of the body of a
function for each error in it, and the variable CHANGED of the environment says which one runs. Errors outside of functions, or that cannot be switched on like that, are counted but not tried.
Results stay in target/small-errors/results.json, and errors that are there are not tried again; remove the file after a change. Needs 5 GB of memory. With four cores 1200 errors take
half an hour of compiling and ten minutes of playing, and a few take almost as long to compile."""
import collections, json, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

FOLDER = "target/small-errors"

def errors(): return [json.loads(l) for l in open("tools/small-errors.jsonl")]

def blank(text):
    """The text with comments, strings and characters blanked out, so that brackets can be counted."""
    pattern = r'//[^\n]*|/\*.*?\*/|b?r(#*)".*?"\1|b?"(?:\\.|[^"\\])*"|b?\'(?:\\[^\n]{1,8}?|[^\\\'\n])\''
    return re.sub(pattern, lambda m: re.sub(r"[^\n]", " ", m[0]), text, flags=re.S)

def functions(text):
    """Start and end of the bodies of all functions, with the braces."""
    plain, found = blank(text), []
    for m in re.finditer(r"\bfn\s+\w+", plain):
        before = plain[max(0, plain.rfind("\n", 0, m.start())):m.start()]
        depth, i = 0, m.end()
        while i < len(plain):
            c = plain[i]
            if c in "([": depth += 1
            elif c in ")]": depth -= 1
            elif c == ";" and depth == 0: i = -1; break
            elif c == "{" and depth == 0: break
            i += 1
        if i < 0 or i >= len(plain): continue
        start, depth = i, 0
        while True:
            if plain[i] == "{": depth += 1
            if plain[i] == "}": depth -= 1
            i += 1
            if depth == 0: break
        found.append((start, i, bool(re.search(r"\bconst\b", before)), re.match(r"\s*\(\s*\)|.*", text[m.end():start], re.S)[0]))
    return found

def changed(text, list_):
    """The text with a copy of a body for each (number, old, new); and the numbers that do not fit."""
    all_, by, left = functions(text), {}, []
    for number, old, new in list_:
        at = text.find(old)
        inside = [f for f in all_ if at >= 0 and text.count(old) == 1 and f[0] < at and at + len(old) < f[1]]
        if not inside: left.append(number); continue
        f = max(inside, key=lambda f: f[0])
        if f[2]: left.append(number); continue
        by.setdefault(f, []).append((number, at, old, new))
    def body(start, end):
        """A piece of the original, with what its functions get."""
        out, at = "", start
        for f in sorted(by):
            if f[0] < at or f[1] > end or f[0] < start: continue
            if (f[0], f[1]) == (start - 1, end + 1): continue
            out += text[at:f[0] + 1] + copies(f) + body(f[0] + 1, f[1] - 1); at = f[1] - 1
        return out + text[at:end]
    def copies(f):
        return "".join(f" if crate::changed::on({n}) {{ return {{{text[f[0] + 1:at]}{new}{text[at + len(old):f[1] - 1]}\n}}; }} " for n, at, old, new in by[f])
    return body(0, len(text)), left

def make(folder, numbers):
    """A copy of the library with these errors; gives the numbers of those that are outside of functions."""
    all_, files, none = errors(), {}, []
    for part in ("src", "tests"):
        shutil.rmtree(f"{folder}/{part}", ignore_errors=True)
        shutil.copytree(part, f"{folder}/{part}", ignore=shutil.ignore_patterns("tapes"))
    os.symlink(os.path.abspath("tests/tapes"), f"{folder}/tests/tapes")
    for f in ("Cargo.toml", "Cargo.lock"): shutil.copy(f, folder)
    for n in numbers: files.setdefault(all_[n][1], []).append((n, all_[n][2], all_[n][3]))
    for path, list_ in files.items():
        text, left = changed(open(path).read(), list_)
        none += left
        open(f"{folder}/{path}", "w").write(text)
    module = """//! Which deliberate error is on.
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};
static NOW: AtomicU32 = AtomicU32::new(u32::MAX);
pub fn set(n: u32) { NOW.store(n, Relaxed); }
#[inline]
pub fn on(n: u32) -> bool { NOW.load(Relaxed) == n }
"""
    open(f"{folder}/src/changed.rs", "w").write(module)
    lib = open(f"{folder}/src/lib.rs").read()
    open(f"{folder}/src/lib.rs", "w").write("#![allow(warnings)]\n" + re.sub(r"^//!.*\n", "", lib, flags=re.M).replace("pub mod clocks;", "pub mod changed;\npub mod clocks;", 1))
    main = open(f"{folder}/tests/replay/main.rs").read()
    main = main.replace('    let only = std::env::var("TAPE")', '    if let Ok(n) = std::env::var("CHANGED") { orekit_rs::changed::set(n.parse().unwrap()); }\n    let only = std::env::var("TAPE")')
    assert "changed::set" in main
    open(f"{folder}/tests/replay/main.rs", "w").write(main)
    casters = open(f"{folder}/tests/replay/casters.rs").read()
    new = casters.replace("fn casters() {\n", 'fn casters() {\n    if let Ok(n) = std::env::var("CHANGED") { orekit_rs::changed::set(n.parse().unwrap()); }\n')
    assert new != casters
    open(f"{folder}/tests/replay/casters.rs", "w").write(new)
    return none

def cargo(folder, *command):
    return subprocess.run(["cargo", *command, "--test", "replay", "-j2", "--message-format=json"], cwd=folder, env=dict(os.environ, CARGO_TARGET_DIR=os.path.abspath(f"{FOLDER}/target")),
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout.splitlines()

def not_compiling(folder):
    bad, others = set(), []
    for l in cargo(folder, "check"):
        m = json.loads(l).get("message")
        if not isinstance(m, dict) or m.get("level") != "error" or not m["spans"]: continue
        span = next((s for s in m["spans"] if s["is_primary"]), m["spans"][0])
        found = re.findall(r"crate::changed::on\((\d+)\)", open(f"{folder}/{span['file_name']}", "rb").read()[:span["byte_start"]].decode())
        if found: bad.add(int(found[-1]))
        else: others.append(m["rendered"])
    if others and not bad: sys.exit("\n".join(others[:5]))
    return bad

def play(binary, name, number, limit):
    """The exit status of the tapes of a comparison with this error, and how long they took."""
    env = dict(os.environ, TAPES=os.path.abspath("tests/tapes"), TAPE=name, RUST_MIN_STACK="16777216")
    if number is not None: env["CHANGED"] = str(number)
    start = time.time()
    # the client for casters has a test of its own instead of a tape
    test = "casters::casters" if name == "NtripParity" else "others"
    # an error may also make it run for ever, or take all memory
    try:
        run = subprocess.run(["bash", "-c", 'ulimit -v 12000000; exec "$0" "$1" --exact', binary, test], env=env, capture_output=True, timeout=limit)
        status = run.returncode
        if status == 0 and b" 1 passed" not in run.stdout: status = "no test"
    except subprocess.TimeoutExpired: status = "late"
    return status, time.time() - start

def main():
    args, each = sys.argv[1:], None
    if args[:1] == ["--each"]: each = int(args[1]); args = args[2:]
    all_, by = errors(), collections.defaultdict(list)
    for n, e in enumerate(all_):
        if not args or e[0] in args: by[e[0]].append(n)
    wanted = sorted(n for list_ in by.values() for n in (list_ if not each or len(list_) <= each else [list_[k * len(list_) // each] for k in range(each)]))
    os.makedirs(FOLDER, exist_ok=True)
    path = f"{FOLDER}/results.json"
    without = [c for c in by if c != "Ntrip" and not os.path.exists(f"tests/tapes/{c}Parity.tape.gz")]
    if without or not by: sys.exit(f"no comparison {' '.join(without or args)}")
    results = {int(n): r for n, r in json.load(open(path)).items()} if os.path.exists(path) else {}
    def keep():
        with open(path + ".new", "w") as f: json.dump(results, f)
        os.replace(path + ".new", path)
    todo, folder = [n for n in wanted if n not in results], f"{FOLDER}/library"
    os.makedirs(folder, exist_ok=True)
    for at in range(0, len(todo), 1200):
        some = [n for n in todo[at:at + 1200]]
        while True:
            for n in make(folder, some): results[n] = "not tried"; some.remove(n)
            bad = not_compiling(folder)
            if not bad: break
            for n in bad: results[n] = "not tried"
            some = [n for n in some if n not in bad]
        binary = next(json.loads(l)["executable"] for l in cargo(folder, "test", "--profile", "quick", "--no-run") if '"executable":"' in l and '"replay"' in l)
        with ThreadPoolExecutor(3) as pool:
            names = sorted({all_[n][0] for n in some})
            usual = dict(zip(names, pool.map(lambda c: play(binary, c + "Parity", None, 900), names)))
            for c, (status, _) in usual.items():
                if status != 0: sys.exit(f"{c} fails without an error: {status}")
            def one(n): return n, play(binary, all_[n][0] + "Parity", n, max(20, 10 * usual[all_[n][0]][1]))[0]
            for k, (n, status) in enumerate(pool.map(one, some)):
                results[n] = "missed" if status == 0 else "caught"
                if k % 50 == 0: keep()
        keep()
        print(f"{min(at + 1200, len(todo))} of {len(todo)}", flush=True)
    for c, list_ in sorted(by.items()):
        r = collections.Counter(results.get(n) for n in list_)
        print(f"{c}: {r['caught']} caught, {r['missed']} missed, {r['not tried']} not tried" + (f", {r[None]} left" if r[None] else ""))
        for n in list_:
            if results.get(n) == "missed": print(f"  MISSED {all_[n][1]}: {all_[n][2]!r} -> {all_[n][3]!r}")
    r = collections.Counter(results.get(n) for n in wanted)
    print(f"{r['caught']} caught, {r['missed']} missed, {r['not tried']} cannot be switched on")

if __name__ == "__main__": main()
