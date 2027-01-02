#!/usr/bin/env python3
"""Shows whether the recorded comparisons (tests/replay, tests/tapes) notice small errors in the library: tools/small-errors.py try [--again RESULT] [--most N] [Comparison or file ...]

tools/small-errors.jsonl has the errors, one on a line: the comparison that should notice it, the file, the text that is replaced, which occurs once in it, and the new text. One after the other
would take days of compiling, so a copy of the library in target/small-errors gets a copy of the body of a function for each error in it, and the variable CHANGED of the environment says which
one runs; the library itself is never changed. First all tapes are played once to see which of them reach which error. Then each error is tried with the tapes that reach it, those of its own
comparison first, until one differs. Errors that have a result for these sources are not tried again.

  tools/small-errors.py try             tries what has no result yet; with --again crash, for example, those with that result too
  tools/small-errors.py count [files]   the results for each comparison, or for each file of the library
  tools/small-errors.py list RESULT     the errors with that result, with their numbers
  tools/small-errors.py alone           tries those with the result "single" in programs of their own, several in one where no tape that is played for one reaches the file of another
  tools/small-errors.py table           the results for each part of the library, for docs/PURE-RUST.md
  tools/small-errors.py units RESULT .. tries those with one of these results, or these numbers, with the tests inside of the library (cargo test --lib)
  tools/small-errors.py build RESULT .. builds the tests and the library for Java with all errors that have one of these results in them, for tools/small-errors-java.py

tools/small-errors-same.jsonl has changes that were taken out of the list since they cannot alter any result, each with the reason.
tools/small-errors-results.txt has the results: commit, comparison, result, then the errors by the first eight digits of the SHA-256 of their file and both texts. The results are
  tape     a recorded answer differs, or a result is missing: noticed
  unit     the recorded answers miss it, but a test inside of the library fails at an assertion
  crash    the library stops with a panic before any answer differs; does not count as noticed
  endless  it runs ten times as long as usual before any answer differs; does not count as noticed
  missed   all recorded answers that reach it stay the same
  reach    no recorded question reaches it
  single   it cannot be switched on like this, because it is outside of functions or does not compile as a copy
  java     the recorded answers miss it, but the comparison with Java notices it
  once     a comparison with Java noticed it once, when it was written, but not again with the random numbers and cases that were tried for the tapes
  both     no comparison with Java was ever seen to notice it
Needs 8 GB of memory."""
import collections, functools, hashlib, itertools, json, os, re, shutil, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor

FOLDER, LIST, RESULTS = os.environ.get("FOLDER", "target/small-errors"), "tools/small-errors.jsonl", "tools/small-errors-results.txt"
SAME = "tools/small-errors-same.jsonl"
# the compiler needs 6 GB for a thousand
BATCH = 1000
# how long an error is tried with the tapes of other comparisons, the short ones first; without it a missed error takes minutes
SECONDS = float(os.environ.get("SECONDS_FOR_OTHERS", "inf"))
PART = f"{FOLDER}/part.txt"
RANK = ["tape", "unit", "java", "once", "both", "crash", "endless", "missed", "reach", "single"]

def errors(): return [json.loads(l) for l in open(LIST)]
def sign(e): return hashlib.sha256(json.dumps(e[1:4]).encode()).hexdigest()[:8]

def results():
    """Result and commit of each error that has one; later lines count more than earlier ones."""
    found = {}
    for path in (RESULTS, PART):
        if not os.path.exists(path): continue
        for l in open(path):
            if l[0] == "#": continue
            commit, _, result, *ids = l.split()
            for i in ids: found[i] = (result, commit)
    return Found(found)

class Found(dict):
    """Results, and which of them are new, so that those that another run has written meanwhile stay."""
    def __init__(self, known): super().__init__(known); self.new = {}
    def __setitem__(self, i, r): super().__setitem__(i, r); self.new[i] = r

def keep(found, to=RESULTS):
    """Writes all results, sorted, so that few lines change. Those of a batch that still runs are in target/ only."""
    of, lines = {sign(e): e[0] for e in errors()}, collections.defaultdict(list)
    found = {**results(), **found.new} if to == RESULTS else found.new
    for i, (result, commit) in found.items():
        if i in of: lines[of[i], RANK.index(result), commit].append(i)
    with open(to + ".new", "w") as f:
        f.write("# Results of tools/small-errors.py: commit, comparison, result, errors. See there.\n")
        for (c, r, commit), ids in sorted(lines.items()): f.write(f"{commit} {c} {RANK[r]} {' '.join(sorted(ids))}\n")
    os.replace(to + ".new", to)

@functools.lru_cache(None)
def blank(text):
    """The text with comments, strings and characters blanked out, so that brackets can be counted."""
    pattern = r'//[^\n]*|/\*.*?\*/|b?r(#*)".*?"\1|b?"(?:\\.|[^"\\])*"|b?\'(?:\\[^\n]{1,8}?|[^\\\'\n])\''
    return re.sub(pattern, lambda m: re.sub(r"[^\n]", " ", m[0]), text, flags=re.S)

@functools.lru_cache(None)
def functions(text):
    """Start and end of the bodies of all functions, with the braces; whether the compiler evaluates them; and their names."""
    plain, found = blank(text), []
    for m in re.finditer(r"\bfn\s+(\w+)", plain):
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
        found.append((start, i, bool(re.search(r"\bconst\b", before)), m[1]))
    return found

def smallest(text, old, new):
    """Where the change is, without what is the same before and after it, and what it puts there; nothing if the text is not there once."""
    if text.count(old) != 1: return None
    at, a, b = text.find(old), 0, 0
    while a < min(len(old), len(new)) and old[a] == new[a]: a += 1
    while b < min(len(old), len(new)) - a and old[-1 - b] == new[-1 - b]: b += 1
    return at + a, old[a:len(old) - b], new[a:len(new) - b]

ITEM = re.compile(r"(?:pub(?:\([a-z: ]+\))? )?(?:const|static) (\w+): ")

@functools.lru_cache(None)
def items(text):
    """The constants outside of functions: start, end and name; but not those of a trait, which cannot get a twin."""
    plain, found, bodies = blank(text), [], functions(text)
    for m in ITEM.finditer(plain):
        # <const N: usize> is none
        if plain[:m.start()].rstrip()[-1:] in tuple("<,") or any(f[0] < m.start() < f[1] for f in bodies): continue
        depth, i = 0, m.end()
        while i < len(plain) and not (plain[i] == ";" and depth == 0): depth += (plain[i] in "([{") - (plain[i] in ")]}"); i += 1
        # the head of the block around it
        depth, k = 0, m.start() - 1
        while k >= 0 and not (plain[k] == "{" and depth == 0): depth += (plain[k] == "}") - (plain[k] == "{"); k -= 1
        head = plain[max(plain.rfind(c, 0, max(k, 0)) for c in ";{}") + 1:k] if k >= 0 else ""
        if not re.search(r"\btrait\b|\bimpl\b.*\bfor\b", head, flags=re.S): found.append((m.start(), i + 1, m[1]))
    return found

def constants(files, all_, numbers):
    """Gives each changed constant a twin with the change, NAME__n, and puts a choice of both in all places that use it; constants that are made of it get a twin too. Changes the texts in
    `files`; gives the numbers that this was possible for."""
    twins, places, imports, done = collections.defaultdict(dict), collections.defaultdict(set), collections.defaultdict(set), set()
    def uses(path, name):
        """Where this constant is used, in all files: path, place, the path before the name; and the places in `use`."""
        out, named = [], []
        below = re.sub(r"(/mod)?\.rs$", "/", path)
        module = [x for x in re.sub(r"(/mod)?\.rs$", "", path).split("/")][-1]
        for q, text in files.items():
            if name not in text: continue
            plain = blank(text)
            statements = [(m.start(), m.end()) for m in re.finditer(r"\buse [^;]*;", plain)]
# imported by its name or with all others of its module
            mine = [plain[a:b] for a, b in statements if re.search(rf"\b{module}::", plain[a:b]) or q.startswith(below) and "super::" in plain[a:b]]
            own = q == path or not re.search(rf"\b(?:const|static) {name}:", plain) and any(re.search(rf"\b{name}\b|::\*|[{{ ]\*", x) for x in mine)
            for m in re.finditer(rf"(?<![\w.])((?:\w+::)*)({name})\b(?!\s*[:(!])", plain):
                before = m[1].split("::")[-2] if m[1] else None
                if any(a < m.start() < b for a, b in statements):
                    if q != path: named.append((q, m.start(2)))
                elif before in (module, "Self", "super", "self") and (q == path or before == module) or before is None and own or before and q == path: out.append((q, m.start(), m[1]))
        return out, named
    for n in numbers:
        path, old, new = all_[n][1:4]
        where = smallest(files[path], old, new)
        item = where and next((x for x in items(files[path]) if x[0] < where[0] and where[0] + len(where[1]) < x[1]), None)
        if not item: continue
        at, was, now = where
        mine, sites, named = {(path, item): files[path][item[0]:at] + now + files[path][at + len(was):item[1]]}, set(), set()
        todo, fits = [(path, item)], True
        while todo and fits:
            q, (start, end, name) = todo.pop()
            found, more = uses(q, name); named |= {(r, a, name) for r, a in more}
            for r, a, before in found:
                if r == q and start <= a < end: continue
                inside = next((x for x in items(files[r]) if x[0] < a < x[1]), None)
                body = [f for f in functions(files[r]) if f[0] < a < f[1]]
                if inside:
                    if (r, inside) not in mine: mine[r, inside] = files[r][inside[0]:inside[1]]; todo.append((r, inside))
                    mine[r, inside] = re.sub(rf"(?<![\w.])((?:\w+::)*){name}\b(?!\s*[:(!])", rf"\g<1>{name}__{n}", mine[r, inside])
                elif body and not any(f[2] for f in body): sites.add((r, a, before, name))
                else: fits = False
        if not fits or not sites: continue
        done.add(n)
        for (r, x), text in mine.items(): twins[r, x][n] = re.sub(rf"(const|static) {x[2]}:", rf"\1 {x[2]}__{n}:", text, count=1)
        for site in sites: places[site].add(n)
        for site in named: imports[site].add(n)
    edits = collections.defaultdict(list)
    for (q, x), some in twins.items(): edits[q].append((x[1], x[1], "".join(" " + text for _, text in sorted(some.items()))))
    for (q, a, before, name), some in places.items():
        edits[q].append((a, a + len(before + name), "(*(" + "".join(f"if crate::changed::on({n}) {{ &{before}{name}__{n} }} else " for n in sorted(some)) + f"{{ &{before}{name} }}))"))
    for (q, a, name), some in imports.items():
        # inside of braces the twins stand beside it, else it gets braces
        alone = files[q][:a].rstrip().endswith("::")
        names = ", ".join([name] + [f"{name}__{n}" for n in sorted(some)])
        edits[q].append((a, a + len(name), "{" + names + "}" if alone else names))
    for q, list_ in edits.items():
        for a, b, text in sorted(list_, reverse=True): files[q] = files[q][:a] + text + files[q][b:]
    return done

def changed(text, list_):
    """The text with a copy of a body for each (number, old, new); and the numbers that do not fit."""
    all_, by, left = functions(text), {}, []
    for number, old, new in list_:
        where = smallest(text, old, new)
        if not where: left.append(number); continue
        at, old, new = where
        inside = [f for f in all_ if f[0] < at and at + len(old) < f[1]]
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

MODULE = """//! Which deliberate error is on: CHANGED=n; with CHANGED=n+m+.. several, and those that run are written to the file REACHED_TO; with CHANGED=reach none, but those that would have run are told.
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering::Relaxed};
const NONE: u32 = u32::MAX;
const REACH: u32 = u32::MAX - 1;
const ASK: u32 = u32::MAX - 2;
const SOME: u32 = u32::MAX - 3;
static NOW: AtomicU32 = AtomicU32::new(ASK);
static SEEN: [AtomicBool; 1 << 16] = [const { AtomicBool::new(false) }; 1 << 16];
static WANTED: [AtomicBool; 1 << 16] = [const { AtomicBool::new(false) }; 1 << 16];
#[inline]
pub fn on(n: u32) -> bool { let now = NOW.load(Relaxed); now == n || now != NONE && now >= SOME && other(n) }
#[cold]
fn other(n: u32) -> bool {
    if NOW.load(Relaxed) == ASK { NOW.store(match std::env::var("CHANGED").as_deref() { Ok("reach") => REACH,
        Ok(some) if some.contains('+') => { for n in some.split('+').filter(|n| !n.is_empty()) { WANTED[n.parse::<usize>().unwrap()].store(true, Relaxed); } SOME }
        Ok(n) => n.parse().unwrap(), Err(_) => NONE }, Relaxed); }
    if NOW.load(Relaxed) == SOME {
        let wanted = WANTED[n as usize].load(Relaxed);
        if wanted && !SEEN[n as usize].swap(true, Relaxed) && let Ok(path) = std::env::var("REACHED_TO") {
            use std::io::Write;
            let _ = std::fs::OpenOptions::new().create(true).append(true).open(path).and_then(|mut f| f.write_all(format!("{n}\\n").as_bytes()));
        }
        return wanted;
    }
    // the tests inside of the library have no end at which all could be told
    if NOW.load(Relaxed) == REACH && !SEEN[n as usize].swap(true, Relaxed) && cfg!(test) { use std::io::Write; let _ = writeln!(std::io::stderr(), "\nSEEN {n}"); }
    NOW.load(Relaxed) == n
}
pub fn tell() { println!("REACHED {}", (0..SEEN.len()).filter(|n| SEEN[*n].load(Relaxed)).map(|n| n.to_string()).collect::<Vec<_>>().join(" ")); }
"""

def put(path, *pairs):
    text = open(path).read()
    for old, new in pairs:
        assert text.count(old) == 1, f"{path}: {old!r}"
        text = text.replace(old, new)
    open(path, "w").write(text)

def make(folder, numbers):
    """A copy of the library with these errors; gives the numbers of those that are outside of functions."""
    all_, files, none = errors(), {}, []
    os.makedirs(folder, exist_ok=True)
    for part in ("src", "tests"):
        shutil.rmtree(f"{folder}/{part}", ignore_errors=True)
        shutil.copytree(part, f"{folder}/{part}", ignore=shutil.ignore_patterns("tapes"))
    os.symlink(os.path.abspath("tests/tapes"), f"{folder}/tests/tapes")
    for f in ("Cargo.toml", "Cargo.lock"): shutil.copy(f, folder)
    texts = {os.path.join(d, f): open(os.path.join(d, f)).read() for d, _, names in os.walk("src") for f in names if f.endswith(".rs")}
    texts.update({all_[n][1]: open(all_[n][1]).read() for n in numbers})
    for n in numbers: files.setdefault(all_[n][1], []).append((n, all_[n][2], all_[n][3]))
    for path, list_ in files.items():
        texts[path], left = changed(texts[path], list_)
        none += left
    fitted = constants(texts, all_, none)
    none = [n for n in none if n not in fitted]
    for path, text in texts.items(): open(f"{folder}/{path}", "w").write(text)
    open(f"{folder}/src/changed.rs", "w").write(MODULE)
    lib = re.sub(r"^//!.*\n", "", open("src/lib.rs").read(), flags=re.M)
    assert "pub mod clocks;" in lib
    open(f"{folder}/src/lib.rs", "w").write("#![allow(warnings)]\n" + lib.replace("pub mod clocks;", "pub mod changed;\npub mod clocks;", 1))
    put(f"{folder}/tests/replay/main.rs", ("    assert_eq!(bad, 0);", "    orekit_rs::changed::tell();\n    assert_eq!(bad, 0);"))
    put(f"{folder}/tests/replay/casters.rs", ("    assert!(wrong.is_empty(),", "    orekit_rs::changed::tell();\n    if std::env::var_os(\"CHANGED\").is_some() && !wrong.is_empty() { eprintln!(\"DIFFERS {}\", wrong[0]); std::process::exit(9); }\n    assert!(wrong.is_empty(),"))
    # the first difference is enough, and nothing comes after it that could crash
    put(f"{folder}/tests/replay/tape.rs",
        ("    fn differs(&mut self, what: String) {", "    fn differs(&mut self, what: String) {\n        if std::env::var_os(\"CHANGED\").is_some() && self.fingerprints.is_empty() { let _ = std::fs::remove_dir_all(&self.files); eprintln!(\"DIFFERS {what}\"); std::process::exit(9); }"),
        ("    if played.is_err() { panic!", "    player.surprises();\n    if played.is_err() { panic!"))
    return none

def cargo(folder, *command):
    # one build at a time in all copies of this repository, as with tools/cargo.sh
    return subprocess.run(["bash", "-c", f'. "{os.getcwd()}/tools/lock.sh"; lock build all; capped cargo "$@"', "-", *command, f"-j{os.cpu_count()}", "--message-format=json"], cwd=folder,
        env=dict(os.environ, CARGO_TARGET_DIR=os.path.abspath(f"{FOLDER}/target")), stdout=subprocess.PIPE, stderr=open(f"{FOLDER}/cargo.txt", "w"), text=True).stdout.splitlines()

def not_compiling(folder, lines):
    """The errors in which the compiler finds a mistake, by what it said."""
    bad, others = set(), []
    for l in lines:
        if l[:1] != "{": continue
        m = json.loads(l).get("message")
        if not isinstance(m, dict) or m.get("level") != "error" or not m["spans"]: continue
        # what the compiler evaluates fails at an assertion; the place that led to it is in the notes
        notes = [s for c in m.get("children", []) for s in c["spans"]] if "evaluation" in m["message"] else []
        on, found = r"(?:crate::changed::on\(|[A-Z0-9]__)(\d+)\b", []
        for span in notes + [next((s for s in m["spans"] if s["is_primary"]), m["spans"][0])]:
            if not os.path.exists(f"{folder}/{span['file_name']}"): continue
            text = open(f"{folder}/{span['file_name']}", "rb").read()
            # the copy of a body that the place is in comes after its number; a choice between constants is in the place itself
            found = re.findall(on, text[span["byte_start"]:span["byte_end"]].decode(errors="replace")) or re.findall(on, text[:span["byte_start"]].decode())[-1:]
            if found: break
        if found: bad |= set(map(int, found))
        else: others.append(m["rendered"])
    if others and not bad: raise RuntimeError("does not compile: " + "\n".join(others[:5]))
    return bad

def build(folder, numbers, *what):
    """Builds the copy with all of these errors that can be switched on; gives the file, the numbers in it and the others."""
    some, single = list(numbers), set()
    while True:
        bad = set(make(folder, some))
        if not bad: bad = not_compiling(folder, cargo(folder, "check", *(("--lib", "--profile", "test") if "--tests" in what else what)))
        if not bad:
            testing = "--test" in what or "--tests" in what
            lines = cargo(folder, "test" if testing else "build", *(w for w in what if w != "--tests"), "--profile", "quick", *(["--no-run"] if testing else []))
            bad = not_compiling(folder, lines)   # some mistakes are found only when code is made
        if not bad: break
        single |= bad; some = [n for n in some if n not in bad]
    kind = '"replay"' if "--test" in what else '"orekit_rs"'
    if "--tests" in what: return next(m["executable"] for m in map(json.loads, lines) if m.get("executable") and m["target"]["name"] == "orekit_rs"), some, single
    for l in lines:
        if kind not in l: continue
        m = json.loads(l)
        if m.get("executable"): return m["executable"], some, single
        for f in m.get("filenames") or []:
            if f.endswith((".so", ".dylib")) and "--test" not in what: return f, some, single
    raise RuntimeError("does not build: " + open(f"{FOLDER}/cargo.txt").read()[-2000:])

def play(binary, tape, number, limit, folder="tests/tapes"):
    """What a tape shows with this error, and how long it took."""
    env = dict(os.environ, TAPES=os.path.abspath(folder), TAPE=tape, RUST_MIN_STACK="16777216", CHANGED=str(number))
    start = time.time()
    # an error may also make it run for ever, or take all memory
    try: p = subprocess.run(["bash", "-c", 'ulimit -v 12000000; ulimit -c 0; exec nice -n 5 "$0" "$1" --exact --nocapture', binary, "casters::casters" if tape == CASTERS else "others"], env=env, capture_output=True, timeout=limit)
    except subprocess.TimeoutExpired: return "endless", time.time() - start, b""
    return {0: "missed", 9: "tape"}.get(p.returncode, "crash"), time.time() - start, p.stdout if p.returncode == 0 else p.stderr

# the conversations with casters have a test of their own instead of a tape
CASTERS = "casters"

def attempt(wanted, ready=()):
    """Tries these errors, batch after batch; while one batch is played the next is built. Of some the program may be ready."""
    commit = subprocess.run(["git", "rev-parse", "--short=7", "HEAD"], capture_output=True, text=True).stdout.strip()
    all_, found, tapes = errors(), results(), sorted(f[:-8] for f in os.listdir("tests/tapes") if f.endswith(".tape.gz")) + [CASTERS]
    # the errors of a function in different batches: each is a copy of the function
    count = -(-len(wanted) // BATCH)
    batches = [wanted[k::count] for k in range(count)]
    def built(list_, name):
        """The programs for these errors: one, or more when it is too much for one."""
        try: file, some, single = build(f"{FOLDER}/library", list_, "--test", "replay")
        except RuntimeError as e:
            if len(list_) < 4: return [(None, [], set(list_))]
            print(f"batch {name} of {len(list_)} errors is divided, it {str(e)[-300:]}", flush=True)
            return built(list_[::2], name + "a") + built(list_[1::2], name + "b")
        to = f"{FOLDER}/replay-{name}"; shutil.copy(file, to)
        return [(os.path.abspath(to), some, single)]
    workers = int(os.environ.get("WORKERS", os.cpu_count()))
    with ThreadPoolExecutor(1) as builder, ThreadPoolExecutor(workers) as pool:
        try:
            coming = [builder.submit(built, list_, str(k + 1)) for k, list_ in enumerate(batches)]
            for k, binary, some, single in itertools.chain(((-1, *one) for one in ready), ((k, *one) for k, b in enumerate(coming) for one in b.result())):
                if not binary:
                    for n in single:
                        if sign(all_[n]) not in found: found[sign(all_[n])] = ("single", commit)
                    keep(found); continue
                start = time.time()
                usual, reach = {}, collections.defaultdict(list)
                for tape, (status, seconds, out) in zip(tapes, pool.map(lambda t: play(binary, t, "reach", 900), tapes)):
                    if status != "missed": sys.exit(f"{tape} fails without an error: {status} {out[-2000:].decode(errors='replace')}")
                    usual[tape] = seconds
                    for n in re.search(rb"REACHED ?(.*)", out)[1].split(): reach[int(n)].append(tape)
                print(f"batch {k + 1} of {len(batches)}: {len(some)} errors, {len(single)} single, {sum(n not in reach for n in some)} not reached, all tapes take {sum(usual.values()):.0f} s, {time.time() - start:.0f} s here", flush=True)
                def one(n):
                    own, worst, seen, others = all_[n][0] + "Parity", "missed" if n in reach else "reach", [], 0
                    # an error that stops one comparison stops most others too: twelve tapes are enough to see whether an answer differs somewhere
                    for t in sorted(reach[n], key=lambda t: (t.split("-")[0] != own, usual[t])):
                        if t.split("-")[0] != own: others += usual[t]
                        if len(seen) >= 12 or others > SECONDS: break
                        status, _, text = play(binary, t, n, max(20, 10 * usual[t]))
                        if status == "tape": return n, "tape", t, text
                        if status != "missed": seen.append(status); worst = status if worst != "crash" else worst
                    return n, worst, "", b""
                count = collections.Counter()
                with open(f"{FOLDER}/log.txt", "a") as log:
                    for n, result, tape, text in pool.map(one, some):
                        found[sign(all_[n])] = (result, commit); count[result] += 1
                        print(n, sign(all_[n]), all_[n][0], result, tape, text[:200].decode(errors="replace").split("\n")[0], file=log, flush=True)
                        if sum(count.values()) % 100 == 0: keep(found, PART)
                for n in single:
                    if sign(all_[n]) not in found: found[sign(all_[n])] = ("single", commit)   # an earlier result stays
                keep(found); os.remove(binary)
                if os.path.exists(PART): os.remove(PART)
                print(f"  {dict(count)}, {time.time() - start:.0f} s", flush=True)
        except BaseException:
            builder.shutdown(wait=False, cancel_futures=True)   # not after all the builds that are still to come
            raise

def alone(wanted):
    """Tries errors that cannot be switched on. Each is built in, together with others that the tapes played for it do not reach, so that a difference can only come from it."""
    commit = subprocess.run(["git", "rev-parse", "--short=7", "HEAD"], capture_output=True, text=True).stdout.strip()
    all_, found, tapes = errors(), results(), sorted(f[:-8] for f in os.listdir("tests/tapes") if f.endswith(".tape.gz"))
    # other errors show which tapes reach a file; where it has none, as some files with tables only, each tape may reach it
    others = collections.defaultdict(list)
    for n, e in enumerate(all_):
        if found.get(sign(e), ("none",))[0] in ("tape", "unit", "missed"): others[e[1]].append(n)
    files = {all_[n][1] for n in wanted}
    scouts = [n for f in sorted(files) for n in others[f][::max(1, len(others[f]) // 12)]]
    file, scouts, _ = build(f"{FOLDER}/library", scouts, "--test", "replay")
    binary = os.path.abspath(f"{FOLDER}/alone"); shutil.copy(file, binary)
    with ThreadPoolExecutor(int(os.environ.get("WORKERS", os.cpu_count()))) as pool:
        reach, usual = collections.defaultdict(set), {}
        for tape, (status, seconds, out) in zip(tapes, pool.map(lambda t: play(binary, t, "reach", 900), tapes)):
            if status != "missed": sys.exit(f"{tape} fails without an error: {status} {out[-2000:].decode(errors='replace')}")
            usual[tape] = seconds
            for n in re.search(rb"REACHED ?(.*)", out)[1].split(): reach[all_[int(n)][1]].add(tape)
        known = {all_[n][1] for n in scouts}
        for f in files - known: reach[f] = set(tapes)
        mine = {n: sorted(reach[all_[n][1]], key=lambda t: (t.split("-")[0] != all_[n][0] + "Parity", usual[t]))[:3] for n in wanted}
        groups = []
        for n in sorted(wanted, key=lambda n: -len(reach[all_[n][1]])):
            apart = lambda m: not reach[all_[m][1]] & set(mine[n]) and not reach[all_[n][1]] & set(mine[m])
            group = next((g for g in groups if all(map(apart, g))), None)
            if group is None: groups.append([n])
            else: group.append(n)
        print(f"{len(wanted)} errors in {len(groups)} programs", flush=True)
        while groups:
            group = groups.pop(0)
            make(f"{FOLDER}/library", [])
            for n in group: put(f"{FOLDER}/library/{all_[n][1]}", tuple(all_[n][2:4]))
            lines = cargo(f"{FOLDER}/library", "test", "--test", "replay", "--profile", "quick", "--no-run")
            file = next((m["executable"] for m in (json.loads(l) for l in lines if '"replay"' in l) if m.get("executable")), None)
            if not file:
                if len(group) > 1: groups[:0] = [group[::2], group[1::2]]
                else: print(group[0], "does not compile:", "".join(json.loads(l)["message"]["rendered"] for l in lines if '"level":"error"' in l)[:600], flush=True)
                continue
            shutil.copy(file, binary)
            for n in group:
                result, tape, text = "missed" if mine[n] else "reach", "", b""
                for t, (status, _, out) in zip(mine[n], pool.map(lambda t: play(binary, t, "alone", max(20, 10 * usual[t])), mine[n])):
                    if status == "tape": result, tape, text = status, t, out; break
                    if status != "missed": result = status
                found[sign(all_[n])] = (result, commit)
                line = f"{n} {sign(all_[n])} {all_[n][0]} {result} alone {tape} {text[:200].decode(errors='replace').splitlines()[:1]}"
                print(line, flush=True)
                with open(f"{FOLDER}/log.txt", "a") as log: print(line, file=log)
            keep(found)
        os.remove(binary)

def units(wanted):
    """Tries these errors with the tests inside of the library: an assertion must fail, or a test misses a result that it needs; a panic of the library does not count."""
    commit = subprocess.run(["git", "rev-parse", "--short=7", "HEAD"], capture_output=True, text=True).stdout.strip()
    all_, found, count = errors(), results(), collections.Counter()
    parts = -(-len(wanted) // 800)
    def in_test(path, line):
        text = open(f"{FOLDER}/library/{path}").read() if os.path.exists(f"{FOLDER}/library/{path}") else ""
        return path.endswith("tests.rs") or path == "src/unasked.rs" or "mod tests {" in text and int(line) > text[:text.index("mod tests {")].count("\n")
    def run(binary, number, limit, *tests):
        env = dict(os.environ, RUST_MIN_STACK="16777216", CHANGED=str(number))
        try: p = subprocess.run(["bash", "-c", 'ulimit -v 12000000; ulimit -c 0; exec nice -n 5 "$@"', "-", binary, "--exact", *tests], cwd=f"{FOLDER}/library", env=env, capture_output=True, text=True, errors="replace", timeout=limit)
        except subprocess.TimeoutExpired: return "endless", ""
        text = p.stdout + p.stderr
        return "unit" if re.search(r"panicked at [^\n]*\n?assertion", text) or any(in_test(*at) for at in re.findall(r"panicked at ([^\s:]+):(\d+):", text)) else "crash" if p.returncode else "missed", text
    with ThreadPoolExecutor(int(os.environ.get("WORKERS", os.cpu_count()))) as pool:
        for k in range(parts):
            file, some, _ = build(f"{FOLDER}/library", wanted[k::parts], "--lib", "--tests")
            binary = os.path.abspath(f"{FOLDER}/units-{k}"); shutil.copy(file, binary)
            names = re.findall(r"^(\S+): test$", subprocess.run([binary, "--list"], capture_output=True, text=True).stdout, flags=re.M)
            reach, usual = collections.defaultdict(list), {}
            def alone(name): start = time.time(); return (*run(binary, "reach", 600, name), time.time() - start)
            for name, (status, text, seconds) in zip(names, pool.map(alone, names)):
                if status != "missed": sys.exit(f"{name} fails without an error: {text[-2000:]}")
                usual[name] = seconds
                for n in set(re.findall(r"^SEEN (\d+)$", text, flags=re.M)): reach[int(n)].append(name)
            print(f"part {k + 1} of {parts}: {len(names)} tests, {len(reach)} of {len(some)} errors reached", flush=True)
            def one(n):
                limit = lambda names: max(30, 10 * sum(usual[t] for t in names))
                result, text = run(binary, n, limit(reach[n]), *reach[n])
                # one test that never ends must not hide that another one fails
                if result in ("endless", "crash"):
                    for name in reach[n]:
                        alone, text_ = run(binary, n, limit([name]), name)
                        if alone == "unit": return n, alone, text_
                return n, result, text
            with open(f"{FOLDER}/log.txt", "a") as log:
                for n, result, text in pool.map(one, sorted(reach)):
                    count[result] += 1
                    print(n, sign(all_[n]), all_[n][0], result, "units", " ".join(re.findall(r"^test (\S+) ... FAILED", text, flags=re.M)), file=log, flush=True)
                    if result == "unit": found[sign(all_[n])] = ("unit", commit)
            keep(found); os.remove(binary); print(f"  {dict(count)}", flush=True)

def main():
    args = sys.argv[1:] or ["count"]
    what, args, all_, found = args[0], args[1:], errors(), results()
    if what == "try":
        again, most = set(), None
        while args[:1] and args[0][:2] == "--":
            if args[0] == "--again": again.add(args[1])
            if args[0] == "--most": most = int(args[1])
            args = args[2:]
        wanted = [n for n, e in enumerate(all_) if (not args or e[0] in args or e[1] in args) and (sign(e) not in found or found[sign(e)][0] in again)][:most]
        os.makedirs(FOLDER, exist_ok=True)
        if wanted: attempt(wanted)
        what = "count"
    if what == "units": units([n for n, e in enumerate(all_) if found.get(sign(e), ("none",))[0] in args or str(n) in args]); what, args, found = "count", [], results()
    if what == "alone": alone([n for n, e in enumerate(all_) if found.get(sign(e), ("none",))[0] == "single"]); what, args, found = "count", [], results()
    if what == "build":
        some, parts = [n for n, e in enumerate(all_) if found.get(sign(e), ("none",))[0] in args], []
        count = -(-len(some) // 800)
        os.makedirs(f"{FOLDER}/built", exist_ok=True)
        for k in range(count):
            files, both = [], set(some)
            for name, how in (("replay", ("--test", "replay")), ("bridge.so", ("--lib", "--features", "bridge"))):
                file, fitting, single = build(f"{FOLDER}/library", some[k::count], *how)
                files.append(f"{FOLDER}/built/{k}-{name}"); shutil.copy(file, files[-1]); print(files[-1], len(fitting), "errors; single:", *sorted(single), flush=True); both &= set(fitting)
            parts.append([*files, sorted(both)])
            json.dump(parts, open(f"{FOLDER}/built.json", "w"))
    if what == "list":
        for n, e in enumerate(all_):
            if found.get(sign(e), ("none",))[0] == args[0]: print(n, e[0], e[1], repr(e[2]), "->", repr(e[3]))
    if what == "table":
        part = lambda path: re.sub(r"\.rs$", "", path.split("/")[1]) if path[:4] == "src/" else "the functions of the test"
        same = [json.loads(l) for l in open(SAME)] if os.path.exists(SAME) else []
        by, equal = collections.defaultdict(collections.Counter), collections.Counter(part(e[0]) for e in same)
        known = {tuple(e[:3]) for e in same}
        for e in all_:
            result = found.get(sign(e), ("none",))[0]
            if tuple(e[1:4]) not in known: by[part(e[1])][result] += 1
        def row(name, r, n):
            stops, left = r["crash"] + r["endless"], r["none"] + r["single"]
            tried = sum(r.values()) - left
            return f"| {name} | {tried} | {r['tape']} | {r['unit']} | {r['java']} | {r['once']} | {stops} | {r['both']} | {r['missed'] + r['reach']} | {left} | {n} |"
        print("| Part | Tried | Noticed by the recorded answers | By the tests inside | By Java only | By Java only, once | Only end the program | By neither | Open | Not tried | Change nothing |\n|---|---|---|---|---|---|---|---|---|---|---|")
        for c in sorted(by): print(row(c, by[c], equal[c]))
        print(row("**All**", sum(by.values(), collections.Counter()), len(same)))
    if what == "count":
        by, all_results = collections.defaultdict(collections.Counter), collections.Counter()
        for e in all_: r = found.get(sign(e), ("none",))[0]; by[e[1 if args == ["files"] else 0]][r] += 1; all_results[r] += 1
        for c, r in sorted(by.items()): print(f"{c}: {sum(r.values())} errors, " + ", ".join(f"{r[x]} {x}" for x in RANK + ["none"] if r[x]))
        print("all:", sum(all_results.values()), dict(all_results))

if __name__ == "__main__": main()
