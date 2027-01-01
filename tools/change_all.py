#!/usr/bin/env python3
"""Tries the deliberate errors of tools/check-small-errors.sh against the recorded comparisons, many with one build: tools/change_all.py make <folder> <first> <last> [exclude file], or @<file with numbers> and anything for <first> and <last>

Writes a copy of the library to the folder in which each function with errors has a copy of its body for each of them, taken if CHANGED has its number. Errors outside of functions, or in those
that the compiler evaluates, cannot be switched on this way; they are listed. Then, in that folder, `cargo test --profile quick --test replay --no-run` builds it, and `tools/change_all.py play` plays the tapes."""
import os, re, shutil, subprocess, sys

def errors(script="tools/check-small-errors.sh"):
    """Comparison, file, old text, new text, cases and the only case of each error in the script."""
    lines = open(script).read().split("\n")
    start = next(i for i, l in enumerate(lines) if l.startswith("m=src/attitude/moving.rs"))
    body = re.sub(r"^one\(\) \{.*$", "", "\n".join(lines[start:]), flags=re.M).replace("exit $missed", "")
    # which cases it runs is decided at the beginning of try
    begin = next(i for i, l in enumerate(lines) if l.startswith("try() {"))
    end = next(i for i, l in enumerate(lines) if "without an error the comparison must pass" in l)
    head = "ONE= checked= whole= missed=0 only= part=\n" + "\n".join(lines[begin:end]) + """
printf '%s\\0%s\\0%s\\0%s\\0%s\\0%s\\0' "$test" "$1" "$2" "$3" "$cases|${JAVA_OPTS:-}" "$ONE"; }
one() { local ONE=$1; shift; try "$@"; }
"""
    out = subprocess.run(["bash", "-s"], input=(head + body).encode(), stdout=subprocess.PIPE, check=True).stdout.decode().split("\0")[:-1]
    found = [out[i:i + 6] for i in range(0, len(out), 6)]
    for e in found: e[1] = re.sub(r"^src/ffi\.rs$", "tests/replay/ffi/mod.rs", e[1]).replace("src/ffi/", "tests/replay/ffi/")
    return found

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

if __name__ == "__main__" and sys.argv[1] == "check":
    # finds which errors do not compile: tools/change_all.py check <folder> <exclude file> <target folder>
    import json
    folder, exclude, target = sys.argv[2:5]
    out = subprocess.run(["cargo", "check", "--test", "replay", "-j2", "--message-format=json"], cwd=folder, env=dict(os.environ, CARGO_TARGET_DIR=os.path.abspath(target)), capture_output=True, text=True).stdout
    bad, others = set(), []
    for l in out.splitlines():
        m = json.loads(l).get("message")
        if not isinstance(m, dict) or m.get("level") != "error" or not m["spans"]: continue
        span = next((s for s in m["spans"] if s["is_primary"]), m["spans"][0])
        text = open(f"{folder}/{span['file_name']}", "rb").read()[:span["byte_start"]].decode()
        found = re.findall(r"crate::changed::on\((\d+)\)", text)
        if found: bad.add(found[-1])
        else: others.append(m["rendered"])
    with open(exclude, "a") as f: f.write(" ".join(sorted(bad)) + "\n" if bad else "")
    print(len(bad), "do not compile", *others[:5], sep="\n")
    sys.exit(1 if bad or others else 0)

if __name__ == "__main__" and sys.argv[1] == "make":
    folder = sys.argv[2]
    # numbers, or @file with a list of them
    wanted = [int(n) for n in open(sys.argv[3][1:]).read().split()] if sys.argv[3][0] == "@" else range(int(sys.argv[3]), int(sys.argv[4]))
    not_these = {int(n) for n in open(sys.argv[5]).read().split()} if len(sys.argv) > 5 and os.path.exists(sys.argv[5]) else set()
    all_ = errors()
    for part in ("src", "tests"):
        shutil.rmtree(f"{folder}/{part}", ignore_errors=True)
        shutil.copytree(part, f"{folder}/{part}", ignore=shutil.ignore_patterns("tapes"))
    os.makedirs(folder, exist_ok=True)
    for f in ("Cargo.toml", "Cargo.lock"): shutil.copy(f, folder)
    files, none = {}, []
    for n in wanted:
        if n < len(all_) and n not in not_these: files.setdefault(all_[n][1], []).append((n, all_[n][2], all_[n][3]))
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
    open(f"{folder}/src/lib.rs", "w").write(lib.replace("pub mod clocks;", "pub mod changed;\npub mod clocks;", 1).replace("//!", "#![allow(warnings)]\n//!", 1) if "#![" not in lib else lib.replace("pub mod clocks;", "pub mod changed;\npub mod clocks;", 1))
    main = open(f"{folder}/tests/replay/main.rs").read()
    main = main.replace('    let only = std::env::var("TAPE")', '    if let Ok(n) = std::env::var("CHANGED") { orekit_rs::changed::set(n.parse().unwrap()); }\n    let only = std::env::var("TAPE")')
    open(f"{folder}/tests/replay/main.rs", "w").write(main)
    open(f"{folder}/left.txt", "w").write(" ".join(map(str, sorted(none))))
    print(sum(map(len, files.values())) - len(none), "errors in place,", len(none), "outside of functions")
