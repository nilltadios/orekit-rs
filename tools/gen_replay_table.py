#!/usr/bin/env python3
"""Writes tests/replay/table.rs: the functions that a tape may name, with how many arguments they take."""
import glob, re
base = "tests/replay/ffi"
rows = []
for path in sorted(glob.glob(base + "/*.rs")):
    module = "" if path.endswith("/mod.rs") else path.split("/")[-1][:-3] + "::"
    for m in re.finditer(r'extern "C" fn (orekit_rs_\w+)(?:<[^>]*>)?\((.*?)\)\s*(?:->|\{)', open(path).read(), re.S):
        n, depth, seen = 0, 0, False
        for c in m[2]:
            if c in "<[(": depth += 1
            if c in ">])": depth -= 1
            if c == "," and depth == 0: n += seen; seen = False
            elif not c.isspace(): seen = True
        rows.append((m[1], module, n + seen))
with open("tests/replay/table.rs", "w") as out:
    out.write("//! The functions that a tape may name. Written by tools/gen_replay_table.py.\nuse crate::ffi::*;\nuse crate::tape::{Arguments, Back, Value};\n\n")
    out.write("/// # Safety\n/// The arguments must be those of the tape.\n#[allow(unused_unsafe)]\npub unsafe fn call(name: &str, a: &mut Arguments) -> Value {\n    unsafe {\n        match name {\n")
    for name, module, n in sorted(rows):
        out.write(f'            "{name}" => Back({module}{name}({", ".join(["a.next()"] * n)})).into(),\n')
    out.write('            _ => panic!("no function {name}"),\n        }\n    }\n}\n')
print(len(rows), "functions")
