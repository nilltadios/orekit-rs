"""How much of Orekit the port covers: `uv run python tools/coverage.py [orekit checkout]`.

Counts Java code lines (no comments, blanks or imports). Which of them run in the comparisons was measured with JaCoCo, and all that do not are in
"Code without results" of docs/PORTING.md, with the reason; every other line is ported and compared. A new class of Orekit counts as ported until it is there, so measure again after a new version.
"""
import collections, pathlib, re, sys

root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path.home() / "Documents/orekit") / "src/main/java/org/orekit"


def code(path):
    text = re.sub(r"/\*.*?\*/", "", path.read_text(errors="replace"), flags=re.S)
    return sum(1 for l in map(str.strip, text.splitlines()) if l and not l.startswith(("//", "import ", "package ")))


size = {str(p.relative_to(root))[:-5]: code(p) for p in root.rglob("*.java")}
# a table, | package | reason | Class lines, Class lines, ... |, and lists, - `package`: Class lines, Class lines, ...
text = (pathlib.Path(__file__).parent.parent / "docs/PORTING.md").read_text().split("## Code without results\n")[1].split("\n## ")[0]
without = collections.Counter()
for package, classes in re.findall(r"^\| (\S+) \| [^|]+ \| ([^|]+ \d+) \|$", text, flags=re.M) + re.findall(r"^- `([\w/]+)`: (.*)$", text, flags=re.M):
    for name, n in (item.split() for item in classes.split(", ")):
        if f"{package}/{name}" not in size: sys.exit(f"no such class: {package}/{name}")
        without[f"{package}/{name}"] += int(n)
for key, n in without.items():
    if n > size[key]: sys.exit(f"{key} has {size[key]} lines, not {n}")

total, ported = collections.Counter(), collections.Counter()
for key, n in size.items():
    kind = "/".join(key.split("/")[:-1][:2])
    total[kind] += n
    ported[kind] += n - without[key]
for kind, n in sorted(total.items(), key=lambda x: -ported[x[0]]):
    if n: print(f"{ported[kind]:8} of {n:6} lines  {ported[kind] / n:4.0%}  {kind}")


def share(keys):
    n, left = sum(size[k] for k in keys), sum(without[k] for k in keys)
    return f"{n - left} of {n} lines, {(n - left) / n:.1%}"


field = [k for k in size if k.split("/")[-1].startswith("Field")]
print(f"\nported and compared: {share(size)}; the other {without.total()} are listed in docs/PORTING.md as code without results")
print(f"classes with derivatives (Field*): {share(field)}; all others: {share(size.keys() - set(field))}")
