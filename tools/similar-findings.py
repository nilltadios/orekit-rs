"""Shows for new findings which older ones may be the same defect: those most alike, and all that name one of the same classes or methods.
  uv run python tools/similar-findings.py                  all NEW-n of this branch
  uv run python tools/similar-findings.py F358 F413       these
  uv run python tools/similar-findings.py "text"           a text not written down yet, best with the class and the method
It compares with docs/UPSTREAM-FINDINGS.md here and with the new findings of all branches in refs/remotes/origin (git fetch first). A high place is only a hint:
whether it is the same defect is decided in the Java source."""
import math, re, subprocess, sys
from collections import Counter
from functools import cache

DOC = "docs/UPSTREAM-FINDINGS.md"
SHOWN = 12
COMMON = 25   # a name in more findings than this says nothing


def git(*args):
    return subprocess.run(["git", *args], capture_output=True, text=True).stdout


def entries(text):
    """Number and text of each finding."""
    parts = re.split(r"\n(?=\*\*(?:F|NEW-)\d+)", "\n" + text)
    found = {}
    for p in parts:
        if m := re.match(r"\s*\*\*(F\d+|NEW-\d+)", p):
            found[m[1]] = p.split("\n\n")[0].strip()
    return found


@cache
def names(text):
    """Classes and methods, without Field, which stands before the version with derivatives."""
    return {n.removeprefix("Field") for n in re.findall(r"\b[A-Za-z]\w*[a-z][A-Z]\w*", text)}


@cache
def words(text):
    """Names of the code count three times, by their parts too, other words once by their stem."""
    out = Counter()
    for name in names(text):
        out[name] += 3
        for part in re.findall(r"[A-Z]?[a-z]+|[A-Z]+(?![a-z])", name):
            out[part.lower()[:6]] += 0.5
    for w in set(re.findall(r"[a-z]{4,}", re.sub(r"`[^`]*`", " ", text).lower())):
        out[w[:6]] += 1
    return out


def ranked(query, others):
    """The others with their likeness from 0 to 1, the most similar first."""
    bags = {k: words(t) for k, t in others.items()}
    seen = Counter(w for b in bags.values() for w in b)
    weight = lambda w: math.log((len(bags) + 1) / (seen[w] + 1)) + 0.1
    length = lambda b: math.sqrt(sum((n * weight(w)) ** 2 for w, n in b.items())) or 1
    q = words(query)
    like = {k: sum(n * b[w] * weight(w) ** 2 for w, n in q.items() if w in b) / (length(q) * length(b)) for k, b in bags.items()}
    return sorted(like.items(), key=lambda x: -x[1])


def candidates(query, others):
    """The most similar ones, then those that share a name of the code, each with what speaks for it."""
    order = ranked(query, others)
    out = {k: "" for k, _ in order[:SHOWN]}
    holders = {n: [k for k, t in others.items() if n in names(t)] for n in names(query)}
    for n, ks in holders.items():
        if len(ks) <= COMMON:
            for k in ks:
                out[k] = (out.get(k, "") + " " + n).strip()
    like = dict(order)
    return [(k, like[k], why) for k, why in sorted(out.items(), key=lambda x: -like[x[0]])]


def title(text):
    return re.sub(r"\s+", " ", text.replace("**", ""))[:150]


def everything():
    here = entries(open(DOC).read())
    known = dict(here)
    for ref in git("for-each-ref", "refs/remotes/origin", "--format=%(refname)").split():
        for k, t in entries(git("show", f"{ref}:{DOC}")).items():
            if k.startswith("NEW-") and t not in known.values():
                known[f"{k} of {ref.removeprefix('refs/remotes/origin/')}"] = t
    return here, known


def main(args):
    here, known = everything()
    queries = {a: known.get(a, a) for a in args} or {k: t for k, t in here.items() if k.startswith("NEW-")}
    if not queries:
        print("no new findings here")
    nameless = [k for k, t in queries.items() if k.startswith("NEW-") and not names(t)]
    for k, text in queries.items():
        print(f"\n{k}: {title(text)}")
        for other, like, why in candidates(text, {o: t for o, t in known.items() if o != k and t != text}):
            print(f"   {like:.2f}  {'' if other[0] == 'F' else other + ': '}{title(known[other])}{'  [' + why + ']' if why else ''}")
    if nameless:
        sys.exit("\nwithout the class and the method where Orekit goes wrong: " + ", ".join(nameless))


if __name__ == "__main__":
    main(sys.argv[1:])
