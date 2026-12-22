"""Writes docs/upstream-findings.html, one slide per finding of docs/UPSTREAM-FINDINGS.md: `tools/findings-slides.sh`.
Usage: build.py <Orekit checkout> <Java output> <page to write>. Set HIPPARCHUS_SOURCES to check its source lines (see
tools/fetch-hipparchus-sources.sh); without it the excerpts kept in hipparchus.json are used."""
import base64, html, io, json, math, os, re, subprocess, sys
from pathlib import Path

from fontTools import subset
from fontTools.ttLib import TTFont

from slides import GROUPS, SLIDES

HERE = Path(__file__).parent
ROOT = HERE.parent.parent
COMMIT = "456fa3608"
FONTS = {"Heading": ("texlive-libertinus-fonts/LibertinusSerif-Semibold.otf", 600), "Display": ("texlive-libertinus-fonts/LibertinusSerifDisplay-Regular.otf", 400),
         "Sans": ("texlive-libertinus-fonts/LibertinusSans-Regular.otf", 400), "SansB": ("texlive-libertinus-fonts/LibertinusSans-Bold.otf", 700),
         "Mono": ("adwaita-mono-fonts/AdwaitaMono-Regular.ttf", 400)}
esc = html.escape


def rich(text): return re.sub(r"`([^`]+)`", r"<code>\1</code>", esc(text, quote=False))


# ---------------------------------------------------------------- figures (SVG, 720 wide)

W = 720


def tip(label, value): return f' class="mark" tabindex="0" data-tip="{esc(label)}: {esc(value)}"'


def number(v): return f"{v:,.10g}".replace("-", "−")


def bars(f):
    rows, log = f["rows"], f["log"]
    data = [r[1] for r in rows if r[1] is not None]
    left, right, y, out = 300, W - 96, 8, []
    if log:
        lo, hi = math.floor(math.log10(min(data))) - (0 if min(data) < 1 else 0), math.ceil(math.log10(max(data)))
        at = lambda v: left + (math.log10(v) - lo) / (hi - lo) * (right - left)
        zero, step = left, max(1, math.ceil((hi - lo) / 5))
        names = {-1: "0.1", 0: "1", 1: "10", 2: "100", 3: "1,000", 4: "10⁴", 5: "10⁵", 6: "10⁶"}
        ticks = [(10.0**k, names[k]) for k in range(lo, hi + 1, step)]
    else:
        low, high = min(0, *data), max(0, *data)
        if low < 0: left, right = 330, W - 80
        at = lambda v: left + (v - low) / ((high - low) or 1) * (right - left)
        zero, ticks = at(0), []
        high = high or 1
    n, heads = len(data), len(rows) - len(data)
    bar = min(46, (430 - heads * 36) / n - 12)
    body = []
    for label, value, tone, text in rows:
        if value is None:
            y += 10
            body.append(f'<text x="0" y="{y + 19}" class="head">{esc(label)}</text>')
            y += 28
            continue
        a, b = sorted((zero, at(value)))
        b = max(b, a + 2)
        r = min(4, (b - a) / 2)
        path = (f"M{a:.1f},{y} H{b - r:.1f} q{r},0 {r},{r} V{y + bar - r:.1f} q0,{r} -{r},{r} H{a:.1f} Z" if value >= 0 else
                f"M{b:.1f},{y} H{a + r:.1f} q-{r},0 -{r},{r} V{y + bar - r:.1f} q0,{r} {r},{r} H{b:.1f} Z")
        body.append(f'<path d="{path}" class="fill {tone}"{tip(label, text)}/>')
        body.append(f'<text x="{(290 if not (min(data) < 0) else 200)}" y="{y + bar / 2 + 7:.1f}" class="lab" text-anchor="end">{esc(label)}</text>')
        body.append(f'<text x="{b + 10 if value >= 0 else a - 10:.1f}" y="{y + bar / 2 + 7:.1f}" class="val" text-anchor="{"start" if value >= 0 else "end"}">{esc(text)}</text>')
        y += bar + 12
    for v, name in ticks:
        out.append(f'<line x1="{at(v):.1f}" x2="{at(v):.1f}" y1="0" y2="{y}" class="grid"/><text x="{at(v):.1f}" y="{y + 24}" class="tick" text-anchor="middle">{name}</text>')
    if log: out.append(f'<text x="{right}" y="{y + 50}" class="tick" text-anchor="end">logarithmic scale</text>')
    out += body
    out.append(f'<line x1="{zero:.1f}" x2="{zero:.1f}" y1="0" y2="{y}" class="axis"/>')
    return svg(y + (58 if log else 6), out)


def nice(low, high, n=5):
    raw = (high - low) / n
    p = 10 ** math.floor(math.log10(raw))
    step = next(p * k for k in (1, 2, 2.5, 5, 10) if p * k >= raw - 1e-12)
    a, b = math.floor(low / step + 1e-9), math.ceil(high / step - 1e-9)
    d = max(0, -math.floor(math.log10(step) + 1e-9) + (1 if abs(step / 10 ** math.floor(math.log10(step) + 1e-9) - 2.5) < 1e-6 else 0))
    return [k * step for k in range(a, b + 1)], d


def line(f):
    top, bottom, left, right = 34, 400, 84, W - 24
    xs = [x for _, _, p in f["series"] for x, *_ in p] + [x for x, _ in f["xticks"]]
    ys = [y for _, _, p in f["series"] for _, y, *_ in p] + ([0] if f["zero"] else [])
    ticks, d = nice(min(ys), max(ys))
    x0, x1 = min(xs), max(xs)
    pad = (x1 - x0) * 0.04
    X = lambda x: left + (x - x0 + pad) / (x1 - x0 + 2 * pad) * (right - left)
    Y = lambda y: bottom - (y - ticks[0]) / (ticks[-1] - ticks[0]) * (bottom - top)
    out = []
    for t in ticks:
        out.append(f'<line x1="{left}" x2="{right}" y1="{Y(t):.1f}" y2="{Y(t):.1f}" class="grid"/><text x="{left - 12}" y="{Y(t) + 6:.1f}" class="tick" text-anchor="end">{f"{t + 0:,.{d}f}".replace("-", "−")}</text>')
    for x, name in f["xticks"]:
        out.append(f'<line x1="{X(x):.1f}" x2="{X(x):.1f}" y1="{bottom}" y2="{bottom + 7}" class="axis"/><text x="{X(x):.1f}" y="{bottom + 30}" class="tick" text-anchor="middle">{esc(name)}</text>')
    out.append(f'<line x1="{left}" x2="{right}" y1="{bottom}" y2="{bottom}" class="axis"/>')
    for x, name in f["marks"]:
        end = X(x) > W * 0.62
        out.append(f'<line x1="{X(x):.1f}" x2="{X(x):.1f}" y1="8" y2="{bottom}" class="note"/><text x="{X(x) + (-8 if end else 8):.1f}" y="20" class="tick" text-anchor="{"end" if end else "start"}">{esc(name)}</text>')
    for name, tone, points in f["series"]:
        d_ = " ".join(f"{X(x):.1f},{Y(y):.1f}" for x, y, *_ in points)
        out.append(f'<polyline points="{d_}" class="line {tone}{" dash" if name == "jump" else ""}"/>')
        if name == "jump": continue
        for x, y in (q for q in points if len(q) == 2):
            out.append(f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="6" class="dot {tone}"/><circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="16" fill="transparent"{tip(name or f["series"][0][0], number(y))}/>')
    named = [(n, t) for n, t, _ in f["series"] if n and n != "jump"]
    y = bottom + 46
    if len(named) > 1:
        x = left
        for n, t in named:
            out.append(f'<line x1="{x}" x2="{x + 34}" y1="{y + 18}" y2="{y + 18}" class="line {t}"/><circle cx="{x + 17}" cy="{y + 18}" r="6" class="dot {t}"/><text x="{x + 46}" y="{y + 25}" class="lab">{esc(n)}</text>')
            x += 90 + 11 * len(n)
        y += 40
    return svg(y, out)


def svg(h, parts): return f'<svg viewBox="0 0 {W} {h:.0f}" role="img">{"".join(parts)}</svg>'


def raised(text): return re.sub("[⁻⁰¹²³⁴-⁹]+", lambda m: "<sup>" + m[0].translate(str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "−0123456789")) + "</sup>", esc(text))


def pair(f):
    boxes = "".join(f'<div class="{tone}{" long" if len(value) > 15 else ""}"><span>{esc(label)}</span><b>{raised(value)}</b>{f"<i>{esc(sub)}</i>" if sub else ""}</div>' for label, value, tone, sub in f["items"])
    return f'<div class="pair">{boxes}</div>'


def table(f):
    row = lambda r: "<tr>" + "".join(f'<td class="{tone}"><span>{esc(text)}</span></td>' for text, tone in r) + "</tr>"
    return f'<table><thead><tr>{"".join(f"<th>{esc(h)}</th>" for h in f["head"])}</tr></thead><tbody>{"".join(map(row, f["rows"]))}</tbody></table>'


FIGURES = dict(bars=bars, line=line, pair=pair, table=table)


# ---------------------------------------------------------------- source excerpts

def excerpt(code, why, repo, kept):
    path, a, b, marked = code
    if path.startswith("hipparchus:"):
        name, key = path.split(":")[1], f"{path}:{a}-{b}"
        if source := os.environ.get("HIPPARCHUS_SOURCES"):
            kept[key] = (Path(source) / name).read_text().splitlines()[a - 1:b]
        lines, origin = kept[key], "Hipparchus 5.0"
    else:
        lines = subprocess.run(["git", "-C", repo, "show", f"{COMMIT}:{path}"], capture_output=True, text=True, check=True).stdout.splitlines()[a - 1:b]
        name, origin = path, f"Orekit {COMMIT}"
    indent = min(len(l) - len(l.lstrip()) for l in lines if l.strip())
    rows = "".join(f'<li{" class=hit" if n in marked else ""}><i>{n}</i><code>{esc(l[indent:]) or " "}</code></li>' for n, l in enumerate(lines, a))
    return f'<figure class="code"><figcaption>The cause <span>{esc(Path(name).name)}, {origin}</span></figcaption><p class="why">{rich(why)}</p><ol>{rows}</ol></figure>'


# ---------------------------------------------------------------- page

def fonts(text):
    css = []
    for name, (file, weight) in FONTS.items():
        font = TTFont(f"/usr/share/fonts/{file}")
        missing = {c for c in text if ord(c) > 32 and ord(c) not in font.getBestCmap()}
        if missing - set("⚠") and name in ("Sans", "Heading"): print(f"{name} lacks {''.join(sorted(missing))}", file=sys.stderr)
        s = subset.Subsetter(subset.Options(flavor="woff2", layout_features=["kern", "liga", "tnum", "lnum", "calt", "ccmp", "mark"]))
        s.populate(text=text)
        s.subset(font)
        font.flavor = "woff2"
        buffer = io.BytesIO()
        font.save(buffer)
        css.append(f'@font-face{{font-family:"{name}";font-weight:{weight};src:url(data:font/woff2;base64,{base64.b64encode(buffer.getvalue()).decode()}) format("woff2")}}')
    return "\n".join(css)


def main(repo, output, page):
    java = {}
    for l in Path(output).read_text().splitlines():
        for i in re.match(r"(?:F\d+ +)*", l)[0].split(): java.setdefault(i, []).append(re.sub(r"^(F\d+ +)+", "", l).rstrip())
    known = [i for h in re.findall(r"^\*\*(F\d+(?: and F\d+)*)\.", (ROOT / "docs/UPSTREAM-FINDINGS.md").read_text(), re.M) for i in h.split(" and ")]
    problems = [f"{i} has no slide" for i in known if i not in {s["id"] for s in SLIDES}] + [f"{s['id']} is not in the findings" for s in SLIDES if s["id"] not in known]
    for s in SLIDES:
        for p in s["proof"]:
            if not any(re.search(p, l) for l in java.get(s["id"], [])): problems.append(f"{s['id']}: not in the Java output: {p}")
    problems += [f"{s['id']}: the source lines need marks and a sentence in WHY" for s in SLIDES if bool(s["code"]) != bool(s["why"]) or s["code"] and not list(s["code"][3])]
    if problems: sys.exit("\n".join(problems))

    store = HERE / "hipparchus.json"
    kept = json.loads(store.read_text()) if store.exists() else {}
    names, sections = dict(GROUPS), []
    for s in SLIDES:
        fig = s["fig"]
        code = excerpt(s["code"], s["why"], repo, kept) if s["code"] else ""
        rows = "\n".join(java[s["id"]])
        if not code and len(rows) < 800:
            code = f'<figure class="code out"><figcaption>What Java prints</figcaption>{"".join(f"<p>{esc(l)}</p>" for l in java[s["id"]])}</figure>'
        sections.append(f'''<section class="slide" id="{s["id"]}" data-group="{s["group"]}" aria-label="{s["id"]}: {esc(s["title"])}">
<header><b class="id">{s["id"]}</b><span>{esc(s["area"])}</span><span class="group">{esc(names[s["group"]])}</span></header>
<h2>{esc(s["title"])}</h2>
<div class="body{"" if code else " nocode"}"><div class="text">{"".join(f"<p>{rich(t)}</p>" for t in s["what"])}
<p class="scope"><b>Affected</b> {rich(s["scope"])}</p>{f'<p class="caveat"><b>Note</b> {rich(s["note"])}</p>' if s["note"] else ""}</div>
<div class="fig"><h3>{esc(fig["title"])}</h3>{FIGURES[fig["kind"]](fig)}</div>{code}</div>
{"" if "code out" in code else f'<details class="java"><summary>Java output</summary><pre>{esc(rows)}</pre></details>'}
</section>''')
    store.write_text(json.dumps(kept, indent=1, ensure_ascii=False) + "\n")
    listed = lambda groups: "".join(f'<div class="list {g}"><h3>{esc(n)} <i>{sum(s["group"] == g for s in SLIDES)}</i></h3><ol>' + "".join(f'<li><a href="#{s["id"]}"><b>{s["id"]}</b>{esc(s["short"])}</a></li>' for s in SLIDES if s["group"] == g) + "</ol></div>" for g, n in groups)
    text = (HERE / "template.html").read_text()
    for k, v in dict(COUNT=str(len(SLIDES)), COMMIT=COMMIT, SLIDES="\n".join(sections), LISTS=listed(GROUPS[:1]), OTHERS=listed(GROUPS[1:])).items(): text = text.replace("{{" + k + "}}", v)
    text = text.replace("{{FONTS}}", fonts("".join(sorted(set(re.sub(r"<[^>]+>", "", html.unescape(text)))))))
    Path(page).write_text(text)
    print(f"{page}: {len(SLIDES)} findings, {len(text) / 1024:.0f} kB, {sum(len(s['proof']) for s in SLIDES)} statements found in the Java output")


main(*sys.argv[1:])
