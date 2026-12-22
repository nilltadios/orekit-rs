"""Writes src/propagation/dp853.rs from the Hipparchus sources.

Usage: uv run python tools/gen_dp853.py <folder made by tools/fetch-hipparchus-sources.sh>
"""
import pathlib
import re
import sys

source = pathlib.Path(sys.argv[1], "ode/org/hipparchus/ode/nonstiff/DormandPrince853Integrator.java").read_text()


def array(method):
    """Text between the outer braces of the array literal returned by `method`."""
    start = source.index("{", source.index("return new double", source.index("public double[]" + method)))
    depth = 0
    for end in range(start, len(source)):
        depth += {"{": 1, "}": -1}.get(source[end], 0)
        if depth == 0:
            text = re.sub(r"//.*", "", source[start + 1:end])
            return re.sub(r"\s+", " ", text).replace("sqrt6", "S6")


def items(text):
    return [t.strip() for t in text.split(",")]


# stages 14 to 16 only serve dense output and are left out
c = items(array(" getC()"))[:12]
a = [items(r) for r in re.findall(r"\{([^{}]*)\}", array("[] getA()"))][:12]
b = items(array(" getB()"))
assert [len(r) for r in a] == list(range(1, 13)) and a[11] == b[:12] and set(b[12:]) == {"0.0"}
errors = re.findall(r"double E([12])_(\d+)\s*=\s*([^;]+);", source)
assert len(errors) == 16

out = ["//! Coefficients of the Dormand-Prince 8(5,3) method. Generated from Hipparchus by tools/gen_dp853.py; do not edit.",
       "const S6: f64 = 2.449489742783178; // square root of 6", "",
       "/// Stage times after the first.", "pub const C: [f64; 12] = [", *(f"    {x}," for x in c), "];", "",
       "/// Stage weights: row k gives stage k+2. The last row is also the solution (first-same-as-last).",
       "pub const A: [&[(usize, f64)]; 12] = ["]
for row in a:
    out.append("    &[" + ", ".join(f"({i}, {x})" for i, x in enumerate(row) if x != "0.0") + "],")
out.append("];")
for k in "12":
    terms = ", ".join(f"({int(i) - 1}, {v})" for q, i, v in errors if q == k)
    out += ["", f"/// Error estimate {k}: (stage, weight).", f"pub const E{k}: [(usize, f64); 8] = [{terms}];"]
pathlib.Path(__file__).parent.parent.joinpath("src/propagation/dp853.rs").write_text("\n".join(out) + "\n")
