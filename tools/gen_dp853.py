"""Writes src/propagation/dp853.rs and src/propagation/field/dp853.rs from the Hipparchus sources.

Usage: uv run python tools/gen_dp853.py <folder made by tools/fetch-hipparchus-sources.sh>
"""
import pathlib
import re
import sys

folder = pathlib.Path(sys.argv[1], "ode/org/hipparchus/ode/nonstiff")
source = (folder / "DormandPrince853Integrator.java").read_text()
interpolator = (folder / "interpolators/DormandPrince853StateInterpolator.java").read_text()


def array(method):
    """Text between the outer braces of the array literal returned by `method`."""
    return literal(source, source.index("return new double", source.index("public double[]" + method)))


def literal(source, start):
    """Text between the outer braces of the first array literal after `start`."""
    start = source.index("{", start)
    depth = 0
    for end in range(start, len(source)):
        depth += {"{": 1, "}": -1}.get(source[end], 0)
        if depth == 0:
            text = re.sub(r"//.*", "", source[start + 1:end])
            return re.sub(r"\s+", " ", text).replace("sqrt6", "S6")


def items(text):
    return [t.strip() for t in text.split(",") if t.strip()]


# stages 14 to 16 only serve dense output
all_c = items(array(" getC()"))
all_a = [items(r) for r in re.findall(r"\{([^{}]*)\}", array("[] getA()"))]
c, a = all_c[:12], all_a[:12]
d = [items(r) for r in re.findall(r"\{([^{}]*)\}", literal(interpolator, interpolator.index("double[][] D")))]
assert len(all_c) == 15 and [len(r) for r in all_a] == list(range(1, 16)) and [len(r) for r in d] == [16] * 7
b = items(array(" getB()"))
assert [len(r) for r in a] == list(range(1, 13)) and a[11] == b[:12] and set(b[12:]) == {"0.0"}
errors = re.findall(r"double E([12])_(\d+)\s*=\s*([^;]+);", source)
assert len(errors) == 16

out = ["//! Coefficients of the Dormand-Prince 8(5,3) method. Generated from Hipparchus by tools/gen_dp853.py; do not edit.",
       "const S6: f64 = 2.449489742783178; // square root of 6", "",
       "/// Stage times after the first.", "pub const C: [f64; 12] = [", *(f"    {x}," for x in c), "];", "",
       "/// Stage weights: row k gives stage k+2. The last row is also the solution (first-same-as-last).",
       "pub const A: [&[(usize, f64)]; 12] = ["]

def rows(table):
    return ["    &[" + ", ".join(f"({i}, {x})" for i, x in enumerate(row) if x != "0.0") + "]," for row in table] + ["];"]


out += rows(a)
out += ["", "/// The same for stages 14 to 16, which only serve output between steps.",
        "pub const DENSE_C: [f64; 3] = [" + ", ".join(all_c[12:]) + "];", "pub const DENSE_A: [&[(usize, f64)]; 3] = [", *rows(all_a[12:])]
used = [i for i in range(16) if any(r[i] != "0.0" for r in d)]
out += ["", "/// Interpolation: (stage, weight in each of the seven polynomials).", f"pub const D: [(usize, [f64; 7]); {len(used)}] = ["]
out += [f"    ({i}, [" + ", ".join(r[i] for r in d) + "])," for i in used] + ["];"]
for k in "12":
    terms = ", ".join(f"({int(i) - 1}, {v})" for q, i, v in errors if q == k)
    out += ["", f"/// Error estimate {k}: (stage, weight).", f"pub const E{k}: [(usize, f64); 8] = [{terms}];"]
pathlib.Path(__file__).parent.parent.joinpath("src/propagation/dp853.rs").write_text("\n".join(out) + "\n")

# the same with derivatives, as fractions, since each kind of number divides in its own way
source = (folder / "DormandPrince853FieldIntegrator.java").read_text()
interpolator = (folder / "interpolators/DormandPrince853FieldStateInterpolator.java").read_text()
real = lambda x: repr(float(x)).replace("e+", "e")


def fractions(source, name, size):
    """What is assigned to the elements of an array: numerator, factor of the square root of 6 in it, and denominator."""
    found = {}
    for index, value in re.findall(rf"\b{name}((?:\[ *\d+\])+)\s*=\s*([^;]+);", source):
        place = tuple(int(i) for i in re.findall(r"\d+", index))
        if f := re.fullmatch(r"(?:FieldExplicitRungeKuttaIntegrator\.)?fraction\((?:getField\(\)|field),\s*([-\d.]+),\s*([\d.]+)\)", value): found[place] = f[1], 0, f[2]
        elif f := re.fullmatch(r"sqrt6(?:\.multiply\(\s*([-\d.]+)\))?\.add\(\s*([-\d.]+)\)\.divide\(\s*([-\d.]+)\)", value): found[place] = f[2], f[1] or 1, f[3]
        elif value.endswith("getOne()"): found[place] = 1, 0, 1
        else: assert value.endswith("getZero()") or name == "d" and place[0] in (1, 2), value
    assert len(found) == size, (name, len(found))
    return {place: "(" + ", ".join(map(real, f)) + ")" for place, f in found.items()}


c, a, b, d = fractions(source, "c", 15), fractions(source, "a", 82), fractions(source, "b", 8), fractions(interpolator, "d", 56)
out = ["//! Coefficients of the Dormand-Prince 8(5,3) method as fractions: numerator, factor of the square root of 6 in it, denominator. Generated from Hipparchus by tools/gen_dp853.py; do not edit.",
       "pub type Fraction = (f64, f64, f64);", "", "/// Stage times after the first.", f"pub const C: [Fraction; 15] = [{', '.join(c.values())}];", "",
       "/// Stage weights: row k gives stage k+2. The twelfth is also the solution, and those after it only serve output between steps.", "pub const A: [&[(usize, Fraction)]; 15] = ["]
out += ["    &[" + ", ".join(f"({j}, {f})" for (i, j), f in a.items() if i == k) + "]," for k in range(15)] + ["];"]
assert {j: f for (i, j), f in a.items() if i == 11} == {j: f for (j,), f in b.items()} == {j: f for (i, j), f in d.items() if i == 0}
out += ["", "/// Interpolation: polynomial, stage and weight. The second and the third polynomial follow from the first.", f"pub const D: [(usize, usize, Fraction); {len(d)}] = ["]
out += ["    " + " ".join(f"({i}, {j}, {f})," for (i, j), f in d.items() if i == k) for k in (0, 3, 4, 5, 6)] + ["];"]
pathlib.Path(__file__).parent.parent.joinpath("src/propagation/field/dp853.rs").write_text("\n".join(out) + "\n")
