"""Reproduce the nine checks and compare all plotted values. Standard library only."""
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import sys


# Stable lines and count fields, excluding timings.
EXPECTED = {
    "ratio_gap_check.py": (
        "checked 3258 strict 3204 exact 54",
        "[(0, '1/3'), (0, '1/2'), (0, '3/5'), (0, '3/4'), (1, '1/2'), "
        "(2, '1/4'), (2, '2/5'), (2, '1/2'), (2, '2/3')]",
    ),
    "ratio_layers.py": ("models 924", "'full': 504", "'residual': 420"),
    "ratio_test_layers.py": (
        "'brackets': 72", "'equal': 144", "'defects': 72",
        "'vertices': 205020", "'edges': 245880",
    ),
    "ratio_scale.py": ("finite 1395 limits 155 right slopes 324",),
    "ratio_rare_paths.py": (
        "'parameters': 432", "'tree_orders': 708", "48 0.050507627228",
    ),
    "ratio_balanced.py": (
        "'checked': 876", "'unequal tree orders': 800",
        "'vertices': 165256", "'edges': 190016",
    ),
    "ratio_frontier.py": (
        "exceptional rows: 2477 block exit pairs: 120",
        "forests: 24 vertices: 573600 sources: 228",
    ),
    "ratio_both_sides.py": (
        "kernels: 24 vertices: 864000 special vertices: 176",
        "incompatible reference kernels: 18 vertices: 648036 special vertices: 72",
    ),
    "ratio_figures.py": (),
}


def check_tables(output, root):
    rows = output.strip().splitlines()
    if len(rows) != 57:
        raise ValueError("Expected two headings, 37 graph rows and 18 limit rows")
    for filename, part in (("gaps.csv", rows[:38]), ("limits.csv", rows[38:])):
        expected = (root / filename).read_text(encoding="ascii").splitlines()
        if part != expected:
            raise ValueError("Recomputed values differ from " + filename)
    zeros = []
    intervals = {}
    for order, row in enumerate(rows[1:38], 4):
        s, h, lo, hi, steps = map(int, row.split(","))
        assert s == order and 2**h <= s < 2**(h+1)
        assert 0 <= lo <= hi <= lo+11 and steps >= 0
        zeta = Fraction(s+1, 2**h) - 1
        sharp = zeta in (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2), 1)
        assert (lo == 0) == sharp
        if sharp:
            zeros.append(s)
        intervals[s] = (lo, hi)
    assert zeros == [5, 7, 11, 15, 23, 31]
    assert intervals[20] == (9418, 9429)
    assert all(hi < 9418 for key, (_, hi) in intervals.items() if key != 20)
    with localcontext() as ctx:
        ctx.prec = 50
        limit = Decimal(2).sqrt()/28
        vals = [(int(h), Decimal(v)) for h, v in (row.split(",") for row in rows[39:])]
        assert [h for h, _ in vals] == [*range(2, 17), 24, 32, 48]
        assert all(a[1] < b[1] for a, b in zip(vals, vals[1:]))
        assert abs(vals[-1][1] - limit) < Decimal("5e-13")

        source = (root / 'main.tex').read_text(encoding='ascii')
        check_coordinates(source, intervals, vals, limit)


def check_drawings(source):
    """Decode the three combinatorial examples that use the same drawing convention."""
    names = ("example core four fractions interpolate supply twobuild lengths terminal "
             "twoback weights obstruction balanced cut ring port route control limit uppergap").split()
    parts = source.split(r"\begin{figure}")[1:]
    if len(parts) != len(names) or source.count(r"\end{figure}") != len(names):
        raise ValueError("The manuscript has twenty numbered figures")
    panels = {}
    for name, part in zip(names, parts):
        p, sep, _ = part.partition(r"\end{figure}")
        if not sep or re.findall(r"\\label\{fig:([^}]+)\}", p) != [name]:
            raise ValueError("Unexpected figure position for " + name)
        panels[name] = p

    def graph(name, left=0, right=420):
        # Coordinates are exact decimals. An edge joins two drawn vertices.
        # Width 1.8 denotes a marked edge. Width 1.5 is its transverse stroke.
        p = panels[name]
        vertices, edges, marks = {}, {}, []
        for x, y, ink in re.findall(r"\\put\(([\d.]+),([\d.]+)\)\{\\graphink\{([01]) g ", p):
            a = Decimal(x), Decimal(y)
            if left <= a[0] < right:
                assert a not in vertices
                vertices[a] = int(ink)
        for line in p.splitlines():
            f = line.split()
            if len(f) not in (11,15) or f[1] != "G" or f[3] != "w" or f[6] != "m":
                continue
            u = tuple(map(Decimal, f[4:6]))
            v = tuple(map(Decimal, f[-4:-2]))
            if not (left <= u[0] < right and left <= v[0] < right):
                continue
            if f[2] == "1.5":
                marks.append((u,v))
                continue
            if f[0] == "0.45":  # between-panel arrow
                continue
            assert u in vertices and v in vertices and u != v
            pair = tuple(sorted((u,v)))
            assert pair not in edges
            edges[pair] = f[2] == "1.8"
        for (u,v), long in edges.items():
            if not long:
                continue
            match = [(a,b) for a,b in marks if
                     all(abs(u[i]+v[i]-a[i]-b[i]) < Decimal(".03") for i in (0,1))
                     and abs((u[0]-v[0])*(a[0]-b[0]) + (u[1]-v[1])*(a[1]-b[1])) < 3]
            assert len(match) == 1
            marks.remove(match[0])
        assert not marks
        nbr = {v: {} for v in vertices}
        for (u,v), long in edges.items():
            nbr[u][v] = nbr[v][u] = long
        seen = {next(iter(vertices))}
        for _ in vertices:
            seen |= {u for v in seen for u in nbr[v]}
        assert seen == set(vertices)
        return vertices, edges, nbr

    for x0, x1, degrees, long in [(0,135,[1,2,3,3,3,3,3],0),
                                  (135,285,[2,2,3,3,3,3],0), (285,420,[3]*4,2)]:
        vertices, edges, nbr = graph("core",x0,x1)
        assert sorted(map(len,nbr.values())) == degrees
        assert len(edges)-len(vertices) == 2 and sum(edges.values()) == long

    for x0, x1, nx, ny, h, b in [(0,210,4,2,1,2), (210,420,2,6,3,1)]:
        vertices, edges, nbr = graph("twobuild",x0,x1)
        assert len(vertices) == nx+ny and sum(vertices.values()) == ny
        for v,y in vertices.items():
            assert len(nbr[v]) == 3 and sum(nbr[v].values()) == y
            assert sum(vertices[u] != y for u in nbr[v]) == (b if y else h)

    vertices, edges, nbr = graph("obstruction")
    assert len(vertices) == 12 and len(edges) == 18 and sum(edges.values()) == 1
    assert all(len(n)==3 for n in nbr.values())
    rows = [sorted(v for v in vertices if v[1] == y) for y in (16,54,96)]
    assert list(map(len,rows)) == [2,4,6] and edges[tuple(rows[0])]
    assert all(sum(u in rows[0] for u in nbr[v]) == 1 for v in rows[1])
    counts = [sum(u in rows[1] for u in nbr[v]) for v in rows[2]]
    printed = {Decimal(x): int(j) for x,j in re.findall(
        r"\\graphlabel\{([\d.]+)\}\{[\d.]+\}\{\}\{\$(\d)\$\}", panels["obstruction"])}
    assert [printed[v[0]] for v in rows[2]] == counts
    assert sum(counts) == 8 and all(3*j != 4 for j in counts)
    return [panels[k].splitlines() for k in ("limit","uppergap")]


def check_coordinates(source, intervals, values, limit):
    """Read the two vector plots in the TeX source. Coordinates are rounded to 0.01 bp."""
    gain, gap = check_drawings(source)

    def compare(label, actual, expected):
        if len(actual) != len(expected):
            raise ValueError(f"{label} has {len(actual)} entries, expected {len(expected)}")
        for i, (obs, want) in enumerate(zip(actual, expected)):
            if len(obs) != len(want) or any(abs(a - b) > Decimal("0.00501")
                                            for a, b in zip(obs, want)):
                raise ValueError(f"{label}, position {i+1}: read {obs}, expected {want}")

    def circles(lines):
        points = []
        for line in lines:
            if not line.endswith(" c B"):
                continue
            # Four cubic arcs. The right endpoint and the top point determine
            # the center and radius independently of rounding the control points.
            fields = line.split()
            if len(fields) != 32 or fields[2] != "m" or fields[9:31:7] != ["c"]*4:
                raise ValueError("Unexpected marker path")
            right, y, x, top = (Decimal(fields[j]) for j in (0, 1, 7, 8))
            points.append((x, y, right, top))
        return points

    def path(line):
        fields = line.split()
        if fields[-1] != "S" or fields[2:-1:3] != ["m"] + ["l"]*(len(fields)//3-1):
            raise ValueError("Unexpected line path")
        return [(Decimal(fields[j]), Decimal(fields[j+1])) for j in range(0, len(fields)-1, 3)]

    left = [(39 + Decimal("14.1")*(h-2), 25 + 2070*v) for h, v in values if h <= 16]
    right = [(296 + Decimal("16.5")*(h-10), 25 + 92000*(limit-v))
             for h, v in values if 10 <= h <= 16]
    curves = [path(t) for t in gain if t.count(" l ") > 1 and t.endswith(" l S")]
    if len(curves) != 2:
        raise ValueError("Expected two gain curves")
    compare("scaled gain", curves[0], left)
    compare("distance", curves[1], right)
    r = Decimal("2.65")
    compare("gain dots", circles(gain), [(x, y, x+r, y+r) for x, y in left+right])
    lines = [path(t) for t in gain if t.startswith("39 ") and " 238.4 " in t]
    if len(lines) != 1:
        raise ValueError("Expected one horizontal limit")
    y = 25 + 2070*limit
    compare("limit", lines[0], [(39, y), (Decimal("238.4"), y)])

    dots, bars = [], []
    for s, (lo, hi) in intervals.items():
        x = 45 + Decimal("9.8")*(s-4)
        y = 26 + Decimal("0.0051")*(lo+hi) if lo else Decimal(26)
        r = Decimal("2.6") if lo else Decimal(3)
        dots.append((x, y, x+r, y+r))
        if lo:
            bars.extend([(x, 26), (x, y)])
    compare("graph dots", circles(gap), dots)
    stems = [path(t) for t in gap if " 26 m " in t and t.endswith(" l S")]
    compare("graph stems", [p for a, b in stems if a[0] == b[0] and a[0] > 40
                            and b[1] > 26 for p in (a, b)], bars)


def main():
    if not __debug__:
        raise RuntimeError("Rerun without -O or PYTHONOPTIMIZE")
    root = Path(__file__).resolve().parent
    for name, fields in EXPECTED.items():
        run = subprocess.run(
            [sys.executable, "-E", "-s", "-B", name],
            check=True, cwd=root, stdout=subprocess.PIPE, text=True,
        )
        for field in fields:
            if field not in run.stdout:
                raise ValueError(f"Unexpected result from {name}, missing {field!r}")
        if name == "ratio_figures.py":
            check_tables(run.stdout, root)
        print("PASS", name, flush=True)
    print("All nine checks and both tables reproduced. All twenty figures are in order. Three diagrams and both plots agree.")


if __name__ == "__main__":
    main()
