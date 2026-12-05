"""Exact graph enumerations for the honeycomb walk and its cylinder.

A vertex is (column, layer, color). Vertical edges join (i, j-1, 1)
to (i, j, 0) and cross cut j at port i. The planar graph uses integer
columns. On a cylinder we identify columns modulo its width.
"""

from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator
from functools import cache
from hashlib import sha256
from math import fsum, sqrt
from pathlib import Path as FilePath

Vertex = tuple[int, int, int]
Path = tuple[Vertex, ...]
# Coefficients indexed by (number of vertices, terminal port displacement).
Histogram = Counter[tuple[int, int]]
ROOT = (0, 0, 0)
ACTIVITY = 1 / sqrt(2 + sqrt(2))


def neighbors(vertex: Vertex) -> tuple[Vertex, Vertex, Vertex]:
    x, y, color = vertex
    if color == 0:
        return ((x, y, 1), (x - 1, y, 1), (x, y - 1, 1))
    return ((x, y, 0), (x + 1, y, 0), (x, y + 1, 0))


def plane_paths(max_edges: int, start: Vertex = ROOT, half_plane: bool = False) -> Iterator[Path]:
    """Yield each rooted walk of at most max_edges edges, including the root."""
    path = [start]
    occupied = {start}

    def extend() -> Iterator[Path]:
        yield tuple(path)
        if len(path) == max_edges + 1:
            return
        for vertex in neighbors(path[-1]):
            if vertex in occupied or (half_plane and vertex[1] < 0):
                continue
            path.append(vertex)
            occupied.add(vertex)
            yield from extend()
            occupied.remove(path.pop())

    yield from extend()


def crossing_counts(path: Path) -> Counter[int]:
    """Count actual vertical-edge crossings of each horizontal cut."""
    return Counter(max(a[1], b[1]) for a, b in zip(path, path[1:]) if a[1] != b[1])


def vertices_mask(vertices: Iterable[Vertex], numbering: dict[Vertex, int]) -> int:
    mask = 0
    for vertex in vertices:
        bit = numbering.setdefault(vertex, len(numbering))
        mask |= 1 << bit
    return mask


def require_equal(name, actual, expected):
    if actual != expected:
        # A coefficient index in the message makes a failed identity inspectable.
        if isinstance(actual, Counter) and isinstance(expected, Counter):
            keys = sorted(actual.keys() | expected.keys())
            key = next(k for k in keys if actual[k] != expected[k])
            raise AssertionError(f"{name} at {key}: got {actual[key]}, expected {expected[key]}")
        raise AssertionError(f"{name}: got {actual}, expected {expected}")


def split_counts():
    """c_(i+j) counts disjoint pairs of lengths i,j from a common start."""
    splits = [(n, n) for n in range(1, 9)] + [(0, 6), (1, 7), (3, 8), (5, 6)]
    max_arm = max(max(pair) for pair in splits)
    numbering: dict[Vertex, int] = {}
    masks: dict[int, list[int]] = defaultdict(list)
    for path in plane_paths(max_arm):
        masks[len(path) - 1].append(vertices_mask(path[1:], numbering))

    direct = Counter(len(path) - 1 for path in plane_paths(max(i + j for i, j in splits)))
    for i, j in splits:
        disjoint = sum(not (a & b) for a in masks[i] for b in masks[j])
        require_equal(f"disjoint split {i}+{j}", disjoint, direct[i + j])
    print(f"split-counts: {len(splits)} exact splits; c_8={direct[8]}, c_16={direct[16]}")


def polygon_arms():
    """A pair with common endpoints and disjoint interiors marks an oriented polygon."""
    max_perimeter = 12
    numbering: dict[Vertex, int] = {}
    # An interior mask excludes both the root and the final vertex.
    arms: dict[tuple[int, Vertex], list[int]] = defaultdict(list)
    polygons: Counter[int] = Counter()
    root_neighbors = set(neighbors(ROOT))
    for path in plane_paths(max_perimeter - 1):
        edges = len(path) - 1
        if edges == 0:
            continue
        tip = path[-1]
        arms[edges, tip].append(vertices_mask(path[1:-1], numbering))
        if edges > 1 and tip in root_neighbors:
            polygons[edges + 1] += 1

    marked: Counter[int] = Counter()
    for (length, tip), first_masks in arms.items():
        for other_length in range(1, max_perimeter - length + 1):
            if length == other_length == 1:
                # Two copies of the same edge do not constitute a polygon.
                continue
            other_masks = arms.get((other_length, tip), ())
            marked[length + other_length] += sum(
                not (first & other) for first in first_masks for other in other_masks)
    for perimeter in range(3, max_perimeter + 1):
        require_equal(f"polygon arms at perimeter {perimeter}",
                      marked[perimeter], (perimeter - 1) * polygons[perimeter])
    print(f"polygon-arms: perimeters 3..{max_perimeter}; at {max_perimeter}, "
          f"{polygons[max_perimeter]} oriented rooted polygons, {marked[max_perimeter]} marked pairs")


@cache
def slab_coefficients(width: int, height: int, lower_depth: int, start: Vertex,
                      midpoint_source: bool = False) -> tuple[Histogram, Histogram]:
    """Enumerate all upper-port exits, and those with no interior singleton cut.

    Include all vertices in layers -lower_depth,...,height-1. Each visit
    to a possible upper exit yields a walk that uses the final half-edge.
    The DFS also explores continuations that decline this exit. At a
    midpoint source, the first half-edge has been traversed already.
    """
    total: Histogram = Counter()
    no_singleton: Histogram = Counter()
    if not -lower_depth <= start[1] < height:
        return total, no_singleton
    blocked = {ROOT, (0, -1, 1)}
    positive_cuts = [0] * (height - 1)
    occupied = {start}

    def extend(vertex: Vertex) -> None:
        col, row, color = vertex
        if row == height - 1 and color == 1:
            key = len(occupied), (col - start[0]) % width
            total[key] += 1
            if 1 not in positive_cuts:
                no_singleton[key] += 1
        for x, y, k in neighbors(vertex):
            other = x % width, y, k
            if not -lower_depth <= y < height or other in occupied:
                continue
            if midpoint_source and vertex in blocked and other in blocked:
                continue
            cut = max(y, row)
            tested = row != y and 0 < cut < height
            if tested:
                positive_cuts[cut - 1] += 1
            occupied.add(other)
            extend(other)
            occupied.remove(other)
            if tested:
                positive_cuts[cut - 1] -= 1

    extend(start)
    return total, no_singleton


def concatenate(left: Histogram, right: Histogram, width: int) -> Histogram:
    """Convolve vertex lengths and terminal displacements on the cylinder."""
    product: Histogram = Counter()
    for (m, i), first in left.items():
        for (n, j), second in right.items():
            product[m + n, (i + j) % width] += first * second
    return product


def bridge_renewal():
    """B(h) = sum_t I(t) B(h-t) in the length/displacement polynomial ring."""
    cases = 0
    unit = Counter({(0, 0): 1})
    top_mass = 0
    for width, max_height in ((3, 4), (4, 3), (5, 2)):
        bridges = [unit]
        irreducibles = [Counter()]
        for height in range(1, max_height + 1):
            total, first = slab_coefficients(width, height, 0, ROOT)
            bridges.append(total)
            irreducibles.append(first)
            result: Histogram = Counter()
            for t in range(1, height + 1):
                result.update(concatenate(irreducibles[t], bridges[height - t], width))
            require_equal(f"bridge renewal ({width}, {height})", result, total)
            if any(length % 2 for length, _ in total):
                raise AssertionError("strict bridge with odd vertex length")
            if height > 1 and not (0 < first.total() < total.total()):
                raise AssertionError("missing irreducible or decomposable bridge")
            cases += 1
            if (width, height) == (3, 4):
                top_mass = total.total()
    print(f"bridge-renewal: {cases} cylinders, integer length/port coefficients; "
          f"width 3, height 4: {top_mass} bridges")


def cap_renewal():
    """Exhaustively factor paths from a vertex at the first singleton above it."""
    cases = 0
    unit = Counter({(0, 0): 1})
    for width, max_height, depth in ((3, 4, 0), (3, 3, 1), (3, 2, 2),
                                      (4, 3, 0), (4, 2, 1)):
        bridges = [unit] + [slab_coefficients(width, h, 0, ROOT)[0]
                            for h in range(1, max_height + 1)]
        for color in (0, 1):
            caps = [Counter()]
            for height in range(1, max_height + 1):
                total, cap = slab_coefficients(width, height, depth, (0, 0, color))
                caps.append(cap)
                recovered: Histogram = Counter()
                for t in range(1, height + 1):
                    recovered.update(concatenate(caps[t], bridges[height - t], width))
                require_equal(f"cap renewal ({width}, {height}, {depth}, {color})", recovered, total)
                cases += 1
    print(f"cap-renewal: {cases} source/slab cases; both colors, lower depths 0, 1, 2; exact coefficients")


def end_sewing():
    """Recount walks with two extreme upward singleton cuts by sewing two ends and a bridge.

    Enumeration of the comparison class uses one fixed start of each color.
    Each translation class has exactly one such starting representative.
    """
    max_vertices = 15
    ends: Counter[int] = Counter()
    bridges: Counter[int] = Counter()
    for path in plane_paths(max_vertices - 1, half_plane=True):
        length = len(path)
        if 1 not in crossing_counts(path).values():
            ends[length] += 1
        _, row, color = path[-1]
        if color == 1 and all(vertex[1] <= row for vertex in path):
            bridges[length] += 1

    direct: Counter[int] = Counter()
    for color in (0, 1):
        for path in plane_paths(max_vertices - 1, start=(0, 0, color)):
            if path[-1][1] <= 0:
                continue
            if sum(value == 1 for value in crossing_counts(path).values()) >= 2:
                direct[len(path)] += 1

    for length in range(1, max_vertices + 1):
        sewn = sum(first * middle * ends[length - a - b]
                   for a, first in ends.items() for b, middle in bridges.items())
        require_equal(f"extreme singleton sewing, {length} vertices", sewn, direct[length])
    print(f"end-sewing: exact at 1..{max_vertices} vertices; "
          f"{direct[max_vertices]} sewable translation classes at {max_vertices}")


def cap_lifts():
    """Root a lifted cap at its terminal port and reverse it to recover a planar end.

    Retain planar ends whose projections are simple and whose lower depth
    after reversal fits the comparison slab. The resulting equality keeps
    the color of the source, the length, and the displacement of the free port.
    """
    max_vertices = 14
    geometries = ((3, 2, 0), (3, 2, 1), (3, 3, 1), (4, 2, 1),
                  (4, 3, 0), (5, 1, 1))
    projected = {(w, h, q, t): Counter() for w, h, q in geometries for t in (0, 1)}
    rejected = 0
    for path in plane_paths(max_vertices - 1, half_plane=True):
        if 1 in crossing_counts(path).values():
            continue
        end_col, end_row, end_color = path[-1]
        height = end_row + 1
        depth = max(v[1] for v in path) - end_row
        for w, h, q in geometries:
            if height != h or depth > q:
                continue
            folded = {(x % w, y, color) for x, y, color in path}
            if len(folded) < len(path):
                rejected += 1
                continue
            # Reversing and rotating the end places its former tip at column 0.
            projected[w, h, q, 1 - end_color][len(path), end_col % w] += 1
    for (width, height, depth, color), coefficients in projected.items():
        _, cap = slab_coefficients(width, height, depth, (0, 0, color))
        truncated = Counter({key: count for key, count in cap.items() if key[0] <= max_vertices})
        require_equal(f"lifted caps ({width}, {height}, {depth}, {color})", coefficients, truncated)
    if rejected == 0:
        raise AssertionError("no projected walks with a repeated vertex were encountered")
    print(f"cap-lifts: {len(projected)} source/slab cases through {max_vertices} vertices; "
          f"{rejected} colliding projections excluded")


def portrait_pieces(walk: Path):
    """Recover the three slabs from the uncolored walk in traversal order."""
    require_equal("distinct portrait vertices", len(set(walk)), len(walk))
    # In these integer coordinates an edge has squared length 4 under
    # the quadratic form 3 dX^2 + dY^2. This bypasses the renderer's
    # neighbor table.
    embedded = [(2 * x + y + c, 3 * y + c) for x, y, c in walk]
    for i, ((x, y), (u, v)) in enumerate(zip(embedded, embedded[1:])):
        require_equal(f"portrait edge {i}", 3 * (x - u) ** 2 + (y - v) ** 2, 4)
    crossings = defaultdict(list)
    for offset, (a, b) in enumerate(zip(walk, walk[1:]), start=1):
        if a[1] != b[1]:
            crossings[max(a[1], b[1])].append(offset)
    seams = sorted(cut for cut, offsets in crossings.items() if len(offsets) == 1)
    if len(seams) < 2:
        raise AssertionError("expected two distinct extreme singleton cuts")
    low, high = seams[0], seams[-1]
    left, right = crossings[low][0], crossings[high][0]
    if left >= right:
        raise AssertionError("the walk must cross the lower cut first")
    lower, bridge, upper = walk[:left], walk[left:right], walk[right:]
    if not (max(v[1] for v in lower) < low
            and all(low <= v[1] < high for v in bridge)
            and min(v[1] for v in upper) >= high):
        raise AssertionError("the pieces must occupy three disjoint ordered slabs")
    require_equal("upward bridge ports", (bridge[0][1:], bridge[-1][1:]),
                  ((low, 0), (high - 1, 1)))
    return seams, (lower, bridge, upper)


def portrait_walk():
    """Erase the lattice-scale panel's colors and recover its original pieces."""
    from paper.figures.render_geometry import cover_walk

    lower, bridge, upper = cover_walk()
    walk = tuple(lower + bridge + upper)
    seams, recovered = portrait_pieces(walk)
    require_equal("recover the three marked pieces",
                  recovered, (tuple(lower), tuple(bridge), tuple(upper)))
    # Pin the original 235-edge example, including its absolute orientation.
    vertices = "\n".join(f"{i} {j} {color}" for i, j, color in walk)
    require_equal("original example walk", sha256(vertices.encode("ascii")).hexdigest(),
                  "79f58581996d608230534617c626674f415c3a07400d8c86628e02ce838c73d8")
    lengths = " + ".join(str(len(piece)) for piece in recovered)
    print(f"portrait-walk: {len(walk) - 1} edges; singleton cuts {seams}; "
          f"recovered vertices {lengths}")


def pivot_portrait():
    """Recover the sampled panel's bridge directly from its saved lattice word."""
    data = FilePath(__file__).with_name("data") / "pivot-6000.txt"
    moves = "".join(data.read_text(encoding="ascii").split())
    require_equal("sample length in edges", len(moves), 6000)
    if set(moves) - set("012"):
        raise AssertionError("expected honeycomb neighbor indices 0, 1, 2")
    vertices = [ROOT]
    for move in moves:
        vertices.append(neighbors(vertices[-1])[int(move)])
    seams, pieces = portrait_pieces(tuple(vertices))
    lengths = tuple(map(len, pieces))
    require_equal("singleton count and extreme rows", (len(seams), seams[0], seams[-1]),
                  (97, 21, 239))
    require_equal("sample vertices in the three slabs", lengths, (2018, 1980, 2003))
    print(f"pivot-portrait: {len(moves)} edges; {len(vertices)} distinct vertices; "
          f"{len(seams)} singleton cuts (outermost {seams[0]} and {seams[-1]}); "
          f"recovered vertices {' + '.join(map(str, lengths))}")


def slab_sources():
    """Compare both rooted half-edge masses to the independent complex spin transfer."""
    import numpy as np
    from .spin import P, Sector

    cases = ((3, 1, 0), (3, 1, 1), (3, 1, 2), (3, 2, 1),
             (3, 2, 2), (3, 3, 2), (4, 2, 2), (5, 1, 1),
             (3, 3, 0), (3, 2, 3), (4, 3, 1), (5, 2, 0))
    for width, height, lower_depth in cases:
        neutral, minus = Sector(width, 0), Sector(width, -1)
        below = neutral.seed.astype(complex)
        lower_row = neutral.row(1j)
        for _ in range(lower_depth):
            below = lower_row @ below
        upper_row = minus.row(1)
        for spin, first_vertex in enumerate((ROOT, (0, -1, 1))):
            data = neutral.insert(below, minus, "bare", sites=(0,), input_spin=spin)
            if spin == 1:
                data /= P
            for _ in range(height):
                data = upper_row @ data
            hist, _ = slab_coefficients(width, height, lower_depth, first_vertex, midpoint_source=True)
            mass = fsum(count * ACTIVITY**n for (n, _), count in hist.items())
            np.testing.assert_allclose(minus.seed @ data, mass, atol=1e-12, rtol=1e-11,
                                       err_msg=f"width {width}, height {height}, depth {lower_depth}, germ {spin}")
    print(f"slab-sources: {len(cases)} finite slabs, {2 * len(cases)} graph/spin masses; "
          "atol=1e-12, rtol=1e-11")


CHECKS = {
    "split-counts": split_counts,
    "portrait-walk": portrait_walk,
    "pivot-portrait": pivot_portrait,
    "polygon-arms": polygon_arms,
    "bridge-renewal": bridge_renewal,
    "cap-renewal": cap_renewal,
    "cap-lifts": cap_lifts,
    "end-sewing": end_sewing,
    "slab-sources": slab_sources,
}
