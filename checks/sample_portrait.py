"""Regenerate the 6,000-edge honeycomb pivot sample in Figure 1(b).

Run `python -m checks.sample_portrait` from the repository root. The figure
uses one configuration and one lattice orientation chosen to make its three
pieces visible. The seed, observation time (including rejected proposals),
and final orientation below specify that configuration completely.
"""

from itertools import permutations
from pathlib import Path
from random import Random
from textwrap import wrap

import numpy as np


EDGES = 6000
SEED = 739281
PROPOSALS = 104500
DISPLAY_AXES = (0, 2, 1)
OUTPUT = Path(__file__).resolve().parent / "data" / "pivot-6000.txt"


def sample():
    """Return the neighbor digits in traversal order and the accepted count."""
    # Represent a vertex by three integers (a,b,c). Their sum is the
    # sublattice k in {0,1}; the manuscript's (i,j,k) is (-b,-c,k).
    # Each edge adds a unit coordinate vector from k=0 and subtracts one
    # from k=1. Its axis 0, 1 or 2 is exactly its neighbor-table digit.
    # The initial rod alternates digits 0 and 1 and starts at the origin.
    offsets = np.zeros((EDGES, 3), dtype=np.int32)
    offsets[0::2, 0] = 1
    offsets[1::2, 1] = -1
    path = np.zeros((EDGES + 1, 3), dtype=np.int32)
    path[1:] = np.cumsum(offsets, axis=0)
    sublattice = np.arange(EDGES + 1) % 2

    def site_keys(vertices, kinds):
        # |b|, |c| <= EDGES for any trial rooted at the origin. Thus
        # b*(2*EDGES+1)+c identifies the pair, and k distinguishes the
        # two sublattices. NumPy can test intersections on integer keys.
        return 2 * (vertices[:, 1] * (2 * EDGES + 1) + vertices[:, 2]) + kinds

    # The six axis permutations give the vertex stabilizer D_3. Draw a
    # pivot and a nonidentity symmetry uniformly; fix the entire prefix.
    symmetries = tuple(permutations(range(3)))[1:]
    rng = Random(SEED)
    keys = site_keys(path, sublattice)
    accepted = 0
    for _ in range(PROPOSALS):
        pivot = rng.randrange(EDGES)
        symmetry = rng.choice(symmetries)
        tail = slice(pivot + 1, None)
        relative = path[tail] - path[pivot]
        proposed = path[pivot] + relative[:, symmetry]
        new_keys = site_keys(proposed, sublattice[tail])
        # The transformed suffix is self-avoiding by symmetry. Only
        # intersections with the fixed prefix can invalidate the move.
        if np.intersect1d(keys[:pivot + 1], new_keys, assume_unique=True).size:
            continue
        path[tail] = proposed
        keys[tail] = new_keys
        accepted += 1

    steps = np.abs(np.diff(path[:, DISPLAY_AXES], axis=0))
    assert np.all(steps.sum(axis=1) == 1)
    assert np.unique(keys).size == EDGES + 1
    digits = "".join(str(axis) for axis in steps.argmax(axis=1))
    return digits, accepted


if __name__ == "__main__":
    moves, accepted = sample()
    OUTPUT.write_text("\n".join(wrap(moves, width=100)) + "\n", encoding="ascii")
    print(f"Figure 1(b): {EDGES} edges, seed {SEED}, "
          f"{accepted}/{PROPOSALS} proposals accepted")
