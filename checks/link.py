"""Complete dilute link-space transfer check by edge selection on one cylinder layer."""

from functools import lru_cache
from itertools import combinations, product

import numpy as np
from scipy.sparse.csgraph import connected_components

from .spin import ANGLE, P, Sector, relative_check


@lru_cache(maxsize=None)
def noncrossing_pairs(ports):
    if not ports:
        return ((),)
    pairs = []
    for j in range(1, len(ports), 2):
        for inside in noncrossing_pairs(ports[1:j]):
            for outside in noncrossing_pairs(ports[j+1:]):
                pairs.append(((ports[0], ports[j]),) + inside + outside)
    return tuple(pairs)


def boundary_patterns(n):
    """Cut just after the defect to obtain a linear noncrossing matching."""
    states = []
    for defect in range(n):
        ordered = [(defect+j) % n for j in range(1, n)]
        for k in range(0, n, 2):
            for ports in combinations(ordered, k):
                for pairs in noncrossing_pairs(ports):
                    states.append((defect, pairs))
    return states


def pairing_key(defect, pairs):
    return defect, tuple(sorted(tuple(sorted(pair)) for pair in pairs))


def link_matrix(n, patterns):
    """Build the unoriented positive transfer by enumerating 2^(2N) row bond subsets.

    Sites U_i=i and D_i=n+i have the incoming and outgoing vertical edges.
    Internal bonds in cyclic order are U_i D_i and D_i U_{i+1}. The occupancy
    of an outgoing edge is fixed by the two internal bonds at D_i.
    """
    activity = 1 / (2*np.cos(ANGLE))
    internal = [(i, n+i) for i in range(n)] + [(n+i, (i+1) % n) for i in range(n)]
    index = {pairing_key(*pattern): j for j, pattern in enumerate(patterns)}
    matrix = np.zeros((len(patterns), len(patterns)))
    for selected in product((0, 1), repeat=2*n):
        neighbors = [[] for _ in range(2*n)]
        for used, (u, v) in zip(selected, internal):
            if used:
                neighbors[u].append(v)
                neighbors[v].append(u)
        bottom = {i for i in range(n) if len(neighbors[i]) == 1}
        top = {n+i for i in range(n) if len(neighbors[n+i]) == 1}
        if len(bottom) % 2 == 0:
            continue
        # Degree 1 acquires its vertical edge; degree 2 uses both row edges.
        weight = activity ** sum(bool(s) for s in neighbors)
        for col, (defect, cups) in enumerate(patterns):
            if {defect}.union(*cups) != bottom:
                continue
            # Keep these connections separate: at a dangling port the lower
            # link can be parallel to a row connection, creating a closed loop.
            joined = [lst.copy() for lst in neighbors]
            for a, b in cups:
                joined[a].append(b)
                joined[b].append(a)
            used = set()
            new_cups = []
            new_defect = None
            for i, adjacent in enumerate(joined):
                if not adjacent or i in used:
                    continue
                component = {i}
                stack = [i]
                while stack:
                    for v in joined[stack.pop()]:
                        if v not in component:
                            component.add(v)
                            stack.append(v)
                used.update(component)
                terminals = sorted(v-n for v in component.intersection(top))
                if defect in component:
                    if len(terminals) != 1:
                        raise AssertionError("the through strand has the wrong endpoint count")
                    new_defect = terminals[0]
                elif len(terminals) == 2:
                    new_cups.append(tuple(terminals))
                else:
                    break  # A fully closed component has fugacity zero.
            else:
                row = index[pairing_key(new_defect, new_cups)]
                matrix[row, col] += weight
    return matrix


def spin_embedding(sector, patterns):
    """Orient each cup in cyclic order after the defect; vacancies have weight one."""
    index = {tuple(word): i for i, word in enumerate(sector.words)}
    embedding = np.zeros((len(index), len(patterns)), dtype=complex)
    for column, (defect, cups) in enumerate(patterns):
        for signs in product((-1, 1), repeat=len(cups)):
            word = [0]*sector.size
            word[defect] = sector.charge
            for (left, right), sign in zip(cups, signs):
                word[left], word[right] = sign, -sign
            embedding[index[tuple(word)], column] = P**sum(signs)
    return embedding


def check_link_transfer():
    for n in (3, 4, 5):
        patterns = boundary_patterns(n)
        matrix = link_matrix(n, patterns)
        components = connected_components(matrix > 0, directed=True, connection="strong",
                                          return_labels=False)
        if components != 1 or not np.any(np.diag(matrix) > 0):
            raise AssertionError("the positive row graph failed irreducibility or the self-loop test")
        for charge in (-1, 1):
            sector = Sector(n, charge)
            embedding = spin_embedding(sector, patterns)
            if embedding.shape[0] != embedding.shape[1]:
                raise AssertionError("charge and link dimensions differ")
            if np.linalg.matrix_rank(embedding, tol=1e-11) != len(patterns):
                raise AssertionError("link-spin embedding is singular")
            relative_check("positive link transfer and spin intertwiner",
                           sector.row(1) @ embedding, embedding @ matrix, 3e-12)
        print(f"N={n}  link dimension={len(patterns)}  primitive row; both charge sectors intertwine")


CHECKS = {"link-transfer": check_link_transfer}
