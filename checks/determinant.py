"""Periodic one-defect link determinant (Morin-Duchesne & Saint-Aubin, Theorem 4.5)."""

from itertools import combinations, product
from math import comb

import numpy as np

from .link import noncrossing_pairs


def dense_link_spin_matrix(width, angle):
    """Matrix of formula (12) at through-strand twist v=1, on occupied sites."""
    pair_count = (width - 1) // 2
    # An all-up state with one lowered spin per cup has total charge +1.
    spin_words = combinations(range(width), pair_count)
    row_for_down_spins = {word: i for i, word in enumerate(spin_words)}
    dimension = len(row_for_down_spins)
    matrix = np.zeros((dimension, dimension), dtype=complex)
    u = np.exp(0.5j * angle)
    col = 0
    for defect in range(width):
        ports = tuple((defect + j) % width for j in range(1, width))
        for cups in noncrossing_pairs(ports):
            # The factor for the ordered cup (i,j) is u sigma^-_j + u^-1 sigma^-_i.
            for ends in product((0, 1), repeat=pair_count):
                down = tuple(sorted(cup[end] for cup, end in zip(cups, ends)))
                matrix[row_for_down_spins[down], col] = u ** (2 * sum(ends) - pair_count)
            col += 1
    if col != dimension:
        raise AssertionError(f"width {width}: {col} link patterns for {dimension} spin words")
    return matrix


def predicted_log_abs_determinant(width, angle):
    """Theorem 4.5 with d=1 and mu=0, ignoring the basis-dependent sign."""
    pair_count = (width - 1) // 2
    terms = []
    for j in range(1, pair_count + 1):
        factor = abs(2 * np.sin((np.pi - angle) * (j + 0.5)))
        multiplicity = comb(width, pair_count - j)
        terms.append(multiplicity * np.log(factor))
    return sum(terms)


def check_dense_determinant():
    """Compare quantitative determinant products and force a singular case."""
    regular_angles = (-np.pi / 2, np.pi / 2, 0.43)
    for width in (1, 3, 5, 7, 9):
        for angle in regular_angles:
            matrix = dense_link_spin_matrix(width, angle)
            sign, observed = np.linalg.slogdet(matrix)
            expected = predicted_log_abs_determinant(width, angle)
            if sign == 0 or not np.isfinite(observed) or abs(observed - expected) > 3e-10:
                raise AssertionError(f"width {width}, angle {angle}: "
                                     f"log|det|={observed}, expected {expected}")
        if width > 1:
            # At angle pi/3 the j=1 factor is 2i sin(pi)=0. Test the
            # matrix directly rather than taking the logarithm of a zero.
            critical = dense_link_spin_matrix(width, np.pi / 3)
            singular_values = np.linalg.svd(critical, compute_uv=False)
            if not np.isfinite(singular_values).all() or singular_values[-1] > 2e-12 * singular_values[0]:
                raise AssertionError(f"width {width}: critical matrix lacks a numerical null direction")
        dimension = comb(width, (width - 1) // 2)
        print(f"k={width}  dimension={dimension}  three determinant products agree")
    print("k=3,5,7,9  critical matrices singular at lambda=pi/3")


CHECKS = {"dense-determinant": check_dense_determinant}
