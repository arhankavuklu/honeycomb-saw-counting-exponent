"""Local spin tensor, row transfer and physical current on a finite cylinder.

Site charges are ordered (+1, 0, −1). Spectral arguments are in radians.
The row advances one honeycomb layer. Cap pairings are bilinear transposes.
"""

import itertools
from functools import cached_property, lru_cache

import numpy as np
from scipy.linalg import eig, schur
from scipy.sparse.linalg import LinearOperator, eigs

from .bethe import ANGLE, magnetic_tq, predicted_germ_ratio, real_roots_and_log_residue


P = np.exp(-2j * ANGLE)
T = np.exp(3j * ANGLE)
SPINS = (1, 0, -1)
SPECTRAL_TOL = 5e-9
WIDTHS = (3, 5, 7, 9)


def relative_check(name, actual, expected, tolerance=SPECTRAL_TOL):
    actual = np.asarray(actual)
    expected = np.asarray(expected)
    error = np.linalg.norm(actual - expected) / max(np.linalg.norm(expected), 1e-13)
    if not np.isfinite(error) or error > tolerance:
        raise AssertionError(f"{name}: relative error {error:.3g} exceeds {tolerance:g}")


def local_row(argument):
    """R on auxiliary and site spins, axes (aux out, site out, aux in, site in)."""
    u, l = argument, ANGLE
    denominator = np.sin(2*l+u) * np.sin(3*l+u)
    a = np.sin(2*l) * np.sin(3*l-u) / denominator
    b = np.sin(2*l) * np.sin(u) / denominator
    h = np.sin(3*l-u) * np.sin(u) / denominator
    d = np.sin(3*l-u) * np.sin(2*l-u) / denominator
    e = np.sin(u-l) * np.sin(u) / denominator
    tensor = np.zeros((3, 3, 3, 3), dtype=complex)

    for i, m in enumerate(SPINS):
        for j, n in enumerate(SPINS):
            block = tensor[:, :, i, j]
            if m == n == 0:
                block[i, j] = 1
                for spin in (-1, 1):
                    block[1-spin, 1+spin] = b * P**spin
            elif m == 0 or n == 0:
                block[i, j] = h
                block[j, i] = a
            else:
                block[j, i] = d
                if m == -n:
                    block[1, 1] = b * P**(-m)
                    for spin in (-1, 1):
                        block[1-spin, 1+spin] += e * P**(spin-m)
    return tensor


class Sector:
    def __init__(self, size, charge):
        self.size = size
        self.charge = charge
        self.words = np.asarray([s for s in itertools.product(SPINS, repeat=size)
                                 if sum(s) == charge], dtype=int)
        self.places = 3 ** np.arange(size-1, -1, -1)
        self.indices = (1 - self.words) @ self.places
        self.seed = (np.count_nonzero(self.words, axis=1) == abs(charge)).astype(float)
        self.tensor_shape = (3,) * size

    def row(self, twist, argument=ANGLE, sites=None):
        if sites is None:
            sites = (0,) * self.size
        if len(sites) != self.size:
            raise ValueError("the site list must contain one argument per port")
        gates = [local_row(argument - site) for site in sites]
        transposed = [gate.transpose(2, 3, 0, 1) for gate in gates]
        n = self.size

        def apply(vector, transpose=False):
            full = np.zeros(3**n, dtype=complex)
            full[self.indices] = vector.reshape(-1)
            output = np.zeros_like(full)
            gate_list = transposed if transpose else gates
            order = range(n) if transpose else range(n-1, -1, -1)
            for i, aux_spin in enumerate(SPINS):
                block = np.zeros((3,) + self.tensor_shape, dtype=complex)
                block[i] = full.reshape(self.tensor_shape)
                for j in order:
                    tmp = np.tensordot(gate_list[j], block, axes=((2, 3), (0, j+1)))
                    block = np.moveaxis(tmp, 1, j+1)
                output += twist**aux_spin * block[i].ravel()
            return output[self.indices]

        shape = (len(self.indices), len(self.indices))
        return LinearOperator(shape, matvec=apply, dtype=complex,
                              rmatvec=lambda v: apply(v.conj(), True).conj())

    def insert(self, vector, destination, operator, sites=None, input_spin=None):
        """Apply a local lowering, the summed lowering F or double raising X."""
        full = np.zeros(3**self.size, dtype=complex)
        if sites is None:
            sites = range(self.size)
        for j in sites:
            m = self.words[:, j]
            left = self.words[:, :j].sum(axis=1)
            right = self.charge - left - m
            if operator == "X":
                allowed = m == -1
                delta = -2
                phase = 2 * T**(-2) * T**(2*left - 2*right)
            elif operator in ("F", "bare"):
                delta = 1
                allowed = m >= 0 if input_spin is None else m == input_spin
                phase = T**(right-left) if operator == "F" else np.ones(len(m))
            else:
                raise ValueError(operator)
            target = self.indices[allowed] + delta*self.places[j]
            np.add.at(full, target, phase[allowed] * vector[allowed])
        return full[destination.indices]


def leading_eigenpair(matrix, start):
    values, vectors = eigs(matrix, k=1, which="LM", v0=start, tol=2e-13)
    return values[0], vectors[:, 0]


class PhysicalCylinder:
    """Empty-normalized caps and the Perron projection in its two eigenvectors."""

    def __init__(self, n):
        self.n = n
        self.neutral, self.minus, self.plus = (Sector(n, s) for s in (0, -1, 1))
        self.row = self.minus.row(1)
        self.rho, self.right = leading_eigenpair(self.row, self.minus.seed)
        self.dual_rho, left_adjoint = leading_eigenpair(self.row.H, self.minus.seed)
        self.left = left_adjoint.conj()
        relative_check("left/right eigenvalue", self.rho, self.dual_rho.conj())

    @cached_property
    def caps(self):
        lower_value, lower = leading_eigenpair(self.neutral.row(1j), self.neutral.seed)
        upper_value, upper_adjoint = leading_eigenpair(self.neutral.row(-1j).H,
                                                       self.neutral.seed)
        upper = upper_adjoint.conj()
        lower /= self.neutral.seed @ lower
        upper /= upper @ self.neutral.seed
        relative_check("lower vacuum eigenvalue", lower_value, 1)
        relative_check("upper vacuum eigenvalue", upper_value, 1)
        relative_check("empty cap normalization", upper @ lower, 1)
        return lower, upper

    @cached_property
    def current(self):
        return self.neutral.insert(self.caps[0], self.minus, "F")

    def projection(self, vector):
        return self.right * ((self.left @ vector) / (self.left @ self.right))

    def upper_insertion(self, vector):
        raised = self.minus.insert(vector, self.plus, "X")
        return self.caps[1] @ self.plus.insert(raised, self.neutral, "F")


cylinder = lru_cache(maxsize=len(WIDTHS))(PhysicalCylinder)


def check_magnetic_spectrum():
    arguments = (ANGLE, 0.27, 0.33 + 0.09j)
    for n in WIDTHS:
        case = cylinder(n)
        y, _ = real_roots_and_log_residue(n, True)
        relative_check("Perron value from real roots", case.rho, magnetic_tq(n, y, ANGLE))
        for u in arguments:
            actual = case.minus.row(1, u) @ case.right
            relative_check("common eigenline at a second row", actual,
                           magnetic_tq(n, y, u) * case.right)
        print(f"N={n}  rho={case.rho.real:.8f}  3 row arguments agree")


def check_current_residue():
    for n in WIDTHS:
        case = cylinder(n)
        _, log_magnetic = real_roots_and_log_residue(n, True)
        _, log_vacuum = real_roots_and_log_residue(n, False)
        residue_ratio = np.exp(log_magnetic - log_vacuum)
        cap = case.upper_insertion(case.projection(case.current))
        relative_check("absolute current divided by residue", abs(cap) / residue_ratio,
                       1 / np.sqrt(2))
        relative_check("complex current phase", cap / residue_ratio, -(1+1j) / 2)
        scaled = cap / residue_ratio
        print(f"N={n}  d_N={residue_ratio:.7f}  current/d_N="
              f"{scaled.real:.7f}{scaled.imag:+.7f}i")


def check_ward_identity():
    for n in WIDTHS:
        case = cylinder(n)
        seed = case.minus.seed
        seed_weight = seed @ case.projection(seed)
        relative_check("seed is real", seed_weight, seed_weight.real)
        if seed_weight.real <= 0:
            raise AssertionError("projected seed coefficient must be positive")
        amplitude = seed @ case.projection(case.current)
        cap = case.upper_insertion(case.projection(case.current))
        relative_check("rank-one Ward identity", abs(amplitude)**2,
                       abs(cap)*seed_weight/2)
        down, up = seed, case.current
        for height in range(7):
            relative_check(f"finite Ward identity at H={height}", case.upper_insertion(down),
                           2*T**(-2) * (seed @ up))
            down, up = case.row @ down, case.row @ up
        print(f"N={n}  |summed current|={abs(amplitude):.7f}  H=0..6 and projection agree")


def check_tagged_germs():
    for n in WIDTHS:
        case = cylinder(n)
        y, _ = real_roots_and_log_residue(n, True)
        lower, _ = case.caps
        vacancy = case.neutral.insert(lower, case.minus, "bare", sites=(0,), input_spin=0)
        occupied = case.neutral.insert(lower, case.minus, "bare", sites=(0,), input_spin=1)
        up = case.minus.seed @ case.projection(vacancy)
        down = (case.minus.seed @ case.projection(occupied)) / P
        for value in (up, down):
            relative_check("localized germ is real", value, value.real)
            if value.real <= 0:
                raise AssertionError("both localized positive masses must be positive")
        ratio = (up+down) / (up-down)
        relative_check("root prediction for two-tag local ratio", ratio, predicted_germ_ratio(n, y))
        print(f"N={n}  up={up.real:.7f}  down={down.real:.7f}  tag ratio={ratio.real:.7f}")


def swap_matrix():
    return np.eye(9).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)


def first_third_pair(matrix):
    # Conjugate an operator on slots 1 and 2 by the swap of slots 2 and 3.
    swap = np.kron(np.eye(3), swap_matrix())
    return swap @ np.kron(matrix, np.eye(3)) @ swap


def check_local_fusion():
    swap = swap_matrix()
    cup = np.zeros(9, dtype=complex)
    cup[2], cup[6] = P, P**(-1)
    vacant = np.eye(9)[:, 4]
    activity = 1 / (2 * np.cos(ANGLE))
    two = np.zeros((9, 3), dtype=complex)
    two[:, 1] = vacant + activity*cup
    two[[1, 3], 0] = activity
    two[[5, 7], 2] = activity
    for shift, insertion, rank in ((2, two, 3), (3, (vacant+cup)[:, None], 1)):
        gate = local_row(shift * ANGLE).reshape(9, 9)
        actual_rank = np.linalg.matrix_rank(gate, tol=1e-11)
        if actual_rank != rank:
            raise AssertionError(f"fusion at {shift}l has rank {actual_rank}, expected {rank}")
        relative_check("two-site fusion", gate, insertion @ insertion.T @ swap, 2e-12)
        extended = np.kron(insertion, np.eye(3))
        for u in (0.12, 0.21, 0.43 + 0.07j):
            gate23 = np.kron(np.eye(3), local_row(u).reshape(9, 9))
            gate13 = first_third_pair(local_row(u + shift*ANGLE).reshape(9, 9))
            fused = local_row(u + ANGLE).reshape(9, 9) if shift == 2 else np.eye(3)
            relative_check("third-site fusion", gate23 @ gate13 @ extended, extended @ fused,
                           2e-12)
    print("2l: rank 3; 3l: rank 1. Both factorizations and 6 third-site fusions agree.")


def check_local_inversion():
    swap = swap_matrix()
    relative_check("zero-argument permutation", local_row(0).reshape(9, 9), swap, 2e-12)
    for u in (0.11, -0.27, 0.49, 0.16+0.13j):
        gate = local_row(u).reshape(9, 9)
        reverse = swap @ local_row(-u).reshape(9, 9) @ swap
        relative_check("inversion of a site pair", gate @ reverse, np.eye(9), 2e-12)
    print("R(0) is the swap; R12(u) R21(-u) is the identity at 4 arguments.")


def check_yang_baxter():
    spectral_pairs = ((0.23, 0.09), (0.45, -0.2), (0.19+0.11j, -0.13+0.07j))
    for u, v in spectral_pairs:
        gate12 = np.kron(local_row(u-v).reshape(9, 9), np.eye(3))
        gate13 = first_third_pair(local_row(u).reshape(9, 9))
        gate23 = np.kron(np.eye(3), local_row(v).reshape(9, 9))
        relative_check("Yang-Baxter on all spin words", gate12 @ gate13 @ gate23,
                       gate23 @ gate13 @ gate12, 2e-12)
    print("The two 27x27 Yang-Baxter products agree at 3 spectral pairs.")


def check_row_commutation():
    sites = (-0.17, -0.05, 0.13, 0.24)
    rng = np.random.default_rng(1729)
    for charge in (-1, 0, 1):
        sector = Sector(4, charge)
        identity = np.eye(len(sector.indices))
        for twist in (1, np.exp(0.37j), 1.2-0.14j):
            row = sector.row(twist, 0.19, sites)
            other = sector.row(twist, 0.31+0.05j, sites)
            # Form complete sector matrices, so the commutator is tested on every word.
            first, second = row @ identity, other @ identity
            relative_check("row commutation", first @ second, second @ first, 2e-12)
            probe = rng.normal(size=len(identity)) + 1j*rng.normal(size=len(identity))
            relative_check("matrix-free adjoint", row.H @ probe, first.conj().T @ probe, 2e-12)
    print("9 inhomogeneous width-4 sectors/twists: full row products and adjoints agree.")


def _separated_caps(sector, sites, height):
    identity = np.eye(len(sector.indices))
    caps = []
    for lower, twist in ((True, 1j), (False, -1j)):
        # The physical and intermediate rows fix the same empty-normalized cap.
        physical = sector.row(twist, ANGLE, sites) @ identity
        tagged = sector.row(twist, 0.5j * height, sites) @ identity
        if not lower:
            physical, tagged = physical.T, tagged.T
        system = np.vstack((physical - identity, tagged - identity, sector.seed))
        target = np.zeros(len(system), dtype=complex)
        target[-1] = 1
        cap, _, rank, _ = np.linalg.lstsq(system, target, rcond=None)
        if rank != len(identity):
            raise AssertionError("the stacked fixed equations do not isolate one normalized cap")
        relative_check("separated-site cap equations", system @ cap, target, 2e-11)
        caps.append(cap)
    return caps


def _project_tagged_row(tagged, physical, cluster, radius, dimension, shorter_rho, caps):
    def schur_basis(matrix, center):
        _, basis, count = schur(matrix, output="complex",
                                sort=lambda value: abs(value-center) < radius)
        if count != dimension:
            raise AssertionError(f"tag Schur cluster has dimension {count}, expected {dimension}")
        return basis[:, :count]

    # Two orthonormal Schur bases provide right and left cluster coordinates.
    # A single orthogonal projection would give a different cap coefficient.
    right_basis = schur_basis(tagged, cluster)
    left_basis = schur_basis(tagged.conj().T, cluster.conjugate()).conj().T
    coordinates = np.linalg.solve(left_basis @ right_basis, left_basis)
    restricted = right_basis.conj().T @ physical @ right_basis
    values, left, right = eig(restricted, left=True, right=True)
    distances = np.abs(values - shorter_rho)
    best, runner_up = np.argsort(distances)[:2]
    if distances[best] >= distances[runner_up] / 4:
        raise AssertionError("the continued physical eigenvalue is ambiguous")
    row = left[:, best].conj()
    column = right[:, best]
    lower, upper = caps
    return (upper @ right_basis @ column) * (row @ coordinates @ lower) / (row @ column)


def check_remote_projection():
    """Evaluate the ordered confluence before either parameter is at its limit."""
    shorter = cylinder(3)
    long_sector = Sector(4, 0)
    identity = np.eye(len(long_sector.words))
    _, log_mag = real_roots_and_log_residue(3, True)
    _, log_vac = real_roots_and_log_residue(3, False)
    limiting_residue = 4 * np.sqrt(2) * np.exp(log_mag - log_vac)
    deltas = (0.12, 0.06, 0.03, 0.015)
    table = np.empty((len(deltas), 3))
    heights = (9, 11, 13)
    for j, height in enumerate(heights):
        sites = (0, 0, 0, 1j * height)
        caps = _separated_caps(long_sector, sites, height)
        for i, delta in enumerate(deltas):
            twist = T**(-2) / (1 + delta)
            phases = twist * T**(4 * np.array((1, 0, -1)))
            blocks = 1 + phases + 1 / phases
            gap = blocks[0] - blocks[1]
            radius = 0.4 * min(abs(blocks[0] - blocks[1:]))
            tagged = long_sector.row(twist, 0.5j*height, sites) @ identity
            physical = long_sector.row(twist, ANGLE, sites) @ identity
            amplitude = _project_tagged_row(tagged, physical, blocks[0], radius,
                                            len(shorter.minus.indices), shorter.rho, caps)
            table[i, j] = abs(gap**2 * amplitude) * np.exp(2 * height) / limiting_residue
    # Reference values are rounded finite-parameter results. Separate tests check
    # stabilization in B at fixed delta and proximity to the predicted second limit.
    reference = [1.008361, 1.002204, 1.000567, 1.000144]
    np.testing.assert_allclose(table[:, -1], reference, atol=1e-6, rtol=0)
    if not np.all(np.abs(table[:, 2] - table[:, 1]) < np.abs(table[:, 1] - table[:, 0])):
        raise AssertionError("the finite-height differences did not decrease in this table")
    relative_check("last finite confluence sample", table[-1, -1], 1, 2e-4)
    print("N=3   normalized full tagged coefficient")
    print("delta       B=9       B=11      B=13")
    for delta, row in zip(deltas, table):
        print(f"{delta:.3f}   " + "  ".join(f"{value:.6f}" for value in row))


CHECKS = {
    "remote-projection": check_remote_projection,
    "local-inversion": check_local_inversion,
    "local-fusion": check_local_fusion,
    "yang-baxter": check_yang_baxter,
    "row-commutation": check_row_commutation,
    "magnetic-spectrum": check_magnetic_spectrum,
    "current-residue": check_current_residue,
    "ward-identity": check_ward_identity,
    "tagged-germs": check_tagged_germs,
}
