"""Finite-cylinder renewal mean and magnetic current from spin-row projections.

The unweighted singleton vector v sums the N possible ports. If P is the
one-strand Perron projector, v.T @ P @ v / N is the tilted bridge plateau,
whose reciprocal is m_N. Applying the summed lowering F to the disk cap
Psi with empty coefficient one gives A_N = abs(v.T @ P @ F @ Psi).
The Bethe residues are evaluated only after both measurements are made.
"""

import argparse
from functools import cached_property
from math import log
import os

# The optional wider run starts directly at this module, bypassing checks.__main__.
if __name__ == "__main__":
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[variable] = "1"

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator

from .asymptotics import renewal_profile
from .bethe import ANGLE, magnetic_tq, real_roots_and_log_residue
from .port_projection import geometric_projection
from .spin import SPINS, Sector, leading_eigenpair, local_row, relative_check


class AuxiliaryStep:
    """Act at the last port, then rotate that port to the front of the chain."""

    def __init__(self, width, codes, gate):
        self.codes = codes
        length = 3**width
        # Each base-three digit 0, 1, 2 represents a spin +1, 0, -1.
        # The most significant digit is the auxiliary spin.
        index = np.full(3 * length, -1, dtype=np.int32)
        index[codes] = np.arange(len(codes), dtype=np.int32)
        port_code = codes % length
        incoming_pair = 3 * (codes // length) + port_code % 3
        remaining_ports = port_code // 3

        rows = []
        columns = []
        weights = []
        for incoming in range(9):
            column = np.flatnonzero(incoming_pair == incoming).astype(np.int32)
            for outgoing in np.flatnonzero(gate[:, incoming]):
                auxiliary, port = divmod(int(outgoing), 3)
                next_code = auxiliary * length + port * (length // 3) + remaining_ports[column]
                row = index[next_code]
                if np.any(row < 0):
                    raise AssertionError("the local gate changed the total charge")
                rows.append(row)
                columns.append(column)
                weights.append(np.full(len(column), gate[outgoing, incoming]))
        self.forward = csr_matrix((np.concatenate(weights),
                                   (np.concatenate(rows), np.concatenate(columns))),
                                  shape=(len(codes), len(codes)))

    @cached_property
    def adjoint(self):
        return self.forward.getH().tocsr()


class HomogeneousRow:
    """Contract a periodic row as N sparse local steps and an auxiliary trace."""

    def __init__(self, width):
        self.width = width
        self.gate = local_row(ANGLE).reshape(9, 9)
        self.steps = {}
        charges = np.array([0], dtype=np.int8)
        for _ in range(width + 1):
            charges = np.concatenate((charges + 1, charges, charges - 1))
        self.charges = charges

    def step(self, total_charge):
        if total_charge not in self.steps:
            codes = np.flatnonzero(self.charges == total_charge).astype(np.int32)
            self.steps[total_charge] = AuxiliaryStep(self.width, codes, self.gate)
        return self.steps[total_charge]

    def row(self, sector, twist):
        traces = []
        for digit, spin in enumerate(SPINS):
            step = self.step(sector.charge + spin)
            indices = np.searchsorted(step.codes, sector.indices + digit * 3**self.width)
            traces.append((step, indices, twist**spin))

        def apply(vector, adjoint=False):
            result = np.zeros(len(sector.indices), dtype=complex)
            for step, indices, phase in traces:
                matrix = step.adjoint if adjoint else step.forward
                state = np.zeros(matrix.shape[1], dtype=complex)
                state[indices] = vector.reshape(-1)
                for _ in range(self.width):
                    state = matrix @ state
                result += (np.conj(phase) if adjoint else phase) * state[indices]
            return result

        size = len(sector.indices)
        return LinearOperator((size, size), dtype=complex, matvec=apply,
                              rmatvec=lambda vector: apply(vector, adjoint=True))


def check_against_tensor_row(sector, twist, sparse_row):
    """Test the full action and its adjoint on a reproducible complex probe."""
    rng = np.random.default_rng(235)
    probe = rng.normal(size=len(sector.indices)) + 1j * rng.normal(size=len(sector.indices))
    tensor_row = sector.row(twist)
    relative_check("sparse versus tensor row", sparse_row @ probe, tensor_row @ probe, 2e-12)
    relative_check("sparse versus tensor adjoint", sparse_row.H @ probe, tensor_row.H @ probe,
                   2e-12)


def measure_width(width):
    """Return (rho_N, m_N, A_N) using magnetic left/right and neutral right solves."""
    transfer = HomogeneousRow(width)
    magnetic = Sector(width, -1)
    magnetic_row = transfer.row(magnetic, 1)
    neutral = Sector(width, 0)
    vacuum_row = transfer.row(neutral, 1j)
    if width == 5:
        check_against_tensor_row(magnetic, 1, magnetic_row)
        check_against_tensor_row(neutral, 1j, vacuum_row)

    seed = magnetic.seed
    rho, right = leading_eigenpair(magnetic_row, seed)
    adjoint_rho, dual = leading_eigenpair(magnetic_row.H, seed)
    cap_rho, cap = leading_eigenpair(vacuum_row, neutral.seed)
    relative_check("positive Perron value", rho, abs(rho), 2e-11)
    relative_check("adjoint Perron value", adjoint_rho, rho.conjugate(), 2e-11)
    relative_check("neutral cap eigenvalue", cap_rho, 1, 2e-11)
    relative_check("Perron residual", magnetic_row @ right, rho * right, 2e-11)
    relative_check("adjoint residual", magnetic_row.H @ dual, rho.conjugate() * dual, 2e-11)
    relative_check("vacuum residual", vacuum_row @ cap, cap, 2e-11)

    # dual is an adjoint eigenvector, so v^T P = (v^T right) dual^H / (dual^H right).
    terminal = (seed @ right) * dual.conjugate() / np.vdot(dual, right)
    cap = cap / (neutral.seed @ cap)
    projected_seed = terminal @ seed
    relative_check("positive projected seed", projected_seed, abs(projected_seed), 2e-11)
    if projected_seed.real <= 0:
        raise AssertionError("the one-port renewal plateau must be positive")
    mean = width / projected_seed.real
    amplitude = abs(terminal @ neutral.insert(cap, magnetic, "F"))

    roots, magnetic_residue = real_roots_and_log_residue(width, True)
    _, vacuum_residue = real_roots_and_log_residue(width, False)
    relative_check("Bethe row eigenvalue", rho, magnetic_tq(width, roots, ANGLE), 2e-10)
    residue_ratio = np.exp(magnetic_residue - vacuum_residue)
    relative_check("current and renewal mean versus residue",
                   2*np.sqrt(2)*amplitude**2 * mean / width, residue_ratio, 2e-10)
    if width in (3, 5, 7):
        _, first_return, _, _ = renewal_profile(width)
        heights = np.arange(len(first_return))
        relative_check("mean from finite-height first returns",
                       mean, heights @ first_return, 2e-10)
    return rho.real, mean, amplitude


def check_transfer_amplitudes(max_width=13):
    print("N   rho_N       m_N         A_N")
    measurements = {}
    for width in range(3, max_width + 1, 2):
        rho, mean, amplitude = measure_width(width)
        # The large spin matrices have been released before building the
        # independent positive one-strand row indexed by port connectivities.
        geometric_rho, geometric_mean = geometric_projection(width)
        relative_check("spin versus geometric Perron value", rho, geometric_rho, 2e-10)
        relative_check("spin versus geometric renewal mean", mean, geometric_mean, 2e-10)
        measurements[width] = mean, amplitude
        print(f"{width:2d}  {rho:.8f}  {mean:.8f}  {amplitude:.8f}")

    print("widths  slope(m_N)  slope(A_N)")
    for width in range(7, max_width + 1, 2):
        lower = width - 4
        mean, amplitude = measurements[width]
        old_mean, old_amplitude = measurements[lower]
        log_width = log(width / lower)
        print(f"{lower:2d}->{width:2d}    {log(mean/old_mean)/log_width:.6f}"
              f"    {log(amplitude/old_amplitude)/log_width:.6f}")


CHECKS = {"transfer-amplitudes": check_transfer_amplitudes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-width", type=int, choices=(13, 15), default=13)
    check_transfer_amplitudes(parser.parse_args().max_width)
