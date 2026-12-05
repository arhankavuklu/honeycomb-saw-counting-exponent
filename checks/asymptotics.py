"""Continuum identities, finite root quantiles, and residue bookkeeping.

The integrations here start with the real-space density. No extrapolation is
used to decide whether a check passes. The width-dependent quantities used in
the paper figures are also available as ordinary Python functions.
"""

from functools import lru_cache

import numpy as np
from scipy.integrate import quad

from .bethe import ANGLE, counting_jacobian, kernel, real_roots_and_log_residue


TAIL_RATE = 8 / 3
DENSITY_CUTOFF = 30.0
WIDTHS = (7, 15, 31, 63, 127)
QUAD_TOL = 2e-12


def density(y):
    """Closed-form root density with its removable singularity cancelled."""
    u = np.cosh(TAIL_RATE * y)
    return u / (ANGLE * np.sin(np.pi / 3) * (4 * u**2 - 1))


def distribution(y):
    """Integral of density, after the substitution s=sinh(8y/3)."""
    return 0.5 + np.arctan(2 * np.sinh(TAIL_RATE * y) / np.sqrt(3)) / np.pi


def central_integral(integrand, points=()):
    """Integrate on a fixed symmetric interval; split at known singularities."""
    return quad(integrand, -DENSITY_CUTOFF, DENSITY_CUTOFF,
                points=points, epsabs=QUAD_TOL, epsrel=QUAD_TOL, limit=240)[0]


def quantile_errors(width):
    magnetic, _ = real_roots_and_log_residue(width, True)
    return width * distribution(magnetic) - np.arange(1, width)


def log_cosine(shift, y):
    """Real log magnitude of 2 cos(shift - i*y)."""
    return np.log(2.0) + 0.5 * np.log(np.cos(shift)**2 + np.sinh(y)**2)


@lru_cache(maxsize=None)
def continuum_log_product(h):
    return central_integral(lambda y: density(y) * log_cosine(h * ANGLE, y))


def normalized_log_products(width):
    roots, _ = real_roots_and_log_residue(width, True)
    return np.array([log_cosine(h * ANGLE, roots).sum() - width * continuum_log_product(h)
                     for h in range(4)])


def log_site(k, y):
    return np.log(4 * (np.sinh(y)**2 + np.sin(k * ANGLE)**2))


def log_pair(y):
    return log_site(0, y) + log_site(2, y) - log_site(1, y)


def root_potential(width, y):
    """Phi before deletion, after deletion, or after the remaining roots move."""
    i, j = np.tril_indices(y.size, -1)
    pairs = log_pair(y[i] - y[j]).sum()
    site_and_density = width * log_site(1, y).sum() + np.log(width * density(y)).sum()
    return pairs - site_and_density


def symmetric_logdet(width, roots):
    """Quantile Gaudin determinant in symmetric coordinates."""
    a = np.sqrt(width * density(roots))
    sym = counting_jacobian(width, roots) / np.outer(a, a)
    factors = np.linalg.cholesky(sym)
    return 2 * np.log(np.diag(factors)).sum()


@lru_cache(maxsize=None)
def residue_parts(width):
    """Decompose log d_N into two changes of potential, a determinant, and log(2π)."""
    vacuum, _ = real_roots_and_log_residue(width, False)
    magnetic, _ = real_roots_and_log_residue(width, True)
    deleted = root_potential(width, vacuum[:-1])
    deletion = deleted - root_potential(width, vacuum)
    motion = root_potential(width, magnetic) - deleted
    det_ratio = symmetric_logdet(width, vacuum) - symmetric_logdet(width, magnetic)
    return np.array([deletion, motion, det_ratio, np.log(2 * np.pi)])


def check_density():
    modes = (0.0, 0.25, 1.0, 2.0, 4.0, 7.0, 11.0, 16.0)
    for mode in modes:
        numerical = central_integral(lambda y: density(y) * np.cos(mode * y))
        np.testing.assert_allclose(numerical, 1 / (2 * np.cosh(ANGLE * mode) - 1),
                                   atol=3e-12, rtol=0)
    for y in (-3.0, -1.1, -0.4, 0.0, 0.4, 1.1, 3.0):
        integral = quad(density, -DENSITY_CUTOFF, y, epsabs=QUAD_TOL)[0]
        np.testing.assert_allclose(integral, distribution(y), atol=3e-12, rtol=0)
        scattered = central_integral(
            lambda t: density(t) * (kernel(1, y-t) - kernel(2, y-t)))
        np.testing.assert_allclose(kernel(1, y) + scattered, density(y), atol=3e-12, rtol=0)
    print("8 Fourier modes, 7 CDF values and 7 real-space convolution values agree (abs tol 3e-12).")


def check_quantiles():
    peak = 0.0
    for width in WIDTHS:
        offsets = quantile_errors(width)
        # Reflection predicts an antisymmetric signed error at the paired labels.
        np.testing.assert_allclose(offsets, -offsets[::-1], atol=4e-11, rtol=0)
        this_peak = np.max(np.abs(offsets))
        if this_peak >= 0.21:
            raise AssertionError(f"quantile displacement {this_peak:g} at N={width}")
        peak = max(peak, this_peak)
    print(f"N=7,15,31,63,127: largest |N F(y_j)-j| = {peak:.6f} (bound 0.21).")


def check_products():
    for h in (0, 1, 2):
        actual = continuum_log_product(h + 1) + continuum_log_product(h - 1) - continuum_log_product(h)
        np.testing.assert_allclose(actual, np.log(2 * np.cos(h * ANGLE)), atol=3e-12, rtol=0)
    for width in WIDTHS:
        y, _ = real_roots_and_log_residue(width, True)
        # This independently pairs the roots instead of summing absolute logarithms.
        positive = y[y > 0]
        for h, normalized in enumerate(normalized_log_products(width)):
            pair_sum = np.log(4 * (np.cosh(positive)**2 - np.sin(h * ANGLE)**2)).sum()
            expected = pair_sum - width * continuum_log_product(h)
            np.testing.assert_allclose(normalized, expected, atol=8e-11, rtol=0)
    print("3 harmonic identities and 20 finite cosine products agree (abs tol 3e-12 and 8e-11).")


def check_force():
    # The singularity at t=y is logarithmic. QUADPACK treats it as an endpoint
    # of two integrals. This checks the integrated force without a PV derivative.
    for y in (-2.0, -1.0, -0.25, 0.0, 0.25, 1.0, 2.0):
        force = central_integral(lambda t: density(t) * log_pair(y-t), points=(y,))
        np.testing.assert_allclose(force, log_site(1, y), atol=2e-11, rtol=0)
    print("The convolution g*rho=L_1 holds at 7 offsets by singular quadrature (abs tol 2e-11).")


def check_parts():
    for width in WIDTHS:
        _, m = real_roots_and_log_residue(width, True)
        _, v = real_roots_and_log_residue(width, False)
        np.testing.assert_allclose(residue_parts(width).sum(), m-v, atol=8e-10, rtol=0)
    print("Deletion + motion + determinant + log(2*pi) reconstruct log d_N at 5 widths (abs tol 8e-10).")


def check_trace():
    for width in (7, 15, 31, 63):
        for magnetic in (True, False):
            y, _ = real_roots_and_log_residue(width, magnetic)
            a = width * density(y)
            differences = y[:, None] - y[None, :]
            scattering = kernel(1, differences) - kernel(2, differences)
            diagonal = (width * kernel(1, y) + scattering.sum(axis=1)) / a
            b = scattering / np.outer(diagonal, a)
            q = np.max(np.abs(b).sum(axis=1))
            if q >= 1:
                raise AssertionError("trace-log expansion is not contractive")
            total = np.log(diagonal).sum()
            power = np.eye(len(y))
            for k in range(1, 256):
                power = power @ b
                total -= np.trace(power) / k
                remainder_bound = len(y) * q**(k+1) / ((k+1) * (1-q))
                if remainder_bound < 1e-11:
                    break
            else:
                raise AssertionError("trace series did not reach the tail tolerance")
            np.testing.assert_allclose(total, symmetric_logdet(width, y), atol=3e-11, rtol=0)
    print("8 quantile determinants agree by trace series and Cholesky (abs tol 3e-11; series tails <1e-11).")


@lru_cache(maxsize=None)
def renewal_profile(width):
    """Tilted bridge and first-return masses from repeated rows at fixed width."""
    from .spin import cylinder

    case = cylinder(width)
    rho = float(case.rho.real)
    seed = case.minus.seed
    free = seed.astype(complex)
    killed = free.copy()
    bridge, first = [1.0], [0.0]
    for _ in range(16 * width):
        free = (case.row @ free) / rho
        killed = (case.row @ killed) / rho
        bridge.append((seed @ free) / width)
        first.append((seed @ killed) / width)
        # Paths crossing this cut once cease contributing to later first returns.
        killed[seed != 0] = 0
    plateau = (seed @ case.projection(seed)) / width
    for value in (bridge, first, plateau):
        np.testing.assert_allclose(np.imag(value), 0, atol=8e-12, rtol=0)
    return np.real(bridge), np.real(first), float(plateau.real), rho


def enumerated_returns(width, height, rho):
    from .walks import ACTIVITY, ROOT, slab_coefficients
    from math import fsum

    coefficients = slab_coefficients(width, height, 0, ROOT)
    return np.array([fsum(m * ACTIVITY**length for (length, _), m in hist.items())
                     for hist in coefficients]) / rho**height


def check_plateau():
    for width in (3, 5, 7):
        bridge, first, plateau, rho = renewal_profile(width)
        if np.min(first) < -1e-12 or np.min(bridge) <= 0:
            raise AssertionError("negative renewal weight")
        assembled = np.convolve(first, bridge)[:len(bridge)]
        np.testing.assert_allclose(assembled[1:], bridge[1:], atol=6e-12, rtol=0)
        np.testing.assert_allclose(first.sum(), 1, atol=6e-12, rtol=0)
        truncated_mean = np.dot(np.arange(len(first)), first)
        np.testing.assert_allclose(truncated_mean * plateau, 1, atol=6e-12, rtol=0)
        np.testing.assert_allclose(bridge[-1], plateau, atol=6e-12, rtol=0)
        for h in range(1, 4 if width == 3 else 3):
            np.testing.assert_allclose(enumerated_returns(width, h, rho), [bridge[h], first[h]],
                                       atol=6e-12, rtol=0)
        print(f"N={width}: return mass={first.sum():.8f}  truncated mean={truncated_mean:.8f}"
              f"  Perron plateau={plateau:.8f}")


CHECKS = {
    "density-transform": check_density,
    "root-quantiles": check_quantiles,
    "root-products": check_products,
    "residue-force": check_force,
    "residue-decomposition": check_parts,
    "jacobian-traces": check_trace,
    "renewal-plateau": check_plateau,
}
