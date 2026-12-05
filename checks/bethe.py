"""Real counting equations, ordinary residues and two-root algebra."""

from functools import lru_cache

import numpy as np
from scipy.optimize import root


ANGLE = np.pi / 8
ROOT_TOL = 2e-11


def integrated_kernel(k, y):
    return np.arctan(np.tanh(y) / np.tan(k * ANGLE)) / np.pi + 0.5 - k / 8


def kernel(k, y):
    phase = 2 * k * ANGLE
    return np.sin(phase) / (np.pi * (np.cosh(2 * y) - np.cos(phase)))


def counting_residual(n, magnetic, y):
    shifts = y[:, None] - y[None, :]
    labels = np.arange(1, y.size + 1) - (1 / 8 if magnetic else 1 / 4)
    pair_terms = integrated_kernel(1, shifts) - integrated_kernel(2, shifts)
    return n * integrated_kernel(1, y) + pair_terms.sum(axis=1) - labels


def counting_jacobian(n, y):
    shifts = y[:, None] - y[None, :]
    pair_terms = kernel(1, shifts) - kernel(2, shifts)
    return np.diag(n * kernel(1, y) + pair_terms.sum(axis=1)) - pair_terms


@lru_cache(maxsize=None)
def real_roots_and_log_residue(n, magnetic):
    """Return the ordered roots and log of the absolute ordinary residue."""
    m = n - int(magnetic)
    quantiles = np.arange(1, m + 1, dtype=float) - (0 if magnetic else 1 / 6)
    initial = (3 / 8) * np.log(quantiles / (n - quantiles))
    result = root(lambda y: counting_residual(n, magnetic, y), initial,
                  jac=lambda y: counting_jacobian(n, y), tol=1e-12)
    y = result.x
    error = np.max(np.abs(counting_residual(n, magnetic, y)))
    if not np.isfinite(error) or error > ROOT_TOL or np.any(np.diff(y) <= 0):
        raise AssertionError(f"root order/residual failed at N={n}: {error:g}")
    sign, logdet = np.linalg.slogdet(2 * np.pi * counting_jacobian(n, y))
    if sign != 1 or not np.isfinite(logdet):
        raise AssertionError(f"real Gaudin determinant failed at N={n}")
    left, right = np.tril_indices(m, -1)
    differences = y[left] - y[right]

    def log_factor(k, arguments):
        return np.log(4 * (np.sinh(arguments) ** 2 + np.sin(k * ANGLE) ** 2))

    pair_sum = np.sum(log_factor(0, differences) + log_factor(2, differences)
                      - log_factor(1, differences))
    return y, pair_sum - n * log_factor(1, y).sum() - logdet


def magnetic_tq(n, y, u):
    """Three-term row eigenvalue. Call away from removable 0/0 quotients."""
    l = ANGLE

    def q(v):
        return np.prod(np.sin(v - 1j * y - l))

    first = (np.sin(3*l-u) * np.sin(2*l-u))**n * q(u+2*l) / q(u)
    third = (np.sin(u-l) * np.sin(u))**n * q(u-3*l) / q(u-l)
    middle = (np.sin(3*l-u) * np.sin(u))**n * q(u-2*l)*q(u+l) / (q(u)*q(u-l))
    denominator = (np.sin(u+2*l) * np.sin(u+3*l))**n
    return ((-1)**(n-1) * (first + third) + middle) / denominator


def predicted_germ_ratio(n, y):
    """Return the symmetric-to-antisymmetric ratio at the two physical tags."""
    l = ANGLE

    def q(h):
        return np.prod(np.cos(h*l - 1j*y))

    def g(h):
        return (2*np.cos((h+1)*l))**n * q(h+1) / (q(h)*q(h+2))

    def four_shifts(h):
        return (g(h) - g(h+2) + g(h+4) - g(h+6)) / 2

    u = -3*l
    kplus = np.sin(u-3*l) * np.cos(u/2-l) / np.cos(u/2)
    kminus = np.sin(u-3*l) * np.sin(u/2-l) / np.sin(u/2)
    at_zero, at_tag = four_shifts(0), four_shifts(-3)
    return (kplus / kminus) * (at_zero + at_tag) / (at_zero - at_tag)


def check_jacobians():
    """Differentiate every equation independently by imaginary perturbation."""
    for n in (3, 4, 9, 16, 33, 64):
        for magnetic in (False, True):
            y, _ = real_roots_and_log_residue(n, magnetic)
            if magnetic:
                np.testing.assert_allclose(y, -y[::-1], atol=2e-11, rtol=0)
            step = 1e-20
            columns = []
            for j in range(len(y)):
                varied = y.astype(complex)
                varied[j] += 1j * step
                columns.append(counting_residual(n, magnetic, varied).imag / step)
            np.testing.assert_allclose(counting_jacobian(n, y),
                                       np.column_stack(columns),
                                       atol=2e-12, rtol=2e-11)
    print("12 root systems at N=3,4,9,16,33,64: ordered roots, positive determinants,")
    print("magnetic reflection and all complex-step Jacobian columns agree.")


def check_remote_pair():
    """Reproduce the exact regularity certificate in the prime field F_41."""
    prime = 41
    q, level = 3, 6
    qi, q2i = pow(q, -1, prime), pow(q*q, -1, prime)
    total = ((q*q + q)*level**2 - 1 + q**3) * pow((level-1)*(level+q), -1, prime) % prime
    product = -(q*(level**2-1)*total + 1-q*q*level**2) * pow(q*q-level**2, -1, prime) % prime
    # Solve the monic quadratic by exhaustion; no root choices enter the test.
    roots = [z for z in range(prime) if (z*z - total*z + product) % prime == 0]
    if (total, product, roots) != (12, 18, [16, 37]):
        raise AssertionError("unexpected two-root fibre in F_41")
    z1, z2 = roots
    orbit = {pow(q, j, prime) for j in range(8)}
    if z1 in orbit or z2 in orbit or z1 * pow(z2, -1, prime) % prime in orbit:
        raise AssertionError("a remote root or pair ratio lies on the excluded orbit")

    def equation(x, y):
        first = (x-qi)*(x-q*q*y)*(x-qi*y)
        second = (x-q)*(x-q2i*y)*(x-q*y)
        return (first - level*second) % prime

    if equation(z1, z2) or equation(z2, z1):
        raise AssertionError("candidate roots fail a remote equation")
    # The centred four-point derivative is exact on degree ≤4 polynomials;
    # 12 is a unit in F_41. It checks the Jacobian without hand-coded derivatives.
    def derivative(f, point):
        value = f(point-2) - 8*f(point-1) + 8*f(point+1) - f(point+2)
        return value * pow(12, -1, prime) % prime

    a = derivative(lambda x: equation(x, z2), z1)
    b = derivative(lambda y: equation(z1, y), z2)
    c = derivative(lambda x: equation(z2, x), z1)
    d = derivative(lambda y: equation(y, z1), z2)
    determinant = (a*d - b*c) % prime
    if (a, b, c, d, determinant) != (4, 13, 33, 25, 40):
        raise AssertionError("remote Jacobian certificate failed")
    print("F_41: roots=(16,37), Jacobian=[[4,13],[33,25]], determinant=40.")


def twisted_neutral_roots(width, delta, initial):
    """Solve T(y_i)=i-1/2+delta at one twist, checking the physical root order."""
    def residual(y):
        return counting_residual(width, False, y) - (delta - 1 / 4)

    result = root(residual, initial, jac=lambda y: counting_jacobian(width, y), tol=1e-12)
    y = result.x
    if not np.all(np.isfinite(y)) or np.max(np.abs(residual(y))) > 3e-12 or np.any(np.diff(y) <= 0):
        raise AssertionError(f"ordered neutral solution failed at N={width}, delta={delta}")
    return y


@lru_cache(maxsize=None)
def twist_profile(width):
    """Neutral solutions on a finite logarithmic mesh approaching delta=3/8."""
    gap = np.exp2(-np.arange(3, 21, dtype=float))
    start, _ = real_roots_and_log_residue(width, False)
    magnetic, _ = real_roots_and_log_residue(width, True)
    initial = start.copy()
    rows = []
    for epsilon in gap:
        y = twisted_neutral_roots(width, 3 / 8 - epsilon, initial)
        rows.append(y)
        initial = y.copy()
        # Predict the next outer root from exp(-2Y) proportional to the gap.
        # Each corrected solution must independently pass the residual test.
        initial[-1] += np.log(2) / 2
    a = np.sin(2 * ANGLE)
    coefficient = width * a - (1-a) * np.exp(2*magnetic).sum()
    if coefficient <= 0:
        raise AssertionError("nonpositive tangent coefficient")
    return gap, np.vstack(rows), magnetic, np.pi / coefficient


def check_twist_escape():
    def tail(k, z):
        # Integral of p_k from v to infinity in the variable z=exp(-2v).
        # This expression avoids subtracting two nearly equal arctangents.
        angle = 2 * k * ANGLE
        return np.arctan2(z * np.sin(angle), 1 - z * np.cos(angle)) / np.pi

    for width in (5, 7, 9):
        gap, rows, magnetic, tangent = twist_profile(width)
        last = rows[:, -1]
        if np.any(np.diff(last) <= 0):
            raise AssertionError("the sampled last root failed to increase")
        z = np.exp(-2*last)
        relative = np.exp(-2*(last[:, None] - rows[:, :-1]))
        integrated = width*tail(1, z) + np.sum(tail(1, relative) - tail(2, relative), axis=1)
        np.testing.assert_allclose(integrated, gap, atol=7e-14, rtol=2e-9)

        # Independently differentiate a central mesh point in the additive twist.
        delta = 5 / 16
        center = rows[1]
        step = 2.0**(-16)
        forward = twisted_neutral_roots(width, delta+step, center)
        backward = twisted_neutral_roots(width, delta-step, center)
        finite_difference = (forward-backward) / (2*step)
        implicit = np.linalg.solve(counting_jacobian(width, center), np.ones(width))
        np.testing.assert_allclose(finite_difference, implicit, atol=2e-8, rtol=2e-6)

        # These two tolerances test the stated last finite mesh point only.
        np.testing.assert_allclose(rows[-1, :-1], magnetic, atol=6e-7, rtol=0)
        np.testing.assert_allclose(z[-1]/gap[-1], tangent, atol=0, rtol=6e-6)
        print(f"N={width}: 18 twists; at gap 2^-20, Y={last[-1]:.5f}, "
              f"finite-root error={max(abs(rows[-1, :-1]-magnetic)):.2e}")


CHECKS = {"bethe-jacobian": check_jacobians, "remote-pair": check_remote_pair,
          "twist-escape": check_twist_escape}
