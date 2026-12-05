"""One-tag roots, real shifts and the two-tag local mass at 13 rim sites."""

import numpy as np

from .bethe import ANGLE, real_roots_and_log_residue


FIGURE_WIDTH = 13


def tag_roots():
    """Ordered magnetic rapidities of the cylinder in the figure."""
    return real_roots_and_log_residue(FIGURE_WIDTH, True)[0]


def real_shifts():
    """The seven arguments Q(h l), -3 <= h <= 3, used to compute F_-."""
    return np.arange(-3, 4) * ANGLE


def tag_polynomial(z, roots):
    """Evaluate the one-tag shape Q(z)=prod cos(z-i*y_j) for scalar or array z."""
    z = np.asarray(z)
    value = np.ones_like(z, dtype=np.complex128)
    for root in roots:
        value *= np.cos(z - 1j*root)
    return value


def fused_source_weights(roots):
    """Obtain the two initial weights divided by the summed amplitude from G_±."""
    l = ANGLE
    n = FIGURE_WIDTH
    # The physical pair of rapidities is (-3l,0). Its first alternating
    # sum F_- uses the seven marked Q values. The g_3 term vanishes since
    # cos(4l)=0. F_0 also uses Q(4l), which is nonzero for this even root list.
    marked = tag_polynomial(real_shifts(), roots)
    q = dict(zip(range(-3, 4), marked, strict=True))
    q[4] = tag_polynomial(4*l, roots)

    def g(h):
        return (2*np.cos((h+1)*l))**n * q[h+1] / (q[h]*q[h+2])

    f_minus = (g(-3) - g(-1) + g(1)) / 2
    # At width 13, symmetry and periodicity give g_4=-g_2 and g_6=-g_0.
    f_zero = g(0) - g(2)

    def k_plus(u):
        return np.sin(u-3*l)*np.cos(u/2-l)/np.cos(u/2)

    critical_weight = 1 / (2*np.cos(l))
    c_zero = 4*critical_weight*np.cos(2*l)/k_plus(2*l)
    tau = np.exp(3j*l)
    c_star = -2j*np.sin(2*l)*tau/(1-1j*tau**2)
    d = 4*np.cos(l)*np.cos(2*l)
    u = -3*l
    k_minus = np.sin(u-3*l)*np.sin(u/2-l)/np.sin(u/2)
    scale = c_zero*c_star * 2**len(roots)*q[0]*q[3] / (2*np.cos(3*l)*d**n)
    g_plus = scale * k_plus(u) * (f_zero + f_minus)
    g_minus = scale * k_minus * (f_zero - f_minus)
    return np.abs([(g_plus + g_minus)/2, (g_plus - g_minus)/2])


def transfer_source_weights():
    """Compute each local spin insertion relative to the rim-wide insertion."""
    from .spin import P, Sector, leading_eigenpair
    from .width_amplitudes import HomogeneousRow

    n = FIGURE_WIDTH
    transfer = HomogeneousRow(n)
    magnetic = Sector(n, -1)
    neutral = Sector(n, 0)
    _, dual = leading_eigenpair(transfer.row(magnetic, 1).H, magnetic.seed)
    _, cap = leading_eigenpair(transfer.row(neutral, 1j), neutral.seed)
    left = dual.conjugate()
    left /= left @ magnetic.seed
    cap /= neutral.seed @ cap
    summed = abs(left @ neutral.insert(cap, magnetic, "F"))
    up = left @ neutral.insert(cap, magnetic, "bare", sites=(0,), input_spin=0)
    down = (left @ neutral.insert(cap, magnetic, "bare", sites=(0,), input_spin=1)) / P
    for weight in (up, down):
        np.testing.assert_allclose(weight.imag, 0, atol=2e-12, rtol=0)
        assert weight.real > 0
    return np.array([up.real, down.real]) / summed


def check_tagged_polynomial():
    roots = tag_roots()
    m = len(roots)
    np.testing.assert_allclose(roots, -roots[::-1], atol=2e-12, rtol=0)
    shifts = real_shifts()
    probes = np.concatenate((shifts, [-1.06+0.32j, 0.38-0.71j, 1.55+0.17j]))
    paired = np.ones_like(probes)
    for y in roots[m//2:]:
        paired *= np.cos(probes)**2 + np.sinh(y)**2
    np.testing.assert_allclose(tag_polynomial(probes, roots), paired, rtol=3e-12, atol=1e-14)

    zeros = np.concatenate((-np.pi/2 + 1j*roots, np.pi/2 + 1j*roots))
    radius = min(np.diff(roots).min(), np.pi) / 4
    circles = zeros[:, None] + radius*np.exp(1j*np.linspace(0, 2*np.pi, 129))
    values = tag_polynomial(circles, roots)
    turns = np.angle(values[:, 1:]/values[:, :-1]).sum(axis=1)/(2*np.pi)
    np.testing.assert_allclose(turns, 1, rtol=0, atol=2e-12)
    np.testing.assert_allclose(tag_polynomial(zeros, roots), 0, rtol=0, atol=2e-13)

    height = 16
    leading = 2**m*np.exp(-m*height)*tag_polynomial(1j*height, roots)
    np.testing.assert_allclose(leading, 1, atol=2e-12, rtol=0)

    from_tags = fused_source_weights(roots)
    direct = transfer_source_weights()
    np.testing.assert_allclose(from_tags, direct, rtol=2e-10, atol=0)
    print("N=13: 24 simple zeros on two columns; paired factors and leading coefficient agree.")
    print(f"Two-tag fusion and spin transfer: up/A={direct[0]:.8f}, down/A={direct[1]:.8f}, "
          f"total/A={direct.sum():.8f}")


CHECKS = {"tagged-polynomial": check_tagged_polynomial}
