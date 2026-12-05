"""A positive one-strand transfer assembled by sweeping the physical hexagon row.

The cut is encoded by cyclic vacant, opening and closing digits (0,1,2).
There is one excess opening, the through strand. Cutting after it leaves
a nonnegative balanced Motzkin word with unlabelled vacancies.
"""
from functools import lru_cache

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import LinearOperator, eigs

from .walks import ACTIVITY


def motzkin_codes(length):
    """All length-n balanced words (little-endian ternary encoding)."""
    codes = []

    def visit(i, height, code):
        if i == length:
            codes.append(code)
            return
        place = 3**i
        if height < length-i:
            visit(i+1, height, code)
        if height + 1 <= length-i-1:
            visit(i+1, height+1, code+place)
        if height:
            visit(i+1, height-1, code+2*place)

    visit(0, 0, 0)
    return np.sort(np.array(codes, dtype=np.int32))


def rotations(codes, n):
    current = codes
    for _ in range(n):
        yield current
        current = current//3 + (current%3)*3**(n-1)


def mirror(codes, length):
    result = np.zeros_like(codes)
    moving = codes.copy()
    for _ in range(length):
        digit = moving%3
        result = result*3 + np.where(digit == 0, 0, 3-digit)
        moving //= 3
    return np.searchsorted(codes, result)


def partner_correction(codes, n, opens):
    """Repair the orientation of a cup when two openings or two closings are joined."""
    direction = 1 if opens else -1
    positions = range(2, n) if opens else range(n-1, 1, -1)
    balance = np.ones(len(codes), dtype=int)
    correction = np.zeros_like(codes)
    for j in positions:
        digit = (codes//3**j)%3
        balance += direction * ((digit == 1).astype(int) - (digit == 2))
        hit = (balance == 0) & (correction == 0)
        correction[hit] = -direction * 3**j
    if np.any(correction == 0):
        raise AssertionError("cup partner missing")
    return correction


def sweep_gate(n):
    """Sweep two adjacent dangling legs and rotate to the next pair of legs."""
    rooted = 1 + 3*motzkin_codes(n-1)
    words = np.sort(np.concatenate(list(rotations(rooted, n))))
    lookup = np.full(3**n, -1, dtype=np.int32)
    lookup[words] = np.arange(len(words), dtype=np.int32)
    # Joining an adjacent () closes a component. Both upper-vertex
    # outcomes then have zero weight. Every other input has two outcomes.
    first = (words % 3).astype(np.int8)
    second = ((words // 3) % 3).astype(np.int8)
    allowed = ~((first == 1) & (second == 2))
    offsets = np.empty(len(words) + 1, dtype=np.int32)
    offsets[0] = 0
    np.cumsum(allowed, dtype=np.int32, out=offsets[1:])
    offsets *= 2
    active = words[allowed]
    first, second = first[allowed], second[allowed]
    empty = (first == 0) & (second == 0)
    joined = (first != 0) & (second != 0)

    # At the lower trivalent vertex, one input occupies the central bond.
    # Zero inputs leave it vacant, and two join there. The upper vertex
    # has the same degree rule. Each visited vertex has weight x.
    lower_routing = active.copy()
    lower_routing[joined] -= first[joined] + 3 * second[joined]
    for digit in (1, 2):
        same = (first == digit) & (second == digit)
        lower_routing[same] += partner_correction(active[same], n, opens=(digit == 1))
    alternatives = active + 2 * (first - second)  # move a single occupied leg
    # An outgoing cup uses opening/closing digits 1 and 2: code increment 7.
    both_or_empty = joined | empty
    alternatives[both_or_empty] = lower_routing[both_or_empty] + 7

    # Two entries per active column; construct its sparse format directly.
    indices = np.empty((len(active), 2), dtype=np.int32)
    for column, dest in enumerate((lower_routing, alternatives)):
        rotated = dest // 3 + (dest % 3) * 3**(n-1)
        indices[:, column] = lookup[rotated]
    if np.any(indices < 0):
        raise AssertionError("a sweep transition left the one-strand sector")
    weights = np.full((len(active), 2), ACTIVITY**2)
    weights[empty, 0], weights[empty, 1] = 1, ACTIVITY
    weights[joined, 0] = ACTIVITY
    gate = csc_matrix((weights.ravel(), indices.ravel(), offsets),
                      shape=(len(words), len(words)))
    return gate, lookup


def port_row(width):
    """Reflection-even row in coordinates rooted at the unique incoming defect."""
    shapes = motzkin_codes(width-1)
    reflected = mirror(shapes, width-1)
    rooted = 1+3*shapes
    gate, lookup = sweep_gate(width+1)
    ports = np.stack([lookup[3*word] for word in rotations(rooted, width)])
    if np.any(ports < 0):
        raise AssertionError("vacant seam states missing")
    transposed = gate.T
    gate = gate.tocsr()

    def apply(v, transpose=False):
        # Exactly one of the two row bonds incident to the incoming
        # defect is vacant. Reflection exchanges the two options. Sum the
        # vacant-left option and its mirror in the reflection-even sector.
        v = np.ravel(v)
        work = np.zeros(gate.shape[0], dtype=v.dtype)
        symmetric = v + v[reflected]
        if transpose:
            work[ports] = symmetric
        else:
            work[ports[0]] = symmetric
        local = transposed if transpose else gate
        for _ in range(width):
            work = local @ work
        output = work[ports[0]] if transpose else work[ports].sum(axis=0)
        return (output + output[reflected]) / 2
    return LinearOperator((len(shapes), len(shapes)), dtype=np.float64,
                          matvec=apply, rmatvec=lambda v: apply(v, True))


@lru_cache
def geometric_projection(width):
    """Return the Perron rate and independently projected tilted mean height."""
    row = port_row(width)
    seed = np.zeros(row.shape[0])
    seed[0] = 1  # the rooted singleton with all other sites vacant
    # The first row has two directions along its cycle, and an exit after
    # each of the first N pairs of visited vertices in either direction.
    one_row_mass = 2 * sum(ACTIVITY**(2*j) for j in range(1, width+1))
    np.testing.assert_allclose((row @ seed)[0], one_row_mass, atol=2e-13, rtol=0)

    def perron(matrix):
        if matrix.shape[0] <= 2:
            values, vectors = np.linalg.eig(matrix @ np.eye(matrix.shape[0]))
            j = np.argmax(values.real)
            value, vector = values[j], vectors[:, j]
        else:
            values, vectors = eigs(matrix, k=1, which="LR", v0=seed, ncv=min(len(seed), 12), tol=1e-12)
            value, vector = values[0], vectors[:, 0]
        np.testing.assert_allclose(value.imag, 0, atol=2e-12)
        vector = np.real_if_close(vector)
        if np.linalg.norm(matrix @ vector - value.real*vector) > 5e-11:
            raise AssertionError("geometric Perron residual too large")
        return value.real, vector

    rho, right = perron(row)
    dual_rho, left = perron(row.T)
    np.testing.assert_allclose(rho, dual_rho, rtol=0, atol=2e-11)
    # Starting at a single port and summing terminal ports gives the
    # renewal plateau e^T P e = 1/m_N in these rotation-reduced coordinates.
    mean = np.dot(left, right) / (left[0]*right[0])
    return float(rho), float(mean)
