"""Finite-time ball enclosures for the infinite lattice at half filling."""

import json
import math
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

ctx.prec = 384
scale = 10**12


def gap(T, N):
    size = 2 * N + 1
    # Row j of V is the jth power of the generator at the origin,
    # multiplied by T^j / j!.
    V = acb_mat(N + 1, size)
    V[0, N] = 1
    for j in range(1, N + 1):
        for r in range(-j, j + 1):
            i = r + N
            left = V[j - 1, i - 1] if i else acb(0)
            right = V[j - 1, i + 1] if i + 1 < size else acb(0)
            V[j, i] = (acb(0, 1) * (left + right) - 2 * (r == 0) * V[j - 1, i]) * T / j
    # H = minus adjacency, hence the occupied projector has sine kernel.
    p = [arb(1) / 2] + [
        (arb(1) if j % 4 == 1 else arb(-1)) / (j * arb.pi()) if j % 2 else arb(0)
        for j in range(1, size)
    ]
    P = acb_mat([[p[abs(x - y)] for y in range(size)] for x in range(size)])
    gram = V * P * V.conjugate().transpose()
    W = acb_mat([[4 * T / (i + j + 1) for j in range(N + 1)] for i in range(N + 1)])
    X = gram * W
    for j in range(N + 1):
        X[j, j] -= 1
    value = (-X).det()
    delta = 2 * T.sqrt() * (4 * T) ** (N + 1) / math.factorial(N + 1)
    if not delta < arb(1) / 4 or not value.imag.contains(0):
        raise ArithmeticError
    return value.real + arb(0, delta * (4 * T.sqrt() + delta))


def values():
    return {str(t): gap(arb(t), n) for t, n in [(1, 40), (2, 56), (4, 84)]}


def accept(data, calc):
    if type(data) is not dict or data.keys() != calc.keys():
        return False
    for t, x in calc.items():
        v = data[t]
        if type(v) is not list or len(v) != 2 or any(type(n) is not int for n in v):
            return False
        lo, hi = v
        if not (lo + 1 == hi and lo < x * scale < hi):
            return False
    return True


if __name__ == "__main__":
    cert = json.loads(Path(__file__).with_name("bounds.json").read_text())
    calc = values()
    if not accept(cert, calc):
        raise ArithmeticError
    for t, pair in cert.items():
        print("T", t, pair, "in 10^-12")
        for move in [-1, 1]:
            if accept({**cert, t: [n + move for n in pair]}, calc):
                raise ArithmeticError
        if accept({**cert, t: [pair[0] - 1, pair[1]]}, calc):
            raise ArithmeticError
    print("Rejected nine altered certificates")
