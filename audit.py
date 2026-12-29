"""Numerical checks using matrix exponentials on boxes."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import roots_legendre


def box(T, R):
    pos = np.arange(-R, R + 1)
    u = np.diag(np.ones(2 * R), 1)
    A = 1j * (u + u.T)
    A[R, R] = -2
    P = np.sinc((pos[:, None] - pos) * 0.5) / 2
    U = expm(A * T)
    M = U.conj().T @ U
    value = np.linalg.det(np.eye(len(P)) + (M - np.eye(len(P))) @ P)
    if abs(value.imag) > 1e-12:
        raise ArithmeticError
    # Reversing the hopping sign exchanges the Fermi bands.
    other = np.linalg.det(np.eye(len(P)) + (M - np.eye(len(P))) @ (np.eye(len(P)) - P))
    if abs(value - other) > 1e-12:
        raise ArithmeticError
    return value.real


def step_test(T, k):
    # Uniformly thinned band of unit width. Compare time and frequency kernels.
    p, w = roots_legendre(k)

    def det(length, width):
        t = p * length / 2
        v = np.sqrt(w * length / 2)
        K = width / (2 * np.pi) * np.sinc((t[:, None] - t) * width / (2 * np.pi))
        return np.linalg.det(np.eye(k) - 0.8 * v[:, None] * K * v)

    if abs(det(T, 1) - det(2, T / 2)) > 2e-13:
        raise ArithmeticError


if __name__ == "__main__":
    cert = json.loads(Path(__file__).with_name("bounds.json").read_text())
    for t, pair in cert.items():
        for r in [32, 48]:
            x = box(int(t), r)
            if not pair[0] < x * 10**12 < pair[1]:
                raise ArithmeticError
        print("box radii 32 and 48 passed at T", t)
    for T in [2, 7, 25, 63]:
        step_test(T, 64)
    leading = quad(
        lambda a: 4 * np.cos(a) * np.log(np.tan(a / 2)) / np.pi, 0, np.pi / 2
    )[0]
    if abs(leading + 2) > 1e-10:
        raise ArithmeticError
    print("four step-kernel normalizations and bulk integral passed")


def asymptotic_check():
    # Check the retained powers in the combination with the exact Barnes term.
    # The auxiliary expression omits other O(L) terms of the physical problem.
    import mpmath as mp

    mp.mp.dps = 65
    d = mp.log(4)
    b = mp.mpf("1.5") - mp.log(2 / mp.pi)
    c = mp.log(2 * mp.pi)
    for k, tol in [(4, "0.02"), (8, "0.00002"), (12, "0.000000006")]:
        L = mp.mpf(10) ** k
        ell = mp.log(L)
        a = L - ell + d
        r = 2 * a / mp.pi
        half_step = r * r * L + 2 * mp.log(abs(mp.barnesg(1 + 1j * r)))
        B = (
            L**3 / 3
            - L**2 * ell
            + (mp.mpf("1.5") + c) * L**2
            + L * ell**2
            - (2 + 2 * c) * L * ell
        )
        residual = (a**3 / 3 - a * a * (L - ell) + half_step * mp.pi**2 / 4 - B) / L
        if abs(residual - (d * d + 2 * d * b - d)) > mp.mpf(tol):
            raise ArithmeticError
    print("three 65-digit Barnes combination tests passed")


if __name__ == "__main__":
    asymptotic_check()
