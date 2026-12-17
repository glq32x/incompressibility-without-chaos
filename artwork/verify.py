# Copyright 2026 Liqun Gao
# SPDX-License-Identifier: CC-BY-NC-4.0
# https://creativecommons.org/licenses/by-nc/4.0/
"""Numerical cross-checks for the published samples, using only NumPy."""
from pathlib import Path
import math
import numpy as np

DATA = Path(__file__).resolve().parent / 'data'


def series(name):
    return np.loadtxt(DATA / (name + '.csv'), delimiter=',', skiprows=1).T


def unit_rule(n):
    t, w = np.polynomial.legendre.leggauss(n)
    return (1 + t) / 2, w / 2


def direct_residual(T):
    # Discretize both spatial variables and time independently.
    # Double centering implements (F10). The weighted SVD uses (2).
    x, wx = unit_rule(40)
    t, wt = unit_rule(84)
    F = np.cos(2 * np.pi * T * t[:, None, None] *
               (x[:, None] + x[None, :]))
    avg_x = np.einsum('ijk,j->ik', F, wx)
    avg_y = np.einsum('ijk,k->ij', F, wx)
    avg = avg_y @ wx
    B = F - avg_x[:, None, :] - avg_y[:, :, None] + avg[:, None, None]
    weights = wt[:, None, None] * wx[None, :, None] * wx[None, None, :]
    A = (np.sqrt(weights) * B).reshape(len(t), -1)
    s = np.linalg.svd(A, compute_uv=False)
    return np.linalg.norm(s[2:])


def quartic_rk4(grid, A):
    # For u'' = -2 u^3, P_1 = 4 int_0^1 (1-u^4)^(-1/2) du.
    P1 = math.gamma(.25) * math.sqrt(math.pi) / math.gamma(.75)
    h = (grid[1] - grid[0]) * P1 / 16
    x, v = A, 0.
    samples = [1.]
    for _ in grid[1:]:
        for step in range(16):
            a, b = v, -2 * x**3
            c, d = v + h*b/2, -2 * (x + h*a/2)**3
            e, f = v + h*d/2, -2 * (x + h*c/2)**3
            g, k = v + h*f, -2 * (x + h*e)**3
            x += h * (a + 2*c + 2*e + g) / 6
            v += h * (b + 2*d + 2*f + k) / 6
        samples.append(x / A)
    return np.array(samples)


def main():
    windows, residuals = series('rank2')
    for T in (0.5, 1., 2., 4., 8.):
        ref = residuals[np.isclose(windows, T)].item()
        val = direct_residual(T)
        print(f'T = {T:g}    direct rank-2 residual {val:.10f}    difference {abs(val-ref):.2e}')
        np.testing.assert_allclose(val, ref, atol=2e-9, rtol=0)
    beta, tri, rect = series('cost')
    np.testing.assert_allclose(tri, 1.5 * np.maximum(1-beta, 0))
    np.testing.assert_allclose(rect, 2 * tri)
    psi, radial = series('tide')
    np.testing.assert_allclose(radial, 3 * np.cos(np.radians(psi))**2 - 1, atol=1e-12)
    for name, freq in [('cosine_phase', 1.05), ('cosine_snapshots', 4)]:
        t, y, z = series(name)
        np.testing.assert_allclose(y, np.cos(2*np.pi*t), atol=1e-12)
        np.testing.assert_allclose(z, np.cos(2*np.pi*freq*t), atol=1e-12)
    t, u, v = series('quartic')
    for A, curve in [(1., u), (1.1, v)]:
        error = np.max(np.abs(curve - quartic_rk4(t, A)))
        print(f'A = {A:g}    maximum RK4 discrepancy {error:.2e}')
        np.testing.assert_allclose(error, 0, atol=1e-8)
    print('All numerical checks passed.')


if __name__ == '__main__':
    main()
