"""Floating-point ground state of Q'' + (d-1)/r Q' - Q + Q^(1+4/d) = 0.

Used by the figures only. No statement of the paper depends on it.
Variables: x = ln r, b = -r Q'/Q, U = ln(Q^(4/d)).
"""
import numpy as np
from scipy.integrate import solve_ivp


def shoot(d, U0, x1):
    e = 4.0 / d

    def f(x, y):
        b, U = y
        r2 = np.exp(2 * x)
        return [-(d - 2) * b + b * b + r2 * (np.exp(U) - 1), -e * b]

    lo = lambda x, y: y[0] + 1e-9           # Q' > 0: the value U0 is too small
    hi = lambda x, y: y[0] - (d + 2 * np.exp(x) + 5)  # Q reaches zero: too large
    lo.terminal = hi.terminal = True
    x0 = np.log(1e-3 / np.exp(U0 / 2))
    b0 = (np.exp(U0) - 1) * np.exp(2 * x0) / d
    return solve_ivp(f, (x0, x1), [b0, U0], method="LSODA", rtol=1e-12,
                     atol=1e-13, events=[lo, hi], dense_output=True)


def ground(d, rmax=60.0):
    """Return x-grid, b, u of the ground state, with the far tail b ~ r + (d-1)/2."""
    lo, hi = 1e-6, 60.0
    x1 = np.log(rmax)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid in (lo, hi):
            break
        s = shoot(d, mid, x1)
        if len(s.t_events[1]):
            hi = mid
        else:
            lo = mid
    s1, s2 = shoot(d, lo, x1), shoot(d, hi, x1)
    xe = min(s1.t[-1], s2.t[-1])
    x = np.linspace(max(s1.t[0], s2.t[0]), xe, 20001)
    y1, y2 = s1.sol(x), s2.sol(x)
    ok = np.abs(y1[0] - y2[0]) < 1e-5 * (1 + np.abs(y1[0]))
    n = len(x) if ok.all() else int(np.argmin(ok))
    return x[:n], y1[0][:n], np.exp(y1[1][:n])


def mu_l2(d, ell=2):
    """Lowest eigenvalue of -g'' + [((d-2)/2)^2 + l(l+d-2) + r^2 V1] g in x = ln r."""
    from scipy.linalg import eigh_tridiagonal
    x, b, u = ground(d)
    W = -(2.0 / d) * (4.0 / d + 1) * u * b * np.exp(2 * x)
    X = np.linspace(-14.0, 6.0, 40001)
    h = X[1] - X[0]
    w = np.interp(X, x, W, left=0.0, right=0.0)
    C = ((d - 2) / 2.0) ** 2 + ell * (ell + d - 2)
    return eigh_tridiagonal(2 / h**2 + C + w, -np.ones(len(X) - 1) / h**2,
                            select="i", select_range=(0, 0), eigvals_only=True)[0]


def s_star(d):
    x, b, u = ground(d)
    a = b / d
    i = int(np.argmax(a >= 0.5))
    t = (0.5 - a[i - 1]) / (a[i] - a[i - 1])
    return float(np.exp(2 * (x[i - 1] + t * (x[i] - x[i - 1]))) / d)
