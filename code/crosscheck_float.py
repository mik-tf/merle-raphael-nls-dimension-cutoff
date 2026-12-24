"""Second computation of the sign conditions, in floating point.

Not part of the proof. It uses ordinary double precision, other formulas and
another integrator than the certified programs, and delta = 0. For each
dimension it finds the ground state by matching a solution from the origin with
a decaying solution from r = 60, solves L W = F for the conditions of each
sector and prints
  zeros   number of zeros of the regular zero-energy solution (negative directions),
  det     determinant of the matrix of inner products (W_i, F_j),
  neg     number of negative eigenvalues of that matrix.
Only l = 0, 1, 2 are examined, for 3 <= d <= 13. A sector is nonnegative on the constrained space exactly when neg = zeros.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

R, RM, R0 = 60.0, 5.0, 1e-3
OPT = dict(method="DOP853", rtol=1e-12, atol=1e-14)


def rhs(d):
    return lambda r, y: [4 / d * y[1], 1 - np.exp(y[0]) - y[1] ** 2 - (d - 1) / r * y[1]]


def start(d, b):
    return [np.log(b) + 2 / d * (1 - b) / d * R0**2, (1 - b) / d * R0]


def ground(d):
    """y = (log u, p) with u = Q^(4/d), p = Q'/Q."""
    f = rhs(d)
    zero = lambda r, y: y[1] + d + 20          # Q is about to vanish
    turn = lambda r, y: y[1] - 1e-6            # Q starts to increase
    zero.terminal = turn.terminal = True
    lo, hi = 1.5, 60.0
    for _ in range(45):
        b = (lo + hi) / 2
        s = solve_ivp(f, (R0, 30), start(d, b), events=[zero, turn], **OPT)
        lo, hi = (lo, b) if len(s.t_events[0]) else (b, hi)
    s = solve_ivp(f, (R0, RM), start(d, b), **OPT)
    c = s.y[0, -1] - 4 / d * ((R - RM) + (d - 1) / 2 * np.log(R / RM))
    pend = -1 - (d - 1) / (2 * R)

    def gap(z):
        y1 = solve_ivp(f, (R0, RM), start(d, z[0]), **OPT).y[:, -1]
        y2 = solve_ivp(f, (R, RM), [z[1], pend], **OPT).y[:, -1]
        return y1 - y2

    z = fsolve(gap, [b, c], xtol=1e-13)
    assert np.abs(gap(z)).max() < 1e-8
    s1 = solve_ivp(f, (R0, RM), start(d, z[0]), dense_output=True, **OPT).sol
    s2 = solve_ivp(f, (R, RM), [z[1], pend], dense_output=True, **OPT).sol
    return z[0], lambda r: s1(r) if r < RM else s2(r)


def sector(d, g, op, ell, end=R, neumann=False):
    """Return zeros, K for the operator L_op on harmonics of degree ell."""
    N = d + 2 * ell
    k = 2 / d * (4 / d + 1 if op == 1 else 1)

    def weights(r, lu, p):
        Q = np.exp(lu * d / 4)
        if ell == 0:
            a = (d / 2 + r * p) * Q
            if op == 1:
                return [Q, a]
            return [a, (r * r * (1 - np.exp(lu)) + 2 * r * p + d * d / 4) * Q]
        if ell == 1:
            return [Q if op == 1 else p * Q / r]
        return []

    m = len(weights(1.0, *g(1.0)))

    def f(r, y):
        lu, p = g(r)
        F = weights(r, lu, p)
        V = k * np.exp(lu) * r * p
        G, H = y[: m + 1], y[m + 1: 2 * m + 2]
        src = np.array([0.0] + F)
        J = np.outer(G, F).ravel() * r ** (N - 1) if m else []
        return np.concatenate([H, V * G - src - (N - 1) / r * H, J])

    y0 = np.zeros(2 * m + 2 + (m + 1) * m)
    y0[0] = 1
    s = solve_ivp(f, (R0, end), y0, dense_output=False, max_step=0.1,
                  method="DOP853", rtol=1e-10, atol=1e-13)
    G, H = s.y[: m + 1, -1], s.y[m + 1: 2 * m + 2, -1]
    lim = H if neumann else G + end * H / (N - 2)
    phi = np.append(s.y[0], lim[0])
    zeros = int(np.sum(phi[1:] * phi[:-1] < 0))
    I = s.y[2 * m + 2:, -1].reshape(m + 1, m) if m else np.zeros((1, 0))
    K = I[1:] - np.outer(lim[1:] / lim[0], I[0])
    return zeros, K


def main():
    print("  d      u(0)  sector      zeros  neg            det")
    for d in range(3, 14):
        b, g = ground(d)
        full = radial = True
        for op, ell in ((1, 0), (2, 0), (1, 1), (2, 1), (1, 2), (2, 2)):
            z, K = sector(d, g, op, ell)
            K = (K + K.T) / 2
            neg = int(np.sum(np.linalg.eigvalsh(K) < 0)) if K.size else 0
            det = "%14.3g" % np.linalg.det(K) if K.size else "             -"
            print("%3d  %8.4f  L%d, l=%d  %8d  %3d %s" % (d, b, op, ell, z, neg, det))
            full &= neg == z
            radial &= neg == z or ell > 0
        print("%3d  all functions: %s   radial functions: %s"
              % (d, "holds" if full else "fails", "holds" if radial else "fails"))
        if d == 5:
            for end in (10, 14, 20, 40):
                K = sector(d, g, 1, 0, end, True)[1]
                print("  5  L1, l=0 with zero derivative imposed at r = %d: det %.3g"
                      % (end, np.linalg.det(K)))


if __name__ == "__main__":
    main()
