#!/usr/bin/env python3
"""Check that a differential lies in the Neron lattice, by adjunction on a regular model.

Let X be a regular model of a curve over a DVR, with special fibre sum m_i Gamma_i
(all Gamma_i smooth rational curves), W the Weierstrass model and omega a differential
regular on W. The divisor of omega on X is H + V, with H the closure of its divisor on the
generic fibre and V = sum n_i Gamma_i vertical. Adjunction gives, for every component,

    (H + V) . Gamma_i = K_X . Gamma_i = -Gamma_i^2 - 2,

which determines V up to multiples of the fibre; V is normalized by n = 0 on the strict
transform of the special fibre of W, where omega generates the dualizing sheaf of W.
omega is in the Neron lattice H^0(X, omega_X) iff V >= 0. If V - F is not >= 0, omega/pi
is not in it.

Input: multiplicities, the edges of the dual graph (transversal intersections of
multiplicity one), the component that is the strict transform of W's special fibre, and
H . Gamma_i for each differential (the number of zeros of omega, with multiplicity, on
points reducing to Gamma_i; sections through smooth points meet multiplicity-1
components transversally).

Run without arguments for the example of the quadratic twist of X_0(41) by Q(i) at p = 2
(components numbered as in Magma's internal fibre list; see ../tamagawa).
"""
from fractions import Fraction as Fr


def intersection_matrix(mults, edges):
    n = len(mults)
    M = [[0] * n for _ in range(n)]
    for a, b in edges:
        M[a - 1][b - 1] += 1
        M[b - 1][a - 1] += 1
    for i in range(n):
        s = sum(M[i][j] * mults[j] for j in range(n) if j != i)
        assert s % mults[i] == 0
        M[i][i] = -s // mults[i]
    return M


def vertical_part(mults, edges, H, normal_component):
    """n_i (1-based keys) with (H + V).Gamma_i = -Gamma_i^2 - 2 and n[normal_component] = 0."""
    M = intersection_matrix(mults, edges)
    n = len(mults)
    K = [-M[i][i] - 2 for i in range(n)]
    deg = sum(mults[i] * H.get(i + 1, 0) for i in range(n))
    canon = sum(mults[i] * K[i] for i in range(n))
    assert deg == canon, f"deg H = {deg} but K.F = {canon}: wrong H or non-rational components"
    idx = [i for i in range(n) if i != normal_component - 1]
    A = [[Fr(M[r][c]) for c in idx] + [Fr(K[r] - H.get(r + 1, 0))] for r in idx]
    m = len(idx)
    for c in range(m):
        piv = next(r for r in range(c, m) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        for r in range(m):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    sol = {normal_component: Fr(0)}
    for c in range(m):
        sol[idx[c] + 1] = A[c][m] / A[c][c]
    r = normal_component - 1
    assert sum(M[r][j] * sol[j + 1] for j in range(n)) == K[r] - H.get(r + 1, 0)
    return sol


def check(mults, edges, normal_component, differentials):
    ok = True
    for name, H in differentials.items():
        V = vertical_part(mults, edges, H, normal_component)
        vals = [V[i] for i in range(1, len(mults) + 1)]
        integral = all(v.denominator == 1 for v in vals)
        inside = integral and min(vals) >= 0
        ok &= inside
        print(f"{name}: V = {[str(v) for v in vals]}  -> {'in' if inside else 'NOT in'} the Neron lattice;"
              f" omega/pi in it: {min(v - m for v, m in zip(vals, mults)) >= 0}")
    return ok


if __name__ == "__main__":
    # Twist of X_0(41) by Q(i), y^2 = G(x), at p = 2, model over Q(zeta_3) (see ../tamagawa).
    mults = [2, 2, 2, 2, 2, 1, 1, 2, 1, 2, 1, 1, 2, 1, 1, 1, 2]
    edges = [(2, 6), (2, 7), (1, 8), (2, 8), (3, 9), (1, 10), (3, 10), (3, 11), (4, 12), (1, 13),
             (4, 13), (4, 14), (5, 15), (5, 16), (1, 17), (5, 17)]
    # omega = q(x) dx / 2y: H = the points over the roots of q, two per root, on the components
    # met by the points (x, +-y) (PointOnRegularModel): x = 1 -> 14, x = -1 -> 12, x = w -> 11,
    # x = w^2 -> 7.
    diffs = {
        "(x^2 - 1) dx/2y": {14: 2, 12: 2},
        "(x^2 + x + 1) dx/2y": {11: 2, 7: 2},
        "(x - 1)(x - w^2) dx/2y = (x^2 + w x + w^2) dx/2y": {14: 2, 7: 2},
    }
    ok = check(mults, edges, 1, diffs)
    # The coefficient vectors (in 1, x, x^2) of the three polynomials have determinant 3w,
    # a unit at 2, so they span the Weierstrass lattice over Z_2[w].
    print("Neron lattice = Weierstrass lattice" if ok else "the Weierstrass lattice is larger")
