r"""
p-adic L-function of a two-dimensional modular abelian variety A_f at a prime
p || N with U_p = 1, computed without completing the coefficient field.

Write the Hecke eigensymbol of f as phi = psi_a + alpha * psi_b, where alpha
generates the quadratic coefficient field F and psi_a, psi_b take rational
values. Because U_p is defined over Q and acts as 1 on the whole space, psi_a
and psi_b are both U_p-fixed. They are not T_q-eigensymbols, so the Eisenstein
error of the naive lift is killed with the rational 2x2 matrix of T_q acting on
span(psi_a, psi_b) instead of a scalar eigenvalue.

For each embedding sigma of F into Qbar_p,
    L_p(f^sigma, T) = L_a(T) + sigma(alpha) * L_b(T),
so the product over both embeddings is the norm form
    L_a^2 + Tr(alpha) L_a L_b + N(alpha) L_b^2,
which lies in Q_p[[T]] whether p is split or inert in F.
"""

from sage.all import (QQ, ZZ, Qp, matrix, prime_range, identity_matrix)
from sage.modular.pollack_stevens.space import ps_modsym_from_simple_modsym_space
from sage.modular.pollack_stevens.padic_lseries import pAdicLseries


def rational_components(space):
    """Return (phi, psi_a, psi_b, alpha) with phi = psi_a + alpha psi_b."""
    phi = ps_modsym_from_simple_modsym_space(space)
    F = phi.base_ring()
    if F.degree() != 2:
        raise ValueError(f"expected a quadratic coefficient field, got {F}")
    alpha = F.gen()
    MQ = phi.parent().change_ring(QQ)
    coords = [F(v.moment(0)).list() for v in phi.values()]
    psi_a = MQ([c[0] for c in coords])
    psi_b = MQ([c[1] for c in coords])
    return phi, psi_a, psi_b, alpha


def _coordinates(sym, basis):
    """Solve sym = x * basis[0] + y * basis[1] on the Manin generator values."""
    rows = [[b.values()[i].moment(0) for b in basis] for i in range(len(sym.values()))]
    rhs = [sym.values()[i].moment(0) for i in range(len(sym.values()))]
    A = matrix(QQ, rows)
    x = A.solve_right(matrix(QQ, len(rhs), 1, rhs))
    if A * x != matrix(QQ, len(rhs), 1, rhs):
        raise ArithmeticError("symbol not in the span of the basis")
    return [x[0, 0], x[1, 0]]


def auxiliary_prime(psis, N, p):
    """A prime q not dividing Np with T_q - (q+1) invertible on span(psis)."""
    for q in prime_range(2, 200):
        if (N * p) % q == 0:
            continue
        Tq = matrix(QQ, [_coordinates(psi.hecke(q), psis) for psi in psis])
        B = (q + 1) * identity_matrix(QQ, 2) - Tq
        if B.det() != 0:
            return q, Tq, B
    raise ValueError("no auxiliary prime found")


def lift_pair(psis, p, M, N):
    """Overconvergent U_p-fixed lifts of the two rational symbols in psis.

    Returns (lifts, info) where info records the auxiliary prime and the
    working precision.
    """
    for psi in psis:
        if psi.Tq_eigenvalue(p) != 1:
            raise ValueError("U_p does not act as 1")
    q, Tq, B = auxiliary_prime(psis, N, p)
    eisenloss = max(0, B.det().valuation(p)) + max(
        [0] + [-c.valuation(p) for c in B.inverse().list() if c != 0])
    newM = ZZ(M + 1 + eisenloss)
    eplog = (newM - 1).exact_log(p)
    while eplog < (newM + eplog).exact_log(p):
        eplog = (newM + eplog).exact_log(p)
    newM += eplog
    for psi in psis:
        s = psi.valuation(p)
        if s < 0:
            newM += -s
    R = Qp(p, newM + (newM - 1).exact_log(p))
    Phis = [psi._lift_to_OMS(p, newM, R, 'greenberg') for psi in psis]
    Phis = [Phi.hecke(p) for Phi in Phis]
    # Kill the Eisenstein error: E(Phi) = (q+1) Phi - T_q Phi lifts B applied
    # to the rational symbol, with B = (q+1) - T_q on span(psis).
    Phis = [(q + 1) * Phi - Phi.hecke(q) for Phi in Phis]
    for _ in range(newM - 1):
        Phis = [Phi.hecke(p) for Phi in Phis]
        for Phi in Phis:
            Phi._normalize()
    # Row i of Tq holds the coordinates of T_q psi_i, so E(Phi_i) lifts
    # sum_j B[i, j] psi_j; invert to get lifts of psi_i themselves.
    Binv = B.inverse()
    lifts = [sum(Binv[i, j] * Phis[j] for j in range(2)) for i in range(2)]
    lifts = [L.reduce_precision(M)._normalize(include_zeroth_moment=True) for L in lifts]
    return lifts, {"aux_prime_q": int(q), "working_moments": int(newM)}


def leading_coefficient(space, p, M, order, N):
    """Coefficient of T^(2*order) of prod_sigma L_p(f^sigma, T).

    Also returns the coefficients of T^0..T^order of L_a and L_b, so the caller
    can check the vanishing of each factor to order `order`.
    """
    phi, psi_a, psi_b, alpha = rational_components(space)
    (Phi_a, Phi_b), info = lift_pair([psi_a, psi_b], p, M, N)
    La = pAdicLseries(Phi_a, gamma=1 + p)
    Lb = pAdicLseries(Phi_b, gamma=1 + p)
    ca = [La[i] for i in range(order + 1)]
    cb = [Lb[i] for i in range(order + 1)]
    tr, nm = alpha.trace(), alpha.norm()
    lead = ca[order] ** 2 + tr * ca[order] * cb[order] + nm * cb[order] ** 2
    info.update({
        "coefficient_field": str(phi.base_ring().defining_polynomial()),
        "alpha_trace": str(tr), "alpha_norm": str(nm),
        "phi_first_value": str(phi.values()[0].moment(0)),
    })
    return lead, ca, cb, phi, info
