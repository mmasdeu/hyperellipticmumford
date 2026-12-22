r"""
Helpers for checking the exceptional-zero p-adic BSD formula for Jacobians of
genus-two curves of GL2-type with split purely toric reduction at p.

The formula, with r the Mordell-Weil rank and k = r/2 + 1, is

    [s^(2k)] L_p(A, s) = L-invariant * Reg_p(A/Q) * #Sha * prod c_l / #A(Q)_tors^2.

- sextic_model: a model y^2 = F(x) with deg F = 6,
- newform_space: the modular symbols space of the newform attached to A,
- padic_L_leading_coefficient: the leading coefficient of
  prod_sigma L_p(f^sigma, T), from rational Pollack-Stevens symbols,
- schottky_fields: the p-adic fields for the Schottky uniformization,
- robust_period_matrix, L_invariant_matrix: the L-invariant,
- descend_to_Qp: a p-adic number of a tower of extensions as an element of Q_p.

Together with MumfordCurve_from_polynomial and regulator_cyclotomic from
discontinuous_groups they are all that is needed to run one check; see
bsd_survey/ and the scripts on its website.

p-adic L-function. Write the Hecke eigensymbol of f as phi = psi_a + alpha psi_b,
where alpha generates the quadratic coefficient field F and psi_a, psi_b take
rational values. Because U_p is defined over Q and acts as 1 on the whole space,
psi_a and psi_b are both U_p-fixed. They are not T_q-eigensymbols, so the
Eisenstein error of the naive lift is killed with the rational 2x2 matrix of
T_q acting on span(psi_a, psi_b) instead of a scalar eigenvalue. For each
embedding sigma of F into Qbar_p, L_p(f^sigma, T) = L_a(T) + sigma(alpha) L_b(T),
so the product over both embeddings is the norm form
L_a^2 + Tr(alpha) L_a L_b + N(alpha) L_b^2, which lies in Q_p[[T]] whether p is
split or inert in F.
"""

from copy import copy

from sage.all import (QQ, ZZ, RR, GF, Qp, Qq, ceil, gcd, prod, matrix,
                      prime_range, identity_matrix, ModularSymbols)
from sage.modular.pollack_stevens.space import ps_modsym_from_simple_modsym_space
from sage.modular.pollack_stevens.padic_lseries import pAdicLseries

from discontinuous_groups import absolute_trace


# ------------------------------------------------------------------ models

def sextic_model(f_coeffs, h_coeffs):
    """y^2 + h y = f  ->  Y^2 = F with deg F = 6, and the change of variables.

    Coefficient lists start with the constant term.
    """
    R = QQ["x"]
    x = R.gen()
    f = R(f_coeffs)
    h = R(h_coeffs)
    # Completing the square multiplies by 4; skip it when h = 0, and in general
    # strip square factors of the content (y -> q y), since a non-minimal model
    # at q breaks Magma's local intersection computations there.
    F = f if h == 0 else 4 * f + h ** 2
    content = ZZ(gcd(F.coefficients()))
    square_part = prod(q ** (e // 2) for q, e in content.factor()) if content > 1 else 1
    F = R(F / square_part ** 2)
    info = {"F_from_lmfdb": [int(c) for c in F.list()], "substitution": None,
            "content_square_removed": int(square_part)}
    if F.degree() == 5:
        for a in range(0, 50):
            if F(a) != 0:
                break
        # x^6 F(a + 1/x) = sum_i c_i (a x + 1)^i x^(6 - i)
        G = R(sum(c * (a * x + 1) ** i * x ** (6 - i) for i, c in enumerate(F.list())))
        info["substitution"] = f"x -> {a} + 1/x, y -> y/x^3"
        F = G
    if F.degree() != 6:
        raise ValueError(f"unexpected degree {F.degree()}")
    info["F"] = [int(c) for c in F.list()]
    return F, info


def hyperelliptic_model(f_coeffs, h_coeffs):
    """y^2 + h y = f  ->  Y^2 = F with deg F = 2g + 2 even (any genus).

    For genus two this is sextic_model.
    """
    R = QQ["x"]
    x = R.gen()
    f = R(f_coeffs)
    h = R(h_coeffs)
    F = f if h == 0 else 4 * f + h ** 2
    content = ZZ(gcd(F.coefficients()))
    square_part = prod(q ** (e // 2) for q, e in content.factor()) if content > 1 else 1
    F = R(F / square_part ** 2)
    info = {"F_from_model": [int(c) for c in F.list()], "substitution": None,
            "content_square_removed": int(square_part)}
    d = F.degree()
    if d % 2:
        for a in range(0, 50):
            if F(a) != 0:
                break
        # x^(d+1) F(a + 1/x) = sum_i c_i (a x + 1)^i x^(d + 1 - i)
        F = R(sum(c * (a * x + 1) ** i * x ** (d + 1 - i) for i, c in enumerate(F.list())))
        info["substitution"] = f"x -> {a} + 1/x, y -> y/x^{(d + 1) // 2}"
    info["F"] = [int(c) for c in F.list()]
    return F, info


def newform_space(C, N, p, primes_bound=100, dim=None):
    """Sign-plus new subspace of dimension g (the genus of C) with U_p = 1
    matching C's Euler factors."""
    if dim is None:
        dim = C.genus()
    newspace = ModularSymbols(N, 2, 1).cuspidal_submodule().new_subspace()
    cands = [S for S in newspace.decomposition()
             if S.dimension() == dim and S.hecke_matrix(p) == identity_matrix(QQ, dim)]
    disc = C.hyperelliptic_polynomials()[0].discriminant()
    used = []
    for q in prime_range(3, primes_bound):
        if len(cands) <= 1 and len(used) >= 5:
            break
        if N % q == 0 or disc % q == 0:
            continue
        frob = C.change_ring(GF(q)).frobenius_polynomial()
        cands = [S for S in cands if S.abelian_variety().frobenius_polynomial(q) == frob]
        used.append(int(q))
    if len(cands) != 1:
        raise ValueError(f"expected one matching newspace, found {len(cands)}")
    return cands[0], used


def schottky_fields(F, p, digits):
    r"""
    p-adic fields for the Schottky uniformization of y^2 = F at p.

    Returns a dict with L = Q_{p^2} (precision 2 digits + 4), the base field
    containing the branch points, the field Cp, the ramification index e of
    the base (precision is measured in units of its uniformizer, so use
    m = e * digits) and a description.

    If the branch points lie in Q_{p^2}, base = Q_{p^2} and Cp = Q_{p^2}(sqrt(-p)).
    If they only lie in Q_{p^2}(sqrt(-p)), the fixed points of the Schottky
    group need a further square root, and base = Cp = Q_{p^2}((-p)^(1/4)).
    """
    p = ZZ(p)
    L = Qq(p ** 2, 2 * digits + 4, names="t")
    u = L["u"].gen()
    nb = F.degree()                     # number of branch points, 2g + 2
    nroots = len(F.change_ring(L).roots(multiplicities=False))
    if nroots == nb:
        return {"L": L, "base": L, "Cp": L.extension(u ** 2 + p, names="u"), "e": 1,
                "roots_over_Qp2": nroots,
                "description": "base Q_{p^2}, Cp = Q_{p^2}(sqrt(-p))"}
    C2 = L.extension(u ** 2 + p, names="w")
    n2 = len(F.change_ring(C2).roots(multiplicities=False))
    if n2 != nb:
        raise NotImplementedError(
            f"branch points not all defined over Q_{{p^2}}(sqrt(-p)) "
            f"({nroots} over Q_{{p^2}}, {n2} over Q_{{p^2}}(sqrt(-p)))")
    base = L.extension(u ** 4 + p, names="v")
    return {"L": L, "base": base, "Cp": base, "e": 4,
            "roots_over_Qp2": nroots, "roots_over_Qp2_sqrt_minus_p": n2,
            "description": "base = Cp = Q_{p^2}((-p)^(1/4))"}


# -------------------------------------------------------- L-invariant

def robust_period_matrix(X, m):
    r"""
    Schottky period matrix of X to precision m, with information on it.

    The period matrix does not depend on the base point z1 used by
    SchottkyGroup.period_matrix. Before darmonpoints commit f324ed1 an unlucky
    z1 (close to infinity, where the generators lose most of the absolute
    precision) could give a matrix that was wrong beyond a few digits while
    reporting full precision; this function then took a consensus of five base
    points. With that fix one computation suffices.
    """
    P = X.periods(m)
    info = {
        "trials": 1,
        "trial_relative_precisions": [[int(o.precision_relative()) for o in P.list()]],
        "best_relative_precisions": [int(o.precision_relative()) for o in P.list()],
    }
    return P, info


def L_invariant_matrix(P):
    """log_p(Q) * ord_p(Q)^(-1) for a Schottky period matrix Q (log_p(p) = 0)."""
    Plog = P.apply_map(lambda x: x.log(0))
    Pord = P.apply_map(lambda x: x.ordp())
    return Plog * ~Pord


# ------------------------------------------------------------ Q_p values

def descend_to_Qp(z):
    """Descend z to Q_p by trace / degree; return (value, defect).

    defect is the valuation of z minus its descent, which must be large if z
    really lies in Q_p.
    """
    w = absolute_trace(z) / z.parent().absolute_degree()
    p = w.parent().prime()
    w = Qp(p, max(1, w.precision_absolute() - min(0, w.valuation())))(w)
    try:
        defect = (z - z.parent()(w)).valuation()
    except Exception:
        defect = None
    return w, defect


def small_rational(z, p):
    """Rational reconstruction of a Q_p number, if it is of small height."""
    if z.precision_relative() <= 0:
        return None
    try:
        r = QQ(z.rational_reconstruction())
    except (ArithmeticError, ValueError, TypeError):
        return None
    height = max(abs(r.numerator()), abs(r.denominator()))
    # Reconstruction is only meaningful with digits to spare.
    if 2 * RR(height).log(p) + 4 > z.precision_relative():
        return None
    return r


# ---------------------------------------------------- p-adic L-function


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
    # The lifting routine fails (not a U_p-eigensymbol) on symbols with denominators
    # (e.g. N660, p = 3, where the second component has valuation -2): lift the
    # integral multiples c_i psi_i and divide by c_i at the end.
    scale = [QQ(p) ** max(0, -psi.valuation(p)) for psi in psis]
    Phis = [(c * psi)._lift_to_OMS(p, newM, R, 'greenberg') for c, psi in zip(scale, psis)]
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
    lifts = [sum(Binv[i, j] * scale[i] / scale[j] * Phis[j] for j in range(2)) for i in range(2)]
    lifts = [L.reduce_precision(M)._normalize(include_zeroth_moment=True) for L in lifts]
    # NB: lifts[i] lifts scale[i] * psi_i, not psi_i (non-integral distributions are not
    # accepted by the L-series code): callers divide the L-series by scale[i].
    return lifts, {"aux_prime_q": int(q), "working_moments": int(newM), "scale": [int(c) for c in scale]}


def padic_L_leading_coefficient(space, p, M, order, N):
    """Coefficient of T^(2*order) of prod_sigma L_p(f^sigma, T).

    Also returns the coefficients of T^0..T^order of L_a and L_b, so the caller
    can check the vanishing of each factor to order `order`.
    """
    phi, psi_a, psi_b, alpha = rational_components(space)
    (Phi_a, Phi_b), info = lift_pair([psi_a, psi_b], p, M, N)
    La = pAdicLseries(Phi_a, gamma=1 + p)
    Lb = pAdicLseries(Phi_b, gamma=1 + p)
    sa, sb = info["scale"]
    ca = [La[i] / sa for i in range(order + 1)]
    cb = [Lb[i] / sb for i in range(order + 1)]
    tr, nm = alpha.trace(), alpha.norm()
    lead = ca[order] ** 2 + tr * ca[order] * cb[order] + nm * cb[order] ** 2
    info.update({
        "coefficient_field": str(phi.base_ring().defining_polynomial()),
        "alpha_trace": str(tr), "alpha_norm": str(nm),
        "phi_first_value": str(phi.values()[0].moment(0)),
    })
    return lead, ca, cb, phi, info


# -------------------------------------- p-adic L-function, any dimension
#
# For a coefficient field F of degree d with generator alpha, write the
# eigensymbol as phi = sum_i alpha^i psi_i with rational psi_i. Then
# L_p(f^sigma, T) = sum_i sigma(alpha)^i L_i(T), and the product over the d
# embeddings is the norm N(sum_i L_i alpha^i) = det(sum_i L_i M^i), with M the
# matrix of multiplication by alpha. For d = 2 this is the same as the
# functions above; those are kept unchanged for the genus-two runs.

def rational_components_general(space):
    """Return (phi, [psi_0, ..., psi_{d-1}], alpha) with phi = sum_i alpha^i psi_i."""
    phi = ps_modsym_from_simple_modsym_space(space)
    F = phi.base_ring()
    d = F.degree()
    alpha = F.gen()
    MQ = phi.parent().change_ring(QQ)
    coords = [F(v.moment(0)).list() for v in phi.values()]
    psis = [MQ([c[i] for c in coords]) for i in range(d)]
    return phi, psis, alpha


def _coordinates_general(sym, basis):
    """Solve sym = sum_i x_i basis[i] on the Manin generator values."""
    n = len(sym.values())
    A = matrix(QQ, [[b.values()[i].moment(0) for b in basis] for i in range(n)])
    rhs = matrix(QQ, n, 1, [sym.values()[i].moment(0) for i in range(n)])
    x = A.solve_right(rhs)
    if A * x != rhs:
        raise ArithmeticError("symbol not in the span of the basis")
    return [x[i, 0] for i in range(len(basis))]


def lift_family(psis, p, M, N):
    """Overconvergent U_p-fixed lifts of the rational symbols in psis.

    The Eisenstein error of the naive lift is killed with B = (q+1) - T_q,
    the matrix of T_q on span(psis), for an auxiliary prime q.
    """
    d = len(psis)
    for psi in psis:
        if psi.Tq_eigenvalue(p) != 1:
            raise ValueError("U_p does not act as 1")
    for q in prime_range(2, 200):
        if (N * p) % q == 0:
            continue
        Tq = matrix(QQ, [_coordinates_general(psi.hecke(q), psis) for psi in psis])
        B = (q + 1) * identity_matrix(QQ, d) - Tq
        if B.det() != 0:
            break
    else:
        raise ValueError("no auxiliary prime found")
    eisenloss = max(0, B.det().valuation(p)) + max(
        [0] + [-c.valuation(p) for c in B.inverse().list() if c != 0])
    newM = ZZ(M + 1 + eisenloss)
    eplog = (newM - 1).exact_log(p)
    while eplog < (newM + eplog).exact_log(p):
        eplog = (newM + eplog).exact_log(p)
    newM += eplog
    for psi in psis:
        sv = psi.valuation(p)
        if sv < 0:
            newM += -sv
    R = Qp(p, newM + (newM - 1).exact_log(p))
    # The lifting routine fails (not a U_p-eigensymbol) on symbols with denominators
    # (e.g. N660, p = 3, where the second component has valuation -2): lift the
    # integral multiples c_i psi_i and divide by c_i at the end.
    scale = [QQ(p) ** max(0, -psi.valuation(p)) for psi in psis]
    Phis = [(c * psi)._lift_to_OMS(p, newM, R, 'greenberg') for c, psi in zip(scale, psis)]
    Phis = [Phi.hecke(p) for Phi in Phis]
    Phis = [(q + 1) * Phi - Phi.hecke(q) for Phi in Phis]
    for _ in range(newM - 1):
        Phis = [Phi.hecke(p) for Phi in Phis]
        for Phi in Phis:
            Phi._normalize()
    Binv = B.inverse()
    lifts = [sum(Binv[i, j] * scale[i] / scale[j] * Phis[j] for j in range(d)) for i in range(d)]
    lifts = [Lf.reduce_precision(M)._normalize(include_zeroth_moment=True) for Lf in lifts]
    # NB: lifts[i] lifts scale[i] * psi_i, not psi_i (non-integral distributions are not
    # accepted by the L-series code): callers divide the L-series by scale[i].
    return lifts, {"aux_prime_q": int(q), "working_moments": int(newM), "scale": [int(c) for c in scale]}


def padic_L_leading_coefficient_general(space, p, M, order, N):
    """Coefficient of T^(d*order) of prod_sigma L_p(f^sigma, T), d = dim(space).

    Returns (lead, coefficients, phi, info), where coefficients[i] lists the
    coefficients of T^0..T^order of L_i.
    """
    phi, psis, alpha = rational_components_general(space)
    lifts, info = lift_family(psis, p, M, N)
    Ls = [pAdicLseries(Phi, gamma=1 + p) for Phi in lifts]
    coeffs = [[Lf[i] / c for i in range(order + 1)] for Lf, c in zip(Ls, info["scale"])]
    Mal = alpha.matrix()                 # multiplication by alpha on the power basis
    K = coeffs[0][order].parent()
    S = sum(coeffs[i][order] * Mal.change_ring(QQ) ** i for i in range(len(psis)))
    lead = S.change_ring(K).determinant()
    info.update({
        "coefficient_field": str(phi.base_ring().defining_polynomial()),
        "phi_first_value": str(phi.values()[0].moment(0)),
    })
    return lead, coeffs, phi, info
