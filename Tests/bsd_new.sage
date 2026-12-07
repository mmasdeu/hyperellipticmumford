"""Cyclotomic p-adic BSD check for a rank-two, split-toric genus-two Jacobian.

Run with `sage bsd_new.sage` alongside hyperellipticmumford's
discontinuous_groups.py. The example uses its existing height backend.
"""

from discontinuous_groups import (
    MumfordCurve_from_polynomial,
    local_cyclotomic_hom,
    regulator_cyclotomic,
)
from sage.modular.pollack_stevens.space import ps_modsym_from_simple_modsym_space
from sage.modular.pollack_stevens.padic_lseries import pAdicLseries


def find_eigenspace_curve(C, N, target_dimension=2, primes_bound=50):
    """Match the sign-plus newspace to the Jacobian using good Euler factors."""
    newspace = ModularSymbols(N, 2, 1).cuspidal_submodule().new_subspace()
    candidates = [S for S in newspace.decomposition()
                  if S.dimension() == target_dimension]
    disc = C.hyperelliptic_polynomials()[0].discriminant()
    for q in prime_range(3, primes_bound):
        if N % q == 0 or mod(disc, q) == 0:
            continue
        frobenius = C.change_ring(GF(q)).frobenius_polynomial()
        candidates = [S for S in candidates
                      if S.abelian_variety().frobenius_polynomial(q) == frobenius]
        if not candidates:
            break
    if len(candidates) != 1:
        raise ValueError(f"Expected one matching newspace, found {len(candidates)}")
    return candidates[0]


def Lseries(space, p, prec=15):
    """Return the two Pollack–Stevens series at a split coefficient prime."""
    if space.hecke_matrix(p) != identity_matrix(QQ, space.dimension()):
        raise ValueError("This formula requires U_p = 1 on the newspace")
    symbol = ps_modsym_from_simple_modsym_space(space)
    if len(symbol.base_ring().defining_polynomial().change_ring(Qp(p, prec + 10)).roots()) != 2:
        raise NotImplementedError(
            "For a nonsplit coefficient prime, pass leading_T computed over both "
            "embeddings, for example from rational Hecke symbols in PARI."
        )
    completions = symbol.completions(p, prec + 2)
    return [pAdicLseries(phi.lift(p, eigensymbol=True, M=prec), gamma=1+p)
            for phi, _ in completions]


def Lvaluerank2(space, p, prec=15):
    """Return the product of the degree-two coefficients over both embeddings."""
    series = Lseries(space, p, prec)
    factors = []
    for Lp in series:
        for i in (0, 1):
            coefficient = Lp[i]
            if coefficient != 0 or coefficient.precision_absolute() <= 0:
                raise ArithmeticError(
                    f"Coefficient of T^{i} is not zero at usable precision"
                )
        leading = Lp[2]
        if leading == 0:
            raise ArithmeticError("Increase precision to detect the coefficient of T^2")
        factors.append(leading)
    return prod(factors), series


def schottky_l_invariant(Q, p):
    """Compute det(log_p Q)/det(ord_p Q) with ord_p(p) = 1."""
    ord_Q = Q.apply_map(lambda q: QQ(q.valuation()) / q.parent()(p).valuation())
    log_Q = Q.apply_map(local_cyclotomic_hom)
    return log_Q.det() / ord_Q.det()




x = QQ["x"].gen()
N = 819
p = 7
m = 40
f = 9*x^6 - 18*x^5 + 75*x^4 + 30*x^3 + 165*x^2 + 72*x + 108
L = Qq(p^2, 2*m+4, names="t")
u = L["u"].gen()
Cp = L.extension(u^2 + p, names="u")
# Local Taawa numbers at 3, 7, and 13 are 16, 8, and 4.
bsd_data = {"tam": 16 * 8 * 4, "sha": 1, "tors": 4}
prec = 15
neron_scale = 1  # recorded Sage normalization of 819.2.a.h

"""Compare the coefficient of s^4 with the arithmetic leading term.

Here T = (1+p)^s - 1. The factor neron_scale multiplies the product of
modular-symbol coefficients to put it in the real Néron-period
normalization. Use 1 for the recorded Sage normalization of 819.2.a.h.

The default path computes the regulator and the coefficient from scratch.
Supply regulator or leading_T to reuse a value computed at known precision.
leading_T is the coefficient in the T variable, before neron_scale.
"""
if bsd_data is None:
    raise ValueError("Supply the Tamagawa product, Sha order, and torsion order")
if p == 2 or not ZZ(p).is_prime():
    raise ValueError("This computation requires an odd prime")
if N % p != 0 or N % (p^2) == 0:
    raise ValueError("This computation assumes p divides the newform level exactly once")
tam, sha, tors = (ZZ(bsd_data[key]) for key in ("tam", "sha", "tors"))
if min(tam, sha, tors) <= 0:
    raise ValueError("The BSD factors must be positive")

fL = f.change_ring(L)
if f.degree() != 6 or len(fL.roots(multiplicities=False)) != 6:
    raise ValueError("Use a sextic whose six branch points split over L")
X = MumfordCurve_from_polynomial(fL, base=L, Cp=Cp if Cp is not None else L, ncpus=1)
X.initialize_groups(m)
Lambda = schottky_l_invariant(X.periods(m), p)

C = HyperellipticCurve(f)
regulator = regulator_cyclotomic(Jacobian(C), X, L, m, magma=magma)[0]
space = find_eigenspace_curve(C, N)
leading_T, _ = Lvaluerank2(space, p, prec)

K = Lambda.parent()
leading_T = K(leading_T)
regulator = K(regulator)
# Each of the two eigenforms contributes a zero of order two.
leading_s = neron_scale * leading_T * K(1+p).log()^4
arithmetic = Lambda * regulator * (QQ(tam) * sha / tors^2)
if arithmetic == 0:
    raise ArithmeticError("Increase precision to detect the arithmetic leading coefficient")

print(f'{Lambda = }')
print(f'{regulator = }')
print(f'{leading_T = }')
print(f'{leading_s = }')
print(f'{arithmetic = }')
print(f'residual = {leading_s - arithmetic}')
print(f'ratio = {leading_s / arithmetic}')
