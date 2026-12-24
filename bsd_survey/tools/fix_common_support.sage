# Replace explicit Mordell-Weil generators whose supports meet by a unimodular change of basis.
#
#     sage fix_common_support.sage [--write] <case.json>...
#
# Magma's LocalIntersectionData needs D_i and D_j (i != j), and D_i and its image under
# the hyperelliptic involution (diagonal), to have disjoint support. For the generators
# (u_i, v_i) on Y^2 = F of a case file (generators_on_model_F), this looks for a matrix M
# in GL_2(Z) with small entries such that the points Q_k = sum_l M[k][l] P_l
#   - are represented by (u, v) with deg u = 2 and no points at infinity, and
#   - have pairwise disjoint support (and no Weierstrass points: v and u coprime), and
#   - have u splitting over Q_{p^2}, the field the p-adic part of the run works over.
# The regulator and the index of the subgroup do not change (|det M| = 1).
# With --write the case file gets the new generators, the old ones under
# generators_original, and the matrix under generators_change_of_basis.

import itertools
import json
import sys

R = QQ["x"]


def splits_over_Qp2(u, p):
    """Whether u splits over the unramified quadratic extension of Q_p (p odd)."""
    for g, _ in u.factor():
        if g.degree() > 2:
            return False
        if g.degree() == 2 and g.discriminant().valuation(p) % 2 == 1:
            return False
    return True


def conflicts(gens, p=None):
    """Pairs (i, j) whose divisors share a point (i == j: a point with y = 0); with p,
    also (i, 'split') when u_i does not split over Q_{p^2}, where the run computes."""
    bad = []
    for i, (u, v) in enumerate(gens):
        if gcd(u, v % u).degree() > 0:
            bad.append((i, i))
        if p is not None and p != 2 and not splits_over_Qp2(u, p):
            bad.append((i, "split"))
    for i, j in itertools.combinations(range(len(gens)), 2):
        (u1, v1), (u2, v2) = gens[i], gens[j]
        g = gcd(u1, u2)
        if g.degree() > 0 and gcd(g, (v1 - v2) % g).degree() > 0:
            bad.append((i, j))
    return bad


def magma_sum(F, gens, row):
    """sum_l row[l] P_l as (u, v) with deg u = 2 and no points at infinity, or None."""
    terms = " + ".join(f"({c})*elt<J | {R(u)}, {R(v)}, 2>" for c, (u, v) in zip(row, gens) if c != 0)
    out = magma.eval(f"""_<x> := PolynomialRing(Rationals());
C := HyperellipticCurve({F}, 0); J := Jacobian(C);
Q := {terms};
printf "%o|%o|%o\\n", Coefficients(Q[1]), Coefficients(Q[2]), Q[3];""").strip().splitlines()[-1]
    a, b, d = out.split("|")
    u = R(sage_eval(a)); v = R(sage_eval(b)) % R(sage_eval(a)); d = ZZ(d)
    if d != 2 or u.degree() != 2:
        return None
    return u, v


def search(F, gens, bound=3, p=None):
    rng = range(-bound, bound + 1)
    rows = [r for r in itertools.product(rng, repeat=2) if gcd(r[0], r[1]) == 1]
    pts = {r: magma_sum(F, gens, list(r)) for r in rows}
    best = None
    for r1, r2 in itertools.combinations(rows, 2):
        M = matrix(ZZ, [r1, r2])
        if abs(M.det()) != 1 or pts[r1] is None or pts[r2] is None:
            continue
        new = [pts[r1], pts[r2]]
        if conflicts(new, p):
            continue
        size = sum(abs(c.numerator()) + c.denominator() for q in new for c in q[0].list() + q[1].list())
        cost = (sum(abs(e) for e in M.list()), size)
        if best is None or cost < best[0]:
            best = (cost, M, new)
    return best


write = "--write" in sys.argv
for path in [a for a in sys.argv[1:] if not a.startswith("--")]:
    case = json.load(open(path))
    gens = [(R([QQ(c) for c in u]), R([QQ(c) for c in v])) for u, v in case["generators"]]
    if len(gens) != 2 or not case.get("generators_on_model_F"):
        print(path, ": skipped (needs two generators on the model y^2 = F)", flush=True)
        continue
    from padic_bsd import hyperelliptic_model
    F, _ = hyperelliptic_model(*case["eqn"])
    for u, v in gens:
        assert (v ** 2 - F) % u == 0, "generator not on y^2 = F"
    p = ZZ(case["p"])
    bad = conflicts(gens, p)
    if not bad:
        print(path, ": supports already disjoint, every u splits over Q_{p^2}", flush=True)
        continue
    best = search(F, gens, p=p)
    if best is None:
        print(path, ": conflicts", bad, "- no unimodular basis with entries <= 3 works", flush=True)
        continue
    _, M, new = best
    print(path, ": conflicts", bad, "-> M =", M.list(), [(str(u), str(v)) for u, v in new], flush=True)
    if write:
        case.setdefault("generators_original", case["generators"])
        case["generators"] = [[[str(c) for c in u.list()], [str(c) for c in v.list()]] for u, v in new]
        case["generators_change_of_basis"] = [[int(c) for c in row] for row in M.rows()]
        case["generators_note"] = (case.get("generators_note", "") +
                                   "; replaced by a unimodular change of basis (generators_change_of_basis) "
                                   "so that the supports are disjoint, as LocalIntersectionData requires, "
                                   "and each u splits over Q_{p^2}")
        json.dump(case, open(path, "w"), indent=1)
