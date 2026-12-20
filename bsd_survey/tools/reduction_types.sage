r"""
Stable-reduction type (a), (b) or (c) of the genus-2 test curves at their prime p, as in
mumford.tex (Section "Mumford curves and position in genus 2"):

    (a) two projective lines meeting transversally in 3 points (theta graph),
    (b) one genus-0 curve with two nodes (two loops on one vertex),
    (c) two genus-0 curves with one node each, meeting in a smooth point (dumbbell).

    sage reduction_types.sage [out.json]

Output: {case id: {"type": "a" | "b" | "c" | null, "twins": T, "note": ...}} for every genus-2
case of data/*candidates.json (default output data/reduction_types.json).

Method. The type is read off the six branch points r_1..r_6 of y^2 = F (a sextic after a
Moebius change if deg F < 6), computed in the field of schottky_fields (they all lie there).
A twin is a pair {r_i, r_j} cut off from the other four by one edge of the tree of the branch
points: for all k, l, v(r_i-r_j)+v(r_k-r_l) > v(r_i-r_k)+v(r_j-r_l), v(r_i-r_l)+v(r_j-r_k).
(This is invariant under Moebius transformations; the cluster criterion is not.)
For a curve with totally toric reduction:
    three twins                                   -> (a) (the dual graph is the theta graph),
    two twins and two lone points s1, s2:
        the quartet (c1, c2, s1, s2), c_i in twin i, is a star    -> (b) (two loops on one vertex),
                                       has an inner edge          -> (c) (dumbbell).
The quartet test compares A = v(c1-c2)+v(s1-s2), B = v(c1-s1)+v(c2-s2), C = v(c1-s2)+v(c2-s1),
which are shifted by the same amount by any Moebius transformation.
Anything else (or roots equal to working precision) gets type null with a note.
"""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, REPO)
from padic_bsd import schottky_fields, sextic_model  # noqa: E402

DIGITS = 14


def classify(F, p):
    R = F.parent()
    F = R(F)
    if F.degree() < 6:
        # infinity is a branch point: move it to a finite point by x -> 1/(x - t)
        t = next(t for t in range(100) if F(t) != 0)
        F = R(F(R.gen() + t).reverse(6))
    try:
        fields = schottky_fields(F, p, DIGITS)
    except NotImplementedError:
        return {"type": None, "twins": None, "note": "branch points not over Q_{p^2}(sqrt(-p))"}
    base, e = fields["base"], fields["e"]
    roots = F.change_ring(base).roots(multiplicities=False)
    if len(roots) != 6:
        return {"type": None, "twins": None, "note": f"{len(roots)} branch points found"}
    big = 10 ** 6

    def v(a, b):
        d = a - b
        return big if d == 0 or d.valuation() >= base.precision_cap() - 4 else QQ(d.valuation()) / e

    d = [[v(roots[i], roots[j]) if i != j else None for j in range(6)] for i in range(6)]
    if any(d[i][j] == big for i in range(6) for j in range(6) if i != j):
        return {"type": None, "twins": None, "note": "two branch points agree to working precision"}
    def is_twin(i, j):
        # {r_i, r_j} is cut off by one edge of the tree of the branch points: every quartet
        # (i, j, k, l) splits as ij|kl. Unlike the cluster criterion, this does not depend
        # on where infinity is.
        rest = [k for k in range(6) if k not in (i, j)]
        return all(d[i][j] + d[k][l] > max(d[i][k] + d[j][l], d[i][l] + d[j][k])
                   for a, k in enumerate(rest) for l in rest[a + 1:])

    twins = [(i, j) for i in range(6) for j in range(i + 1, 6) if is_twin(i, j)]
    if len(twins) == 3:
        return {"type": "a", "twins": 3, "note": ""}
    if len(twins) == 2:
        singles = [k for k in range(6) if all(k not in t for t in twins)]
        c1, c2 = twins[0][0], twins[1][0]
        s1, s2 = singles
        sums = [d[c1][c2] + d[s1][s2], d[c1][s1] + d[c2][s2], d[c1][s2] + d[c2][s1]]
        if sums[0] == sums[1] == sums[2]:
            return {"type": "b", "twins": 2, "note": ""}
        if sums[0] == max(sums):
            return {"type": None, "twins": 2, "note": "lone points form a twin of the quartet: unexpected"}
        return {"type": "c", "twins": 2, "note": ""}
    return {"type": None, "twins": len(twins), "note": f"{len(twins)} twins: not totally toric?"}


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "bsd_survey", "data", "reduction_types.json")
    cases = []
    for name in sorted(glob.glob(os.path.join(REPO, "bsd_survey", "data", "*candidates.json"))):
        cases += json.load(open(name))["candidates"]
    result = {}
    for c in cases:
        if c.get("genus", 2) != 2:
            continue
        try:
            F, _ = sextic_model(*c["eqn"])
            result[c["id"]] = classify(F, ZZ(c["p"]))
        except Exception as ex:
            result[c["id"]] = {"type": None, "twins": None, "note": f"{type(ex).__name__}: {str(ex)[:80]}"}
    json.dump(result, open(out, "w"), indent=1, default=int)
    from collections import Counter
    print(len(result), "cases:", dict(Counter(r["type"] for r in result.values())))
    print(dict(Counter((r["twins"], r["note"][:40]) for r in result.values() if r["type"] is None)))
