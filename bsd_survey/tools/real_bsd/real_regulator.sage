r"""
Real Neron-Tate height matrix and regulator of explicit points on y^2 = G(x),
for curves where Magma's own HeightPairing fails at 2.

    sage real_regulator.sage case.json [--magma magma] [--myheight myheight.m] [--prec 40]

Method. Magma computes the archimedean part and the local terms at odd primes (with a
regular model where needed) through the patched copy myheight.m (make_patched_height.py).
The local terms at 2 are replaced by the intersection numbers on a model over a number
field K that is smooth above 2 (two_model), computed by
discontinuous_groups._intersection_at_2; local Neron pairings are compatible with base
change.

The case file uses the format of bsd_survey/data/*candidates.json, plus a "real_bsd" entry:

  "eqn": [[G_0, ..., G_{2g+2}], []]                       y^2 = G(x), G integral, h = 0
  "generators": [[[u_0, u_1, ...], [v_0, v_1, ...]], ...]  Mumford pairs on y^2 = G
  "two_model": {"field": [..], "name": "i", "f0": [..], "h0": [..], "c": "i"}
                 a model y0^2 + h0 y0 = f0 over K, smooth above 2, with y0 = (c*y - h0(x))/2
  "real_bsd": {"mobius": [a, b, c, d], "lambdas": [1, 3], "mu": 5,
               "l_value_product": "...", "omega": "...", "tamagawa_product": 80, "torsion_order": 2}

Magma needs rational points at infinity, so the computation runs on the model
x = (a t + b)/(c t + d), with [a b; c d] in GL_2(Z) (smooth models stay smooth). On that
model the points must have monic u with 2-integral coefficients, and lambda, mu must be
2-integral and avoid the roots of the u's; the script checks this. The diagonal entries
use <P, P> = -<P, -P> (the supports are disjoint as point sets). Each entry is computed for
every lambda in "lambdas" and the values must agree.

If l_value_product (prod_sigma L^{(r/g)}(f^sigma, 1) / (r/g)!, see l_derivatives.m),
omega, tamagawa_product and torsion_order are given, the script also prints
#Sha / index^2 = prod L * tors^2 / (Omega * Reg * prod c).
"""
import argparse
import json
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from discontinuous_groups import _intersection_at_2  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("case")
ap.add_argument("--magma", default="magma")
ap.add_argument("--myheight", default=os.path.join(HERE, "myheight.m"))
ap.add_argument("--prec", type=int, default=40)
args = ap.parse_args(sys.argv[1:])

case = json.load(open(args.case))
rb = case["real_bsd"]
R = PolynomialRing(QQ, "x"); x = R.gen()
G = R(case["eqn"][0])
assert not case["eqn"][1], "the curve must be given as y^2 = G(x)"
g = (G.degree() - 1) // 2
assert G.degree() == 2 * g + 2, "G must have even degree 2g+2"
a, b, c, d = [ZZ(t) for t in rb["mobius"]]
assert abs(a * d - b * c) == 1, "the Mobius transformation must be in GL_2(Z)"


def homogeneous_transform(F, n, ring):
    """(c t + d)^n F((a t + b)/(c t + d)) in ring."""
    t = ring.gen()
    return sum(ring(co) * (a * t + b) ** k * (c * t + d) ** (n - k) for k, co in enumerate(F.list()))


Gt = homogeneous_transform(G, 2 * g + 2, R)
assert Gt.leading_coefficient().is_square(), "after the Mobius map the points at infinity must be rational"


def transform_point(u, v):
    """Mumford pair (u, v) on y^2 = G to the model y'^2 = Gt, y' = (c t + d)^(g+1) y."""
    u = R(u); v = R(v)
    ut = homogeneous_transform(u, u.degree(), R)
    ut = ut / ut.leading_coefficient()
    assert ut.degree() == u.degree(), "a point of the support goes to infinity; change the Mobius map"
    vt = homogeneous_transform(v, g + 1, R) % ut
    assert (vt ** 2 - Gt) % ut == 0
    return ut, vt


gens = [transform_point(R(u), R(v)) for u, v in case["generators"]]
am = case["two_model"]
K = NumberField(R(am["field"]), am.get("name", "a"))
S = PolynomialRing(K, "t")
ev = lambda s: K(sage_eval(str(s), locals={K.variable_name(): K.gen()}))
f0 = S([ev(s) for s in am["f0"]]); h0 = S([ev(s) for s in am["h0"]]); cK = ev(am["c"])
f0t = homogeneous_transform(f0, 2 * g + 2, S)
h0t = homogeneous_transform(h0, g + 1, S)
assert S(Gt) * cK ** 2 == h0t ** 2 + 4 * f0t, "two_model is not a model of y^2 = G with y0 = (c y - h0)/2"
two_model = (K, f0t, h0t, cK)
lambdas = [QQ(l) for l in rb.get("lambdas", [1, 3])]
mu = QQ(rb.get("mu", 5))
for (ut, vt) in gens:
    assert all(co.valuation(2) >= 0 for co in ut.list()), "u must have 2-integral coefficients on the new model"
    assert all(ut(l) != 0 for l in lambdas + [mu])
assert mu not in lambdas and all(l.valuation(2) >= 0 for l in lambdas + [mu])

# ------------------------------------------------------------------ Magma part
def mpol(p):
    return "(" + " + ".join(f"({co})*x^{k}" for k, co in enumerate(R(p).list())) + ")" if p != 0 else "0"


pairs = []
for i in range(len(gens)):
    for j in range(i, len(gens)):
        for l in lambdas:
            pairs.append((i, j, l))
lines = [
    "SetColumns(0);",
    f'Attach("{args.myheight}");',
    "_<x> := PolynomialRing(Rationals());",
    f"C := HyperellipticCurve({mpol(Gt)});",
    "J := Jacobian(C);",
]
for k, (ut, vt) in enumerate(gens):
    lines.append(f"P{k} := elt<J | {mpol(ut)}, {mpol(vt)}, {ut.degree()}>;")
for (i, j, l) in pairs:
    B = f"P{j}" if i != j else f"-P{i}"
    lines += [
        f"z, il, si, fac, PP, QQ, la, m := MyHeightParts(P{i}, {B} : lambda := {l}, mu := {mu}, prec := {args.prec});",
        f'printf "PAIR;{i};{j};{l};%o;%o;%o;%o;%o;%o;%o;%o;%o;%o\\n", si, fac, la, m, '
        "Eltseq(PP[1]), Eltseq(PP[2]), PP[3], Eltseq(QQ[1]), Eltseq(QQ[2]), QQ[3];",
        f'for t in il do printf "INT;{i};{j};{l};%o;%o;%o\\n", Norm(t[1]), t[2], t[3]; end for;',
    ]
lines.append("quit;")
with tempfile.NamedTemporaryFile("w", suffix=".m", delete=False) as fh:
    fh.write("\n".join(lines) + "\n")
    script = fh.name
print(f"running Magma on {len(pairs)} pairs ...", flush=True)
out = subprocess.run([args.magma, "-b", script], capture_output=True, text=True, stdin=subprocess.DEVNULL).stdout
os.unlink(script)
if "PAIR;" not in out:
    sys.exit("Magma failed:\n" + out[-3000:])

# ------------------------------------------------------------------ correction at 2
RF = RealField(4 * args.prec)
parts, ints = {}, {}
for line in out.splitlines():
    if line.startswith("PAIR;"):
        _, i, j, l, si, fac, la, m, a1, b1, d1, a2, b2, d2 = line.split(";")
        parts[(int(i), int(j), QQ(l))] = dict(
            si=RF(si), fac=QQ(fac), la=QQ(la), mu=QQ(m),
            P=(R(sage_eval(a1)), R(sage_eval(b1)), ZZ(d1)), Q=(R(sage_eval(a2)), R(sage_eval(b2)), ZZ(d2)))
    elif line.startswith("INT;"):
        _, i, j, l, N, t2, t3 = line.split(";")
        ints.setdefault((int(i), int(j), QQ(l)), []).append((ZZ(N), QQ(sage_eval(t2)), QQ(sage_eval(t3))))


def corrected(key):
    dd = parts[key]
    (uP, vP, dP), (uQ, vQ, dQ) = dd["P"], dd["Q"]
    if not (uP.degree() == dP and uQ.degree() == dQ and uP.is_monic() and uQ.is_monic()):
        raise ValueError(f"pair {key}: Magma used representatives with points at infinity; change lambda/mu or the Mobius map")
    la, m = dd["la"], dd["mu"]
    i2 = (_intersection_at_2((uP, vP), (uQ, vQ), two_model) - QQ(dQ) / 2 * uP(m).valuation(2)
          - QQ(dP) / 2 * uQ(la).valuation(2) + QQ(dP * dQ) / 2 * (la - m).valuation(2))
    s0 = sum(RF(N).log() * t2 * t3 for N, t2, t3 in ints.get(key, []) if N != 2)
    return (s0 + i2 * RF(2).log() + dd["si"]) / dd["fac"]


n = len(gens)
H = matrix(RF, n, n)
for i in range(n):
    for j in range(i, n):
        vals = [corrected((i, j, l)) * (-1 if i == j else 1) for l in lambdas]
        spread = max(abs(v - vals[0]) for v in vals)
        print(f"<P{i+1},P{j+1}> = {vals[0]:.20f}   (spread over lambda {float(spread):.1e})")
        H[i, j] = H[j, i] = vals[0]
reg = H.det()
print("Reg_inf =", reg)
if all(k in rb for k in ("l_value_product", "omega", "tamagawa_product", "torsion_order")):
    q = RF(rb["l_value_product"]) * rb["torsion_order"] ** 2 / (RF(rb["omega"]) * reg * rb["tamagawa_product"])
    print("#Sha / index^2 =", q)
