# Diagnose lift_x_to_Omega failures: lift every point of the divisors that
# height_matrix_cyclotomic uses, one at a time, and print where each one sits.
#
#     sage debug_lift.sage [--max-candidates N] [--only i,j,...] [--verbose level] [--scan vmin,vmax] case.json
#
# For every point: its x after X.iso, the valuations of x, x - 1 and x - r for the
# other branch points r, the Newton slopes and leading digits of _possible_slopes,
# then the outcome and time of lift_to_Omega.

import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))

from discontinuous_groups import (MumfordCurve_from_polynomial, restart_from_leading_terms,
                                  auxiliary_fibres, _divisor_of_mumford, _fibre_divisor)
from padic_bsd import schottky_fields, sextic_model
from darmonpoints.divisors import Divisors

args = sys.argv[1:]
maxc = 200000
only = None
if "--max-candidates" in args:
    k = args.index("--max-candidates"); maxc = int(args[k + 1]); del args[k:k + 2]
if "--verbose" in args:
    k = args.index("--verbose"); set_verbose(int(args[k + 1])); del args[k:k + 2]
scan = None
if "--scan" in args:
    k = args.index("--scan"); scan = [int(i) for i in args[k + 1].split(",")]; del args[k:k + 2]
if "--only" in args:
    k = args.index("--only"); only = [int(i) for i in args[k + 1].split(",")]; del args[k:k + 2]
case = json.load(open(args[0]))
p = ZZ(case["p"])
bits = 53
digits = ZZ(ceil(bits / RR(p).log(2)))
F, model = sextic_model(*case["eqn"])
fields = schottky_fields(F, p, digits)
base, Cp, e = fields["base"], fields["Cp"], fields["e"]
m = e * digits
print("p =", p, "digits =", digits, "m =", m, "field:", fields["description"], flush=True)
X = MumfordCurve_from_polynomial(F.change_ring(base), base=base, Cp=Cp, ncpus=1)
try:
    X.initialize_groups(m)
except RuntimeError as err:
    if "Not a Schottky group" not in str(err):
        raise
    X = restart_from_leading_terms(X, m)
print("branch points (model of X):", [r.add_bigoh(r.valuation() + 4) for r in X._roots], flush=True)

R = QQ["x"]
gens = [(R(u), R(v)) for u, v in case["generators"]]
rk = len(gens)
aux = auxiliary_fibres(F, gens, p, 2 * rk)
Div = Divisors(base.cartesian_product(base))
divs = []
for i, (u, v) in enumerate(gens):
    divs.append((f"P{i}", _divisor_of_mumford((u, v), base, Div, p)))
    divs.append((f"-P{i}", _divisor_of_mumford((u, -v), base, Div, p)))
for s in aux:
    divs.append((f"C_{s}", _fibre_divisor(F, s, base, Div)))

pts = []
for name, D in divs:
    for hP, n in D._data.items():
        pts.append((name, D._ptdict[hP]))
print(len(pts), "points; auxiliary fibres", aux, flush=True)

for k, (name, P) in enumerate(pts):
    if only is not None and k not in only:
        continue
    xy = X.iso(P)
    x = X.Cp(xy[0])
    vals = [(x - X.Cp(r)).valuation() for r in X._roots]
    print(f"\n[{k}] {name}: x = {x.add_bigoh(x.valuation() + 5)}", flush=True)
    print(f"    v(x) = {x.valuation()}, v(x-1) = {(x - 1).valuation()}, v(x - roots) = {vals}", flush=True)
    try:
        sl, _, lead, ext = X._possible_slopes(x)
        print(f"    slopes {sl}, leading digits {{v: #}} = { {v: len(d) for v, d in lead.items()} }, "
              f"extension-only {ext}", flush=True)
    except Exception as err:
        print("    _possible_slopes failed:", repr(err)[:200], flush=True)
    if scan is not None:
        # Brute force: v(Theta(z) - x) for z = pi^v d (+ pi^(v+1)), every residue d
        Th = X.theta01 if hasattr(X, "theta01") else (X.initialize_theta01(m) or X.theta01)
        pi = X.Cp.uniformizer()
        reps = [o.lift_to_precision(m) for o in X.Cp.residue_system()][1:]
        for v in range(scan[0], scan[1] + 1):
            best = []
            for d in reps:
                for z in (pi ** v * d, pi ** v * d + pi ** (v + 1)):
                    try:
                        A = Th.evaluate(X.W.to_fundamental_domain(z)[0])
                        best.append(((A - x).valuation(), z))
                    except Exception:
                        pass
            if best:
                top = max(b[0] for b in best)
                n = len([b for b in best if b[0] == top])
                print(f"    scan v(z) = {v}: best v(Theta(z) - x) = {top} for {n} of {len(best)} z", flush=True)
        continue
    t0 = time.time()
    try:
        z = X.lift_to_Omega(xy, m, max_candidates=maxc)
        print(f"    OK in {time.time() - t0:.1f}s, v(z) = {X.Cp(z).valuation()}", flush=True)
    except Exception as err:
        print(f"    FAILED in {time.time() - t0:.1f}s: {repr(err)[:300]}", flush=True)
