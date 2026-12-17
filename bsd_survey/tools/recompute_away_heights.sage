r"""
Redo the heights away from p of finished run_case.sage results that used explicit
generators (regulator.away_method "Magma LocalIntersectionData"), and the comparison.

    sage recompute_away_heights.sage <result.json> [<result.json> ...]

The local heights at p stored in regulator.local_heights are kept. The heights away from
p are recomputed with away_heights_general (which now frames Magma's output, see its
comments: the Sage interface could drop the first output line after other Magma use,
silently losing a local term). The height matrix and regulator are rebuilt, the
arithmetic side is rescaled by Reg_new / Reg_old, and the comparison and status are
redone. A result whose away data did not change is left untouched. Otherwise the file
is rewritten, with the previous version kept as <result.json>.bak.
"""
import json
import os
import shutil
import sys
from datetime import date

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
from discontinuous_groups import away_heights_general  # noqa: E402
from padic_bsd import small_rational  # noqa: E402
from sage.rings.big_oh import O


def record(z):
    r = {"str": str(z)}
    r["valuation"] = int(z.valuation()) if z != 0 else None
    pa = z.precision_absolute()
    r["precision_absolute"] = int(pa) if pa in ZZ else None
    r["precision_relative"] = int(z.precision_relative())
    return r


for path in sys.argv[1:]:
    res = json.load(open(path))
    reg = res.get("regulator", {})
    if reg.get("away_method") != "Magma LocalIntersectionData" or "comparison" not in res:
        print(f"{path}: skipped (no explicit-generator regulator with Magma away heights)")
        continue
    p = ZZ(res["case"]["p"])
    W = Qp(p, 1000)
    parse = lambda s: W(sage_eval(s, locals={"O": O}))
    R = QQ["x"]
    F = R(res["model"]["F"])
    gens = [(R(u), R(v)) for u, v in reg["generators"]]
    rk = len(gens)
    lam, lam2 = reg["auxiliary_fibres"]
    entries = [(i, j) for i in range(rk) for j in range(i, rk)]
    pairs = [(gens[i], (gens[i][0], -gens[i][1]), lam[i], lam2[i]) if i == j else (gens[i], gens[j], lam[i], lam[j])
             for i, j in entries]
    prec = max(parse(d["away"]["str"]).precision_absolute() for d in reg["local_heights"].values() if d["away"]["str"] != "0")
    prec = max(prec, 50)
    away, raw = away_heights_general(F, pairs, p, prec, magma=magma)
    raw_new = [[str(t) for t in r] for r in raw]
    if sorted(map(tuple, raw_new)) == sorted(map(tuple, reg["away_intersection_data"])):
        print(f"{path}: away data unchanged ({len(raw)} terms), left as it is")
        continue
    Hold, Hnew = {}, {}
    for (i, j), a in zip(entries, away):
        d = reg["local_heights"][f"{i},{j}"]
        hp = parse(d["at_p"]["str"])
        ho = parse(d["away"]["str"]) if d["away"]["str"] != "0" else W(0)
        sgn = -1 if i == j else 1
        Hold[i, j] = Hold[j, i] = sgn * (hp + ho)
        Hnew[i, j] = Hnew[j, i] = sgn * (hp + W(a))
        d["away"] = record(W(a))
    det = lambda H: matrix(W, rk, rk, [H[i, j] for i in range(rk) for j in range(rk)]).determinant()
    factor = det(Hnew) / det(Hold)
    index = ZZ(reg.get("index", 1))
    cmp = res["comparison"]
    lead = parse(cmp["leading_s"]["str"])
    arith = parse(cmp["arithmetic"]["str"]) * factor
    ratio = lead / arith
    r = small_rational(ratio, p)
    shutil.copy(path, path + ".bak")
    reg["value"] = record(det(Hnew) / index ** 2)
    reg["away_intersection_data"] = raw_new
    cmp["arithmetic"], cmp["ratio"] = record(arith), record(ratio)
    cmp["ratio_rational"] = str(r) if r is not None else None
    cmp["recomputed_away"] = (f"{date.today()}: heights away from p recomputed (Magma output framed; "
                              f"the earlier run had lost a line of LocalIntersectionData output)")
    one = ratio.parent()(1)
    if ratio == one:
        res["status"], res["agreement_digits"] = "match", int(ratio.precision_absolute())
    elif r is not None:
        res["status"], res["agreement_digits"] = "match_up_to_rational", int(ratio.precision_relative())
    else:
        res["status"], res["agreement_digits"] = "mismatch", int((ratio - one).valuation())
    json.dump(res, open(path, "w"), indent=1)
    print(f"{path}: away data changed; ratio {cmp['ratio_rational']}, {res['agreement_digits']} digits, status {res['status']}")
