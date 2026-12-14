# Recompute the comparison of a finished run after a change of the Tamagawa product,
# from the stored leading coefficient and arithmetic side (no new computation).
import json, sys, shutil
sys.path.insert(0, '/home/masdeu/bsd_g3')
from padic_bsd import small_rational
from sage.rings.big_oh import O
cand = json.load(open(sys.argv[1]))
cand = cand["candidates"] if isinstance(cand, dict) else cand
new = next(c for c in cand if c["id"] == "X0-41-tw-4_p41")
def rec(z):
    r = {"str": str(z)}
    r["valuation"] = int(z.valuation()) if z != 0 else None
    r["precision_absolute"] = int(z.precision_absolute()); r["precision_relative"] = int(z.precision_relative())
    return r
for path in sys.argv[2:]:
    shutil.copy(path, path + ".before_c2")
    res = json.load(open(path))
    p = ZZ(res["case"]["p"]); R = Qp(p, 400)
    parse = lambda s: R(sage_eval(s, locals={"O": O}))
    old_tam = QQ(res["case"]["tamagawa_product"]); new_tam = QQ(new["tamagawa_product"])
    cmp = res["comparison"]
    lead = parse(cmp["leading_s"]["str"]); arith_old = parse(cmp["arithmetic"]["str"])
    arith = arith_old * (new_tam / old_tam)
    ratio = lead / arith
    assert ratio * (new_tam / old_tam) == parse(cmp["ratio"]["str"]), "stored ratio inconsistent"
    r = small_rational(ratio, p)
    cmp["arithmetic"] = rec(arith); cmp["ratio"] = rec(ratio)
    cmp["ratio_rational"] = str(r) if r is not None else None
    cmp["recomputed"] = (f"2026-12-14: comparison recomputed from the stored leading_s and arithmetic side "
                         f"after the Tamagawa product changed from {old_tam} to {new_tam} (c_2 = 8)")
    for k in ("tamagawa_product", "bsd_note", "unknown_factor"):
        res["case"][k] = new[k]
    if res.get("status") == "match_up_to_rational":
        res["agreement_digits"] = int(ratio.precision_relative())
    json.dump(res, open(path, "w"), indent=1)
    print(path, "ratio_rational", cmp["ratio_rational"], "digits", res.get("agreement_digits"), "status", res["status"])
