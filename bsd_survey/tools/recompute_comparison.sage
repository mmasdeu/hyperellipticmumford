r"""
Redo the comparison of finished run_case.sage results after a change of the BSD constants
(Tamagawa product, analytic Sha or torsion) in data/*candidates.json, from the stored
leading coefficient and arithmetic side. Nothing else is recomputed.

    sage recompute_comparison.sage <candidates.json> <case id> <result.json> [<result.json> ...] [--note TEXT]

Each result file is rewritten; the previous version is kept as <result.json>.bak. The
fields tamagawa_product, analytic_sha, torsion_order, bsd_note and unknown_factor of the
embedded case are replaced by those of the candidates file, and comparison.recomputed
records the change.
"""
import json
import os
import shutil
import sys
from datetime import date

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
from padic_bsd import small_rational  # noqa: E402
from sage.rings.big_oh import O

argv = sys.argv[1:]
note = None
if "--note" in argv:
    k = argv.index("--note")
    note = argv[k + 1]
    argv = argv[:k] + argv[k + 2:]
cand_path, cid, paths = argv[0], argv[1], argv[2:]
cands = json.load(open(cand_path))
cands = cands["candidates"] if isinstance(cands, dict) else cands
new = next(c for c in cands if c["id"] == cid)


def record(z):
    r = {"str": str(z)}
    r["valuation"] = int(z.valuation()) if z != 0 else None
    r["precision_absolute"] = int(z.precision_absolute())
    r["precision_relative"] = int(z.precision_relative())
    return r


def constant(case):
    return QQ(case["tamagawa_product"]) * QQ(case["analytic_sha"]) / QQ(case["torsion_order"]) ** 2


for path in paths:
    res = json.load(open(path))
    assert res["id"] == cid, f"{path} is not a result for {cid}"
    shutil.copy(path, path + ".bak")
    p = ZZ(res["case"]["p"])
    R = Qp(p, 1000)
    parse = lambda s: R(sage_eval(s, locals={"O": O}))
    old_c, new_c = constant(res["case"]), constant(new)
    cmp = res["comparison"]
    lead = parse(cmp["leading_s"]["str"])
    arith = parse(cmp["arithmetic"]["str"]) * (new_c / old_c)
    ratio = lead / arith
    assert ratio * (new_c / old_c) == parse(cmp["ratio"]["str"]), "the stored ratio does not match leading_s / arithmetic"
    r = small_rational(ratio, p)
    cmp["arithmetic"], cmp["ratio"] = record(arith), record(ratio)
    cmp["ratio_rational"] = str(r) if r is not None else None
    cmp["recomputed"] = (f"{date.today()}: comparison recomputed from the stored leading_s and arithmetic side after "
                         f"Tamagawa * Sha / tors^2 changed from {old_c} to {new_c}" + (f" ({note})" if note else ""))
    for k in ("tamagawa_product", "analytic_sha", "torsion_order", "bsd_note", "unknown_factor"):
        if k in new:
            res["case"][k] = new[k]
    if res.get("status") in ("match", "match_up_to_rational"):
        res["status"] = "match" if ratio == 1 else "match_up_to_rational"
        res["agreement_digits"] = int(ratio.precision_absolute() if ratio == 1 else ratio.precision_relative())
    json.dump(res, open(path, "w"), indent=1)
    print(f"{path}: ratio {cmp['ratio_rational']}, {res.get('agreement_digits')} digits, status {res['status']}")
