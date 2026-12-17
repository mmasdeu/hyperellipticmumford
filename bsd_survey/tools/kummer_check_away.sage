r"""
Check, and correct, the heights away from p of genus-2 results with explicit generators
against Magma's Kummer-surface heights.

    sage kummer_check_away.sage [--write] <result.json> [<result.json> ...]

For each pair (P, Q, lambda, mu) of the height matrix, Magma's
HeightPairing(P, Q : lambda, mu, UseArakelov) is the sum of the archimedean term and the
local intersections of LocalIntersectionData (the terms used for the heights away from p),
while HeightPairing(P, Q) without UseArakelov is computed on the Kummer surface (Mueller and
Stoll), without regular models. Their difference is sum_q delta_q log q, where delta_q is the
error in Magma's local intersection at q. LocalIntersectionData was found to be wrong at
q = 2 on y^2 = F (N1022-1 at p = 7: 3 instead of 0 in h(P1, P1); its terms at 2 change
under x -> 1/x), so the difference is written as an integer combination of the logs of the
bad primes (LLL), the local terms are corrected, and the height matrix, regulator and
comparison are redone as in recompute_away_heights.sage.

Without --write only a report is printed. With --write a corrected result is rewritten,
keeping <result.json>.bak, and comparison.kummer_check records the corrections; a result that
agrees gets comparison.kummer_check with no corrections (no .bak).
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

PREC = 60   # decimal digits of the real heights


def record(z):
    r = {"str": str(z)}
    r["valuation"] = int(z.valuation()) if z != 0 else None
    pa = z.precision_absolute()
    r["precision_absolute"] = int(pa) if pa in ZZ else None
    r["precision_relative"] = int(z.precision_relative())
    return r


def real_differences(F, gens, pairs):
    """[(Arakelov - Kummer) height pairing] for each (i, j, lam, mu) in pairs."""
    s = (f"P<x> := PolynomialRing(Rationals()); C := HyperellipticCurve({F}); J := Jacobian(C);\n"
         f"G := [{', '.join(f'elt<J | {u}, {v}, {u.degree()}>' for u, v in gens)}];\n"
         'print "<<BEGIN>>";\n')
    for i, j, l, m in pairs:
        P, Q = f"G[{i + 1}]", (f"-G[{i + 1}]" if i == j else f"G[{j + 1}]")
        s += (f"A := HeightPairing({P}, {Q} : lambda := {l}, mu := {m}, UseArakelov := true, "
              f"Precision := {PREC});\nK := HeightPairing({P}, {Q} : Precision := {PREC});\n"
              'printf "%o\\n", A - K;\n')
    s += 'print "<<END>>";\n'
    out = magma.eval(s)
    if "rror" in out:
        raise RuntimeError(out)
    lines = [l.strip() for l in out.splitlines()]
    body = [l for l in lines[lines.index("<<BEGIN>>") + 1:lines.index("<<END>>")] if l]
    assert len(body) == len(pairs), out
    RF = RealField(int(PREC * 3.3))
    return [RF(t) for t in body]


def as_log_combination(d, primes):
    """Integers (c_q) with d = sum c_q log q, or None."""
    RF = d.parent()
    if abs(d) < RF(10) ** (-PREC // 2):
        return {q: 0 for q in primes}
    v = [d] + [RF(q).log() for q in primes]
    rel = pari(v).lindep()
    c = [ZZ(t) for t in rel]
    if c[0] == 0 or any(t % c[0] for t in c[1:]):
        return None
    cs = {q: -c[k + 1] // c[0] for k, q in enumerate(primes)}
    if abs(d - sum(cs[q] * RF(q).log() for q in primes)) > RF(10) ** (-PREC // 2) or max(map(abs, cs.values())) > 1000:
        return None
    return cs


write = "--write" in sys.argv
for path in [a for a in sys.argv[1:] if a != "--write"]:
    res = json.load(open(path))
    reg = res.get("regulator", {})
    if (reg.get("away_method") != "Magma LocalIntersectionData" or "comparison" not in res
            or res["case"].get("genus", 2) != 2):
        print(f"{path}: skipped (not a genus-2 explicit-generator result with Magma away heights)", flush=True)
        continue
    if "kummer_check" in res["comparison"]:
        # the stored away heights are already checked (and corrected): a second pass
        # would compare fresh Magma terms with them and apply the corrections twice
        print(f"{path}: already checked on {res['comparison']['kummer_check']['date']}, skipped", flush=True)
        continue
    p = ZZ(res["case"]["p"])
    R = QQ["x"]
    F = R(res["model"]["F"])
    gens = [(R(u), R(v)) for u, v in reg["generators"]]
    rk = len(gens)
    lam, lam2 = reg["auxiliary_fibres"]
    entries = [(i, j) for i in range(rk) for j in range(i, rk)]
    pairs = [(i, j, lam[i], lam2[i]) if i == j else (i, j, lam[i], lam[j]) for i, j in entries]
    try:
        diffs = real_differences(F, gens, pairs)
    except Exception as e:
        print(f"{path}: Magma failed: {str(e)[-300:]}", flush=True)
        continue
    primes = sorted(set(ZZ(F.discriminant()).prime_divisors()) | {2})
    corr = [as_log_combination(d, primes) for d in diffs]
    if any(c is None for c in corr):
        print(f"{path}: differences {[f'{float(d):.3g}' for d in diffs]} are not combinations of log q, q in {primes}", flush=True)
        continue
    corr = [{q: c for q, c in cs.items() if c} for cs in corr]
    if not any(corr):
        print(f"{path}: Magma's local terms agree with the Kummer heights", flush=True)
        if write and "kummer_check" not in res["comparison"]:
            # only a marker is added: no .bak
            res["comparison"]["kummer_check"] = {"date": str(date.today()), "corrections": [],
                                                 "note": "Magma's local terms agree with the Kummer-surface heights"}
            json.dump(res, open(path, "w"), indent=1)
        continue
    # Magma's sum of the local terms t_q log q is too large by -d, so t_q -> t_q + c_q.
    W = Qp(p, 1000)
    parse = lambda s: W(sage_eval(s, locals={"O": O}))
    Hold, Hnew = {}, {}
    for k, (i, j) in enumerate(entries):
        d = reg["local_heights"][f"{i},{j}"]
        hp = parse(d["at_p"]["str"])
        ho = parse(d["away"]["str"]) if d["away"]["str"] != "0" else W(0)
        assert p not in corr[k], f"correction at p itself: {corr[k]}"
        hn = ho - sum(c * W(q).log() for q, c in corr[k].items())
        sgn = -1 if i == j else 1
        Hold[i, j] = Hold[j, i] = sgn * (hp + ho)
        Hnew[i, j] = Hnew[j, i] = sgn * (hp + hn)
        d["away"] = record(hn)
    det = lambda H: matrix(W, rk, rk, [H[i, j] for i in range(rk) for j in range(rk)]).determinant()
    cmp = res["comparison"]
    lead = parse(cmp["leading_s"]["str"])
    arith = parse(cmp["arithmetic"]["str"]) * det(Hnew) / det(Hold)
    ratio = lead / arith
    r = small_rational(ratio, p)
    one = ratio.parent()(1)
    if ratio == one:
        status, digits = "match", int(ratio.precision_absolute())
    elif r is not None:
        status, digits = "match_up_to_rational", int(ratio.precision_relative())
    else:
        status, digits = "mismatch", int((ratio - one).valuation())
    desc = "; ".join(f"pair {entries[k]}: " + ", ".join(f"{c:+d} at {q}" for q, c in cs.items())
                     for k, cs in enumerate(corr) if cs)
    print(f"{path}: corrected local terms ({desc}); was {res['status']}, now ratio {r}, {digits} digits, {status}", flush=True)
    if not write:
        continue
    shutil.copy(path, path + ".bak")
    index = ZZ(reg.get("index", 1))
    reg["value"] = record(det(Hnew) / index ** 2)
    cmp["arithmetic"], cmp["ratio"] = record(arith), record(ratio)
    cmp["ratio_rational"] = str(r) if r is not None else None
    cmp["kummer_check"] = {
        "date": str(date.today()),
        "corrections": [{"pair": list(entries[k]), "terms": {str(q): int(c) for q, c in cs.items()}}
                        for k, cs in enumerate(corr) if cs],
        "note": ("Magma's LocalIntersectionData corrected so that its Arakelov height pairing equals "
                 "the Kummer-surface height pairing (see bsd_survey/tools/kummer_check_away.sage)"),
    }
    res["status"], res["agreement_digits"] = status, digits
    json.dump(res, open(path, "w"), indent=1)
