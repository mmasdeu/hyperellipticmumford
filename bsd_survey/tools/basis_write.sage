# (basis_write.sage: as basis_change.sage, and writes the result for the first basis to $WRITE;
#  $BASIS="a,b;c,d" chooses the basis {aP1 + bP2, cP1 + dP2})
# (basis_change.sage) Recompute the regulator on a unimodular basis whose points avoid fields
# ramified at 2 and double roots. Consistency tests of the p-adic height pairing for a rank-2 result:
#   1. bilinearity: h(Q, Q) for Q = a P1 + b P2 against a^2 h11 + 2ab h12 + b^2 h22;
#   2. model independence: the height matrix on y^2 = x^6 F(1/x) (a different Schottky
#      uniformization, so a different computation at p) against the original one.
# The heights away from p are corrected with the Kummer-surface heights first (as in
# tools/kummer_check_away.sage), so a remaining defect is in the local heights at p.
#
#   sage height_consistency.sage <result.json> [bits]
import json, sys, os
sys.path.insert(0, os.path.expanduser("~/bsd_g3"))
from discontinuous_groups import MumfordCurve_from_polynomial, height_matrix_cyclotomic, auxiliary_fibres
from padic_bsd import schottky_fields, descend_to_Qp, small_rational
from sage.rings.big_oh import O

path = sys.argv[1]
bits = int(sys.argv[2]) if len(sys.argv) > 2 else 53
res = json.load(open(path))
p = ZZ(res["case"]["p"]); digits = ZZ(ceil(bits / RR(p).log(2)))
R = QQ["x"]; x = R.gen()
F = R(res["model"]["F"])
gens = [(R(u), R(v)) for u, v in res["regulator"]["generators"]]
PREC = 60
primes = sorted(set(ZZ(F.discriminant()).prime_divisors()) | {2})
print("== %s  p = %s  bad primes %s" % (os.path.basename(path), p, primes), flush=True)


def melt(F, P):
    u, v = P
    return "elt<J | %s, %s, %s>" % (u, v, u.degree())


def kummer_corrections(F, pairs):
    """For each (P, Q, s, t): integers c_q with (Arakelov - Kummer) = sum c_q log q."""
    s = "P<x> := PolynomialRing(Rationals()); C := HyperellipticCurve(%s); J := Jacobian(C);\n" % F
    s += 'print "<<BEGIN>>";\n'
    for P, Q, l, mu in pairs:
        s += ("A := HeightPairing(%s, %s : lambda := %s, mu := %s, UseArakelov := true, Precision := %d);\n"
              "K := HeightPairing(%s, %s : Precision := %d);\nprintf \"%%o\\n\", A - K;\n"
              % (melt(F, P), melt(F, Q), l, mu, PREC, melt(F, P), melt(F, Q), PREC))
    s += 'print "<<END>>";\n'
    out = magma.eval(s)
    lines = [l.strip() for l in out.splitlines()]
    body = [l for l in lines[lines.index("<<BEGIN>>") + 1:lines.index("<<END>>")] if l]
    RF = RealField(int(PREC * 3.3))
    res = []
    for t in body:
        d = RF(t)
        if abs(d) < RF(10) ** (-PREC // 2):
            res.append({}); continue
        rel = pari([d] + [RF(q).log() for q in primes]).lindep()
        c = [ZZ(a) for a in rel]
        assert c[0] != 0 and all(a % c[0] == 0 for a in c[1:]), (t, c)
        cs = {q: -c[k + 1] // c[0] for k, q in enumerate(primes)}
        assert abs(d - sum(cs[q] * RF(q).log() for q in primes)) < RF(10) ** (-PREC // 2)
        res.append({q: v for q, v in cs.items() if v})
    return res


def schottky(FF):
    fields = schottky_fields(FF, p, digits)
    L, Cp, e = fields["base"], fields["Cp"], fields["e"]
    m = e * digits
    X = MumfordCurve_from_polynomial(FF.change_ring(L), base=L, Cp=Cp, ncpus=1)
    X.initialize_groups(m)
    return X, L, m


def heights(XLm, FF, gg, label, fibres=None):
    """Kummer-corrected p-adic height matrix of the points gg on y^2 = FF."""
    X, L, m = XLm
    H, info = height_matrix_cyclotomic(X, L, m, FF, gg, magma=magma, fibres=fibres)
    rk = len(gg)
    lam, lam2 = info["auxiliary_fibres"]
    entries = [(i, j) for i in range(rk) for j in range(i, rk)]
    pairs = [(gg[i], (gg[i][0], -gg[i][1]), lam[i], lam2[i]) if i == j else (gg[i], gg[j], lam[i], lam[j])
             for i, j in entries]
    corr = kummer_corrections(FF, pairs)
    Hc = copy(H)
    for (i, j), cs in zip(entries, corr):
        delta = sum(c * H.base_ring()(q).log() for q, c in cs.items()) if cs else 0
        sgn = -1 if i == j else 1
        Hc[i, j] = H[i, j] - sgn * delta
        Hc[j, i] = Hc[i, j]
    info["kummer_corrections"] = corr
    print("%s: fibres %s, Kummer corrections %s" % (label, info["auxiliary_fibres"],
          {str(e): c for e, c in zip(entries, corr) if c}), flush=True)
    return Hc, info


def inv_point(u, v):
    u2 = R(x ** u.degree() * u(1 / x)); u2 = u2 / u2.leading_coefficient()
    v2 = R(x ** 3 * v(1 / x)) % u2
    assert (v2 ** 2 - R(x ** 6 * F(1 / x))) % u2 == 0
    return (u2, v2)



def kind(u):
    D = u.discriminant()
    if D == 0: return "double"
    if D.is_square(): return "rational"
    n = ZZ(D.numerator() * D.denominator())   # same square class as D
    k = n.valuation(2); m = n // 2 ** k
    return "ram2" if (k % 2 == 1 or m % 4 == 3) else "unram2"

magma.eval("R<x> := PolynomialRing(Rationals()); F := %s; J := Jacobian(HyperellipticCurve(F));" % F)
magma.eval("P1 := J![%s, %s]; P2 := J![%s, %s];" % tuple(str(t) for g in gens for t in g))
print("generators:", [(g, kind(g[0])) for g in gens], flush=True)
good = {}
for a in range(-6, 7):
    for b in range(-6, 7):
        if (a, b) == (0, 0) or gcd(a, b) != 1 or (a < 0 or (a == 0 and b < 0)):
            continue
        magma.eval("Q := %d*P1 + %d*P2;" % (a, b))
        if magma.eval("Degree(Q[1]) eq 2 and Q[3] eq 2 and GCD(Q[1], F) eq 1") != "true":
            continue
        u, v = R(magma.eval("Q[1]")), R(magma.eval("Q[2]"))
        if kind(u) not in ("unram2", "rational") or sum(r[1] for r in u.change_ring(Qp(p, 20)).roots()) < 2:
            continue
        good[a, b] = (u, v)
print("good points:", sorted(good), flush=True)
det = lambda k1, k2: abs(k1[0] * k2[1] - k1[1] * k2[0])
bases = sorted([(k1, k2) for k1 in good for k2 in good if k1 < k2 and det(k1, k2) != 0
                and gcd(good[k1][0], good[k2][0]) == 1],
               key=lambda kk: (det(*kk), max(abs(t) for k in kk for t in k)))
if os.environ.get("BASIS"):
    # a chosen basis, e.g. BASIS="1,-1;1,2" for {P1 - P2, P1 + 2 P2}
    bases = [tuple(tuple(int(t) for t in k.split(",")) for k in os.environ["BASIS"].split(";"))]
print("bases (index):", [(kk, det(*kk)) for kk in bases[:6]], flush=True)
X0 = schottky(F)
Kp = Qp(p, 40)
ratio_old = Kp(sage_eval(res["comparison"]["ratio"]["str"], locals={"O": O}))
reg_old = Kp(sage_eval(res["regulator"]["value"]["str"], locals={"O": O}))
done = 0
for k1, k2 in bases:
    G = [good[k1], good[k2]]
    print("basis", k1, k2, "index", det(k1, k2), G, flush=True)
    cand = auxiliary_fibres(F, G, p, 10)
    Hn = None
    for s1, s2, s3, s4 in [tuple(cand[i] for i in idx) for idx in [(0, 1, 2, 3), (0, 1, 4, 5), (2, 3, 4, 5), (0, 2, 1, 3), (4, 5, 6, 7), (6, 7, 8, 9)]]:
        try:
            Hn, infon = heights(X0, F, G, "new basis", fibres=[s1, s2, s3, s4])
            break
        except Exception as err:
            print("   fibres %s failed: %s" % ((s1, s2, s3, s4), str(err).strip().splitlines()[-1][:120]), flush=True)
    if Hn is None:
        continue
    reg_new = descend_to_Qp(Hn.determinant())[0]
    ratio = ratio_old * reg_old / Kp(reg_new) * det(k1, k2) ** 2
    print("   Reg new =", reg_new)
    print("   Reg old =", reg_old)
    print("   ratio =", ratio, " small rational:", small_rational(ratio, p), flush=True)
    if os.environ.get("WRITE"):
        from datetime import date
        def rec(z):
            r = {"str": str(z)}
            try:
                r["valuation"] = int(z.valuation()) if z != 0 else None
                r["precision_absolute"] = int(z.precision_absolute()); r["precision_relative"] = int(z.precision_relative())
            except Exception:
                pass
            return r
        d0 = det(k1, k2)
        reg = res["regulator"]
        index_old = ZZ(reg.get("index", 1)); index_new = index_old * d0
        reg_val = Kp(reg_new) / index_new ** 2
        ratio_w = ratio_old * reg_old / reg_val
        r = small_rational(ratio_w, p)
        entries = [(0, 0), (0, 1), (1, 1)]
        corr = infon["kummer_corrections"]
        W = Hn.base_ring()
        reg["generators_original"] = reg["generators"]
        reg["generators_change_of_basis"] = [list(map(int, k1)), list(map(int, k2))]
        reg["generators_change_note"] = ("the original generators give p-adic heights that are not bilinear (a generator "
                                         "over a field ramified at 2 or with a double root); new basis of index %s" % d0)
        reg["generators"] = [[str(u), str(v)] for u, v in G]
        reg["index"] = int(index_new)
        reg["value"] = rec(reg_val)
        reg["height_matrix"] = [[rec(c) for c in row] for row in Hn.rows()]
        reg["auxiliary_fibres"] = [[int(t) for t in l] for l in infon["auxiliary_fibres"]]
        reg["local_heights"] = {"%d,%d" % e: {"at_p": rec(infon["entries"][e]["at_p"]),
                                              "away": rec(W(infon["entries"][e]["away"]) - sum(c * W(q).log() for q, c in cs.items()))}
                                for e, cs in zip(entries, corr)}
        reg["away_intersection_data"] = [[str(t) for t in row] for row in infon["away_raw"]]
        cmp = res["comparison"]
        cmp["arithmetic"] = rec(Kp(sage_eval(cmp["arithmetic"]["str"], locals={"O": O})) * reg_val / reg_old)
        cmp["ratio"] = rec(ratio_w)
        cmp["ratio_rational"] = str(r) if r is not None else None
        cmp["kummer_check"] = {"date": str(date.today()),
                               "corrections": [{"pair": list(e), "terms": {str(q): int(c) for q, c in cs.items()}}
                                               for e, cs in zip(entries, corr) if cs],
                               "note": "new generator basis; local terms checked against the Kummer-surface heights"}
        if ratio_w == 1:
            res["status"], res["agreement_digits"] = "match", int(ratio_w.precision_absolute())
        elif r is not None:
            res["status"], res["agreement_digits"] = "match_up_to_rational", int(ratio_w.precision_relative())
        else:
            res["status"], res["agreement_digits"] = "mismatch", int((ratio_w - 1).valuation())
        res.setdefault("notes", []).append("regulator recomputed on the basis %s, %s of index %s (basis_write.sage, %s)"
                                           % (k1, k2, d0, date.today()))
        json.dump(res, open(os.environ["WRITE"], "w"), indent=1)
        print("   written", os.environ["WRITE"], res["status"], cmp["ratio_rational"], res["agreement_digits"], flush=True)
        break
    done += 1
    if done == 2:
        break
