# Consistency tests of the p-adic height pairing for a rank-2 result:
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
    print("%s: fibres %s, Kummer corrections %s" % (label, info["auxiliary_fibres"],
          {str(e): c for e, c in zip(entries, corr) if c}), flush=True)
    return Hc, info


def inv_point(u, v):
    u2 = R(x ** u.degree() * u(1 / x)); u2 = u2 / u2.leading_coefficient()
    v2 = R(x ** 3 * v(1 / x)) % u2
    assert (v2 ** 2 - R(x ** 6 * F(1 / x))) % u2 == 0
    return (u2, v2)


X0 = schottky(F)
H, info = heights(X0, F, gens, "original model")
reg0 = descend_to_Qp(H.determinant())[0]
print("Reg (Kummer-corrected, original model) =", reg0)
print("stored regulator                       =", res["regulator"]["value"]["str"], flush=True)

if os.environ.get("MODEL"):
    Finv = R(x ** 6 * F(1 / x))
    Hi, _ = heights(schottky(Finv), Finv, [inv_point(*P) for P in gens], "model x -> 1/x")
    reg1 = descend_to_Qp(Hi.determinant())[0]
    print("Reg (model x -> 1/x)                   =", reg1)
    print("difference of height matrices, valuations:", [(H[i, j] - Hi[i, j]).valuation() for i in range(2) for j in range(i, 2)])
    print("Reg_orig / Reg_inv =", reg0 / reg1, " small rational:", small_rational(reg0 / reg1, p), flush=True)

# bilinearity: Q = a P1 + b P2 with deg u = 2, u split over Q_p, gcd(u, F) = 1, support disjoint from P1, P2
magma.eval("R<x> := PolynomialRing(Rationals()); F := %s; J := Jacobian(HyperellipticCurve(F));" % F)
magma.eval("P1 := J![%s, %s]; P2 := J![%s, %s];" % tuple(str(t) for g in gens for t in g))
done = 0
for a, b in [(1, 1), (1, -1), (2, 1), (1, 2), (2, -1), (1, -2), (3, 1), (1, 3), (3, -1), (1, -3), (2, 3), (3, 2)]:
    magma.eval("Q := %d*P1 + %d*P2;" % (a, b))
    if magma.eval("Degree(Q[1]) eq 2 and Q[3] eq 2 and GCD(Q[1], F) eq 1") != "true":
        continue
    u, v = R(magma.eval("Q[1]")), R(magma.eval("Q[2]"))
    if sum(r[1] for r in u.change_ring(Qp(p, 20)).roots()) < 2 or any(gcd(u, g[0]) != 1 for g in gens):
        continue
    Q = (u, v)
    print("Q = %d P1 + %d P2 =" % (a, b), Q, flush=True)
    lam, lam2 = info["auxiliary_fibres"]
    cand = [t for t in auxiliary_fibres(F, gens + [Q], p, 14) if t not in list(lam) + list(lam2)]
    HQ = None
    for k, (s1, s2) in enumerate([(s1, s2) for s1 in cand for s2 in cand if s1 != s2][:12]):
        try:
            HQ, infoQ = heights(X0, F, gens + [Q], "with Q", fibres=list(lam) + [s1] + list(lam2) + [s2])
            break
        except Exception as err:
            print("   fibres (%s, %s) failed:" % (s1, s2), str(err).strip().splitlines()[-1][:120], flush=True)
    if HQ is None:
        continue
    pred = a ** 2 * HQ[0, 0] + 2 * a * b * HQ[0, 1] + b ** 2 * HQ[1, 1]
    print("   h(Q,Q) - pred: valuation", (HQ[2, 2] - pred).valuation(), " (precision", HQ[2, 2].precision_absolute(), ")")
    print("   h(P1,Q) - pred: valuation", (HQ[0, 2] - a * HQ[0, 0] - b * HQ[0, 1]).valuation())
    print("   h(P2,Q) - pred: valuation", (HQ[1, 2] - a * HQ[0, 1] - b * HQ[1, 1]).valuation())
    print("   same P1,P2 block as before:", [(HQ[i, j] - H[i, j]).valuation() for i in range(2) for j in range(i, 2)], flush=True)
    W = HQ.base_ring()
    h11 = (HQ[0, 2] - b * HQ[0, 1]) / a
    D = descend_to_Qp(h11 - H[0, 0])[0]
    print("   h11 from bilinearity - stored h11 =", D, flush=True)
    Kp = D.parent()
    for nm, lg in [("log 2", Kp(2).log()), ("log 31", Kp(31).log())]:
        print("      / %s = %s  (small rational: %s)" % (nm, D / lg, small_rational(D / lg, p)))
    rel = pari([D.lift() % p ** 14, Kp(2).log().lift() % p ** 14, Kp(31).log().lift() % p ** 14, p ** 14]).lindep()
    print("      13-adic relation (D, log2, log31, 13^14):", rel)
    Hn = copy(H); Hn[0, 0] = h11
    ratio_old = Kp(sage_eval(res["comparison"]["ratio"]["str"], locals={"O": O}))
    new_ratio = ratio_old * descend_to_Qp(H.determinant())[0] / descend_to_Qp(Hn.determinant())[0]
    print("   ratio with this h11:", new_ratio, " small rational:", small_rational(new_ratio, p),
          " period ratio:", res["comparison"].get("period_ratio"), flush=True)
    # basis {Q, P2}: index |a| in <P1, P2>, so det = a^2 Reg
    regQ = descend_to_Qp(HQ.matrix_from_rows_and_columns([2, 1], [2, 1]).determinant())[0] / a ** 2
    ratio_Q = ratio_old * descend_to_Qp(H.determinant())[0] / regQ
    print("   basis {Q, P2}: Reg =", regQ)
    print("   basis {Q, P2}: ratio =", ratio_Q, " small rational:", small_rational(ratio_Q, p), flush=True)
    done += 1
    if done == 2:
        break
