r"""
Local intersection numbers at the bad primes from the real canonical height (plan B), with
no regular model, compared with Magma's LocalIntersectionData (patched, plan A).

    sage away_kummer.sage [--digits D] [--no-magma] <result.json> [<result.json> ...]

For each pair (P, Q, lambda, mu) of the run's height matrix (the generators of the case,
the auxiliary fibres of auxiliary_fibres, the diagonal paired with (u, -v)), the Neron
symbols of D_P - (d/2) C_lambda and D_Q - (e/2) C_mu sum to the canonical height pairing:

    -hhat(P, Q) = si + sum_q n_q log q,

with si the archimedean symbol (MyArchimedeanPart in mylid.m, built by
make_patched_lid.py) and n_q the local intersection numbers (Magma's t[2] t[3]). hhat is
Magma's Kummer-surface height pairing (Mueller-Stoll), which needs no regular model. At the
primes q not dividing 2 disc(F) the n_q are computed explicitly (y^2 = F is smooth there);
the rest, sum over the q | 2 disc(F) of n_q log q, is split into its terms by an integer
relation (pari lindep) at D digits, accepted only if the residual is below 10^-(D - 20) and
the denominators are small.

The output lists, for each pair, the n_q of both methods and whether they agree.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
REPO = os.environ.get("HYPELL_REPO", os.path.abspath(os.path.join(HERE, "..", "..", "..")))
sys.path.insert(0, REPO)
from discontinuous_groups import (auxiliary_fibres, _local_intersection_smooth,  # noqa: E402
                                  _fibre_intersection_smooth)

MYLID = os.environ.get("MYLID", os.path.join(HERE, "mylid.m"))


def explicit_good_terms(F, P, Q, lam, mu, bad):
    """{q: n_q} at the primes q not in bad where some term can be nonzero (y^2 = F smooth)."""
    R = QQ["x"]
    (uP, vP), (uQ, vQ) = [(R(u), R(v)) for u, v in (P, Q)]
    dP, dQ = ZZ(uP.degree()), ZZ(uQ.degree())
    cand = set()
    # D_P and D_Q meet at q only where x and y agree mod q: in the affine chart q divides
    # Res(u_P, v_P - v_Q) (also when u_P = u_Q, as for (P, iota P)); in the chart at
    # infinity (x' = 1/x, y' = y/x^3) the same with the reversed polynomials.
    xr = R.gen()
    w = (vP - vQ)
    w_inf = R(xr ** 3 * w(1 / xr)) if w != 0 else R(0)
    for a, b in [(uP, w), (uQ, w), (uP.reverse(), w_inf), (uQ.reverse(), w_inf)]:
        if b != 0 and a.degree() > 0:
            res_ab = QQ(a.resultant(b))
            if res_ab != 0:
                cand |= set(res_ab.numerator().prime_divisors())
    for n in [uP.resultant(uQ), uP.reverse().resultant(uQ.reverse()), uP(mu), uQ(lam), lam - mu]:
        n = QQ(n)
        if n != 0:
            cand |= set(n.numerator().prime_divisors()) | set(n.denominator().prime_divisors())
    for g in (uP, vP, uQ, vQ):
        for t in g.list():
            cand |= set(QQ(t).denominator().prime_divisors())
    out = {}
    for q in sorted(cand):
        if q in bad:
            continue
        t = (_local_intersection_smooth(q, (uP, vP), (uQ, vQ), (F, R(0), 2))
             - dQ / 2 * _fibre_intersection_smooth(q, (uP, vP), mu)
             - dP / 2 * _fibre_intersection_smooth(q, (uQ, vQ), lam)
             + dP * dQ / 2 * QQ(lam - mu).valuation(q))
        if t != 0:
            out[q] = QQ(t)
    return out


def split_logs(r, primes, digits, max_den=10**4, max_num=10**8):
    """Rationals n_q with r = sum n_q log q, or None."""
    RF = r.parent()
    eps = RF(10) ** (-(digits - 20))
    if abs(r) < eps:
        return {q: QQ(0) for q in primes}
    rel = pari([r] + [RF(q).log() for q in primes]).lindep()
    c = [ZZ(t) for t in rel]
    if c[0] == 0 or abs(c[0]) > max_den or max(abs(t) for t in c) > max_num:
        return None
    n = {q: QQ(-c[k + 1]) / c[0] for k, q in enumerate(primes)}
    if abs(r - sum(n[q] * RF(q).log() for q in primes)) > eps:
        return None
    return n


def magma_setup(F, gens):
    R = QQ["x"]
    s = (f'Attach("{MYLID}");\nP<x> := PolynomialRing(Rationals()); C := HyperellipticCurve({F});\n'
         f'J := Jacobian(C);\n')
    return s


def elt(u, v):
    return f"elt<J | {u}, {v}, {u.degree()}>"


def kummer_terms(F, pairs, digits):
    """[(-hhat - si, si, n)] for the pairs, in RealField of `digits` digits."""
    s = magma_setup(F, None) + 'print "<<BEGIN>>";\n'
    for P, Q, lam, mu in pairs:
        s += (f"PP := {elt(*P)}; QQ := {elt(*Q)};\n"
              f"si, n := MyArchimedeanPart(PP, QQ : lambda := {lam}, mu := {mu}, Precision := {digits});\n"
              f"hk := HeightPairing(PP, QQ : Precision := {digits});\n"
              'printf "%o;%o;%o\\n", -hk - si, si, n;\n')
    s += 'print "<<END>>";\n'
    out = magma.eval(s)
    if "rror" in out:
        raise RuntimeError(out[-3000:])
    lines = [l.strip() for l in out.splitlines()]
    body = [l for l in lines[lines.index("<<BEGIN>>") + 1:lines.index("<<END>>")] if l]
    assert len(body) == len(pairs), out
    RF = RealField(int(digits * 3.33))
    return [(RF(a), RF(b), ZZ(c)) for a, b, c in (l.split(";") for l in body)]


def magma_lid(F, pairs):
    """[{q: n_q}] from the patched LocalIntersectionData, or an error string per pair."""
    res = []
    for P, Q, lam, mu in pairs:
        s = (magma_setup(F, None)
             + f"S := MyLocalIntersectionData({elt(*P)}, {elt(*Q)} : lambda := {lam}, mu := {mu});\n"
             + 'print "<<BEGIN>>"; for t in S do printf "%o;%o;%o\\n", t[1], t[2], t[3]; end for; print "<<END>>";\n')
        try:
            out = magma.eval(s)
        except Exception as e:  # noqa: BLE001
            res.append(f"error: {str(e)[-300:]}")
            continue
        if "rror" in out or "<<END>>" not in out:
            msg = [l for l in out.splitlines() if "rror" in l]
            res.append("error: " + (msg[-1].strip() if msg else out[-300:]))
            continue
        lines = [l.strip() for l in out.splitlines()]
        body = [l for l in lines[lines.index("<<BEGIN>>") + 1:lines.index("<<END>>")] if l]
        d = {}
        for l in body:
            q, a, b = [QQ(sage_eval(t)) for t in l.split(";")]
            if a * b != 0:
                d[ZZ(q)] = d.get(ZZ(q), 0) + a * b
        res.append(d)
    return res


def case_pairs(res):
    R = QQ["x"]
    F = R(res["model"]["F"])
    gens = [(R(u), R(v)) for u, v in res["case"]["generators"]]
    p = ZZ(res["case"]["p"])
    rk = len(gens)
    aux = auxiliary_fibres(F, gens, p, 2 * rk)
    lam, lam2 = aux[:rk], aux[rk:]
    pairs, entries = [], []
    for i in range(rk):
        for j in range(i, rk):
            entries.append((i, j))
            if i == j:
                u, v = gens[i]
                pairs.append((gens[i], (u, -v), lam[i], lam2[i]))
            else:
                pairs.append((gens[i], gens[j], lam[i], lam[j]))
    return F, p, entries, pairs


def main():
    args = sys.argv[1:]
    digits = 120
    if "--digits" in args:
        k = args.index("--digits")
        digits = int(args[k + 1])
        del args[k:k + 2]
    use_magma = "--no-magma" not in args
    args = [a for a in args if a != "--no-magma"]
    for path in args:
        res = json.load(open(path))
        name = res["id"]
        if res["case"].get("genus", 2) != 2 or not res["case"].get("generators"):
            print(f"{name}: skipped (not genus 2 with explicit generators)", flush=True)
            continue
        F, p, entries, pairs = case_pairs(res)
        bad = sorted(set(ZZ(F.discriminant()).prime_divisors()) | {2})
        t0 = time.time()
        try:
            kt = kummer_terms(F, pairs, digits)
        except Exception as e:  # noqa: BLE001
            print(f"{name}: plan B failed in Magma: {str(e)[-400:]}", flush=True)
            continue
        tB = time.time() - t0
        t0 = time.time()
        lid = magma_lid(F, pairs) if use_magma else [None] * len(pairs)
        tA = time.time() - t0
        print(f"== {name} (p = {p}, bad = {bad}; plan B {tB:.0f}s, Magma LID {tA:.0f}s)", flush=True)
        for (i, j), (P, Q, lam, mu), (r, si, n), m in zip(entries, pairs, kt, lid):
            good = explicit_good_terms(F, P, Q, QQ(lam), QQ(mu), bad)
            RF = r.parent()
            rest = r - sum(c * RF(q).log() for q, c in good.items())
            split = split_logs(rest, bad, digits)
            if split is None:
                print(f"  pair {(i, j)}: no small relation for {float(rest):.6g} over {bad}", flush=True)
                continue
            B = {q: c for q, c in list(split.items()) + list(good.items()) if c != 0}
            line = f"  pair {(i, j)} (lam {lam}, mu {mu}, n {n}): B = {dict(sorted(B.items()))}"
            if isinstance(m, dict):
                same = all(B.get(q, 0) == m.get(q, 0) for q in set(B) | set(m))
                line += f"; Magma = {dict(sorted(m.items()))}; " + ("AGREE" if same else "DIFFER")
                if not same:
                    diff = {q: B.get(q, 0) - m.get(q, 0) for q in sorted(set(B) | set(m)) if B.get(q, 0) != m.get(q, 0)}
                    line += f" (B - Magma = {diff})"
            elif isinstance(m, str):
                line += f"; Magma {m}"
            print(line, flush=True)


main()
