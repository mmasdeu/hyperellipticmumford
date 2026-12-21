#!/usr/bin/env python3
"""Merge results/*.json into bsd_results.json, the database behind the website.

    python3 collect.py [results_dir] [output]
"""

import json
import math
import re
import sys
from collections import Counter
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
MAX_HEIGHT = 10 ** 4


def parse_padic(s, p):
    """Parse Sage's printing of a p-adic number into (x, N) with x mod p^N.

    Returns x as a Fraction whose denominator is a power of p.
    """
    if not s:
        return None
    m = re.search(r"O\((\d+)(?:\^(-?\d+))?\)", s)
    if not m:
        return None
    N = int(m.group(2)) if m.group(2) is not None else 1
    body = s[:m.start()].strip().rstrip("+").strip()
    x = Fraction(0)
    if body:
        # Terms look like c, p, c*p, p^e, c*p^e (e possibly negative).
        for term in body.split(" + "):
            term = term.strip()
            c, _, power = term.rpartition("*") if "*" in term else ("1", "", term)
            base, _, e = power.partition("^")
            x += int(c) * Fraction(int(base)) ** (int(e) if e else 1)
    return x, N


def best_small_rational(s, p, max_height=MAX_HEIGHT):
    """Small-height rational agreeing best with the p-adic number s.

    Returns (r, digits, excess), where r agrees with s modulo p^digits and
    excess = digits - 2 log_p(height(r)) measures how significant the
    agreement is (a random p-adic number agrees with some rational of height
    h to about 2 log_p(h) digits).
    """
    parsed = parse_padic(s, p)
    if parsed is None:
        return None
    x, N = parsed
    v = 0
    if x != 0:
        # strip the power of p (ratios may have negative valuation), reconstruct the unit
        num, den = x.numerator, x.denominator
        while num % p == 0:
            num //= p
            v += 1
        while den % p == 0:
            den //= p
            v -= 1
        x = Fraction(num, den)
    best = _best_unit(x, N - v, p, max_height)
    if best is None:
        return None
    r, digits, excess = best
    return (r * Fraction(p) ** v, digits, excess)


def _best_unit(x, N, p, max_height):
    best = None
    for k in range(N, 0, -1):
        mod = p ** k
        # x modulo p^k as an integer (x is p-integral here, ratios are units)
        if x.denominator % p == 0:
            return None
        a0 = x.numerator * pow(x.denominator, -1, mod) % mod
        # rational reconstruction: a / b = a0 mod p^k with |a|, |b| small
        r0, r1, s0, s1 = mod, a0, 0, 1
        bound = math.isqrt(mod // 2)
        while r1 > bound:
            q = r0 // r1
            r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
        if s1 == 0:
            continue
        r = Fraction(r1, s1)
        h = max(abs(r.numerator), abs(r.denominator))
        if h > max_height:
            continue
        # digits of agreement of x with r, capped at the precision N
        diff = x - r
        if diff == 0:
            digits = N
        else:
            num, den = diff.numerator, diff.denominator
            v = 0
            while num % p == 0:
                num //= p
                v += 1
            while den % p == 0:
                den //= p
                v -= 1
            digits = min(v, N)
        excess = digits - 2 * math.log(h, p) if h > 1 else digits
        if best is None or excess > best[2]:
            best = (r, digits, excess)
    return best


def summary_row(r):
    case = r.get("case", {})
    cmp = r.get("comparison", {})
    p = case.get("p")
    ratio_str = (cmp.get("ratio") or {}).get("str")
    best = best_small_rational(ratio_str, p) if ratio_str and p else None
    ez_str = (cmp.get("exceptional_zero_ratio") or {}).get("str")
    ez_best = best_small_rational(ez_str, p) if ez_str and p else None
    return {
        "id": r["id"],
        "label": case.get("label"),
        "p": case.get("p"),
        "N": case.get("N"),
        "mw_rank": case.get("mw_rank"),
        "status": r.get("status"),
        "reason": r.get("reason") or r.get("error"),
        "ratio": (cmp.get("ratio") or {}).get("str"),
        "ratio_rational": cmp.get("ratio_rational"),
        "exceptional_zero_rational": cmp.get("exceptional_zero_rational"),
        "agreement_digits": r.get("agreement_digits"),
        "ratio_precision": (cmp.get("ratio") or {}).get("precision_absolute"),
        "closest_rational": str(best[0]) if best else None,
        "closest_rational_digits": best[1] if best else None,
        "closest_rational_excess_digits": round(best[2], 1) if best else None,
        "exceptional_zero_closest_rational": str(ez_best[0]) if ez_best else None,
        "exceptional_zero_digits": ez_best[1] if ez_best else None,
        "total_seconds": round(sum(r.get("timings", {}).values()), 1),
    }


def main():
    results_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results"
    output = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "bsd_results.json"
    records = []
    for path in sorted(results_dir.glob("*.json")):
        records.append(json.loads(path.read_text()))
    records.sort(key=lambda r: (r.get("case", {}).get("N", 0), r["id"]))
    envs = {json.dumps(r.get("environment", {}), sort_keys=True) for r in records if "environment" in r}
    params = {json.dumps({k: v for k, v in r.get("parameters", {}).items()
                          if k in ("bits", "seed")}, sort_keys=True) for r in records}
    candidates = json.loads((HERE / "data" / "candidates.json").read_text())
    db = {
        "title": "Exceptional-zero p-adic BSD checks for genus-two Jacobians",
        "formula": ("[s^(2k)] L_p(A,s) = L_p-invariant * Reg_p(A/Q) * #Sha * prod c_l "
                    "/ #A(Q)_tors^2, with k = rank/2 + 1"),
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "lmfdb_snapshot_downloaded": candidates["snapshot_downloaded"],
        "selection": candidates["selection"],
        "parameters": [json.loads(p) for p in sorted(params)],
        "environments": [json.loads(e) for e in sorted(envs)],
        "status_counts": dict(Counter(r.get("status") for r in records)),
        "summary": [summary_row(r) for r in records],
        "results": records,
    }
    output.write_text(json.dumps(db, indent=1))
    print(f"{len(records)} results -> {output}")
    print(db["status_counts"])


if __name__ == "__main__":
    main()
