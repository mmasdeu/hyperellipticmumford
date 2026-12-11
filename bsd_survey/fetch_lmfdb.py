#!/usr/bin/env python3
"""Fetch genus-two curves from the LMFDB and select p-adic BSD test cases.

A test case is a pair (curve, p) where
  * Jac(C) is simple over Q and of GL2-type, so Jac(C) ~ A_f for a weight-two
    newform f of level N with quadratic coefficients, and cond(Jac C) = N^2;
  * p is odd and divides N exactly once (p^2 exactly divides the conductor);
  * the bad Euler factor of Jac(C) at p is (1 - T)^2, i.e. a_p(f) = +1 and the
    reduction at p is split purely toric (an exceptional zero for each f^sigma).

Usage:
    python3 fetch_lmfdb.py            # download the snapshot, then select
    python3 fetch_lmfdb.py --offline  # only redo the selection from the snapshot

Outputs (in data/):
    lmfdb_g2c_snapshot.json  raw API records, the query used and the download time
    candidates.json          one entry per (curve, p) test case
"""

import argparse
import json
import math
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

API = "https://www.lmfdb.org/api/g2c_curves/"
FIELDS = [
    "label", "class", "cond", "eqn", "end_alg", "geom_end_alg", "bad_primes",
    "bad_lfactors", "mw_rank", "mw_rank_proved", "analytic_rank",
    "analytic_rank_proved", "torsion_order", "torsion_subgroup",
    "tamagawa_product", "analytic_sha", "root_number", "st_group",
    "is_simple_geom",
]
QUERY = {"is_gl2_type": "T", "is_simple_base": "T"}
PAGE = 100

DATA = Path(__file__).resolve().parent / "data"
SNAPSHOT = DATA / "lmfdb_g2c_snapshot.json"
CANDIDATES = DATA / "candidates.json"


def fetch_all():
    records = []
    offset = 0
    while True:
        params = dict(QUERY, _format="json", _limit=PAGE, _offset=offset,
                      _fields=",".join(FIELDS))
        url = API + "?" + urllib.parse.urlencode(params)
        for attempt in range(5):
            try:
                with urllib.request.urlopen(url, timeout=120) as resp:
                    page = json.load(resp)
                break
            except Exception as e:  # network hiccup: back off and retry
                print(f"retry {attempt} at offset {offset}: {e}", file=sys.stderr)
                time.sleep(10 * (attempt + 1))
        else:
            raise RuntimeError(f"could not fetch offset {offset}")
        data = page["data"]
        records.extend(data)
        print(f"offset {offset}: {len(data)} records", file=sys.stderr)
        if len(data) < PAGE:
            break
        offset += PAGE
        time.sleep(1)  # be polite to the LMFDB
    for r in records:
        r.pop("id", None)
    records.sort(key=lambda r: (r["cond"], r["label"]))
    return {
        "source": API,
        "query": QUERY,
        "fields": FIELDS,
        "downloaded": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "count": len(records),
        "records": records,
    }


def factor(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def select(snapshot):
    cands = []
    for r in snapshot["records"]:
        cond = r["cond"]
        N = math.isqrt(cond)
        if N * N != cond:
            continue
        lfac = {q: coeffs for q, coeffs in json.loads(r["bad_lfactors"])}
        for p, e in sorted(factor(N).items()):
            if p == 2 or e != 1:
                continue
            if lfac.get(p) != [1, -2, 1]:
                continue
            f, h = json.loads(r["eqn"])
            cands.append({
                "id": f"{r['label']}_p{p}",
                "label": r["label"],
                "isogeny_class": r["class"],
                "p": p,
                "N": N,
                "conductor": cond,
                "eqn": [f, h],
                "end_alg": r["end_alg"],
                "geom_end_alg": r["geom_end_alg"],
                "st_group": r["st_group"],
                "mw_rank": r["mw_rank"],
                "mw_rank_proved": r["mw_rank_proved"],
                "analytic_rank": r["analytic_rank"],
                "analytic_rank_proved": r["analytic_rank_proved"],
                "torsion_order": r["torsion_order"],
                "torsion_subgroup": r["torsion_subgroup"],
                "tamagawa_product": r["tamagawa_product"],
                "analytic_sha": r["analytic_sha"],
                "root_number": r["root_number"],
                "bad_lfactor_p": lfac[p],
                "lmfdb_url": "https://www.lmfdb.org/Genus2Curve/Q/" + r["label"].replace(".", "/"),
            })
    return cands


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true",
                    help="reuse data/lmfdb_g2c_snapshot.json instead of downloading")
    args = ap.parse_args()
    DATA.mkdir(exist_ok=True)
    if args.offline:
        snapshot = json.loads(SNAPSHOT.read_text())
    else:
        snapshot = fetch_all()
        SNAPSHOT.write_text(json.dumps(snapshot, indent=1, sort_keys=True))
    cands = select(snapshot)
    out = {
        "snapshot_downloaded": snapshot["downloaded"],
        "selection": "cond = N^2, p odd, p || N, bad L-factor at p equal to (1 - T)^2",
        "count": len(cands),
        "candidates": cands,
    }
    CANDIDATES.write_text(json.dumps(out, indent=1))
    print(f"{snapshot['count']} GL2-type simple curves, {len(cands)} test cases")


if __name__ == "__main__":
    main()
