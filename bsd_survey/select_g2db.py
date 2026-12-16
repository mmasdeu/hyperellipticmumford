#!/usr/bin/env python3
"""Select survey cases from the curves preprocessed by import_g2db.sage.

    python3 select_g2db.py <out_dir> [--max53 6] [--max200 6]

A case is a pair (curve, p) with p odd, p || N and bad Euler factor (1 - T)^2 at p
(split purely toric reduction, an exceptional zero for each f^sigma). Cases already in
data/candidates.json (same conductor, |discriminant| and p) are skipped, and so are
rank-two cases without proved Mordell-Weil generators: without them run_case.sage
falls back to searching for multiples of the generators, which can run forever
(638401.a.638401.1 at p = 17).

The run time of each case is estimated from the finished survey runs (see the
docstring of estimate_seconds), and a case is kept if its 53-bit estimate is at most
--max53 hours. Cases whose 200-bit estimate is at most --max200 hours are also listed
in data/cases_200bits.txt.

The BSD constants are those of import_g2db.sage: torsion, and the Tamagawa numbers it
could determine. Analytic Sha is not known for these curves, so every case gets an
unknown_factor "#Sha" (times the Tamagawa numbers that are not known), as for the
twist of X_0(41): the survey then shows the value of that factor that the formula
predicts.

Writes data/g2db_candidates.json and appends to data/cases_200bits.txt.
"""
import argparse
import glob
import json
import math
from collections import defaultdict
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def estimate_seconds(N, p, rank, bits):
    """Run time of run_case.sage, fitted on the survey runs (antz9, 2026-12):

    p-adic L-series: about 25 N seconds at 200 bits (50 N for p = 3, 5), about N at 53 bits.
    Schottky uniformization: dominated by small p (p = 3: 7 h at 200 bits) and by large p
    (p = 211: 2.3 h already at 53 bits, growing like p^3.6).
    Rank-two regulator with explicit generators: about 5000 s at 200 bits, 300 s at 53 bits.
    """
    if bits >= 200:
        L = (50 if p <= 5 else 25) * N
        if p == 3:
            S = 25000
        elif p == 5:
            S = 13000
        elif p == 7:
            S = 4000
        elif p <= 19:
            S = 2500
        elif p <= 73:
            S = 900
        else:
            S = 900 * (p / 73) ** 3.6
        R = 5000 if rank else 0
    else:
        L = N + 30
        if p == 3:
            S = 500
        elif p == 5:
            S = 300
        elif p == 7:
            S = 100
        elif p <= 73:
            S = 70 + 95 * (p / 73) ** 2
        else:
            S = 165 * (p / 73) ** 3.6
        R = 300 if rank else 0
    return L + S + R


def factor(n):
    out, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--max53", type=float, default=6.0)
    ap.add_argument("--max200", type=float, default=6.0)
    a = ap.parse_args()

    cur = json.loads((DATA / "candidates.json").read_text())
    cur = cur["candidates"] if isinstance(cur, dict) else cur
    have = {(c["conductor"], int(c["label"].split(".")[2]), c["p"]) for c in cur if c.get("label")}

    recs = [json.load(open(f)) for f in glob.glob(f"{a.out_dir}/*.json")]
    recs.sort(key=lambda r: r["k"])
    number = defaultdict(int)
    cases, skipped = [], defaultdict(list)
    for r in recs:
        N = r["N"]
        number[N] += 1
        name = f"N{N}-{number[N]}"
        fac = factor(N)
        # one Euler factor per prime dividing the discriminant of the model, in increasing order
        lmap = dict(zip(sorted(factor(abs(int(r["disc"])))), r["bad_lfactors"]))
        tam_c = {}
        for l, v in r["tamagawa"].items():
            inv, lf_l = v["phi_geometric"], lmap[int(l)]
            if inv is None:
                tam_c[int(l)] = None
            elif lf_l == [1, -2, 1]:
                tam_c[int(l)] = math.prod(inv) if inv else 1
            elif lf_l == [1, 2, 1]:
                tam_c[int(l)] = 2 ** len([a for a in inv if a % 2 == 0])
            else:
                tam_c[int(l)] = 1 if not inv else None
        for q in r["bad_primes"]:
            lf = lmap[q]
            if q == 2 or fac[q] != 1 or lf != [1, -2, 1]:
                continue
            cid = f"{name}_p{q}"
            if (r["cond"], abs(int(r["disc"])), q) in have:
                skipped["already in the survey"].append(cid)
                continue
            if r["rank"] > 0 and not (r.get("mw_proved") and r.get("generators") and r.get("mw_rank") == r["rank"]):
                skipped["rank 2 without proved generators"].append(cid)
                continue
            t53 = estimate_seconds(N, q, r["rank"], 53)
            t200 = estimate_seconds(N, q, r["rank"], 200)
            if t53 > a.max53 * 3600:
                skipped[f"53-bit estimate above {a.max53} h"].append(cid)
                continue
            known = tam_c
            unknown_c = [l for l, c in sorted(known.items()) if c is None]
            tam = math.prod(c for c in known.values() if c is not None)
            tors = r.get("torsion_order")
            unknown = "#Sha" + "".join(f" c_{l}" for l in unknown_c)
            if tors is None:
                unknown += " / #tors^2"
            case = {
                "id": cid,
                "label": name,
                "source": (f"genus2curves.txt (curve {r['k']}): conductor {N}^2, discriminant {r['disc']}, "
                           f"hash {r['hash']}; not in the LMFDB snapshot"),
                "p": q,
                "N": N,
                "conductor": r["cond"],
                "genus": 2,
                "eqn": r["eqn"],
                "st_group": r["st_group"],
                "mw_rank": r["rank"],
                "mw_rank_proved": bool(r.get("mw_proved")) if r["rank"] else False,
                "analytic_rank": r["rank"],
                "analytic_rank_proved": False,
                "torsion_order": tors or 1,
                "tamagawa_product": tam,
                "analytic_sha": 1,
                "unknown_factor": unknown,
                "bad_lfactor_p": lf,
                "bad_lfactors": {str(l): lmap[l] for l in r["bad_primes"]},
                "tamagawa_numbers": {str(l): c for l, c in known.items()},
                "bsd_note": ("Not in the LMFDB. Torsion from Magma's TorsionSubgroup. Tamagawa numbers from the "
                             "geometric component group of Magma's regular model: #Phi for split toric reduction, "
                             "#Phi[2] for non-split toric reduction, 1 for additive reduction with trivial Phi"
                             + (f"; unknown at {', '.join(map(str, unknown_c))}" if unknown_c else "")
                             + ". Analytic Sha is not known, so the formula predicts the unknown factor."),
                "estimated_seconds": {"53": round(t53), "200": round(t200)},
                "run_200": t200 <= a.max200 * 3600,
            }
            if r["rank"]:
                case.update({"generators": r["generators"], "generators_index": r["generators_index"],
                             "generators_on_model_F": True,
                             "generators_note": "Magma MordellWeilGroupGenus2 on the model y^2 = F of the run "
                                                "(first multiple of each generator without points at infinity)"})
            cases.append(case)

    out = {"source": "genus2curves.txt, preprocessed by import_g2db.sage and selected by select_g2db.py",
           "max_hours_53": a.max53, "max_hours_200": a.max200, "candidates": cases}
    (DATA / "g2db_candidates.json").write_text(json.dumps(out, indent=1) + "\n")
    ids200 = [c["id"] for c in cases if c["run_200"]]
    path200 = DATA / "cases_200bits.txt"
    old = path200.read_text().split() if path200.exists() else []
    path200.write_text("\n".join(old + [i for i in ids200 if i not in old]) + "\n")
    print(f"{len(cases)} cases selected ({sum(c['mw_rank'] > 0 for c in cases)} of rank 2), "
          f"{len(ids200)} also at 200 bits")
    print(f"estimated CPU time: {sum(c['estimated_seconds']['53'] for c in cases) / 3600:.0f} h at 53 bits, "
          f"{sum(c['estimated_seconds']['200'] for c in cases if c['run_200']) / 3600:.0f} h at 200 bits")
    for why, ids in skipped.items():
        print(f"skipped ({why}): {len(ids)}")


if __name__ == "__main__":
    main()
