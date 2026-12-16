#!/usr/bin/env python3
"""Inputs of the period computations for the cases of data/g2db_candidates.json.

    python3 make_g2db_periods.py [--chunks 4]

Writes omega_g2db<tag>.m (Magma: the Neron real period of each curve, output in the format
of omega.m, to be saved as omega_output_g2db.txt) and cases_g2db<tag>_<i>.json, the cases
split into chunks for symbol_periods.sage (outputs symbol_periods_g2db_<i>.json).
combine.py then reads all of them.
"""
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def poly(coeffs):
    return "x^0*(" + "+".join(f"({c})*x^{i}" for i, c in enumerate(coeffs)) + ")" if coeffs else "Parent(x)!0"


ap = argparse.ArgumentParser()
ap.add_argument("--chunks", type=int, default=4)
ap.add_argument("--skip-cases", help="JSON list of case ids whose symbol periods are already known")
ap.add_argument("--skip-curves", help="JSON list of curve labels whose Neron period is already known")
ap.add_argument("--tag", default="", help="suffix of the output files")
a = ap.parse_args()
skip_cases = set(json.loads(Path(a.skip_cases).read_text())) if a.skip_cases else set()
skip_curves = set(json.loads(Path(a.skip_curves).read_text())) if a.skip_curves else set()
cases = json.loads((HERE.parent / "data" / "g2db_candidates.json").read_text())["candidates"]
text = (HERE / "omega.m").read_text()
head = text[: text.index("end procedure;") + len("end procedure;")] + "\n"
curves = {}
for c in cases:
    if c["label"] not in skip_curves:
        curves.setdefault(c["label"], c["eqn"])
lines = [f'Omega("{lab}", {poly(f)}, {poly(h)});' for lab, (f, h) in curves.items()]
(HERE / f"omega_g2db{a.tag}.m").write_text(head + "\n".join(lines) + "\nquit;\n")
todo = [c for c in cases if c["id"] not in skip_cases]
for i in range(a.chunks):
    part = todo[i :: a.chunks]
    (HERE / f"cases_g2db{a.tag}_{i}.json").write_text(json.dumps(part, indent=1))
print(f"{len(curves)} curves in omega_g2db{a.tag}.m, {len(todo)} cases in {a.chunks} chunks")
