#!/usr/bin/env python3
"""Combine the Neron periods (Magma) and the modular-symbol periods (Sage).

    python3 combine.py [omega_output.txt] [symbol_periods.json] [periods.json]

omega_output.txt is the output of omega.m: for each curve, the Neron real
period Omega_A of the Jacobian, the number of components of J(R), the volume
of the identity component, the number of real roots of F, and two numerical
error estimates.

symbol_periods.json is the output of symbol_periods.sage: for each test case
the periods Omega_sigma of the Pollack-Stevens eigensymbol for each embedding
sigma of the coefficient field, with their product.

The output gives, for each test case, the period ratio Omega_A /
prod_sigma Omega_sigma. With L_p computed in the modular-symbol normalization,
the p-adic BSD formula predicts exactly this value for the ratio of the two
sides.
"""

import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def parse_omega(path):
    toks = Path(path).read_text().split()
    out = {}
    i = 0
    while i < len(toks):
        t = toks[i]
        if (re.fullmatch(r"\d+\.[a-z]+\.\d+\.\d+", t) or re.fullmatch(r"N\d+-\d+", t)
                or t.startswith("819") or t.startswith("X0-")):
            out[t] = {
                "Omega_A": toks[i + 1],
                "components_JR": int(toks[i + 2]),
                "Omega_identity_component": toks[i + 3],
                "real_roots_of_F": int(toks[i + 4]),
                "conjugation_rounding_error": toks[i + 5],
                "real_lattice_imaginary_part": toks[i + 6],
            }
            i += 7
        else:
            i += 1
    return out


def main():
    """Read every omega_output*.txt and symbol_periods*.json here (or the files given)."""
    output = HERE / "periods.json"
    if len(sys.argv) > 1:
        omegas, symbols = [Path(sys.argv[1])], [Path(sys.argv[2])]
        output = Path(sys.argv[3]) if len(sys.argv) > 3 else output
    else:
        omegas = sorted(HERE.glob("omega_output*.txt"))
        symbols = sorted(HERE.glob("symbol_periods*.json"))
    neron = {}
    for path in omegas:
        neron.update(parse_omega(path))
    sym = {}
    for path in symbols:
        sym.update(json.loads(Path(path).read_text()))
    cases = {}
    for cid, v in sym.items():
        curve = cid.rsplit("_p", 1)[0]
        if curve not in neron:
            continue
        OA = float(neron[curve]["Omega_A"])
        prod = float(v["prod"])
        cases[cid] = {
            "curve": curve,
            "Omega_A": neron[curve]["Omega_A"],
            "Omega_sigma": v["Omega_sigma"],
            "prod_Omega_sigma": v["prod"],
            "period_ratio": OA / prod,
            "symbol_period_spread": v.get("spread"),
            "atkin_lehner_eigenvalue": v.get("eps_N"),
        }
    Path(output).write_text(json.dumps({
        "description": ("Omega_A is the Neron real period of the Jacobian (Magma, minimal model, "
                        "differentials x^i dx/(2y+h), times the number of components of J(R)); "
                        "Omega_sigma are the periods of the Pollack-Stevens eigensymbol for each "
                        "embedding sigma. period_ratio = Omega_A / prod_sigma Omega_sigma."),
        "curves": neron,
        "cases": cases,
    }, indent=1))
    print(f"{len(neron)} curves, {len(cases)} cases -> {output}")


if __name__ == "__main__":
    main()
