#!/usr/bin/env python3
"""Build myheight.m, a patched copy of Magma's hyperelliptic height code.

    python3 make_patched_height.py [path/to/magma/package/Geometry/CrvHyp/height.m] [-o myheight.m]

Magma's source is not distributed here: the script reads your own installation
(default: $MAGMA_ROOT/package/... or /usr/share/magma/package/...) and applies four
edits, each of which must match exactly once:

1. the intrinsics are renamed with the prefix "My", so the copy can be attached next
   to Magma's own;
2. the prime 2 is never treated as a prime that needs a regular model: its local
   terms are computed naively on the given model and must be replaced by the caller
   (real_regulator.sage does this with a model that is smooth at 2);
3. height_pairing keeps a nonzero mu instead of resetting it to 0 when the first
   divisor has no point at infinity in its support. With mu = 0 the archimedean code
   evaluates the analytic Jacobian at the points at infinity and divides by zero;
4. height_pairing also returns its parts (local intersection list, archimedean part,
   factor, the representatives used, lambda, mu), and a new intrinsic MyHeightParts
   exposes them.

Tested with Magma V2.27-7.
"""
import argparse
import os
import sys

EDITS = [
    # (old, new, count)
    ("intrinsic LocalIntersectionData(", "intrinsic MyLocalIntersectionData(", 1),
    ("intrinsic HeightPairing(", "intrinsic MyHeightPairing(", 1),
    ("intrinsic CanonicalHeight(", "intrinsic MyCanonicalHeight(", 1),
    ("intrinsic HeightPairingMatrix(", "intrinsic MyHeightPairingMatrix(", 1),
    ("intrinsic Regulator(", "intrinsic MyRegulator(", 1),
    ("pot_irreg_primes := [p : p in bad | Valuation(disc, p) gt 1];",
     "pot_irreg_primes := [p : p in bad | Valuation(disc, p) gt 1 and p ne 2];", 2),
    ("""  else
    mu := 0;
  end if;
  ints_list := finite_intersection(P, Q, C, lambda, mu, pot_irreg_primes,""",
     """  end if;
  ints_list := finite_intersection(P, Q, C, lambda, mu, pot_irreg_primes,""", 1),
    ("  return 1 / factor * (s0 + si);\n",
     "  return 1 / factor * (s0 + si), ints_list, si, factor, P, Q, lambda, mu;\n", 1),
]

EXTRA = """

intrinsic MyHeightParts(P::JacHypPt, Q::JacHypPt : lambda := 0, mu := 1, prec := 40) -> ., ., ., ., ., ., ., .
{The parts of the height pairing of P and Q: the value (with the naive local terms at 2),
the list of non-archimedean local intersections <prime, t2, t3> (the finite part is
sum log(Norm(prime)) * t2 * t3), the archimedean part, the factor the sum is divided by,
the representatives of P and Q used, lambda and mu.}
  z, il, si, fac, PP, QQ, la, m := height_pairing(P, Q, lambda, mu, prec, 60);
  return z, il, si, fac, PP, QQ, la, m;
end intrinsic;
"""


def default_source():
    roots = [os.environ.get("MAGMA_ROOT"), "/usr/share/magma", "/usr/local/magma", "/opt/magma"]
    for r in roots:
        if r:
            path = os.path.join(r, "package", "Geometry", "CrvHyp", "height.m")
            if os.path.exists(path):
                return path
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", nargs="?", default=default_source(), help="Magma's CrvHyp/height.m")
    ap.add_argument("-o", "--output", default="myheight.m")
    a = ap.parse_args()
    if not a.source or not os.path.exists(a.source):
        sys.exit("cannot find Magma's package/Geometry/CrvHyp/height.m; pass its path")
    text = open(a.source).read()
    for old, new, count in EDITS:
        found = text.count(old)
        if found != count:
            sys.exit(f"edit not applicable to this Magma version: expected {count} occurrence(s) of\n{old}\nfound {found}")
        text = text.replace(old, new)
    open(a.output, "w").write(text + EXTRA)
    print(f"wrote {a.output} from {a.source}")


if __name__ == "__main__":
    main()
