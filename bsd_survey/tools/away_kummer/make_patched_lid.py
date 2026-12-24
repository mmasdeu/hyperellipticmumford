#!/usr/bin/env python3
"""Build mylid.m, a patched copy of Magma's hyperelliptic height code (CrvHyp/height.m).

    python3 make_patched_lid.py [path/to/height.m] [-o mylid.m]

Magma's source is not distributed here: the script reads your own installation
(default: $MAGMA_ROOT/package/... or /usr/share/magma/package/...) and applies these
edits, each of which must match exactly as often as stated:

1. The intrinsics are renamed with the prefix "My", so that the copy can be attached
   next to Magma's own.
2. Plan A: a bug in have_nonsingular_p_intersection. When both divisors are points
   whose y-coordinates need a quadratic extension K of the local field, Magma replaces
   ip by ip * iK and then calls singular_intersection(L1, L2, M, ip * iK, int) with the
   divisors L1, L2 still over the unextended field. divisor_on_regular_model then stops
   at "assert K1 eq Codomain(ip)" (height.m line 1244 in V2.27-7; seen for N790-1 at
   q = 2: K1 = Q_2, Codomain(ip) = a ramified quadratic extension of Q_2). The other
   branch of the same function passes the unextended ip together with the unextended
   divisors, and so does the patched code: ip is no longer overwritten, and the call
   uses ip.
3. Plan B: a new intrinsic MyArchimedeanPart(P, Q : lambda, mu, Precision), the
   archimedean part of Magma's height_pairing for exactly the divisors
   D_P - (d/2) C_lambda and D_Q - (e/2) C_mu that LocalIntersectionData(P, Q : lambda,
   mu) pairs, with no change of lambda or mu (height_pairing moves lambda off the
   multiples of P that it uses and sets mu to 0 when P has no point at infinity). With
   it, Magma's Arakelov height pairing is -(s0 + si), where s0 = sum over the finite
   primes of log(q) t[2] t[3] for t in LocalIntersectionData, and si is this value.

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
    # plan A
    ("""            K, iK := (an_extension(x ^ 2 - y1_squared, Kp));
            ip := ip * iK;
          elif not bool2 then
            K, iK := (an_extension(x ^ 2 - y2_squared, Kp));
            ip := ip * iK;
          end if;""",
     """            K, iK := (an_extension(x ^ 2 - y1_squared, Kp));
          elif not bool2 then
            K, iK := (an_extension(x ^ 2 - y2_squared, Kp));
          end if;""", 1),
    ("int := singular_intersection(L1, L2, M, ip*iK, int);",
     "int := singular_intersection(L1, L2, M, ip, int); // patched: was ip*iK", 1),
]

EXTRA = r"""

intrinsic MyArchimedeanPart(P::JacHypPt, Q::JacHypPt : lambda := 2, mu := 3, Precision := 60) -> FldReElt, RngIntElt
{The archimedean Neron symbol si of D_P - (d/2) C_lambda and D_Q - (e/2) C_mu, with C_t
the fibre x = t, as in Magma's height_pairing but for exactly these lambda and mu: the
Arakelov height pairing of P and Q is -(s0 + si), s0 the finite part from
LocalIntersectionData(P, Q : lambda := lambda, mu := mu). Also returns the multiple n of P
used to write it as a difference of non-special divisors.}
  C := Curve(Parent(P));
  f, h := HyperellipticPolynomials(C);
  require h eq 0: "The curve must be given as y^2 = f(x)";
  require BaseRing(C) cmpeq Rationals(): "Only curves over Q";
  require lambda ne mu and mu ne 0: "Need lambda ne mu and mu ne 0";
  require Evaluate(Q[1], lambda) ne 0 and Evaluate(P[1], mu) ne 0:
    "D_Q must miss C_lambda and D_P must miss C_mu";
  require not have_common_affine_support(P, Q): "D_P and D_Q must have disjoint support";
  prec := Precision;
  assert prec ge 20;
  J := Parent(P);
  g := Genus(C);
  Q := [Q[1], Q[2], Q[3]];
  n := 1;
  P0 := elt<J | [P[1], P[2]], Integers() ! (P[3])>;
  P1 := P0;
  repeat
    P1 +:= P0;
    n +:= 1;
    if IsZero(P1) then return RealField(prec) ! 0, 0; end if;
    require n le 500: "No small multiple of P is usable";
  until Degree(P1[1]) eq g and Degree((-P1)[1]) eq g
          and are_disjoint([[P1[1], P1[2], P1[3]], Q], 1, false)
          and are_disjoint([[(-P1)[1], (-P1)[2], (-P1)[3]], Q], 0, false)
          and Evaluate(P1[1], mu) ne 0 and Evaluate((-P1)[1], mu) ne 0;
  P2 := -P1;
  P1 := [P1[1], P1[2], P1[3]];
  P2 := [P2[1], P2[2], P2[3]];
  Pl := [P0[1], P0[2], P0[3]];
  DP1 := mumford_to_effective_div(P1, C);
  DP2 := mumford_to_effective_div(P2, C);
  DP := mumford_to_effective_div(Pl, C);
  FC<X, Y> := FunctionField(C);
  _, beta := IsPrincipal(DP1 - DP2 - 2 * n * DP + n * Degree(DP) *
                         Numerator(Divisor(C, X - lambda)));
  si := ArchimedeanNeronSymbol([P1, P2, Q, [1, 0, 0]], C, beta, mu,
                               Ceiling(5/4*prec) + Ceiling(Log(2 * n))) / n;
  return RealField(prec) ! Real(si), n;
end intrinsic;
"""


def default_source():
    roots = [os.environ.get("MAGMA_ROOT"), "/usr/share/magma", "/usr/local/magma"]
    for r in roots:
        if r:
            path = os.path.join(r, "package", "Geometry", "CrvHyp", "height.m")
            if os.path.exists(path):
                return path
    sys.exit("height.m not found: pass its path")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("source", nargs="?", default=None)
    ap.add_argument("-o", "--output", default="mylid.m")
    args = ap.parse_args()
    src = open(args.source or default_source()).read()
    for old, new, count in EDITS:
        found = src.count(old)
        if found != count:
            sys.exit(f"edit not applicable ({found} matches, expected {count}):\n{old}")
        src = src.replace(old, new)
    open(args.output, "w").write(src + EXTRA)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
