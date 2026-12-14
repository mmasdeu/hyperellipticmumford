// Check TamagawaViaFrobenius against Tate's algorithm on quadratic twists by -1 of
// elliptic curves with good reduction at 2 (Kodaira type I4* or II* at 2).
//   magma -b test_elliptic.m
load "frobenius_tamagawa.m";
_<x> := PolynomialRing(Rationals());
ok := true;
for lab in ["11a1", "15a1", "17a1", "33a1", "73a1", "83a1", "89b1"] do
  E := MinimalModel(QuadraticTwist(EllipticCurve(lab), -1));
  a1, a2, a3, a4, a6 := Explode(aInvariants(E));
  C := HyperellipticCurve(x^3 + a2*x^2 + a4*x + a6, a1*x + a3);
  c, info := TamagawaViaFrobenius(C, 2, 3 : Box := 12, XScales := [0, 1]);
  t := TamagawaNumber(E, 2);
  printf "%o twisted by -1: %o, Tate c_2 = %o, from Frobenius %o (possible values %o; %o of %o graph automorphisms consistent)\n",
    lab, KodairaSymbol(E, 2), t, c, info`values, info`consistent, info`automorphisms;
  ok and:= c eq t;
end for;
print ok select "all agree" else "DISAGREEMENT";
quit;
