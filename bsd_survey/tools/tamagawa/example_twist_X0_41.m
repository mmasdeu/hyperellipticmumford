// c_2 of the quadratic twist of X_0(41) by Q(i):  y^2 = G(x).
//   magma -b example_twist_X0_41.m        (expected: c_2 = 8)
load "frobenius_tamagawa.m";
_<x> := PolynomialRing(Rationals());
G := -x^8 + 4*x^7 + 8*x^6 - 10*x^5 - 20*x^4 - 8*x^3 + 15*x^2 + 20*x + 8;
C := MinimalWeierstrassModel(HyperellipticCurve(G));
c, info := TamagawaViaFrobenius(C, 2, 3 : Box := 16);
printf "geometric component group %o\n", Invariants(info`geometric_group);
printf "components met by points: %o of %o (multiplicity-1 components: %o)\n", #info`hit, #info`multiplicities,
  #[i : i in [1..#info`multiplicities] | info`multiplicities[i] eq 1];
printf "graph automorphisms %o, consistent with Frobenius observations %o, possible values %o\n",
  info`automorphisms, info`consistent, info`values;
printf "c_2 = %o\n", c;
quit;
