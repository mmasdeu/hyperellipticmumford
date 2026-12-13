_<x> := PolynomialRing(Rationals());
G := -x^8 + 4*x^7 + 8*x^6 - 10*x^5 - 20*x^4 - 8*x^3 + 15*x^2 + 20*x + 8;
C := HyperellipticCurve(G);
Cm := MinimalWeierstrassModel(C);
print "minimal model:", Cm;
print "disc:", Factorization(Integers()!Discriminant(Cm));
t := Cputime();
try
  M := RegularModel(Cm, 2);
  print "regular model at 2 built", Cputime(t);
  print "components:", Multiplicities(M);
  CG := ComponentGroup(M);
  print "component group at 2:", CG;
catch e
  print "FAILED:", e`Object;
end try;
try
  M41 := RegularModel(Cm, 41);
  print "component group at 41:", ComponentGroup(M41);
catch e
  print "41 FAILED:", e`Object;
end try;
quit;
