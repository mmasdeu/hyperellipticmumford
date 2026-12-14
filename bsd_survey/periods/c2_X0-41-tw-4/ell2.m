_<x> := PolynomialRing(Rationals());
F := x^8-4*x^7-8*x^6+10*x^5+20*x^4+8*x^3-15*x^2-20*x-8;
Q2 := pAdicField(2, 60);
print "F over Q2:", [<Degree(a[1]), a[2]> : a in Factorization(ChangeRing(F, Q2))];
// elliptic tests: model y^2 = -(4x^3+b2x^2+2b4x+b6) for E good at 2, minimal model of twist
K<w> := CyclotomicField(3);
sigma := hom<K->K | w^2>;
for lab in ["15a1","17a1","83a1","33a1","73a1","89b1"] do
  E := EllipticCurve(lab);
  Et := MinimalModel(QuadraticTwist(E, -1));
  a1,a2,a3,a4,a6 := Explode(aInvariants(Et));
  C := HyperellipticCurve(x^3+a2*x^2+a4*x+a6, a1*x+a3);
  CK := BaseChange(C, K);
  M := RegularModel(CK, 2);
  _ := IntersectionMatrix(M);
  AF := M`abstract_fibres;
  mults := [AF[i]`multiplicity : i in [1..#AF]];
  edges := [pt`fibres : pt in M`points | pt`is_regular and #pt`fibres ge 2];
  f, h := HyperellipticPolynomials(CK);
  res := {};
  for a, b in [-12..12] do
    for den in [1,2,4] do
    xx := (a + b*w)/den;
    hx := Evaluate(h, xx); disc := hx^2 + 4*Evaluate(f, xx);
    ok, s := IsSquare(disc);
    if not ok then continue; end if;
    P := CK![xx, (s - hx)/2];
    Q := CK![sigma(P[1]), sigma(P[2]), sigma(P[3])];
    try
      c1 := PointOnRegularModel(M, P)`component_indices;
      c2 := PointOnRegularModel(M, Q)`component_indices;
      Include(~res, <c1, c2>);
    catch e ; end try;
    end for;
  end for;
  print lab, "c2(E') =", TamagawaNumber(Et, 2), "geomCG", Invariants(ComponentGroup(M)), "mults", mults;
  print "  edges", edges;
  print "  Frob data", res;
end for;
quit;
