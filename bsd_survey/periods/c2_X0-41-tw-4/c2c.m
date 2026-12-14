K<w> := CyclotomicField(3);
_<x> := PolynomialRing(Rationals());
G := -x^8 + 4*x^7 + 8*x^6 - 10*x^5 - 20*x^4 - 8*x^3 + 15*x^2 + 20*x + 8;
Cm := MinimalWeierstrassModel(HyperellipticCurve(G));
CK := BaseChange(Cm, K);
M := RegularModel(CK, 2);
_ := IntersectionMatrix(M);
AF := M`abstract_fibres;
print "mults internal", [AF[i]`multiplicity : i in [1..#AF]];
print "edges:";
for pt in M`points do
  if pt`is_regular and #pt`fibres ge 2 then
    print pt`fibres, Degree(pt`field, M`k);
  end if;
end for;
f, h := HyperellipticPolynomials(CK);
sigma := hom<K->K | w^2>;
seen := {};
xs := [a + b*w : a, b in [-25..25]] cat [1/(a+b*w) : a, b in [-12..12] | [a,b] ne [0,0]]
      cat [(a+b*w)/2 : a, b in [-12..12]] cat [(a+b*w)/4 : a, b in [-12..12]];
for xx in xs do
  hx := Evaluate(h, xx); disc := hx^2 + 4*Evaluate(f, xx);
  ok, s := IsSquare(disc);
  if not ok then continue; end if;
  P := CK![xx, (s - hx)/2];
  Q := CK![sigma(P[1]), sigma(P[2]), sigma(P[3])];
  try
    a1 := PointOnRegularModel(M, P)`component_indices;
    a2 := PointOnRegularModel(M, Q)`component_indices;
  catch e print "fail", xx; continue; end try;
  if <a1,a2> notin seen then
    Include(~seen, <a1,a2>);
    print xx, a1, "conj ->", a2;
  end if;
end for;
print "done";
quit;
