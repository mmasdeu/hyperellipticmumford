K<w> := CyclotomicField(3);
_<x> := PolynomialRing(Rationals());
G := -x^8 + 4*x^7 + 8*x^6 - 10*x^5 - 20*x^4 - 8*x^3 + 15*x^2 + 20*x + 8;
Cm := MinimalWeierstrassModel(HyperellipticCurve(G));
CK := BaseChange(Cm, K);
M := RegularModel(CK, 2);
_ := IntersectionMatrix(M);
AF := M`abstract_fibres;
print "mults", [AF[i]`multiplicity : i in [1..#AF]];
print "edges", [pt`fibres : pt in M`points | pt`is_regular and #pt`fibres ge 2];
Kp, m := Completion(K, 2*Integers(K) : Precision := 60);
PS := PointSet(CK, m);
Q2 := pAdicField(2, 60);
sig := hom<K->K | w^2>;
seen := {};
for a in [-16..16], b in [-16..16] do
  xx := K!(a + b*w);
  val := Evaluate(G, xx);
  if val eq 0 then continue; end if;
  ok, y := IsSquare(m(val));
  if not ok then continue; end if;
  xs := sig(xx); ok2, ys := IsSquare(m(Evaluate(G, xs)));
  try
    c1 := PointOnRegularModel(M, PS![m(xx), y, 1])`component_indices;
    c2 := PointOnRegularModel(M, PS![m(xx), -y, 1])`component_indices;
    c3 := PointOnRegularModel(M, PS![m(xs), ys, 1])`component_indices;
    c4 := PointOnRegularModel(M, PS![m(xs), -ys, 1])`component_indices;
    key := <c1, c2, c3, c4>;
    if key notin seen then
      Include(~seen, key);
      printf "x=%o  (x,+y)->%o (x,-y)->%o   conj x: %o / %o\n", xx, c1, c2, c3, c4;
    end if;
  catch e
    printf "x=%o failed: %o\n", xx, e`Object;
  end try;
end for;
print "done";
quit;
