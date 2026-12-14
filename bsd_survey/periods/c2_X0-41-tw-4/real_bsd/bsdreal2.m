SetDefaultRealFieldPrecision(30);
K<i> := QuadraticField(-1);
_<x> := PolynomialRing(Rationals());
X := SmallModularCurve(41);
f0, h0 := HyperellipticPolynomials(X);
S<t> := PolynomialRing(K);
f := S!f0; h := S!h0;
CK := HyperellipticCurve(f, h);
JK := Jacobian(CK);
// C': y'^2 = G = -(h^2+4f); y' = i(2Y+h)  =>  Y = (y'/i - h)/2
function tr(u, v)
  uK := S!u; vK := S!v;
  V := ((vK/i) - h)/2 mod uK;
  return elt<JK | uK, V, 2>;
end function;
gens := [tr(x^2-x-1, -2*x), tr(x^2-3*x+1, -16*x+2), tr(x^2-2, x-2)];
print gens;
t := Cputime();
try
  H := HeightPairingMatrix(gens);
  print "height matrix over Q(i)", H;
  print "det", Determinant(H), Cputime(t);
catch e
  print "height failed:", e`Object;
end try;
// newform
G := -x^8 + 4*x^7 + 8*x^6 - 10*x^5 - 20*x^4 - 8*x^3 + 15*x^2 + 20*x + 8;
Cp := HyperellipticCurve(G);
tr_q := [<q, q + 1 - #ChangeRing(Cp, GF(q))> : q in [3,5,7,11,13]];
print "traces", tr_q;
N := Newforms(CuspForms(656));
for orb in N do
  ff := orb[1];
  KK := BaseRing(Parent(ff));
  if Type(KK) eq FldRat or Degree(KK) ne 3 then continue; end if;
  if forall{c : c in tr_q | Trace(Coefficient(ff, c[1])) eq c[2]} then
    print "found newform, field", DefiningPolynomial(KK);
    prod := 1;
    for j in [1..3] do
      L := LSeries(ff : Embedding := func<a | Conjugates(a)[j]>);
      v := Evaluate(L, 1 : Derivative := 1);
      print "embedding", j, "L'(1) =", v, "check", CFENew(L);
      prod *:= v;
    end for;
    print "prod L' =", prod;
  end if;
end for;
quit;
