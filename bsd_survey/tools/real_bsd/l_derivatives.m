/*
  prod_sigma L^{(r)}(f^sigma, 1) / r! for the newform orbit attached to y^2 = G(x).

    magma -b N:=656 r:=1 G:="-x^8+4*x^7+8*x^6-10*x^5-20*x^4-8*x^3+15*x^2+20*x+8" l_derivatives.m

  The orbit of dimension g = genus is identified by the traces a_q of Frobenius
  (q + 1 - #C(F_q)) at the first good primes. Each L-series is checked with CFENew.
*/
SetColumns(0);
_<x> := PolynomialRing(Rationals());
N := StringToInteger(N);
r := StringToInteger(r);
G := eval G;
C := HyperellipticCurve(G);
g := Genus(C);
bad := PrimeDivisors(N * Integers()!Discriminant(C));
qs := [q : q in PrimesUpTo(60) | q notin bad][1..6];
traces := [<q, q + 1 - #ChangeRing(C, GF(q))> : q in qs];
found := 0;
for orb in Newforms(CuspForms(N)) do
  f := orb[1];
  F := BaseRing(Parent(f));
  d := Type(F) eq FldRat select 1 else Degree(F);
  if d ne g then continue; end if;
  if not forall{t : t in traces | Trace(Coefficient(f, t[1])) eq t[2]} then continue; end if;
  found +:= 1;
  printf "newform orbit of level %o, coefficient field %o\n", N, d eq 1 select "Q" else DefiningPolynomial(F);
  prod := 1;
  for j in [1..d] do
    L := LSeries(f : Embedding := func<a | Conjugates(a)[j]>);
    v := Evaluate(L, 1 : Derivative := r) / Factorial(r);
    printf "  embedding %o: L^(%o)(1)/%o! = %o   (functional equation check %o)\n", j, r, r, v, CFENew(L);
    prod *:= v;
  end for;
  printf "product = %o\n", prod;
end for;
if found ne 1 then printf "found %o matching orbits (expected 1)\n", found; end if;
quit;
