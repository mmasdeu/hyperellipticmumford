
function generators_g2(J)
  // Compute generators of the Mordell-Weil group of a genus 2 Jacobian
  // Requires version >= 2.25.
  A, psi, proved, finite_index := MordellWeilGroupGenus2(J);
  assert proved; // otherwise, more work...
  torsion_orders := [Order(A.i) : i in  [1..#Generators(A)] | Order(A.i) gt 0]; 
  torsion_bas := [psi(A.i) : i in [1..#torsion_orders]];
  free_gens := [psi(A.i) : i in [#torsion_bas+1..#Generators(A)]]; 
  assert #free_gens eq 2; // Need rank = 2
  return torsion_bas, torsion_orders, free_gens;
end function;




Zt<x> := PolynomialRing(Integers());
f3 := -24*x^5 - 35*x^4 + 114*x^3 + 37*x^2 - 72*x + 16;
C3 := HyperellipticCurve(f3);
print C3;
J := Jacobian(C3);
P1 := elt<J | [x - 1, -6], 1>;
P2 := elt<J | [x, -4], 1>;
print P1;
print P2;
Ps, factors, ss := good_representatives(P1,P2,3);
print away_heights(Ps[1], Ps[2], ss[1], ss[2], 3);
//print generators_g2(J)[3];
//A, psi, proved, finite_index := MordellWeilGroupGenus2(J);
//print A;
