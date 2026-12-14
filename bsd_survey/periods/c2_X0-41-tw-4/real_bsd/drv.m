Attach("myheight.m");
_<x> := PolynomialRing(Rationals());
G := -x^8 + 4*x^7 + 8*x^6 - 10*x^5 - 20*x^4 - 8*x^3 + 15*x^2 + 20*x + 8;
Gt := Numerator(x^8 * Evaluate(G, (x+1)/x));
C := HyperellipticCurve(Gt);
J := Jacobian(C);
function tr(u, v)
  a := Coefficient(u,1); b := Coefficient(u,0);
  up := (1+a+b)*x^2 + (2+a)*x + 1; up := up/LeadingCoefficient(up);
  vp := x^3*(Coefficient(v,1)*(x+1) + Coefficient(v,0)*x) mod up;
  return elt<J | up, vp, 2>;
end function;
P := [tr(x^2-x-1, -2*x), tr(x^2-3*x+1, -16*x+2), tr(x^2-2, x-2)];
function nice(R)
  a := R[1]; b := R[2];
  return Degree(a) eq R[3] and IsMonic(a) and forall{c : c in Coefficients(a) cat Coefficients(b) | Denominator(c) eq 1};
end function;
procedure out(tag, A, B, lam)
  z, il, si, fac, PP, QQ, la, m := MyHeightParts(A, B : lambda := lam, mu := 5, prec := 40);
  printf "PAIR;%o;%o;%o;%o;%o;%o;%o;%o;%o;%o;%o;%o\n", tag, z, si, fac, la, m,
     Eltseq(PP[1]), Eltseq(PP[2]), PP[3], Eltseq(QQ[1]), Eltseq(QQ[2]), QQ[3];
  for t in il do printf "INT;%o;%o;%o;%o\n", tag, Norm(t[1]), t[2], t[3]; end for;
end procedure;
for ij in [[1,2],[1,3],[2,3]] do
  for lam in [1, 3] do
    out(Sprintf("%o%o_l%o", ij[1], ij[2], lam), P[ij[1]], P[ij[2]], lam);
  end for;
end for;
for i in [1..3] do
  cnt := 0;
  for k in [1..3] do
    if k eq i then continue; end if;
    for s in [1, -1] do
      R := P[i] + s*P[k];
      if nice(R) and GCD(R[1], P[i][1]) eq 1 then
        printf "DIAG;%o;%o;%o\n", i, k, s;
        out(Sprintf("d%o_R%o%o", i, k, s), P[i], R, 1);
        out(Sprintf("d%o_K%o%o", i, k, s), P[i], s*P[k], 1);
        cnt +:= 1;
      end if;
    end for;
  end for;
  printf "diag %o candidates %o\n", i, cnt;
end for;
quit;
