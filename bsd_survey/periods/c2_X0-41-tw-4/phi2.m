mults := [ 2, 2, 2, 2, 2, 1, 1, 2, 1, 2, 1, 1, 2, 1, 1, 1, 2 ];
E := [{2,6},{2,7},{1,8},{2,8},{3,9},{1,10},{3,10},{3,11},{4,12},{1,13},{4,13},{4,14},{5,15},{5,16},{1,17},{5,17}];
n := #mults;
mat := ZeroMatrix(Integers(), n, n);
for e in E do a,b := Explode(Setseq(e)); mat[a,b] := 1; mat[b,a] := 1; end for;
for i in [1..n] do mat[i,i] := -(&+[mat[i,j]*mults[j] : j in [1..n] | j ne i]) div mults[i]; end for;
A := FreeAbelianGroup(n); Z := FreeAbelianGroup(1);
B := Kernel(hom<A->Z | [m*Z.1 : m in mults]>);
R := sub<A | [&+[mat[i,j]*A.i : i in [1..n]] : j in [1..n]]>;
Phi, q := quo<B | [B!r : r in Generators(R)]>;
print "Phi geometric", Phi;
for swap5 in [false, true], swap4 in [false, true] do
  perm := [1..n];
  // arms 2<->3, 8<->10, 6<->9, 7<->11
  for pr in [[2,3],[8,10],[6,9],[7,11]] do perm[pr[1]] := pr[2]; perm[pr[2]] := pr[1]; end for;
  if swap5 then perm[15] := 16; perm[16] := 15; end if; if swap4 then perm[12] := 14; perm[14] := 12; end if;
  F := hom<A->A | [A.perm[i] : i in [1..n]]>;
  // action on Phi
  FPhi := hom<Phi->Phi | [q(B!F(A!(Phi.k @@ q))) : k in [1..Ngens(Phi)]]>;
  fix := Kernel(hom<Phi->Phi | [FPhi(Phi.k) - Phi.k : k in [1..Ngens(Phi)]]>);
  print "swap5", swap5, "swap4", swap4, " Phi(F2) =", #fix, fix;
end for;
quit;
