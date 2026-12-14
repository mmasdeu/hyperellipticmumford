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
// arms: [B, D, leaf, leaf]
arms := [[8,2,6,7],[10,3,9,11],[13,4,12,14],[17,5,15,16]];
res := {};
for s in Sym(4) do
  if Order(s) gt 2 then continue; end if;
  for flips in CartesianPower([false,true], 4) do
    perm := [1..n];
    for a in [1..4] do
      b := a^s; src := arms[a]; dst := arms[b];
      perm[src[1]] := dst[1]; perm[src[2]] := dst[2];
      if flips[a] then perm[src[3]] := dst[4]; perm[src[4]] := dst[3];
      else perm[src[3]] := dst[3]; perm[src[4]] := dst[4]; end if;
    end for;
    if not IsIdentity(Sym(n)!perm ^ 2) then continue; end if;
    F := hom<A->A | [A.perm[i] : i in [1..n]]>;
    FPhi := hom<Phi->Phi | [q(B!F(A!(Phi.k @@ q))) : k in [1..Ngens(Phi)]]>;
    fix := Kernel(hom<Phi->Phi | [FPhi(Phi.k) - Phi.k : k in [1..Ngens(Phi)]]>);
    Include(~res, <CycleStructure(s), [flips[a] : a in [1..4]], #fix>);
  end for;
end for;
for r in Sort(SetToSequence(res), func<a,b | a[3]-b[3]>) do print r; end for;
quit;
