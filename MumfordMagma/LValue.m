function find_eigenspace(M, data)
    V := 0;
    for tuple in data do
        M := Kernel(tuple 
        print("Cutting out with prime ",p)
        if V is None:
            V = Plam(Tp).kernel()
        else:
            V = V.intersection(Plam(Tp).kernel())
        print('..dimension=',V.dimension())
        if V.dimension() <= target_dimension:
            return M.submodule(V.basis_matrix() * M.free_module().basis_matrix(), check=False)

        
end function;

//function find_subspace(C)
R := Parent(x);
C := SimplifiedModel(HyperellipticCurve(R![0, 0, 0, 0, 0, -1], R![1, 1, 0, 1]));
p := 1;
level := Conductor(C);
S := CuspidalSubspace(ModularSymbols(level, 2,1));
M := NewSubspace(S);
data := [];
L := LSeries(C : LocalData := "Ogg");
bad := BadPrimes(C);
repeat
  p := NextPrime(p);
  if p notin bad then
    char_poly := Polynomial(Reverse(Coefficients(EulerFactor(L, p))));
    tr := -Coefficient(char_poly, 3);
    nm := Coefficient(char_poly, 2) - 2*p;
    poly := x^2+tr*x+nm;
    M := Kernel([<p, poly>], M);
    assert Dimension(M) ge 2;
  end if;
until Dimension(M) eq 2;  



/*
    V = None
    for p, Plam, Tp in data:
        print('Cutting out with prime ',p)
        if V is None:
            V = Plam(Tp).kernel()
        else:
            V = V.intersection(Plam(Tp).kernel())
        print('..dimension=',V.dimension())
        if V.dimension() <= target_dimension:
            return M.submodule(V.basis_matrix() * M.free_module().basis_matrix(), check=False)
    print('Final dimension is', V.dimension())
    print('Need more primes to reach target dimension?')
    return None
*/
