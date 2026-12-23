/*
  Tamagawa numbers of hyperelliptic Jacobians from Magma's regular model and the
  Frobenius action on its components.

  Magma's ComponentGroup(RegularModel(C, p)) returns the geometric component group
  Phi(kbar). The Tamagawa number is c_p = #Phi(F_p) = #Phi(kbar)^Frob. Often Magma can
  only build the model after an unramified extension (for instance at p = 2 it may extend
  to Q(zeta_3), with residue field F_4), so the Frobenius action is not visible in the
  output. This file reads it off from points:

    For K = Q(zeta_n) with p not dividing n, sigma: zeta -> zeta^p is a Frobenius at the
    primes above p. For a point P of C over the completion K_P, the component of the
    special fibre met by sigma(P) is the Frobenius image of the component met by P.

  Candidates for the Frobenius action are the automorphisms of the weighted dual graph
  (multiplicities and intersection numbers) whose order divides the residue degree f,
  and that agree with every observation. The function returns #Phi^Frob for each of them.
  When that number is the same for all of them (in practice, once points reach every
  multiplicity-1 component), it is the Tamagawa number.

  Usage:
    load "frobenius_tamagawa.m";
    c, info := TamagawaViaFrobenius(C, p, n : Box := 16);
  C is a hyperelliptic curve over Q with integral equation. The result c is an integer, or 0
  if the observations do not determine it; info`values is the set of possible values.

  Limitations:
  - The regular model is built over Q(zeta_n) by Magma; if Magma needs a further
    extension, choose another n (the function stops with an error).
  - The components must be geometrically irreducible over the residue field of
    Q(zeta_n); this is checked against Magma's ComponentGroup.
  - Intersection points are assumed transversal (multiplicity 1 per point and degree);
    the resulting matrix is checked against Magma's IntersectionMatrix up to reordering.
  - Points are searched with x = sum a_i zeta^i, |a_i| <= Box, i < EulerPhi(n), and also
    x / p^k for k in XScales. Points on some components may need a larger box.
*/

// Abelian group Phi = ker(mult) / im(intersection matrix), with the quotient map.
function component_group(mat, mults)
  n := #mults;
  A := FreeAbelianGroup(n);
  Z := FreeAbelianGroup(1);
  B := Kernel(hom< A -> Z | [mults[i] * Z.1 : i in [1..n]] >);
  rels := [B | &+[mat[i, j] * A.i : i in [1..n]] : j in [1..n]];
  Phi, q := quo< B | rels >;
  return Phi, q, A, B;
end function;

// #Phi^tau for a permutation tau of the components (given as a sequence).
function fixed_order(mat, mults, tau)
  Phi, q, A, B := component_group(mat, mults);
  n := #mults;
  // Images of the ORDERED generators Phi.1, ..., Phi.k (Generators(Phi) is an unordered set).
  k := Ngens(Phi);
  if k eq 0 then return 1; end if;
  F := hom< A -> A | [A.tau[i] : i in [1..n]] >;
  imgs := [q(B ! F(A ! (Phi.i @@ q))) : i in [1..k]];
  D := hom< Phi -> Phi | [imgs[i] - Phi.i : i in [1..k]] >;
  return #Kernel(D);
end function;

// Is there a permutation tau with mults2[tau[i]] = mults1[i] and mat2[tau[i], tau[j]] = mat1[i, j]?
function graphs_isomorphic(mat1, mults1, mat2, mults2)
  n := #mults1;
  if n ne #mults2 or Sort(mults1) ne Sort(mults2) then return false; end if;
  found := false;
  procedure extend(~tau, ~used, i, ~found)
    if found then return; end if;
    if i gt n then found := true; return; end if;
    for c in [1..n] do
      if used[c] or mults2[c] ne mults1[i] or mat2[c, c] ne mat1[i, i] then continue; end if;
      if exists{j : j in [1..i-1] | mat1[i, j] ne mat2[c, tau[j]]} then continue; end if;
      tau[i] := c; used[c] := true;
      extend(~tau, ~used, i + 1, ~found);
      used[c] := false;
      if found then return; end if;
    end for;
  end procedure;
  tau := [0 : i in [1..n]]; used := [false : i in [1..n]];
  extend(~tau, ~used, 1, ~found);
  return found;
end function;

// Weighted dual graph of the regular fibres, in Magma's internal fibre order, which is
// the order used by PointOnRegularModel`component_indices.
function dual_graph(M)
  M0 := IntersectionMatrix(M);
  AF := M`abstract_fibres;
  reg := [i : i in [1..#AF] | AF[i]`is_regular];
  pos := AssociativeArray();
  for t in [1..#reg] do pos[reg[t]] := t; end for;
  n := #reg;
  mults := [AF[i]`multiplicity : i in reg];
  mat := ZeroMatrix(Integers(), n, n);
  for pt in M`points do
    if not pt`is_regular then continue; end if;
    fs := [i : i in pt`fibres];
    if #fs lt 2 or not forall{i : i in fs | i in reg} then continue; end if;
    deg := Degree(pt`field, M`k);
    for a in [1..#fs], b in [a+1..#fs] do
      i := pos[fs[a]]; j := pos[fs[b]];
      mat[i, j] +:= deg; mat[j, i] +:= deg;
    end for;
  end for;
  for i in [1..n] do
    s := &+[mat[i, j] * mults[j] : j in [1..n] | j ne i];
    error if s mod mults[i] ne 0, "self-intersection not integral: non-transversal intersection points?";
    mat[i, i] := -(s div mults[i]);
  end for;
  // Check against Magma's matrix up to a simultaneous reordering: an exact isomorphism of
  // weighted graphs. (Comparing characteristic polynomials is not enough: for N136-3 at 2
  // the graph read from the points had the same characteristic polynomial and #Phi as
  // Magma's, but Phi = Z/2 x Z/2 instead of Z/4.)
  error if not graphs_isomorphic(mat, mults, M0, Multiplicities(M)),
    "the dual graph read from the model does not match IntersectionMatrix";
  return mat, mults, reg, pos;
end function;

// All permutations tau of [1..n] preserving mults and mat (backtracking).
function graph_automorphisms(mat, mults)
  n := #mults;
  auts := [];
  procedure extend(~tau, ~used, i, ~auts)
    if i gt n then Append(~auts, tau); return; end if;
    for c in [1..n] do
      if used[c] or mults[c] ne mults[i] or mat[c, c] ne mat[i, i] then continue; end if;
      if exists{j : j in [1..i-1] | mat[i, j] ne mat[c, tau[j]]} then continue; end if;
      tau[i] := c; used[c] := true;
      extend(~tau, ~used, i + 1, ~auts);
      used[c] := false;
    end for;
  end procedure;
  tau := [0 : i in [1..n]]; used := [false : i in [1..n]];
  extend(~tau, ~used, 1, ~auts);
  return auts;
end function;

function perm_order(tau)
  return Order(Sym(#tau) ! tau);
end function;

TamagawaInfo := recformat< values, observations, hit, automorphisms, consistent,
                           multiplicities, matrix, geometric_group, residue_degree >;

function TamagawaViaFrobenius(C, p, n : Box := 16, XScales := [0], MaxPoints := 20000, Precision := 60)
  error if n mod p eq 0, "p must not divide n";
  K<z> := CyclotomicField(n);
  f0, h0 := HyperellipticPolynomials(C);
  CK := BaseChange(C, K);
  M := RegularModel(CK, p);
  error if not IsIdentical(BaseRing(M`C), K) and BaseRing(M`C) ne K,
    "Magma extended the base field again; choose another n";
  mat, mults, reg, pos := dual_graph(M);
  Phi := component_group(mat, mults);
  // Magma's ComponentGroup is the geometric group Phi(kbar). If some component is not
  // geometrically irreducible over the residue field, Phi computed from the dual graph is
  // wrong; comparing orders is not enough (N136-3 at 2 over Q: Z/2 x Z/2 against Z/4).
  error if Invariants(Phi) ne Invariants(ComponentGroup(M)),
    "components are not geometrically irreducible over the residue field; choose a larger n";

  P := Decomposition(K, p)[1][1];
  f := Degree(ResidueClassField(P));
  Kp, m := Completion(K, P : Precision := Precision);
  sig := hom< K -> K | z^p >;
  // sigma on K_P: write y in the basis m(z)^i, i < f, and apply sigma to the basis.
  Bm := Matrix([Eltseq(m(z)^i) : i in [0..f-1]]);
  Bi := Bm^-1;
  function sigma_local(y)
    c := Vector(Eltseq(y)) * Bi;
    return &+[c[i+1] * m(sig(z)^i) : i in [0..f-1]];
  end function;
  PS := PointSet(CK, m);
  _<Y> := PolynomialRing(Kp);
  f0K := ChangeRing(f0, K); h0K := ChangeRing(h0, K);

  obs := {};
  d := EulerPhi(n);
  count := 0;
  for coeffs in CartesianPower([-Box..Box], d) do
    for k in XScales do
      xx := (&+[coeffs[i] * z^(i-1) : i in [1..d]]) / p^k;
      count +:= 1;
      if count gt MaxPoints then break coeffs; end if;
      fx := m(Evaluate(f0K, xx)); hx := m(Evaluate(h0K, xx));
      for r in Roots(Y^2 + hx * Y - fx) do
        y := r[1];
        try
          c1 := PointOnRegularModel(M, PS ! [m(xx), y, 1])`component_indices;
          c2 := PointOnRegularModel(M, PS ! [m(sig(xx)), sigma_local(y), 1])`component_indices;
        catch e
          continue;
        end try;
        if #c1 eq 1 and #c2 eq 1 then
          Include(~obs, <pos[c1[1]], pos[c2[1]]>);
        end if;
      end for;
    end for;
  end for;

  auts := graph_automorphisms(mat, mults);
  cons := [t : t in auts | f mod perm_order(t) eq 0 and forall{o : o in obs | t[o[1]] eq o[2]}];
  error if #cons eq 0, "no graph automorphism is consistent with the observations";
  values := { fixed_order(mat, mults, t) : t in cons };
  hit := { o[1] : o in obs };
  info := rec< TamagawaInfo | values := values, observations := obs, hit := hit,
               automorphisms := #auts, consistent := #cons, multiplicities := mults,
               matrix := mat, geometric_group := Phi, residue_degree := f >;
  return #values eq 1 select Rep(values) else 0, info;
end function;
