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

function good_reps(bas, p, K : multiple_bound := 20, can_divs_bound := 100)
// Given free generators bas = [P1,P2] of the Jacobian of a rank 2
// genus 2 curve C/Q return
// - multiple n1*P1
// - a multiple n2*P2
// - a canonical divisor can_div_1 = [(s1, t1), (s1, -t1)]
// - a canonical divisor can_div_2 = [(s2, t2), (s2, -t2)]
// such that all these divisors split into degree 1 places over the
// p-adic field K.
// To compute the regulator, we use the following heights:
// h1 = -<D1 - can_div_1, D1minus - can_div2>/n1^2
// h2 = <D1 - can_div_1, D2minus - can_div2>/n1/n2
// h3 = -<D2 - can_div_1, D2minus - can_div2>/n2^2
// where D1minus = (hyp. inv)^*(D1),  D2minus = (hyp. inv)^*(D2), 
// then reg = h1*h3-h2^2
  function splits(Q, g)
    if Degree(Q[1]) lt g then return false; end if;
    fact := Factorisation(ChangeRing(Q[1], K));
    if #fact eq 0 then return false; end if;
    return &+[t[2] : t in fact] eq Degree(Q[1]);
  end function;

  multiples := [];
  factors := [];
  C := Curve(Parent(bas[1]));
  f := HyperellipticPolynomials(C);
  g := Genus(C);
  for P in bas do
    n := 0;
    Q := Zero(Parent(bas[1]));
    repeat
      n +:= 1;
      if n gt multiple_bound then
        error "Need larger muliple_bound";
      end if;
      Q +:= P;
    until GCD(f, Q[1]) eq 1 and  splits(Q, g) 
            and &and[GCD(Q[1], P[1]) eq 1 : P in multiples];
    Append(~multiples, Q);
    Append(~factors, n);
  end for;
  can_divs := [];
  s := 0;
  repeat
    s +:= 1;
    if s gt can_divs_bound then
      error "Need larger can_divs_bound";
    end if;

    if &and[Evaluate(P[1], s) ne 0 : P in multiples] and 
                IsSquare(K!Evaluate(f, s)) then
      Append(~can_divs, s);
    end if;
  until #can_divs eq 2;
  return multiples, factors, can_divs;
end function;


function away_int_pairing(P, Q, lambda, mu, p)
  ints := LocalIntersectionData(P, Q : lambda := lambda, mu := mu);
  assert &and[IsOne(t[3]) : t in ints];
  return [[1,0]] cat [[t[1], t[2]] : t in ints | t[1] ne p and t[2] ne 0];
end function;

function heights_data_g2r2(f, p, L, basis)
  Qp := pAdicField(p, 30);
  fp := ChangeRing(f, Qp);         
  K<a> := SplittingField(fp);
  degK := AbsoluteDegree(K);
  k := ResidueClassField(Integers(K));
  degk := Degree(k);
  euler_p := EulerFactor(L, p);
  split := false;
  C := Curve(Parent(basis[1]));

  split := Roots(euler_p) eq [<1,2>] select true else false;
  //assert split;
  ints := [];
  multiples, factors, can_divs := good_reps(basis, p, K);
  ints[1] := away_int_pairing(multiples[1], -multiples[1], 
                                        can_divs[1], can_divs[2], p);
  ints[2] := away_int_pairing(multiples[1], -multiples[2], 
                                        can_divs[1], can_divs[2], p);
  ints[3] := away_int_pairing(multiples[2], -multiples[2], 
                                        can_divs[1], can_divs[2], p);
  away_heights := [-&+[Qp!(t[2])*Log(Qp!t[1]) : t in ints[i]] : i in [1..3]];

  new_data := <f, p, degK, degk, #k, split, Roots(euler_p), <multiples, factors, can_divs, ints, away_heights> >;
  return new_data;
end function;



function reg_data_g2r2(C)
  // Assume C has genus 2 and rank 2
  // return good generators together with additional data required to
  // compute global p-adic heights
  C := SimplifiedModel(C);
  f := HyperellipticPolynomials(C);
  Ns := PrimeDivisors(Integers()! Discriminant(C));
  data := [* 0 : j in [1..#Ns] *];
  torsion_bas, torsion_orders, free_gens := generators_g2(Jacobian(C));
  // For testing purposes, want dependent points:
  dependent_pts := [free_gens[1], 5*free_gens[1]]; 
  L := LSeries(C : LocalData := "Ogg");
  for j in [1..#Ns] do
    if Ns[j] ne 2 then
      try
        //new_data := heights_data_g2r2(f, Ns[j], L, free_gens);
        // For testing purposes, want dependent points:
        new_data := heights_data_g2r2(f, Ns[j], L, dependent_pts);
        data[j] := new_data;
      catch e;
        e;  
      end try;
    end if;
  end for;
  return data;
end function;
