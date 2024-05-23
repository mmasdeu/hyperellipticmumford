function splits(Q, g, K)
  fact := Factorisation(ChangeRing(Q[1], K));
  if #fact eq 0 then return false; end if;
  return &+[t[2] : t in fact] eq Degree(Q[1]);
end function;



function good_representatives(P1, P2, p : multiple_bound := 20, can_divs_bound := 30)
  // Given points P1,P2 on the Jacobian of a hyperelliptic curve C:y^2=f(x)
  // over Q and a prime p compute
  // - a multiple n1*P1
  // - a multiple n2*P2
  // - a Q-divisor E1 = g/2*((s1, t1) + (s1, -t1))
  // - a Q-divisor E2 = g/2*((s2, t2) + (s2, -t2))
  //
  // such that the effective reduced divisors D_i representing n_i*P_i
  // - have degree g (TODO: Get rid of this)
  // - are in general position (i.e. no Weierstrass points in support)
  // - have disjoint support, not containing (s_i, +-t_i)
  // - have ptwise K-rational support, where K is the splitting field of f over Qp
  //
  // The output is [n1*P1, n2*P2], [n1,n2], [s1,s2].
  //
  // To compute the global p-adic height, use
  // h(P1,P2) = h(n1*P1, n2*P2)/(n1*n2)
  //  = h_p(D1-E1, D2-E2)/(n1*n2) + \sum_{q\ne p}h_q(D1-E1, D2-E2)/(n1*n2) 
  //  where h_v is the local p-adic height at v, and q runs through all
  //  finite primes away from p.
  //
  //  Note: It's not a problem if g is odd and E1, E2 aren't really
  //  divisors, because the height pairing is Q-linear.

  assert Parent(P1) eq Parent(P2);
  assert IsPrime(p);
  J := Parent(P1);
  C := Curve(J);
  f, h := HyperellipticPolynomials(C);
  assert h eq 0;
  Qp := pAdicField(p, 30);
  K<a> := SplittingField(ChangeRing(f, Qp));

  Ps := [];
  factors := [];
  g := Genus(C);
  for P in [P1,P2] do
    n := 0;
    Q := Zero(J);
    repeat
      n +:= 1;
      if n gt multiple_bound then
        error "Need larger multiple_bound. Or perhaps J is torsion?";
      end if;
      Q +:= P;
    until Degree(Q[1]) eq g and GCD(f, Q[1]) eq 1 and splits(Q, g, K) 
            and &and[GCD(Q[1], P[1]) eq 1 : P in Ps];
    Append(~Ps, Q);
    Append(~factors, n);
  end for;
  ss := [];
  s := 0;
  repeat
    s +:= 1;
    if s gt can_divs_bound then
      error "Need larger can_divs_bound";
    end if;

    if &and[Evaluate(P[1], s) ne 0 : P in Ps] and 
                IsSquare(K!Evaluate(f, s)) then
      Append(~ss, s);
    end if;
  until #ss eq 2;
  return Ps, factors, ss;
end function;

// 1. Create hyperelliptic curve in magma from the (QQ-based) one on Sage
// 2. Get generators for the MW group in Magma.
// 3. Given points on Jacobian of C, from magma, call good_representatives
// 4.
//  4.1 feed output of good_representatives to away_heights (not the factors)
//  4.2 together with height at p (using output of good_reps as well),
//      use formula above to get global height (now use factors)

function away_heights(P1, P2, s1, s2, p)
  // Given points P1,P2 on the Jacobian of a hyperelliptic curve C:y^2=f(x)
  // over Q, and integers s1, s2, and a prime p compute
  //     \sum_{q\ne p}h_q(D1-E1, D2-E2),
  // where 
  // - D_i is the effective reduced divisor representing P_i
  // - E_i is the Q-divisor g/2*((s_i, *) + (s_i, -*))
  // - h_q is the local p-adic height at q
  // - q runs through all finite primes away from p 
  //
  // The local p-adic height h_q(D1-E1, D2-E2) is equal to
  // (D1-E1, D2-E2)_q*log_p(q), where  (D1-E1, D2-E2)_q is the 
  // (Q-valued) intersection multiplicity.  
  // 
  // Output: \sum_{q\ne p}h_q(D1-E1, D2-E2) and the enumerated sequence
  // containing all (D1-E1, D2-E2)_q that are nonzero
  
  assert Parent(P1) eq Parent(P2);
  assert IsPrime(p);
  assert s1 ne s2;
  g := Genus(Curve(Parent(P1)));
  assert Degree(P1[1]) eq g and Degree(P2[1]) eq g; // TODO: Get rid of this)
  ints := LocalIntersectionData(P1, P2 : lambda := s1, mu := s2);
  ints := [[t[1], t[2]] : t in ints | t[1] ne p and t[2] ne 0];
  Qp := pAdicField(p, 30);
  sum_of_away_heights := -&+[Qp!(t[2])*Log(Qp!t[1]) : t in ints];
  return sum_of_away_heights, ints;
end function;

