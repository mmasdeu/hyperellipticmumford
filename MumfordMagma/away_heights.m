// TODO:
// 1) Allow more general idele class characters
// 2) Check signs, for f's sake!
// 3) Make everything automatic for the regulator?
// 4) Allow more general representatives?



function p_adic_splitting(P, p : K := 0, prec := 50)
  // For a point P on the Jacobian of a hyperelliptic curve over QQ or over
  // QP, find an 
  // extension L of Qp such that the unique effective divisor of minimal
  // degree representing P splits completely over L and return
  // the points in the decomposition with multiplicity.
  // If K is given, only consider extensions L of K.

  if Type(K) eq RngIntElt then
    K := pAdicField(p, prec);
  end if;
  f := HyperellipticPolynomials(Curve(Parent(P)));

  // The divisor D is out by P[1] and y-P[2].
  aK := ChangeRing(P[1], K);
  bK := ChangeRing(P[2], K);
  fK := ChangeRing(f, K);
  L := SplittingField(aK); 
  roots := Roots(ChangeRing(aK, L));
  fL := ChangeRing(fK, L);
  bL := ChangeRing(bK, L);
  points := [<[roots[i,1], Evaluate(bL, roots[i,1])], roots[i, 2]> : i in [1..#roots]];
  return points;
end function;
  
function good_reps_multiples(pts, p : degree_bound := 1, multiple_bound := 20, prec := 50)
  // Given a sequence pts of points on the Jacobian of a hyperelliptic
  // curve, find a sequence of multiples n_P*P for P in pts such that
  // - the p-adic splitting fields of the Mumford divisors representing 
  //   n_P*P are small wrt to the p-adic splitting field of the ramification
  //   points
  // - the different divisors have disjoint support

  C := Curve(Parent(pts[1]));
  f := HyperellipticPolynomials(C);
  Qp := pAdicField(p, prec);
  fp := ChangeRing(f, Qp);
  K := SplittingField(fp);
  fK := ChangeRing(f, K);
  multiples := [];
  factors := [];
  curve_reps := [* *];
  g := Genus(C);
  for P in pts do
    n := 0;
    Q := Zero(Parent(pts[1]));
    repeat
      n +:= 1;
      if n gt multiple_bound then
        error "Need larger muliple_bound";
      end if;
      Q +:= P;
      curve_pts := p_adic_splitting(Q, p : K := K, prec := prec);
      try 
        deg := Degree(Universe(curve_pts[1,1]), K);
        // The base field of curve_pts should be an extension of K
      catch e;
        e; // something went wrong...
        deg := degree_bound+1;
      end try;
    until deg le degree_bound and &and[GCD(Q[1], R[1]) eq 1 : R in multiples]
            and not IsZero(Evaluate(f, Q[1])) and IsEven(Degree(Q[1])); 
    // want disjoint support, but no Weierstrass points in representatives
    Append(~multiples, Q);
    Append(~factors, n);
    Append(~curve_reps, curve_pts);
  end for;
  return multiples, factors, curve_reps; //can_divs;

end function;

function heights_data(P, Q, p : degree_bound := 1, prec := 50)

  // Given points P,Q on the Jacobian of a hyperelliptic
  // curve, return multiples n*P and m*Q with representative suitable for
  // local height pairings at p and away from p, 
  // together with local heights away from p.  

  multiples, factors, curve_reps := good_reps_multiples([P,Q], p :
                                degree_bound := degree_bound, prec := prec);
                                
  // So multiples contains the points n*P and m*Q. Their minimal effective
  // divisor represtnatives D_nP and D_nQ in good position have even
  // degree 2*l, so we can represent n*P as D_nP - l*D_a, where
  // D_s = (s, t) + (s,-t) is linearly equivalent to 0.
  // We choose D_s for n*P and m*Q so that they split over the splitting
  // field of the ramification points and so that the divisor
  // representatives are disjoint.

  C := Curve(Parent(P));
  f := HyperellipticPolynomials(C);
  Qp := pAdicField(p, prec);
  fp := ChangeRing(f, Qp);
  K := SplittingField(fp);
  fK := ChangeRing(f, K);
  minus_divs_x := [];
  s := 0;
  repeat
    s +:= 1;
    if &and[Evaluate(P[1], s) ne 0 : P in multiples] and 
                                              IsSquare(K!Evaluate(f, s)) then
      Append(~minus_divs_x, s);
    end if;
  until #minus_divs_x eq 2;

  ints := LocalIntersectionData(multiples[1], multiples[2] : lambda :=
                                        minus_divs_x[1], mu := minus_divs_x[2]);

  sum_away_heights := -&+[Qp!(t[2])*Log(Qp!t[1]) : t in ints | t[1] ne p];
  return multiples, factors, minus_divs_x, sum_away_heights, ints;
end function;




