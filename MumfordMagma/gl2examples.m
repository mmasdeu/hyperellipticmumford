load "regdata.log";
load "init_data_regulator.m";
/*
for R in regdata do
  if Type(R) eq List then
    for i := 1 to #R do
      data := R[i];
      if Type(data) eq Tup then
        if data[3] eq 1 and data[4] eq 1 then
          //<i,data[2], data[3], data[4]>;
          data;
        end if;
      end if;
    end for;
  end if;
end for;
*/

  // p=5 example
  // 
Zt<t> := PolynomialRing(Integers());
/*
f5 := 20*x^5 - 19*x^4 + 118*x^3 - 169*x^2 + 50*x + 25;
C5 := HyperellipticCurve(f5);
euler_factors := [];
char_polys := [];
L := LSeries(C5 : LocalData := "Ogg");
for p in PrimesInInterval(3,200) do
  Append(~euler_factors, <p, Zt!EulerFactor(L, p)>);
  Append(~char_polys, <p, Polynomial(Reverse(Coefficients(EulerFactor(L, p))))>);
end for;
  

D5 := Transformation(C5, [0,1,1,1]);
*/
//reg_data_g2r2(D5);
// p=3 example
f3 := -24*x^5 - 35*x^4 + 114*x^3 + 37*x^2 - 72*x + 16;
C3 := HyperellipticCurve(f3);
D3 := Transformation(C3, [0,1,1,0]);
data3 := reg_data_g2r2(D3);

