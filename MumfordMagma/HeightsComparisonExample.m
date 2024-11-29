f := -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33;
C := SimplifiedModel(HyperellipticCurve(f));
J := Jacobian(C);
RankBounds(J);
A,phi:=MordellWeilGroupGenus2(J);
P := C![-1,3];
wP := -P;
Q := C![2,9];
wQ := -Q
