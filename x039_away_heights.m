// Compute local heights away from 3 on X0(39)
// between D=(0,1)-(infty_+) and E=(0,-1)-(infty_-)
// D represents a point P on J0(39) of order 14
// and E represents -P, so the global 3-adic Schneider height
// must be trivial.
//
// This requires https://github.com/emresertoz/neron-tate
AttachSpec("spec");
f := (x^4 - 7*x^3 + 11*x^2 - 7*x + 1)*(x^4 + x^3 - x^2 + x + 1);
C := HyperellipticCurve(f);
pts := Points(C:Bound:=100);
D := pMinimalWeierstrassModel(C,2);
assert #AbelianGroup(Jacobian(ChangeRing(D, GF(2)))) eq 28;
P := (C![0,1])-(C![1,1,0]);
Q := (C![0,-1])-(C![1,-1,0]);
assert Q eq -P;
assert(Order(P)) eq 14;
D := Divisor(C![0,1])-Divisor(C![1,1,0]);
E := Divisor(C![0,-1])-Divisor(C![1,-1,0]);
// want local heights away from 3
int_numbers := NonArchimedeanIntersectionNumbers(D,E : exclude := [3]);
assert IsEmpty(int_numbers);
// no local heights away from 3
// Hence the local height at 3 must also vanish.


