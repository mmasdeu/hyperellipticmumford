
C := HyperellipticCurve(x^5 + 5*x^4 - 168*x^3 + 1584*x^2 - 10368*x +
20736);
D, phi := Transformation(C, [1,1,1,0]);
IspMinimal(D,5);
P := C![-12, 720]; Q :=  C![-8, 528]; R :=  C![0, -144]; S :=  C![12, 432]; T := C![36, 7920];
P := phi(P);
Q := phi(Q);
R := phi(R);
S := phi(S);
T := phi(T);
P;Q;R;S;
