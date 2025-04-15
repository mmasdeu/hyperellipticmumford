






x = QQ['x'].gen()
f3 = -24*x^5 - 35*x^4 + 114*x^3 + 37*x^2 - 72*x + 16
C3 = HyperellipticCurve(f3)
J = C3.jacobian()
P1 = J([x-1, -6])
P2 = J([x, -4])
