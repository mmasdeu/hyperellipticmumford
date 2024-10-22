# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
p = 3
prec = 80
L.<a> = Qq(p**2,prec)
x = polygen(QQ)
f = 16*x^6 - 72*x^5 + 37*x^4 + 114*x^3 - 35*x^2 - 24*x
C = HyperellipticCurve(f)
J = C.jacobian()
P1 = J([x^2 - 2*x + 1, -11*x + 5])
P2 = J([x^2 + 40/3*x - 9, -7757/9*x + 555])
fL = f.change_ring(L)
assert len(fL.roots()) >= 5

Cp.<t> = L.extension(x^2-p)
#X, iso = MumfordCurve_from_polynomial(f, base=L, Cp = Cp, fixed_points_file='fixed_points_gl2_example_Q3_30.sobj') 
# JSM: Didn't work for me: TypeError: object of type 'MumfordCurve' has no len()
X, iso = MumfordCurve_from_polynomial(f, base=L, Cp = Cp)
m = 25
X.initialize_groups(m)

print(global_height(X, Cp, P1, P2, 3, m, local_cyclotomic_hom, iso=iso))
# JSM: Didn't work for me. UnboundLocalError: cannot access local variable 'aa' where it is not associated with a value

