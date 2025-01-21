# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
p = 3
prec = 80
x = polygen(QQ)
L.<a> = Qq(p**2,prec,modulus=x^2+2*x+2)
f = 16*x^6 - 72*x^5 + 37*x^4 + 114*x^3 - 35*x^2 - 24*x
C = HyperellipticCurve(f)
J = C.jacobian()
P1 = J([x^2 - 2*x + 1, -11*x + 5])
# P2 = J([x^2 + 40/3*x - 9, -7757/9*x + 555]) # Cannot lift
P2 = J([x^2 - 51/20*x + 5/4, 186/25*x - 6])
fL = f.change_ring(L)
assert len(fL.roots()) >= 5

Cp.<t> = L.extension(x^2-p)
X, iso = MumfordCurve_from_polynomial(f, base=L, Cp = Cp, fixed_points_file='fixed_points_gl2_example_Q3_40.sobj')
m = 40 # With higher m, takes very long
X.initialize_groups(m)

print(global_height(X, Cp, P1, P2, m, local_cyclotomic_hom, iso=iso))
# 3^3 + 3^4 + 3^5 + 2*3^6 + 2*3^7 + 2*3^8 + 2*3^9 + 2*3^10 + 2*3^11 + 3^14 + 3^15 + 3^16 + 3^17 + 2*3^18 + O(3^20)

# JSM: Didn't work for me. UnboundLocalError: cannot access local variable 'aa' where it is not associated with a value
# MMS: works with the new P2 (Jan 15, 2025)

