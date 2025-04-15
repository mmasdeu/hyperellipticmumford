# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
from darmonpoints.padicperiods import *

p = 5
m = 20
prec = 100
x = QQ['x'].gen()
L.<t> = Qp(p,prec).extension(x^2-p)
f = -351*x^6 + 918*x^5 - 837*x^4 + 394*x^3 - 119*x^2 + 20*x

X, iso = MumfordCurve_from_polynomial(f, base=L,fixed_points_file='debug_lift.sobj')
X.initialize_groups(m)

a, b = 0, 1

## DEBUG
z = L.random_element() # most of them seem to work!
# z = 3*t^-10 + 4*t^-8 + 2*t^-6 + 4*t^-4 + 4*t^-2 + 2 + 2*t^2 + 3*t^3 + t^4 + 2*t^7 + 2*t^8 + t^9 + 3*t^10  #not working
print(f'{z = }')
x = X.F_fc(z, m, 0, 1)
y = X.polynomial()(x).sqrt()
z1 = X.lift_to_Omega((L(x),L(y)), m)
z2 = act(X.generators()[-1], z1)
print((z1/z -1).valuation())
print((z2/z -1).valuation())

### DEBUG
xy0 = 3*5^2 + 2*5^3 + 5^6 + 3*5^12 + 5^8 + 4*5^9 + 3*5^10 + 5^11 + 3*5^12 + 4*5^13 + 3*5^14 + 3*5^15 + 5^16 + 5^17 + 5^18 + 4*5^19 + 3*5^20 + 5^21 + 2*5^22 + 5^23 + 2*5^24 + 2*5^25 + 2*5^26 + 4*5^27 + 5^28 + 4*5^29 + 5^30 + 5^31 + 2*5^33 + 4*5^34 + 4*5^35 + 4*5^36 + 5^38 + 5^39 + O(5^40)
xy1 = 2*5^3 + 4*5^4 + 3*5^5 + 3*5^6 + 4*5^7 + 5^9 + 2*5^11 + 4*5^13 + 3*5^14 + 3*5^15 + 4*5^16 + 4*5^17 + 2*5^18 + 4*5^19 + 4*5^20 + 3*5^21 + 5^22 + 2*5^24 + 2*5^25 + 3*5^26 + 4*5^27 + 4*5^28 + 2*5^29 + 3*5^30 + 2*5^31 + 5^32 + 2*5^33 + 3*5^34 + 5^35 + 3*5^36 + 5^37 + 5^38 + 3*5^40 + 2*5^41 + O(5^42)

z = X.lift_to_Omega((L(xy0), L(xy1)), m) # works
##
