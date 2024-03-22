# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 3
prec = 50
x = polygen(QQ)
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
g = f.change_ring(Qp(p,50)).factor()[3][0]
L.<w> = Qp(3,prec).extension(g) # deg 2
K.<u> = Qp(3,prec).extension(g(x**2)) # deg 4, contains L
phi = L.hom([u**2])
K.register_coercion(phi)
P1 = [x^2 - x - 2, -4*x - 1]
P2 = [x^2 + 4*x + 88/21, -9/7*x - 55/7]
s1 = 3
s2 = 5
Div = Divisors(L.cartesian_product(L))

fL = f.change_ring(L)
assert len(fL.roots()) == 6

D1 = mumford_rep_to_div(P1, L)
D2 = mumford_rep_to_div(P2, L)
D1minus = minus(D1)
D2minus = minus(D2)
assert fL(s1).is_square()
assert fL(s2).is_square()
t1 = fL(s1).square_root()
t2 = fL(s2).square_root()

a1 = P1[0].change_ring(L)
a2 = P2[0].change_ring(L)
b1 = P1[1].change_ring(L)
b2 = P2[1].change_ring(L)

can_div1 = Div((s1,t1)) + Div((s1,-t1))
can_div2 = Div((s2,t2)) + Div((s2,-t2))

X, iso = MumfordCurve_from_polynomial(f, base=L, Cp = K, fixed_points_file = 'fixed_points_gl2_example_30.sobj')

m = 30
X.initialize_groups(m)


# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_1, D2minus - can_div2>
# Note that the heights are independent of changes of model.

#####
h1 = X.height_list((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20)
h2 = X.height_list((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20)
h3 = X.height_list((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20)

### DEBUG: can't lift this guy
x = 2*w^7 + 2*w^8 + w^12 + 2*w^13 + w^16 + 2*w^17 + 2*w^19 + 2*w^21 + 2*w^22 + 2*w^23 + 2*w^25 + w^26 + 2*w^27 + w^28 + 2*w^29 + 2*w^32 + w^33 + w^34 + 2*w^35 + w^36 + w^37 + 2*w^38 + 2*w^39 + w^40 + 2*w^41 + 2*w^43 + w^44 + w^46 + w^47 + w^48 + w^49 + 2*w^50 + 2*w^51 + w^52 + 2*w^53 + 2*w^54 + 2*w^55 + w^59 + w^60 + w^61 + 2*w^62 + 2*w^63 + 2*w^64 + w^66 + 2*w^69 + w^70 + 2*w^71 + 2*w^73 + w^74 + 2*w^75 + w^76 + w^77 + w^79 + 2*w^80 + w^81 + 2*w^82 + w^83 + 2*w^84 + 2*w^87 + 2*w^88 + w^90 + 2*w^94 + w^95 + w^96 + O(w^99)
X.lift_x_to_Omega(x, m,0,1)


# The sum of the heights away from 3 are (up to consistent sign):
# [ -19874553409459*3 + O(3^30), 
#   -8232875016712*3^2 + O(3^30), 
#   -18036985125608*3 + O(3^30) ]
#




