from discontinuous_groups import *

pp = 5
prec = 100
x = QQ['x'].gen()
K = Qp(pp, prec)
Cp.<t> = K.extension(x^2-pp)
m = 40
x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
Div = Divisors(K.cartesian_product(K))

X = MumfordCurve(pol, K, Cp = Cp, fixed_points_file='fixed_points_heights.sobj')
X.initialize_groups(m)


# First test: points defined over Qp, no Weierstrass points
D = Div([(1,X.lift_x(7,m))]) - Div([(1,X.lift_x(10,m))])
E = Div([(1,X.lift_x(-3,m))]) - Div([(1,X.lift_x(-18,m))])
ht1 = X.height_list(D, E, m, local_cyclotomic_hom)
ht2 = X.height_list(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2
# ht1 = 2*5 + 5^3 + 5^4 + 2*5^5 + 4*5^6 + 2*5^7 + 5^8 + 4*5^9 + 4*5^10 + 3*5^11 + 5^13 + 5^14 + 2*5^15 + 2*5^16 + 3*5^17 + 4*5^18 + O(5^20) # Computed on March 31, 2024
ht1 # 2*5 + 4*5^2 + 3*5^3 + 3*5^5 + 2*5^7 + O(5^8) # old computation


## Second test: points defined over Qp, involving Weierstrass points --
E = Div([(1,(K(1),K(0))), (-1,(K(0),K(0)))])

ht1 = X.height_list(D, E, m, local_cyclotomic_hom)
ht2 = X.height_list(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2
# ht1 = 2*5 + 5^3 + 5^4 + 2*5^5 + 4*5^6 + 2*5^7 + 5^8 + 4*5^9 + 4*5^10 + 3*5^11 + 5^13 + 5^14 + 2*5^15 + 2*5^16 + 3*5^17 + 4*5^18 + O(5^20) # Computed on March 31, 2024
ht1 # 2*5 + 5^2 + 3*5^3 + 2*5^4 + O(5^5)


## Third test: one point not defined over Qp
# pp = 5
# prec = 30
# m = 6
L = Qq(pp**2, prec, names = 'b')
# x = polygen(L)
# pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
# X = MumfordCurve(pol, L)
# X.initialize_groups(m) # takes long
D = [X.lift_x(7), X.lift_x(10)]
E = [X.lift_x(L(3)), X.lift_x(-18)]
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)

## Sanity check 0: test equation
from darmonpoints.padicperiods import *

## Sanity check: test periods
# [[Ag, Bg], [_, Dg]] = X.periods(20)
# q1inv = (Bg * Dg) ** -1
# q2inv = (Bg * Ag) ** -1
# q3inv = Bg
A, B, _, D = X.periods(m).list()
q1 = (B**-1*D)
q2 = (A*B**-1)
q3 = B

p1 = q1.sqrt()
p2 = q2.sqrt()
p3 = q3.sqrt()
xv = xvec_padic(p1, p2, p3, q1, q2, q3, 15)
j1, j2, j3 = igusa_clebsch_absolute_from_xvec(xv)

Hf = HyperellipticCurve(pol)
j1g, j2g, j3g = Hf.absolute_igusa_invariants_wamelen()


# Test 2
p = 5
prec = 30
K = Qp(pp,prec)
m = 12

x = polygen(K)
pol = x*(x-1)*(x+180)*(x-295)*(x-650)

X = MumfordCurve(pol, base=K, Cp = K.extension(x^2-p,names='t'))
X.initialize_groups(m)

D = [(x0, pol(x0).sqrt()) for x0 in [2,7]]
E = [(x0, pol(x0).sqrt()) for x0 in [12,17]]
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2

