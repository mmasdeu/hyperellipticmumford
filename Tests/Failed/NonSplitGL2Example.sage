from discontinuous_groups import *

p = 3
m = 25
prec = 100
K = Qp(p,prec)
x = polygen(K)
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
C = HyperellipticCurve(f)

g = f.factor()[-1][0] # only degree 2 factor, rest is linear
L.<w> = Qp(3,prec).extension(g) # deg 2
K.<u> = Qp(3,prec).extension(g(x**2)) # deg 4, contains L
phi = L.hom([u**2])
K.register_coercion(phi)
fL = f.change_ring(L)
assert len(fL.roots()) == 6

X, iso = MumfordCurve_from_polynomial(f, base=K, fixed_points_file='nonsplitgl2example_25.sobj')
#jsm 17-04-25: TypeError: Fixed points (defined over 3-adic Eisenstein Extension Field in w defined by x^2 - 74494547757486665212035/355613768291880389984*x + 1066841304875641169952/73783320220902904432067) cannot be coerced to base (=3-adic Eisenstein Extension Field in u defined by x^4 - 74494547757486665212035/355613768291880389984*x^2 + 1066841304875641169952/73783320220902904432067).

X.initialize_groups(m)
# X.save_fixed_points(f'nonsplitgl2example_{m}.sobj')

P = C(-1,3)
wP = C(-1,-3)
Q = C(2,9)
wQ = C(2,-9)

Div = Divisors(K.cartesian_product(K))
D = Div(P[:2]) - Div(wP[:2])
E = Div(Q[:2]) - Div(wQ[:2])

# z0 = 1+u+2*u^3+u^5; xtest = X.F_fc(z0,m,0,1)
# X.lift_to_Omega((xtest,None), m, initial_lift=z0)
# X.lift_to_Omega((P[0],None), m)

# xtest = u^6 + u^10 + 2*u^14 + 2*u^16 + 2*u^20 + u^22 + u^26 + u^28 + u^30 + 2*u^36 + 2*u^38 + 2*u^40 + u^44
xtest = phi(w^3+w^5+2*w^7+2*w^8+2*w^10+w^11+w^13+w^14+w^15+2*w^18+2*w^19+2*w^20 +O(w^21))
Th = X.theta01
z = K['z'].gen(); rf = Th.rational_function_approximation(z,10)


ht1 = X.height(D, E, m, local_cyclotomic_hom, iso=iso)
ht2 = X.height(E, D, m, local_cyclotomic_hom, iso=iso)
assert ht1 == ht2
print(ht1)


X.lift_x_to_Omega(xtest,m)

il = K(2*u^2 + u^8 + 2*u^10 + u^12 + u^16 + 2*u^18 + u^22 + u^23 + 2*u^24 + 2*u^26 + u^27 + 2*u^28 + u^29 + u^34 + u^35 + u^36 + 2*u^37 + 2*u^38 + 2*u^39 + 2*u^42 + u^43 + 2*u^44 + u^45 + 2*u^46 + u^47 + 2*u^48)
X.lift_x_to_Omega(xtest,m, initial_lift=il)
