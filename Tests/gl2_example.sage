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

X, iso = MumfordCurve_from_polynomial(f, base=K, embedding=K.hom([K.gen()]), fixed_points_file = 'fixed_points_gl2_example_30.sobj')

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


##
a=0;b=1
u = K.gen()
# z = 1 + u + u^3 + u^7
# z = 1 + u^2 + 2*u^5
# z = u + u^6 + 2*u^7
# z = 2 + u + u^2 + u^3
# z = u^-1 + 1 + u + u^3 + u^5
zlist = []
for z0,z1,z2,z3 in tqdm(cartesian_product(4*[range(p)])):
    z = z0 + z1 * u + z2 * u * u + z3*u*u*u
    if z == 0:
        continue
    try:
        x = X.F_fc(z,20, a,b)
    except PrecisionError:
        continue
    zlist.append((z,x))

set_verbose(0)
failures = []
for i, (z, x) in enumerate(zlist):
    print(f'{i = }')
    try:
        z1 = X.lift_to_Omega((x,None), 20,a,b, max_length=5)
        print(((X.F_fc(z1, 20, a,b,max_length=6) / x) - 1).valuation())
        print('...')
    except (RuntimeError,PrecisionError):
        failures.append(i)


# z, x = zlist[26] # 27, 34, 35, 36, 37, 38, 39, fails as well

# y = X.H_fc(z,20, a,max_length=10)
# sc = X.scaling_factor(20, a, b, max_length=10)
# y^2 == sc * f(x)
# valuation_range = X._initial_lift_Omega_slopes(x,a,b)
# initial_lifts = X._initial_lift_Omega(x,a,b,max_length=5)

z = 1 + u^3 + O(u^200)
x = 2*u^-6 + u^-2 + 1 + u^2 + u^4 + 2*u^6
set_verbose(1)
z1 = X.lift_to_Omega((x,None), 20,a,b, max_length=5)#,initial_lift=tuple(initial_lifts))

sg = X.generators()[-1]
z2 = act(sg, z1)
# print((X.F_fc(z1,20,a,b) - x).valuation())
print((X.F_fc(z2,20,a,b) - x).valuation())

###
x,y = (D1-can_div1).apply_map(iso).as_list_of_differences()[0][0]
z1 = X.lift_to_Omega((x,None),15,a,b)
sg = X.generators()[-1]
z2 = act(sg, z1)
x1 = X.F_fc(z1, 20,a,b,max_length=20)
x2 = X.F_fc(z2, 20,a,b,max_length=20)
y10 = X.H_fc(z1,15,a)



# The sum of the heights away from 3 are (up to consistent sign):
# [ -19874553409459*3 + O(3^30), 
#   -8232875016712*3^2 + O(3^30), 
#   -18036985125608*3 + O(3^30) ]
#




