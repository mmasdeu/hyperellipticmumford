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
P1 = [x^2 - x - 2, -4*x - 1]
P2 = [x^2 + 4*x + 88/21, -9/7*x - 55/7]
s1 = 3
s2 = 5

fL = f.change_ring(L)
assert len(fL.roots()) == 6

D1 = mumford_rep_to_div(P1, L)
D2 = mumford_rep_to_div(P2, L)
D1minus = [(t[0], -t[1]) for t in D1]
D2minus = [(t[0], -t[1]) for t in D2]
assert fL(s1).is_square()
assert fL(s2).is_square()
t1 = fL(s1).square_root()
t2 = fL(s2).square_root()

a1 = P1[0].change_ring(L)
a2 = P2[0].change_ring(L)
b1 = P1[1].change_ring(L)
b2 = P2[1].change_ring(L)

can_div1 = [(s1,t1), (s1,-t1)]
can_div2 = [(s2,t2), (s2,-t2)]

X, iso = MumfordCurve_from_polynomial(f, base=L, embedding=phi, fixed_points_file='gl2.sobj')

m = 30
X.initialize_groups(m)


# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_1, D2minus - can_div2>
# Note that the heights are independent of changes of model.

##
z = K.gen()**3 + K.gen() + K.gen()**7+1
x = X.F_fc(z,30, a,b)
# print(f'Initial lift = {X._initial_lift_Omega(x, m=10)}')
z1 = X.lift_to_Omega((x,None), 30,a,b)
sg = X.generators()[-1]
z2 = act(sg, z1)
print((X.F_fc(z1,30, a, b) - x).valuation())
print((z1 - z).valuation())
print((z2 - z).valuation())


h1 = 0
for D in zip(tt0(D1), tt0(can_div1)):
    for E in zip(tt0(D1minus), tt0(can_div2)):
        print('...')
        h1 += X.height(D, E, m, local_cyclotomic_hom, m_periods=20, max_length=6)


# To debug: try lifting examples where we know the z
# Key is probably to have a good initial lift:
# - how many digits are needed (1 is not enough)
# - what about valuation_range?

h1 = X.height_list(tt([(D1, 1), (can_div1, -1)]), tt([(D1minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h2 = X.height_list(tt([(D1, 1), (can_div1, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h3 = X.height_list(tt([(D2, 1), (can_div1, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)

# The sum of the heights away from 3 are (up to consistent sign):
# [ -19874553409459*3 + O(3^30), 
#   -8232875016712*3^2 + O(3^30), 
#   -18036985125608*3 + O(3^30) ]
#




