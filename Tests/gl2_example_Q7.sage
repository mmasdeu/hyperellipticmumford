from discontinuous_groups import *
p = 7
prec = 50
L = Qp(p,prec)
x = polygen(QQ)
f = 9*x^6 - 18*x^5 + 75*x^4 + 30*x^3 + 165*x^2 + 72*x + 108
P1 = [x^2 - 2*x + 1, 18*x + 3 ]
P2  = [ x^2 - 563/212*x + 687/212, -948045/44944*x + 571725/44944 ]

s1 = 8
s2 = 9

Cp.<t> = L.extension(x^2-p)
fL = f.change_ring(L)
assert len(fL.roots()) >= 5

X = MumfordCurve_from_polynomial(fL, base=L, Cp = Cp)

m = 16
X.initialize_groups(m)

M.<g> = Qq(7**2, prec)
Cp2.<u> = M.extension(x^2-p)

phi = Cp.hom([u], codomain=Cp2)
try:
    Cp2._unset_coercions_used()
    Cp2.register_conversion(phi)
    Cp2.register_coercion(phi)
except AssertionError: pass

X = X.change_ring(M, Cp = Cp2)

X = MumfordCurve_from_polynomial(fL, base=M, Cp = Cp2, ncpus = 5, fixed_points_file='debug_Q7.sobj'); m=16

# DEBUG
x = 4 + 4*7^2 + 6*7^3 + 5*7^4 + 7^5 + 2*7^6 + 4*7^7 + 5*7^8 + 5*7^9 + 2*7^10 + 5*7^11 + 7^12 + 2*7^13 + 6*7^15 + 6*7^16 + 4*7^18 + 3*7^19 + 7^20 + 6*7^21 + 4*7^23 + 5*7^24 + 7^25 + 7^26 + 7^27 + 6*7^28 + 2*7^29 + 4*7^31 + 5*7^32 + 3*7^33 + 7^34 + 4*7^35 + 7^36 + 4*7^38 + 3*7^39 + 4*7^41 + 6*7^42 + 7^43 + 4*7^44 + 2*7^45 + 6*7^46 + 2*7^47 + O(7^48)
# answer is 2*u^4 + 5*u^6 + 4*u^8 + 5*u^10 + u^12 + 4*u^14 + 5*u^16 + O(u^104)
X.lift_x_to_Omega(Cp2(x), m=m)

z1 = u**6*(5 + 5*u^2 + 4*u^4 + 2*u^6 + 3*u^8 + 6*u^10 + 3*u^12)
z2 = u**4*(5 + 4*u^2 + 4*u^4 + 5*u^6 + 6*u^8 + 3*u^12 + 6*u^14 + 6*u^16)
z3 = 4 + 2*u^2 + 6*u^4 + 3*u^6 + u^8 + 4*u^10 + u^12 
X.lift_x_to_Omega(Cp2(x), m=m, initial_lift=X.W.to_fundamental_domain(z1)[0])


x = 3*7 + 3*7^2 + 4*7^3 + 3*7^4 + 5*7^6 + 7^8 + 6*7^9 + 2*7^10 + 6*7^11 + 4*7^12 + 2*7^14 + 2*7^15 + 7^17 + 5*7^18 + 5*7^19 + 3*7^20 + 2*7^21 + 7^22 + 4*7^24 + 2*7^25 + 6*7^26 + 3*7^27 + 2*7^28 + 6*7^29 + 3*7^31 + 3*7^32 + 3*7^33 + 2*7^34 + 2*7^35 + 2*7^36 + 5*7^37 + 5*7^38 + 2*7^39 + 5*7^40 + 6*7^41 + 6*7^42 + 3*7^43 + 6*7^44 + 2*7^45 + O(7^47)
X.lift_x_to_Omega(Cp2(x), m=m)
z = 2*u^2 + 2*u^4 + u^6 + 4*u^8 + O(u^102)

while True:
    z0 = L.random_element()    
    z = z0 * u**0
    # z = 5 + 6*7^2 + 4*7^4 + z0*7^5
    # z = 3*u^4 + z0 * u^6
    try:
        x0 = X.F_fc(z, m, 0, 1)
    except AssertionError:
        continue
    if (x0 - x).valuation() > 0:
        print(z)
        print(x0-x)
        break

x = 2*7^2 + 4*7^3 + 4*7^4 + 4*7^5 + 7^6 + 3*7^7 + 7^8 + 6*7^9 + 7^10 + 6*7^11 + 5*7^13 + 6*7^14 + 7^15 + 5*7^16 + 6*7^17 + 7^18 + 7^19 + 2*7^20 + 3*7^21 + 7^22 + 6*7^24 + 7^25 + 7^26 + 5*7^27 + 4*7^29 + 6*7^31 + 5*7^32 + 5*7^33 + 7^36 + 2*7^37 + 7^39 + 5*7^40 + 5*7^41 + 6*7^42 + 6*7^43 + 5*7^45 + 3*7^46 + 5*7^47 + O(7^48)
y = (3*g + 5)*7^5 + g*7^6 + (5*g + 6)*7^7 + (6*g + 6)*7^8 + 3*7^9 + g*7^10 + (2*g + 1)*7^11 + (4*g + 2)*7^12 + (4*g + 2)*7^13 + (4*g + 2)*7^14 + (g + 4)*7^15 + (5*g + 2)*7^16 + (2*g + 1)*7^17 + (4*g + 2)*7^18 + (g + 4)*7^19 + (5*g + 2)*7^20 + (g + 4)*7^21 + (6*g + 6)*7^22 + (3*g + 1)*7^23 + (5*g + 6)*7^24 + (5*g + 2)*7^25 + (2*g + 1)*7^26 + (3*g + 5)*7^27 + (3*g + 1)*7^28 + (3*g + 5)*7^29 + (2*g + 4)*7^30 + (2*g + 4)*7^31 + (2*g + 4)*7^32 + (4*g + 5)*7^33 + (5*g + 2)*7^34 + (g + 4)*7^35 + g*7^36 + (6*g + 3)*7^37 + (2*g + 1)*7^38 + (3*g + 5)*7^39 + (4*g + 5)*7^40 + (3*g + 1)*7^41 + (2*g + 1)*7^42 + (2*g + 1)*7^43 + (3*g + 5)*7^44 + (3*g + 1)*7^45 + (3*g + 5)*7^46 + (4*g + 5)*7^47 + (3*g + 1)*7^48 + O(7^49)
z1 = 3*g*u^4 + (3*g + 5)*u^6 + (g + 2)*u^8 + (5*g + 2)*u^10 + (g + 5)*u^12 + O(u^104)
z2 = 2 + 4*g*u^4 + (3*g + 2)*u^6 + (5*g + 4)*u^8 + (g + 4)*u^10 + (5*g + 1)*u^12 + (6*g + 6)*u^14 + (6*g + 6)*u^16 + (6*g + 6)*u^18 + (6*g + 6)*u^20 + (6*g + 6)*u^22 + (6*g + 6)*u^24 + (6*g + 6)*u^26 + (6*g + 6)*u^28 + (6*g + 6)*u^30 + (6*g + 6)*u^32 + (6*g + 6)*u^34 + (6*g + 6)*u^36 + (6*g + 6)*u^38 + (6*g + 6)*u^40 + (6*g + 6)*u^42 + (6*g + 6)*u^44 + (6*g + 6)*u^46 + (6*g + 6)*u^48 + (6*g + 6)*u^50 + (6*g + 6)*u^52 + (6*g + 6)*u^54 + (6*g + 6)*u^56 + (6*g + 6)*u^58 + (6*g + 6)*u^60 + (6*g + 6)*u^62 + (6*g + 6)*u^64 + (6*g + 6)*u^66 + (6*g + 6)*u^68 + (6*g + 6)*u^70 + (6*g + 6)*u^72 + (6*g + 6)*u^74 + (6*g + 6)*u^76 + (6*g + 6)*u^78 + (6*g + 6)*u^80 + (6*g + 6)*u^82 + (6*g + 6)*u^84 + (6*g + 6)*u^86 + (6*g + 6)*u^88 + (6*g + 6)*u^90 + (6*g + 6)*u^92 + (6*g + 6)*u^94 + (6*g + 6)*u^96 + (6*g + 6)*u^98 + O(u^100)
sc = 3 + 6*u + 5*u^4 + (4*g + 2)*u^5 + (4*g + 1)*u^6 + (2*g + 6)*u^7 + 5*g*u^8 + (g + 5)*u^9 + O(u^10)
Hz0 = (6*g + 3)*u^8 + (6*g + 3)*u^9 + (6*g + 3)*u^10 + (5*g + 6)*u^11 + (6*g + 3)*u^12 + O(u^13)
y = (3*g + 5)*7^5 + g*7^6 + (5*g + 6)*7^7 + (6*g + 6)*7^8 + 3*7^9 + g*7^10 + (2*g + 1)*7^11 + (4*g + 2)*7^12 + (4*g + 2)*7^13 + (4*g + 2)*7^14 + (g + 4)*7^15 + (5*g + 2)*7^16 + (2*g + 1)*7^17 + (4*g + 2)*7^18 + (g + 4)*7^19 + (5*g + 2)*7^20 + (g + 4)*7^21 + (6*g + 6)*7^22 + (3*g + 1)*7^23 + (5*g + 6)*7^24 + (5*g + 2)*7^25 + (2*g + 1)*7^26 + (3*g + 5)*7^27 + (3*g + 1)*7^28 + (3*g + 5)*7^29 + (2*g + 4)*7^30 + (2*g + 4)*7^31 + (2*g + 4)*7^32 + (4*g + 5)*7^33 + (5*g + 2)*7^34 + (g + 4)*7^35 + g*7^36 + (6*g + 3)*7^37 + (2*g + 1)*7^38 + (3*g + 5)*7^39 + (4*g + 5)*7^40 + (3*g + 1)*7^41 + (2*g + 1)*7^42 + (2*g + 1)*7^43 + (3*g + 5)*7^44 + (3*g + 1)*7^45 + (3*g + 5)*7^46 + O(7^47)
ratio = (4*g + 2)*u^-2 + (6*g + 3) + (4*g + 2)*u^2 + O(u^3)

#####

J = Jacobian(HyperellipticCurve(f))

gens = free_generators_g2(J)

reg = regulator_cyclotomic(J, X, M, m)[0]

new_gens = [3*gens[0], -2*gens[1]]
new_rec = regulator_cyclotomic(J, X, L, m, gens=new_gens, index=6)[0]
new_reg/reg


# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_2, D2minus - can_div2>
# Note that the heights are independent of changes of model.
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


a, b = 0, 1
tt = lambda Dlist : apply_iso_to_divisor_list(Dlist, iso)
tt0 = lambda D : apply_iso_to_divisor(D, iso)

###
#z = K.gen()**3 + K.gen() + K.gen()**7+0
#x = X.F_fc(z,13, a,b)
## print(f'Initial lift = {X._initial_lift_Omega(x, m=10)}')
#z1 = X.lift_to_Omega((x,None), 13,a,b)
#sg = X.generators()[-1]
#z2 = act(sg, z1)
#print((X.F_fc(z1,13, a, b) - x).valuation())
#print((z1 - z).valuation())
#print((z2 - z).valuation())


h1 = 0
for D in zip(tt0(D1), tt0(can_div1)):
    for E in zip(tt0(D1minus), tt0(can_div2)):
        print('...')
        h1 += X.local_height(D, E, m, local_cyclotomic_hom, m_periods=20, max_length=6)


h1 = X.local_height(tt([(D1, 1), (can_div1, -1)]), tt([(D1minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h2 = X.local_height(tt([(D1, 1), (can_div1, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h3 = X.local_height(tt([(D2, 1), (can_div2, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)

# The sum of the heights away from 3 are (up to consistent sign):
# [ -19874553409459*3 + O(3^30), 
#   -8232875016712*3^2 + O(3^30), 
#   -18036985125608*3 + O(3^30) ]
# 
# intersections:
#[ [ 3, 1 ], [ 2, -6 ] ],
#[ [ 3, 1/2 ], [ 2, 2 ], [ 199, -1 ] ],
#[ [ 13, 1/2 ], [ 5, 2 ], [ 31, 1 ], [ 2, -3 ], [ 199, -1 ], [ 41, -1 ] ]
# P1 = 2Q1, P2 = 3Q2, J(Q)/tors = <Q1,Q2>

