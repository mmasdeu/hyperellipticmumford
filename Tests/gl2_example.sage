# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 3
prec = 100
x = polygen(QQ)
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
g = f.change_ring(Qp(p,50)).factor()[3][0]
# tmp = load('gl2_example_unramifiedext.sobj')
# L = tmp[0][0].parent()
# w = L.gen()
# F = L.base_ring()
# t = F.gen()

F0 = Qp(3, prec)
M.<w> = F0.extension(g) # deg 2
F.<a> = Qq(9, prec)
L.<u> = F.extension(g)

# L.<u> = F0.extension(g(x**2)) # deg 4, contains L

# phi = M.hom([u], codomain=L)
# L.register_coercion(phi)

# psi = L.hom([w])
#L1.register_coercion(psi)

# psi(tmp[0][0]).parent().base()

# tmp1 = [[psi(o) for o in tmp[0]], [o.apply_map(psi) for o in tmp[1]]]

# phi = L1.hom([u**2])
# K.register_coercion(phi)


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

X, iso = MumfordCurve_from_polynomial(f.change_ring(L), base=L, Cp = L, ncpus=64) # , fixed_points_file='debug_280325.sobj')

m = 26
X.initialize_groups(m)


# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_1, D2minus - can_div2>
# Note that the heights are independent of changes of model.

#####
h1 = X.height((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso)
h2 = X.height((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso)
h3 = X.height((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso)


## DEBUG point that can't be lifted
x0, y0 = can_div2.apply_map(iso).support()[0]
z = X.lift_x_to_Omega(x0,m)

z = u^3 + (2*a + 2)*u^4 + 2*a*u^5 + (a + 1)*u^6 + a*u^7 + (2*a + 2)*u^8 + 2*a*u^9 + (a + 1)*u^10 + (a + 2)*u^11 + a*u^12 + a*u^13
x = X.F_fc(z,m,0,1)
X.lift_x_to_Omega(x,m)

# This function is just a hack to detect when an element is defined over a TR extension of Qp
# It assumes that x lives in a TR extension of Qp(a), where a is an unramified primitive element.
in_Qp = lambda x, prec : 'a' not in str(x.add_bigoh(prec))

for cnt in range(1000):
     z0 = L.random_element()
     z0 = z0.unit_part()
     z =  u**3 + (2*a+2)*u^4 + 2*a*u^5 + (a+1) * u^6 + a*u^7 + (2*a+2)*u^8+2*a*u^9+(a+1)*u^10+(a+2)*u^11 + a*u^12 + z0*u^13
     # Make sure that z is not defined over Qp
     # if in_Qp(z, 6):
     #       continue
     x = X.F_fc(z, m, 0, 1)
     if (x - 1).valuation() > 8 or x.valuation() > 8:
          continue
     try:
        # check if x is defined over a ramified extension of Qp       
        # if in_Qp(x, 4):
        if (x - x0).valuation() > 15:
            print(f'{z = }')
            print(f'{x = }')
            break
     except (ArithmeticError, ValueError, AttributeError) as e:
          print(e)
          continue


####
## DEBUG field of definition
P = Div((s2, t2)).apply_map(iso).support()[0]
x, y = (D1 - can_div1).support()[0]
X.lift_x_to_Omega(x, m)

# DEBUG with known preimage
# vec, start = [2, 1, 2, 2, 2, 0, 2, 1, 0], 1
# vec, start = [2, 0, 1, 0, 2, 2, 1, 1, 2, 2], -4
# vec, start = [1, 1, 2, 1, 1, 1, 0, 0, 2, 1], -1 # Works, but takes a very long time
# vec, start = [2, 1, 1, 0, 1, 0, 2, 1, 0, 0], -2
vec = [randint(0,2) for _ in range(10)]
start = -2
print(f'{vec = }')


z = X.W.to_fundamental_domain(sum(ai * w**i for i, ai in enumerate(vec,start=start)))[0]
x = X.F_fc(z,m,0,1)
z1 = X.lift_x_to_Omega(x,m)
assert z1 is not None

# DEBUG
x = 2 + w + 2*w^3 + 2*w^4 + 2*w^5 + w^6 + 2*w^10 + w^11 + w^12 + w^14 + w^15 + w^17 + 2*w^18 + 2*w^19 + w^21 + w^22 + 2*w^27 + w^28 + 2*w^29 + w^30 + w^31 + 2*w^33 + w^34 + 2*w^36 + 2*w^37 + w^39 + w^41 + 2*w^42 + 2*w^43 + 2*w^45 + w^47 + w^49 + w^50 + 2*w^51 + w^52 + w^53 + 2*w^54 + 2*w^57 + w^58 + w^61 + w^63 + w^65 + 2*w^69 + 2*w^70 + 2*w^72 + 2*w^73 + w^74 + w^75 + w^76 + w^77 + 2*w^78 + w^80 + w^82 + w^83 + 2*w^84 + 2*w^85 + w^86 + 2*w^88 + w^89 + w^90 + 2*w^92 + w^93 + w^94 + w^95 + 2*w^96 + w^97 + O(w^98)
y = 1 + 2*w + 2*w^2 + w^3 + w^6 + 2*w^7 + 2*w^8 + w^9 + 2*w^11 + 2*w^13 + 2*w^15 + w^16 + 2*w^17 + w^18 + w^19 + 2*w^20 + 2*w^22 + 2*w^23 + w^26 + w^27 + w^28 + w^30 + 2*w^31 + w^32 + w^33 + w^34 + w^35 + 2*w^36 + 2*w^39 + 2*w^40 + 2*w^41 + 2*w^43 + 2*w^44 + w^45 + 2*w^47 + w^48 + 2*w^50 + w^51 + w^52 + w^53 + w^54 + 2*w^55 + w^56 + w^58 + 2*w^59 + 2*w^60 + 2*w^61 + 2*w^62 + w^64 + 2*w^65 + 2*w^66 + w^67 + 2*w^68 + 2*w^70 + w^71 + 2*w^75 + w^76 + 2*w^77 + w^78 + w^81 + w^82 + 2*w^84 + 2*w^85 + 2*w^87 + w^89 + w^91 + w^92 + w^93 + 2*w^94 + w^95 + w^96 + 2*w^97 + O(w^98)
z = X.lift_x_to_Omega(phi(x), m, 0, 1)


### DEBUG: can't lift this guy
x = 2*w^7 + 2*w^8 + w^12 + 2*w^13 + w^16 + 2*w^17 + 2*w^19 + 2*w^21 + 2*w^22 + 2*w^23 + 2*w^25 + w^26 + 2*w^27 + w^28 + 2*w^29 + 2*w^32 + w^33 + w^34 + 2*w^35 + w^36 + w^37 + 2*w^38 + 2*w^39 + w^40 + 2*w^41 + 2*w^43 + w^44 + w^46 + w^47 + w^48 + w^49 + 2*w^50 + 2*w^51 + w^52 + 2*w^53 + 2*w^54 + 2*w^55 + w^59 + w^60 + w^61 + 2*w^62 + 2*w^63 + 2*w^64 + w^66 + 2*w^69 + w^70 + 2*w^71 + 2*w^73 + w^74 + 2*w^75 + w^76 + w^77 + w^79 + 2*w^80 + w^81 + 2*w^82 + w^83 + 2*w^84 + 2*w^87 + 2*w^88 + w^90 + 2*w^94 + w^95 + w^96 + O(w^99)
X.lift_to_Omega(x, 12,0,1)


# The sum of the heights away from 3 are (up to consistent sign):
# [ -19874553409459*3 + O(3^30), 
#   -8232875016712*3^2 + O(3^30), 
#   -18036985125608*3 + O(3^30) ]
#




