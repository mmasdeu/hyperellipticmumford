# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
p = 3
prec = 80
L = Qp(p, prec)
L9.<a> = Qq(p**2,prec,modulus=x^2+2*x+2)
x = polygen(QQ)
f = 16*x^6 - 72*x^5 + 37*x^4 + 114*x^3 - 35*x^2 - 24*x
P1 = [x^2 - 2*x + 1, -11*x + 5]
P2 = [x^2 - 51/20*x + 5/4, 186/25*x - 6]
s1 = 2
s2 = 4

fL = f.change_ring(L)
assert len(fL.roots()) >= 5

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

Div = Divisors(L.cartesian_product(L))
can_div1 = Div((s1,t1)) + Div((s1,-t1))
can_div2 = Div((s2,t2)) + Div((s2,-t2))

Cp.<t> = L.extension(x^2-p)
X = MumfordCurve_from_polynomial(f, base=L, Cp = Cp)
m = 15
X.initialize_groups(m)

# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_1, D2minus - can_div2>
# Note that the heights are independent of changes of model.

h1 = X.local_height((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom)
h2 = X.local_height((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom)
h3 = X.local_height((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom)

htest = X.local_height((D1 - D2), (can_div1 - can_div2), m, local_cyclotomic_hom)
F = lambda x : (x - s1) / (x - s2)
eps = local_cyclotomic_hom(prod(F(P[0])**n for P, n in (D1 - D2)))
print(htest / eps) # Should be very close to 1

# h1 = 3^2 + 2*3^4 + 2*3^7 + 2*3^8 + 2*3^11 + 2*3^12 + 2*3^15 + 2*3^17 + O(3^18) # Computed on May 3, 2024 # MMS: match computation 15/1/2025
# h2 = 2*3^2 + 3^3 + 2*3^4 + 3^5 + 3^6 + 3^7 + 2*3^9 + 3^10 + 2*3^11 + 2*3^12 + 3^14 + 2*3^16 + 3^17 + O(3^18) # May 3, 2024
# h3 = 2*3^2 + 2*3^3 + 2*3^4 + 3^5 + 3^7 + 2*3^8 + 2*3^9 + 2*3^10 + 2*3^12 + 2*3^13 + 3^14 + 2*3^16 + 3^17 + O(3^18) # May 3, 2024

heights_at_p = [h1,h2,h3]
# The sum of the heights away from 3 are:
away_heights = [L(10867836272953*3), L(19874553409459*3^2), L(-1752522331640*3^2)]
heights = [heights_at_p[i]+away_heights[i] for i in range(3)]
index = 6
# <P1,P2> has index 6 in J(Q)/tors
regulator = (heights[0]*heights[2]-heights[1]^2)/index^2
# 3^2 + 3^5 + 2*3^6 + 2*3^7 + 2*3^10 + 3^11 + 2*3^13 + 3^14 + 3^15 + O(3^17) # Matches computation of Jan 15, 2025
#
#
# intersections:
#[ [ 2, 4 ] ], [ [ 2, 3 ] ], [ [ 2, 19/2 ], [ 5, 1 ], [ 47, -1 ] ]


### Try with everything over base
from discontinuous_groups import *
roots = [3^7 + 3^8 + 2*3^10 + 3^11 + 3^12 + 2*3^16 + 3^18 + 3^19 + 3^20 + 2*3^23 + 2*3^24 + 3^25 + 2*3^27 + 2*3^29 + \
    2*3^32 + 3^33 + 2*3^36 + 2*3^37 + 2*3^40 + 3^41 + 2*3^42 + 3^43 + 3^44 + 3^45 + 2*3^48 + 3^51 + 2*3^53 + 3^54 + \
    2*3^56 + 3^57 + 3^58 + 3^59 + 2*3^60 + 2*3^61 + 3^63 + 2*3^64 + 3^65 + 2*3^67 + 3^68 + 3^69 + O(3^72),\
    3^4 + 3^5 + 2*3^6 + 3^8 + 2*3^9 + 3^10 + 2*3^11 + 3^12 + 2*3^13 + 2*3^14 + 3^15 + 2*3^16 + 3^19 + 2*3^21 + 3^23 + \
    2*3^25 + 3^26 + 3^27 + 3^29 + 3^30 + 3^31 + 3^32 + 2*3^34 + 2*3^35 + 2*3^36 + 3^38 + 3^39 + 2*3^40 + 3^41 + 3^43 + \
    2*3^44 + 3^45 + 3^46 + 2*3^47 + 2*3^48 + 3^51 + 3^53 + 3^56 + 2*3^58 + 3^59 + 2*3^63 + 2*3^64 + 2*3^66 + 3^68 + \
    2*3^70 + 2*3^71 + O(3^72),\
    3^4 + 2*3^6 + 3^8 + 2*3^10 + 3^11 + 3^12 + 2*3^13 + 3^15 + 3^18 + 3^19 + 3^20 + 2*3^21 + 2*3^22 + 3^23 + 2*3^26 + \
    3^28 + 3^29 + 3^30 + 3^31 + 3^35 + 2*3^36 + 2*3^38 + 3^39 + 3^41 + 2*3^43 + 2*3^45 + 3^46 + 3^47 + 3^48 + 2*3^50 + \
    2*3^51 + 2*3^53 + 2*3^56 + 2*3^57 + 3^60 + 3^61 + 3^62 + 2*3^63 + 3^65 + 3^66 + 3^67 + 3^71 + O(3^72)]

p = 3
prec = 80
L = Qp(p, prec)
x = polygen(QQ)
f = x * (x-1) * prod(x-o for o in roots)

fL = f.change_ring(L)
assert len(fL.roots()) >= 5

X = MumfordCurve(f, base=L)
m = 15
X.initialize_groups(m)

X.scaling_factor(m=m)