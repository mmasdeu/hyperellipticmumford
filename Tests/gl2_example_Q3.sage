# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
p = 3
prec = 80
L.<a> = Qq(p**2,prec)
x = polygen(QQ)
f = 16*x^6 - 72*x^5 + 37*x^4 + 114*x^3 - 35*x^2 - 24*x
P1 = [x^2 - 2*x + 1, -11*x + 5]
P2 = [x^2 - 51/20*x + 5/4, 186/25*x - 6]
s1 = 2
s2 = 4

fL = f.change_ring(L)
assert len(fL.roots()) >= 5

D1 = 2*mumford_rep_to_div(P1, L)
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
X, iso = MumfordCurve_from_polynomial(f, base=L, Cp = Cp, fixed_points_file='fixed_points_gl2_example_Q3_30.sobj')
m = 35
X.initialize_groups(m)

# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_1, D2minus - can_div2>
# Note that the heights are independent of changes of model.

a, b = 0, 1
m = 35
h1 = X.height_list((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso)
h2 = X.height_list((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso)
h3 = X.height_list((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso)

htest = X.height_list((D1 - D2), (can_div1 - can_div2), m, local_cyclotomic_hom, iso=iso)
F = lambda x : (x - s1) / (x - s2)
eps = local_cyclotomic_hom(prod(F(P[0])**n for P, n in (D1 - D2)))
print(htest / eps) # Should be very close to 1

h1 = 3 + 3^3 + 3^4 + 2*3^8 + 3^10 + 2*3^11 + 2*3^13 + 3^14 + 3^15 + 2*3^16 + 3^17 + O(3^18) # Computed on March 31, 2024
h2 = 2*3^2 + 3^3 + 3^5 + 3^6 + 3^7 + 3^8 + 2*3^9 + 3^11 + 2*3^12 + 3^13 + 2*3^16 + O(3^18)  # Computed on March 31, 2024
h3 = 3 + 2*3^2 + 3^3 + 3^6 + 3^8 + 3^10 + 2*3^12 + 3^13 + 3^14 + O(3^18)  # Computed on March 31, 2024

# h1 = 3^2 + 2*3^4 + 2*3^7 + 2*3^8 + 2*3^11 + 2*3^12 + 2*3^15 + 2*3^17 + O(3^18) # Computed on May 3, 2024
# h2 = 2*3^2 + 3^3 + 2*3^4 + 3^5 + 3^6 + 3^7 + 2*3^9 + 3^10 + 2*3^11 + 2*3^12 + 3^14 + 2*3^16 + 3^17 + O(3^18) # May 3, 2024
# h3 = 2*3^2 + 2*3^3 + 2*3^4 + 3^5 + 3^7 + 2*3^8 + 2*3^9 + 2*3^10 + 2*3^12 + 2*3^13 + 3^14 + 2*3^16 + 3^17 + O(3^18) # May 3, 2024

# h1 = 3 + 2*3^2 + 2*3^3 + 2*3^4 + 2*3^5 + 2*3^6 + 2*3^10 + O(3^11)
# h2 = 2*3^3 + 2*3^4 + 2*3^5 + 2*3^6 + 3^7 + 3^8 + 2*3^9 + O(3^11)
# h3 = 2*3 + 2*3^2 + 2*3^3 + 2*3^4 + 2*3^5 + 3^6 + 3^7 + 3^9 + 2*3^10 + O(3^11)

heights_at_p = [h1,h2,h3]
# The sum of the heights away from 3 are:
away_heights = [L(10867836272953*3), L(19874553409459*3^2), L(-1752522331640*3^2)]
heights = [heights_at_p[i]+away_heights[i] for i in range(3)]
index = 6
# <P1,P2> has index 6 in J(Q)/tors
regulator = (heights[0]*heights[2]-heights[1]^2)/index^2
# 3^2 + 3^5 + 2*3^6 + 2*3^7 + 2*3^10 + 3^11 + 2*3^13 + 3^14 + 3^15 + O(3^17)
#
#
# intersections:
#[ [ 2, 4 ] ], [ [ 2, 3 ] ], [ [ 2, 19/2 ], [ 5, 1 ], [ 47, -1 ] ]

