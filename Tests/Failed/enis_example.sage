# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 5
m = 15
prec = 40
x = QQ['x'].gen()
L0 = Qp(p,prec)
L.<a> = L0.extension(x^2-5)
x = polygen(L)
f = x^5 + 5*x^4 - 168*x^3 + 1584*x^2 - 10368*x + 20736
Div = Divisors(L.cartesian_product(L))

fL = f.change_ring(L)
assert len(fL.roots()) >= 5

#D1 = mumford_rep_to_div(P1, L)  # PrecisionError: The coefficient of x^0 has not enough precision

# D1 = 2 * Div((L(1/3),-1)) # computed in magma
# D2 = mumford_rep_to_div(P2, L)
# D1minus = minus(D1)
#D2minus = minus(D2)

#assert fL(s1).is_square() # PrecisionError: The coefficient of x^0 has not enough precision
# assert fL(s2).is_square()
#t1 = fL(s1).square_root()  # PrecisionError: The coefficient of x^0 has not enough precision
# fl(s1) = 5^2
# t1 = L(5)
# t2 = fL(s2).square_root()

# a1 = P1[0].change_ring(L)
# a2 = P2[0].change_ring(L)
# b1 = P1[1].change_ring(L)
# b2 = P2[1].change_ring(L)

# can_div1 = Div((s1,t1)) + Div((s1,-t1))
# can_div2 = Div((s2,t2)) + Div((s2,-t2))


X = MumfordCurve_from_polynomial(f.change_ring(L), base=L)
#jsm, 17-04-25: RuntimeError: Could not find model


X.initialize_groups(m)

# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_1, D2minus - can_div2>
# Note that the heights are independent of changes of model.

a, b = 0, 1

h1 = X.local_height((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20) # 5 + 5^2 + 3*5^3 + 5^4 + 4*5^5 + 2*5^8 + 4*5^10 + 2*5^11 + O(5^12)
h2 = X.local_height((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20) # 2*5^2 + 2*5^3 + 5^4 + 5^5 + 4*5^6 + 4*5^8 + 4*5^9 + 2*5^10 + O(5^12)
h3 = X.local_height((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20) # 3*5^2 + 2*5^3 + 4*5^4 + 2*5^5 + 5^6 + 2*5^9 + 2*5^10 + 4*5^11 + O(5^12)

print(f'{h1 = }')
print(f'{h2 = }')
print(f'{h3 = }')
heights_at_p = [h1,h2,h3]
away_heights = [L(71347154923141839458*5), L( -34902326221988805838*5), L( 77041676323532064217*5)]
heights = [heights_at_p[i]+away_heights[i] for i in range(3)]
index = 4
# <P1,P2> has index 4 in J(Q)/tors
regulator = (heights[0]*heights[2]-heights[1]^2)/index^2
# 4*5^2 + 5^4 + 5^5 + 4*5^6 + 5^7 + 5^10 + 5^11 + 2*5^12 + O(5^13)

# intersections:
#[ [ 3, 4 ], [ 2, -2 ] ], [ [ 3, 2 ] ], [ [ 3, -1 ], [ 53, 1 ], [ 7, -1 ], [ 11, -1 ] ]
