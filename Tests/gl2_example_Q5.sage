# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 5
m = 20
prec = 60
x = polygen(QQ)
f = -351*x^6 + 918*x^5 - 837*x^4 + 394*x^3 - 119*x^2 + 20*x
C = HyperellipticCurve(f)
J = Jacobian(C)
P1 = (x^2 - 2/3*x + 1/9, 2*x - 5/3)
P2 = (x^2 - 11/15*x + 1/30, -189/50*x + 26/25)
L = Qp(p,prec)
x = polygen(L)
f = -351*x^6 + 918*x^5 - 837*x^4 + 394*x^3 - 119*x^2 + 20*x
Cp.<t> = L.extension(x^2-p)


X, iso = MumfordCurve_from_polynomial(f, base=L, Cp = Cp, ncpus=4)
X.initialize_groups(m)

index = 4
#
reg = regulator_cyclotomic(J, X, L, m, iso)[0]
regP1P2 = regulator_cyclotomic(J, X, L, m, iso, gens = [J(P1), J(P2)], index = 4)[0]
print('Compare regulators')
regP1P2-reg # 4*5^9 + O(5^10)

# The following doesn't work yet. Need Timo for the p-adic L-function...
gamma = L(1+p)
#reg_gamma = (4*5^2 + 5^4 + 5^5 + 4*5^6 + 5^7 + 5^10 + 5^11 + 2*5^12 + O(5^13))/log(gamma)^2
reg_gamma = reg / log(gamma)^2
lval = 2 + 4*5^2 + 5^5 + 4*5^6 + 5^7 + 3*5^8 + 3*5^9 + 4*5^10 + 4*5^11 + O(5^12) # (correct up to a power of 2...)
tam = 28 # or a divisor thereof
# [#ComponentGroup(RegularModel(C, p)) : p in BadPrimes(C)];
sha = 1 # Computed by Timo. Fits p-adic BSD at p=7 (good ordinary)
tors = 2
# TorsionSubgroup(Jacobian(C));
# Compute A,B,Tmatrix
A, B = X.periods(m)[0]
Tmatrix = Matrix(ZZ,2,2,[-1,0,0,-1])
linv = p_adic_l_invariant(A, B, Tmatrix)
assert linv[1] == 0
linv = linv[0]
linv = 2*5 + 4*5^3 + 4*5^7 + 4*5^8 + 4*5^9 + 3*5^10 + 2*5^11 + O(5^12)
linv_gamma = linv/(log(gamma))

pbsd_linv = lval*tors^2 / (sha*reg_gamma*tam)
quo = pbsd_linv/linv_gamma
# Check whether this equals the L-invariant -- up to a rational factor



# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_1, D2minus - can_div2>
# Note that the heights are independent of changes of model.


s1 = 1
s2 = 2
Div = Divisors(L.cartesian_product(L))

fL = f.change_ring(L)
assert len(fL.roots()) >= 5

#D1 = mumford_rep_to_div(P1, L)  # PrecisionError: The coefficient of x^0 has not enough precision

D1 = 2 * Div((L(1/3),L(-1))) # computed in magma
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

a, b = 0, 1

hP1P1 = -X.local_height((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso) # 5 + 5^2 + 3*5^3 + 5^4 + 4*5^5 + 2*5^8 + 4*5^10 + 2*5^11 + O(5^12)
hP1P2 = -X.local_height((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso) # 2*5^2 + 2*5^3 + 5^4 + 5^5 + 4*5^6 + 4*5^8 + 4*5^9 + 2*5^10 + O(5^12)
hP2P2 = -X.local_height((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso) # 3*5^2 + 2*5^3 + 4*5^4 + 2*5^5 + 5^6 + 2*5^9 + 2*5^10 + 4*5^11 + O(5^12)

print(f'{hP1P1 = }')
print(f'{hP1P2 = }')
print(f'{hP2P2 = }')
heights_at_p = [hP1P1,hP1P2,hP2P2]
away_heights = [L(71347154923141839458*5), L( -34902326221988805838*5), L( 77041676323532064217*5)]
heights = [heights_at_p[i]+away_heights[i] for i in range(3)]
# <P1,P2> has index 4 in J(Q)/tors
regulator = (heights[0]*heights[2]-heights[1]^2)/index^2
# 4*5^2 + 5^4 + 5^5 + 4*5^6 + 5^7 + 5^10 + 5^11 + 2*5^12 + O(5^13)

