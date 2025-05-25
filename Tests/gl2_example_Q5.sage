# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 5
m = 10
prec = 60
x = polygen(QQ)
f = -351*x^6 + 918*x^5 - 837*x^4 + 394*x^3 - 119*x^2 + 20*x
C = HyperellipticCurve(f)
J = Jacobian(C)
P1 = (x^2 - 2/3*x + 1/9, 2*x - 5/3)
P2 = (x^2 - 11/15*x + 1/30, -189/50*x + 26/25)
L = Qp(p, prec)
Cp.<t> = L.extension(x^2-p)


X = MumfordCurve_from_polynomial(f, base=L, Cp = Cp, ncpus =5)
X.initialize_groups(m)

index = 4
#
reg = regulator_cyclotomic(J, X, L, m)[0]
regP1P2 = regulator_cyclotomic(J, X, L, m, gens = [J(P1), J(P2)], index = 4)[0]
print('Compare regulators')
# jsm: checks out using good_representatives -- 23/05/25
# Doesn't check out if we use magma to find representatives because roots
# can be computed over Q5, but not over L. 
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


