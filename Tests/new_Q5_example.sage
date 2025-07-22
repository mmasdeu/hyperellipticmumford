# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 5
m = 30
prec = 60
x = polygen(QQ)
f = x^6 - 8*x^4 + 10*x^3 - 4*x^2 + 5
C = HyperellipticCurve(f)
J = Jacobian(C)
K = Qp(p, prec)
L.<t> = K.extension(x^2-p)

X = MumfordCurve_from_polynomial(f.change_ring(L), base=L, Cp = L, ncpus =1)
X.initialize_groups(m)
#reg = regulator_cyclotomic(J, X, L, m)[0]
# TODO: Compute abelian logs.

