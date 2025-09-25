# Ex 6.4.2 in Enis' thesis
from discontinuous_groups import *

p = 5
m = 30
prec = 100
K.<a> = Qp(p,prec).extension(x^2 - p)
x = polygen(K)
f = (x^2 - x - 1)*(x^4 + x^3 - 6*x^2 + 5*x  - 5)
# obtained from Enis' example by a transformation
C =  HyperellipticCurve(f)

X = MumfordCurve_from_polynomial(f.change_ring(K), base=K, Cp=K, ncpus=1)


# P = C(11/12, -720/12^3)
# wP = C(11/12, 720/12^3)
# Q = C(7/8, -528/8^3)
# wQ = C(7/8, 528/8^3)
# # R = C(1,  -144 , 0) - doesn't work in sage
# S = C(13/12, 432/12^3)
# T = C(37/36, 7920/36^3)

# Want: h(Q - wQ, S - wP) == 5 + 3 * 5^2 + 2 * 5^3 + 2 * 5^4 + 3 * 5^5 + 4 * 5^6 + O(5^7)

g = f.factor()[-1][0] # only degree 2 factor, rest is linear
L.<w> = Qp(5,prec).extension(g) # deg 2
K.<u> = Qp(5,prec).extension(g(x**2)) # deg 4, contains L
phi = L.hom([u**2])
fL = f.change_ring(L)
assert len(fL.roots()) == 6


X.initialize_groups(m)


