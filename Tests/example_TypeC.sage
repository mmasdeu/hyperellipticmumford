from discontinuous_groups import *

p = 5
prec = 100
x = QQ['x'].gen()
K = Qp(p, prec)
Cp.<t> = K.extension(x^2-p)
m = 10
x = polygen(K)
pol = x*(x-1)*(x-p)*(x-p^3)*(x-p^4)
Div = Divisors(K.cartesian_product(K))

X = MumfordCurve(pol, K)
X.initialize_groups(m)
