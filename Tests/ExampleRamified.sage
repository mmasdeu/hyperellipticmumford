# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *


p = 5
prec = 30
x = polygen(QQ)
f = x*(x-1)*(x+5)*(x-125)*(x-195)
g = x^2 + p*x + p
L.<w> = Qp(p,prec).extension(g) # deg 2
K.<u> = Qp(p,prec).extension(g(x**2)) # deg 4, contains L
phi = L.hom([u**2])

x0 = 7
y0 = L(f(x0)).sqrt()
d = [x0, y0]

x0 = 10
y0 = L(f(x0)).sqrt()
e = [x0, y0]

x0 = -3
y0 = L(f(x0)).sqrt()
x = [x0,y0]

x0 = -18
y0 = L(f(x0)).sqrt()
y = [x0,y0]

D = [d,e]
E = [x,y]

X = MumfordCurve(f, base = L, embedding=phi)
m = 30
X.initialize_groups(m)

ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
