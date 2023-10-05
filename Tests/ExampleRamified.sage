# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *


p = 5
prec = 30
x = polygen(QQ)
f = x*(x-1)*(x+5)*(x-125)*(x-195)
g = x^2 + p*x + p # Eisenstein polynomial
L0 = Qp(p,prec)
L.<w> = L0.extension(g) # deg 2
K.<u> = L0.extension(g(x**2)) # deg 4, contains L
phiL = L.hom([w], codomain=L)
phi = L.hom([u**2]) # Embedding L -> K

x0 = 7
y0 = L0(f(x0)).sqrt()
d = [x0, y0]

x0 = 10
y0 = L0(f(x0)).sqrt()
e = [x0, y0]

x0 = -3
y0 = L0(f(x0)).sqrt()
x = [x0,y0]

x0 = -18
y0 = L0(f(x0)).sqrt()
y = [x0,y0]

D = [d,e]
E = [x,y]

X = MumfordCurve(f, base = L, embedding=phi)
# X = MumfordCurve(f, base = L, embedding=phiL) # works
# X = MumfordCurve(f.change_ring(L0), base=L0, embedding=L0.hom([L(5)])) # Test original code
# X = MumfordCurve(f, base=L0)#, embedding=L0.hom([L0.gen()]))
m = 32
X.initialize_groups(m)

ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)

print(f'{ht1 = }')
print(f'{ht2 = }')
