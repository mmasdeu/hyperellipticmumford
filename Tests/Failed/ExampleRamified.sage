# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *


p = 5
prec = 30
x = polygen(QQ)
f = x*(x-1)*(x+5)*(x-125)*(x-195)
C = HyperellipticCurve(f)
J = Jacobian(C)
g = x^2 + p*x + p # Eisenstein polynomial
L0 = Qp(p,prec)
L.<w> = L0.extension(g) # deg 2
K.<u> = L0.extension(g(x**2)) # deg 4, contains L
phiL = L.hom([w], codomain=L)
phi = L.hom([u**2]) # Embedding L -> K
Div = Divisors(L0.cartesian_product(L0))


D = Div([(1,(L0(7),(L0(f(7)).sqrt()))), (-1,(L0(10),(L0(f(10)).sqrt())))])
E = Div([(1,(L0(-3),(L0(f(-3)).sqrt()))), (-1,(L0(-18),(L0(f(-18)).sqrt())))])

X = MumfordCurve(f, base = L, embedding=phi)


# X = MumfordCurve(f, base = L, embedding=phiL) # works
# X = MumfordCurve(f.change_ring(L0), base=L0, embedding=L0.hom([L(5)])) # Test original code
# X = MumfordCurve(f, base=L0)#, embedding=L0.hom([L0.gen()]))
m = 32
X.initialize_groups(m)

ht1 = X.local_height(D, E, m, local_cyclotomic_hom)
ht2 = X.local_height(E, D, m, local_cyclotomic_hom)

print(f'{ht1 = }')
print(f'{ht2 = }')
assert ht1 == ht2 # MMS 15/1/2025: works

#jsm: How do we get iso for code below?
# I tried
# sage: X, iso = MumfordCurve_from_polynomial(f.change_ring(L), base=L, Cp = K, ncpus=64)
# but then got 
# conversion from different p-adic extensions not yet supported

C = HyperellipticCurve(f)
J = Jacobian(C)

print("Automated regulator computation")
reg = regulator_cyclotomic(J, X, L, m, iso)[0]

