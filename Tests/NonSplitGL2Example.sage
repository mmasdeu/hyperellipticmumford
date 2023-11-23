from discontinuous_groups import *

p = 3
m = 25
prec = 100
K = Qp(p,prec)
x = polygen(K)
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33;
C = HyperellipticCurve(f)
P = C(-1,3)
wP = C(-1,-3)
Q = C(2,9)
wQ = C(2,-9)


g = f.factor()[-1][0] # only degree 2 factor, rest is linear
L.<w> = Qp(3,prec).extension(g) # deg 2
K.<u> = Qp(3,prec).extension(g(x**2)) # deg 4, contains L
phi = L.hom([u**2])
fL = f.change_ring(L)
assert len(fL.roots()) == 6

X, iso = MumfordCurve_from_polynomial(f, base=L, embedding=phi, fixed_points_file=f'nonsplitgl2example_{m}.sobj')
X.initialize_groups(m)
# X.save_fixed_points(f'nonsplitgl2example_{m}.sobj')

P = iso(P)
wP = iso(wP)
Q = iso(Q)
wQ = iso(wQ)
D = [P,wP]
E = [Q,wQ]

# z0 = 1+u+2*u^3+u^5; xtest = X.F_fc(z0,m,0,1)
# X.lift_to_Omega((xtest,None), m, initial_lift=z0)
# X.lift_to_Omega((P[0],None), m)

ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2
print(ht1)
