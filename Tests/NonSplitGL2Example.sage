from discontinuous_groups import *

p = 3
m = 17
prec = 50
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

good_igusa = HyperellipticCurve(f).absolute_igusa_invariants_kohel()
rlist = [o for o, e in fL.roots()]
for j, (S0, sigma) in enumerate(cartesian_product_iterator([[S for S in subsets(rlist) if len(S) == 3], SymmetricGroup(3)])):
    print('j =',j)
    S = sigma(S0)
    to_inf, to_zero, to_one = S
    Sc = [r for r in rlist if r not in S]
    print(Sc)
    assert(len(Sc) == 3)
    try:
        new_r = [frac_trans(o, to_inf, to_zero, to_one) for o in Sc]
        newpol, iso = find_good_model(f, to_inf, to_zero, to_one)
    except(NotImplementedError):
        print('OOps')
        continue
    print('!!!!')
    assert newpol == x*(x-1)*prod(x - o for o in new_r)
    ig = HyperellipticCurve(newpol).absolute_igusa_invariants_kohel()
    print([(u - v).valuation() for u, v in zip(good_igusa,ig)])
    try:
        X = MumfordCurve(newpol, base = L, embedding=phi)
        break
    except AssertionError as e:
        continue

X.initialize_groups(m)
 
P = iso(P)
wP = iso(wP)
Q = iso(Q)
wQ = iso(wQ)
D = [P,wP]
E = [Q,wQ]

ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2
print(ht1)
