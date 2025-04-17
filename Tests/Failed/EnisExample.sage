# Ex 6.4.2 in Enis' thesis
from discontinuous_groups import *

p = 5
m = 20
prec = 100
K = Qp(p,prec)
x = polygen(K)
# f = 20736*x^6 - 134784*x^5 + 364464*x^4 - 524904*x^3 + 424733*x^2 - 183105*x + 32860
f = (x^2 - x - 1)*(x^4 + x^3 - 6*x^2 + 5*x  - 5)
# obtained from Enis' example by a transformation
C =  HyperellipticCurve(f)
# P = C(11/12, -720/12^3)
# wP = C(11/12, 720/12^3)
# Q = C(7/8, -528/8^3)
# wQ = C(7/8, 528/8^3)
# # R = C(1,  -144 , 0) - doesn't work in sage
# S = C(13/12, 432/12^3)
# T = C(37/36, 7920/36^3)

# Want: h(Q - wQ, S - wP) == 5 + 3 * 5^2 + 2 * 5^3 + 2 * 5^4 + 3 * 5^5 + 4 * 5^6 + O(57 )

g = f.factor()[-1][0] # only degree 2 factor, rest is linear
L.<w> = Qp(5,prec).extension(g) # deg 2
K.<u> = Qp(5,prec).extension(g(x**2)) # deg 4, contains L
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
    # print(Sc)
    assert(len(Sc) == 3)
    try:
        new_r = [frac_trans(o, to_inf, to_zero, to_one) for o in Sc]
        newpol, iso = find_good_model(fL, to_inf, to_zero, to_one)
    except NotImplementedError:
        print('OOps')
        continue
    print('!!!!')
    assert newpol == x*(x-1)*prod(x - o for o in new_r)
    ig = HyperellipticCurve(newpol).absolute_igusa_invariants_kohel()
    print([(u - v).valuation() for u, v in zip(good_igusa,ig)])
    try:
        X = MumfordCurve(newpol, base = L, embedding=phi)
        break
    except ValueError as e:
        print(e)
        print('...')
        continue

X.initialize_groups(m)

x = polygen(QQ)
fQ = (x^2 - x - 1)*(x^4 + x^3 - 6*x^2 + 5*x  - 5)
C = HyperellipticCurve(fQ)
J = Jacobian(C)
reg = regulator_cyclotomic(J, X, L, m, iso)[0]
#jsm, 17-04-2025: This is really weird; it's in free_generators, but
#doesn't cause problems in other examples.
#SyntaxError: unterminated string literal (detected at line 4)


