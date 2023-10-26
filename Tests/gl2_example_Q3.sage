# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
p = 3
prec = 80
L = Qq(p**2,prec,names='a')
x = polygen(L)
f = 16*x^6 - 72*x^5 + 37*x^4 + 114*x^3 - 35*x^2 - 24*x
P1 = [x^2 - 2*x + 1, -11*x + 5]
P2 = [x^2 - 51/20*x + 5/4, 186/25*x - 6]
s1 = 2
s2 = 4
phi = L.hom([L.gen()])


fL = f.change_ring(L)
assert len(fL.roots()) >= 5

D1 = 2*mumford_rep_to_div(P1, L)
D2 = mumford_rep_to_div(P2, L)
D1minus = D1.minus()
D2minus = D2.minus()

assert fL(s1).is_square() 
assert fL(s2).is_square()
t1 = fL(s1).square_root()
t2 = fL(s2).square_root()

a1 = P1[0].change_ring(L)
a2 = P2[0].change_ring(L)
b1 = P1[1].change_ring(L)
b2 = P2[1].change_ring(L)

Div = Divisors(L.cartesian_product(L))
can_div1 = Div((s1,t1)) + Div((s1,-t1))
can_div2 = Div((s2,t2)) + Div((s2,-t2))


good_igusa = HyperellipticCurve(f).absolute_igusa_invariants_kohel()
rlist = [o for o, e in f.change_ring(L).roots()]
for S0, sigma in cartesian_product_iterator([[S for S in subsets(rlist) if len(S) == 3], SymmetricGroup(3)]):
    S = sigma(S0)
    to_inf, to_zero, to_one = S
    Sc = [r for r in rlist if r not in S]
    print(Sc)
    assert len(Sc) == 3 and len(S) == 3
    try:
        new_r = [frac_trans(o, to_inf, to_zero, to_one) for o in Sc]
        newpol, iso = find_good_model(f, to_inf, to_zero, to_one)
    except NotImplementedError:
        print('OOps')
        continue
    print('!!!!')
    assert newpol == x*(x-1)*prod(x - o for o in new_r)
    ig = HyperellipticCurve(newpol).absolute_igusa_invariants_kohel()
    print([(u - v).valuation() for u, v in zip(good_igusa,ig)])
    try:
        #X = MumfordCurve(newpol, base = L, embedding=phi)
        X = MumfordCurve(newpol, base = L)
        break
    except AssertionError as e:
        print('OOOhh!')
        continue

X = MumfordCurve(newpol, base = L, embedding=phi)
m = 10
X.initialize_groups(m)


# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_1, D2minus - can_div2>
# Note that the heights are independent of changes of model.

a, b = 0, 1

h1 = X.height_list((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso)
h2 = X.height_list((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso)
h3 = X.height_list((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso)

heights_at_p = [h1,h2,h3]
# The sum of the heights away from 3 are:
away_heights = [L(10867836272953*3), L(19874553409459*3^2), L(-1752522331640*3^2)]
heights = [heights_at_p[i]+away_heights[i] for i in range(3)]
index = 6
# <P1,P2> has index 6 in J(Q)/tors
regulator = (heights[0]*heights[2]-heights[1]^2)/index^2

#
#
# intersections:
#[ [ 2, 4 ] ], [ [ 2, 3 ] ], [ [ 2, 19/2 ], [ 5, 1 ], [ 47, -1 ] ]

