# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
#
from discontinuous_groups import *

def mumford_rep_to_div(P, L = None):
    R = P[0].parent()
    if L != None:
      P[0] = R(P[0]).change_ring(L)
      P[1] = R(P[1]).change_ring(L)
    a = P[0]
    rts = a.roots()
    assert len(rts) == a.degree()
    divisor = []
    for rt in rts:
        x_coord = rt[0]
        y_coord = P[1](x_coord)
        divisor.append((x_coord, y_coord))
    return divisor

def local_cyclotomic_hom(x):
    try:
        return ((x.norm()).unit_part()).log() / x.parent().degree()
    except AttributeError:
        print(x)
        assert x != 0
        return None

    
def apply_iso_to_divisor(D, iso):
    return [iso(*P) for P in D]

def apply_iso_to_divisor_list(Dlist, iso):
    return [(apply_iso_to_divisor(D, iso), nD) for D, nD in Dlist]



p = 3
prec = 50
x = polygen(QQ)
f = x^6 + 2*x^4 + 6*x^3 + 5*x^2 - 6*x + 1
# g = f.change_ring(Qp(p,50)).factor()[3][0]
# L.<w> = Qp(3,prec).extension(g) # deg 2
L.<w> = Qq(3**4,prec) # deg 4
K.<b> = Qq(3**2,prec)
phi = K.hom([b.minimal_polynomial().change_ring(L).roots()[0][0]])
#K.<b> = Qp(3,prec).extension(g(x**2)) # deg 4, contains L
#phi = L.hom([b**2])
P1 = [x^2 - 1, -3]
P2 = [x^2 - 4/3*x, -29/9*x - 1]
s1 = 2
s2 = 3

fL = f.change_ring(L)
assert len(fL.roots()) == 6

D1 = mumford_rep_to_div(P1, L)
D2 = mumford_rep_to_div(P2, L)
D1minus = [(t[0], -t[1]) for t in D1]
D2minus = [(t[0], -t[1]) for t in D2]
assert fL(s1).is_square()
assert fL(s2).is_square()
t1 = fL(s1).square_root()
t2 = fL(s2).square_root()

a1 = P1[0].change_ring(L)
a2 = P2[0].change_ring(L)
b1 = P1[1].change_ring(L)
b2 = P2[1].change_ring(L)

can_div1 = [(s1,t1), (s1,-t1)]
can_div2 = [(s2,t2), (s2,-t2)]

good_igusa = HyperellipticCurve(f).absolute_igusa_invariants_kohel()
rlist = [o for o, e in f.change_ring(L).roots()]
for S0, sigma in cartesian_product_iterator([[S for S in subsets(rlist) if len(S) == 3], SymmetricGroup(3)]):
    S = sigma(S0)
    to_inf, to_zero, to_one = S
    Sc = [r for r in rlist if r not in S]
    assert(len(Sc) == 3), len(Sc)
    try:
        new_r = [frac_trans(o, to_inf, to_zero, to_one) for o in Sc]
        newpol, iso = find_good_model(f, to_inf, to_zero, to_one)
    except NotImplementedError as e:
        print('OOps:', e)
        continue
    print('!!!!')
    assert newpol == x*(x-1)*prod(x - o for o in new_r)
    ig = HyperellipticCurve(newpol).absolute_igusa_invariants_kohel()
    # print([(u - v).valuation() for u, v in zip(good_igusa,ig)])
    try:
        print(dij(new_r,0,1), dij(new_r,1,0))
        X = MumfordCurve(newpol, base = L, embedding=phi)
        # jsm, 17-04-25: TypeError: object of type 'MumfordCurve' has no len()

        break
    except (ValueError,AssertionError,IndexError) as e:
        continue


X = MumfordCurve_from_polynomial(newpol, base = L, embedding=phi, fixed_points_file='gl2.sobj')
m = 30
X.initialize_groups(m)
# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_2, D2minus - can_div2>
# Note that the heights are independent of changes of model.

a, b = 0, 1
tt = lambda Dlist : apply_iso_to_divisor_list(Dlist, iso)
tt0 = lambda D : apply_iso_to_divisor(D, iso)

h1 = 0
for D in zip(tt0(D1), tt0(can_div1)):
    for E in zip(tt0(D1minus), tt0(can_div2)):
        print('...')
        h1 += X.height(D, E, m, local_cyclotomic_hom, m_periods=20, max_length=15)


h1 = X.local_height(tt([(D1, 1), (can_div1, -1)]), tt([(D1minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h2 = X.local_height(tt([(D1, 1), (can_div1, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h3 = X.local_height(tt([(D2, 1), (can_div2, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)

# Local heights away from 3 (possibly up to sign):
#[
#[ 2, -3 ]
#],
#[
#[ 2, -5 ]
#],
#[
#[ 2, -2 ],
#[ 11, 1 ],
#[ 13, 1 ],
#[ 5, -1 ]
#]
#
#factors are [1,6]
