# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
def mumford_rep_to_div(P, L = None):
    if L != None:
      P[0] = P[0].change_ring(L)
      P[1] = P[1].change_ring(L)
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
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
g = f.change_ring(Qp(p,50)).factor()[3][0]
L.<w> = Qp(3,prec).extension(g) # deg 2
K.<u> = Qp(3,prec).extension(g(x**2)) # deg 4, contains L
phi = L.hom([u**2])
P1 = [x^2 - x - 2, -4*x - 1]
P2 = [x^2 + 4*x + 88/21, -9/7*x - 55/7]
s1 = 3
s2 = 5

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

X = MumfordCurve(newpol, base = L, embedding=phi, fixed_points_file='gl2.sobj')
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

##
z = K.gen()**3 + K.gen() + K.gen()**7+1
x = X.F_fc(z,30, a,b)
# print(f'Initial lift = {X._initial_lift_Omega(x, m=10)}')
z1 = X.lift_to_Omega((x,None), 30,a,b, valuation_range=[2])
sg = X.Gamma.generators()[-1]
z2 = act(sg, z1)
print((X.F_fc(z1,30, a, b) - x).valuation())
print((z1 - z).valuation())
print((z2 - z).valuation())

set_verbose(0)
xy = tt0(D2)[0]
print(xy)
lifts = X._initial_lift_Omega(phi(xy[0]), a, b, valuation_range=[-10..10])
for z0 in lifts:
    try:
        print('')
        print(f'TRYING {z0 = }')
        print('')
        try:
            X.lift_to_Omega((phi(xy[0]),None), m, a,b, initial_lift=z0,max_length=12)
        except TypeError:
            print('DID NOT WORK')
            continue
        print('SUCCESS!!!!')
    except KeyboardInterrupt:
        print('BREAK')
        sleep(1)
        continue



h1 = 0
for D in zip(tt0(D1), tt0(can_div1)):
    for E in zip(tt0(D1minus), tt0(can_div2)):
        print('...')
        h1 += X.height(D, E, m, local_cyclotomic_hom, m_periods=20, max_length=6)


h1 = X.height_list(tt([(D1, 1), (can_div1, -1)]), tt([(D1minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h2 = X.height_list(tt([(D1, 1), (can_div1, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h3 = X.height_list(tt([(D2, 1), (can_div2, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)

# The sum of the heights away from 3 are (up to consistent sign):
# [ -19874553409459*3 + O(3^30), 
#   -8232875016712*3^2 + O(3^30), 
#   -18036985125608*3 + O(3^30) ]
#




