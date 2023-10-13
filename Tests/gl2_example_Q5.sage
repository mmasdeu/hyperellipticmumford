# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
def mumford_rep_to_div(P, L = None):
    if L != None:
      P[0] = P[0].change_ring(L)
      P[1] = P[1].change_ring(L)
    a = P[0]
    rts = a.roots()
    #assert len(rts) == a.degree()  # fails for multiple roots
    assert sum([rt[1] for rt in rts]) == a.degree()
    divisor = []
    for rt in rts:
        x_coord = rt[0]
        y_coord = P[1](x_coord)
        divisor.append((x_coord, y_coord))
    return divisor


def apply_iso_to_divisor(D, iso):
    return [iso(*P) for P in D]

def apply_iso_to_divisor_list(Dlist, iso):
    return [(apply_iso_to_divisor(D, iso), nD) for D, nD in Dlist]


p = 5
prec = 30
L = Qp(p,prec)
x = polygen(L)
f = -351*x^6 + 918*x^5 - 837*x^4 + 394*x^3 - 119*x^2 + 20*x
P1 = [x^2 - 2/3*x + 1/9, 2*x - 5/3]
P2 = [x^2 - 11/15*x + 1/30, -189/50*x + 26/25] 
s1 = 1
s2 = 2



fL = f.change_ring(L)
assert len(fL.roots()) >= 5

#D1 = mumford_rep_to_div(P1, L)  # PrecisionError: The coefficient of x^0 has not enough precision

D1 = [(L(1/3),-1), (L(1/3),-1)] # computed in magma
D2 = mumford_rep_to_div(P2, L)
D1minus = [(t[0], -t[1]) for t in D1]
D2minus = [(t[0], -t[1]) for t in D2]
#assert fL(s1).is_square() # PrecisionError: The coefficient of x^0 has not enough precision
assert fL(s2).is_square()
#t1 = fL(s1).square_root()  # PrecisionError: The coefficient of x^0 has not enough precision
# fl(s1) = 5^2
t1 = L(5)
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
        #X = MumfordCurve(newpol, base = L, embedding=phi)
        X = MumfordCurve(newpol, base = L)
        break
    except AssertionError as e:
        continue

#X = MumfordCurve(newpol, base = L, embedding=phi, fixed_points_file='gl2.sobj')
#X = MumfordCurve(newpol, base = L, embedding=phi)
X = MumfordCurve(newpol, base = L)
m = 20
X.initialize_groups(m)


# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_2, D2minus - can_div2>
# Note that the heights are independent of changes of model.

a, b = 0, 1
tt = lambda Dlist : apply_iso_to_divisor_list(Dlist, iso)
tt0 = lambda D : apply_iso_to_divisor(D, iso)

###
#z = L.gen()**3 + L.gen() + L.gen()**7+0
#x = X.F_fc(z,13, a,b)
# print(f'Initial lift = {X._initial_lift_Omega(x, m=10)}')
#z1 = X.lift_to_Omega((x,None), 13,a,b)
#sg = X.generators()[-1]
#z2 = act(sg, z1)
#print((X.F_fc(z1,13, a, b) - x).valuation())
#print((z1 - z).valuation())
#print((z2 - z).valuation())


h1 = 0
for D in zip(tt0(D1), tt0(can_div1)):
    for E in zip(tt0(D1minus), tt0(can_div2)):
        print('...')
        h1 += X.height(D, E, m, local_cyclotomic_hom, max_length=6)
# PrecisionError: cannot divide by something indistinguishable from zero

h1 = X.height_list(tt([(D1, 1), (can_div1, -1)]), tt([(D1minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h2 = X.height_list(tt([(D1, 1), (can_div1, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h3 = X.height_list(tt([(D2, 1), (can_div2, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)

# The sum of the heights away from 3 are (up to consistent sign):
#
#
# intersections:
#[ [ 3, 4 ], [ 2, -2 ] ], [ [ 3, 2 ] ], [ [ 3, -1 ], [ 53, 1 ], [ 7, -1 ], [ 11, -1 ] ]

# <P1,P2> has index 4 in J(Q)/tors
