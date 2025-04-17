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



p = 7
prec = 50
L = Qp(p,prec)
x = polygen(L)
f = 9*x^6 - 18*x^5 + 75*x^4 + 30*x^3 + 165*x^2 + 72*x + 108
P1 = [x^2 - 2*x + 1, 18*x + 3 ]
P2  = [ x^2 - 563/212*x + 687/212, -948045/44944*x + 571725/44944 ]

s1 = 8
s2 = 9

Cp.<t> = L.extension(x^2-p)
fL = f.change_ring(L)
assert len(fL.roots()) >= 5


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
        #X = MumfordCurve(newpol, base = L)
        X, iso = MumfordCurve_from_polynomial(newpol, base=L, Cp = Cp, ncpus=4)

        break
    except AssertionError as e:
        continue

#X = MumfordCurve(newpol, base = L, embedding=phi, fixed_points_file='gl2.sobj')
#X = MumfordCurve(newpol, base = L, embedding=phi)

X, iso = MumfordCurve_from_polynomial(newpol, base=L, Cp = Cp, ncpus=4)
#X = MumfordCurve(newpol, base = L)
m = 15
X.initialize_groups(m)

# jsm, 17-04-2025: ValueError: Fixed points do not satisfy Kadziela's condition


reg = regulator_cyclotomic(J, X, L, m, iso)[0]
gens = free_generators(J)
new_gens = [3*gens[0], -2*gens[1]]
reg_new = regulator_cyclotomic(J, X, L, m, iso, gens=new_gens, index=6)[0]
reg_new/reg


# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_2, D2minus - can_div2>
# Note that the heights are independent of changes of model.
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


a, b = 0, 1
tt = lambda Dlist : apply_iso_to_divisor_list(Dlist, iso)
tt0 = lambda D : apply_iso_to_divisor(D, iso)

###
#z = K.gen()**3 + K.gen() + K.gen()**7+0
#x = X.F_fc(z,13, a,b)
## print(f'Initial lift = {X._initial_lift_Omega(x, m=10)}')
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
        h1 += X.local_height(D, E, m, local_cyclotomic_hom, m_periods=20, max_length=6)


h1 = X.local_height(tt([(D1, 1), (can_div1, -1)]), tt([(D1minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h2 = X.local_height(tt([(D1, 1), (can_div1, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)
h3 = X.local_height(tt([(D2, 1), (can_div2, -1)]), tt([(D2minus, 1), (can_div2,-1)]), m, local_cyclotomic_hom, m_periods=20)

# The sum of the heights away from 3 are (up to consistent sign):
# [ -19874553409459*3 + O(3^30), 
#   -8232875016712*3^2 + O(3^30), 
#   -18036985125608*3 + O(3^30) ]
# 
# intersections:
#[ [ 3, 1 ], [ 2, -6 ] ],
#[ [ 3, 1/2 ], [ 2, 2 ], [ 199, -1 ] ],
#[ [ 13, 1/2 ], [ 5, 2 ], [ 31, 1 ], [ 2, -3 ], [ 199, -1 ], [ 41, -1 ] ]
# P1 = 2Q1, P2 = 3Q2, J(Q)/tors = <Q1,Q2>




