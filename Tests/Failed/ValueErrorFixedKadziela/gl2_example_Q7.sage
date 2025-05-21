from discontinuous_groups import *
p = 7
prec = 50
L = Qp(p,prec)
x = polygen(QQ)
f = 9*x^6 - 18*x^5 + 75*x^4 + 30*x^3 + 165*x^2 + 72*x + 108
P1 = [x^2 - 2*x + 1, 18*x + 3 ]
P2  = [ x^2 - 563/212*x + 687/212, -948045/44944*x + 571725/44944 ]

s1 = 8
s2 = 9

Cp.<t> = L.extension(x^2-p)
fL = f.change_ring(L)
assert len(fL.roots()) >= 5

X = MumfordCurve_from_polynomial(fL, base=L, Cp = Cp, ncpus = 5)
m = 10
X.initialize_groups(m)


gens_Gamma = fixed_points_to_gens(X._fixed_points)
sage: z = X.good_a()
sage: sg = X.sg()
sage: X.H_fc(act(sg,z),m)/X.H_fc(z,m)
#3 + 4*t + 5*t^2 + 4*t^3 + t^4 + 4*t^5 + t^6 + 4*t^8 + 3*t^9 + O(t^10)
sage: quotz=X.H_fc(act(sg,z),m)/X.H_fc(z,m)
sage: s0 = gens_Gamma[0]
sage: assert X.H_fc(act(s0,z),m)/X.H_fc(z,m) == quotz
sage: X.H_fc(act(sg,z-1),m)/X.H_fc(z-1,m)
#5*t^2 + 2*t^3 + 6*t^4 + 4*t^5 + 2*t^7 + 3*t^8 + 4*t^9 + 3*t^11 + O(t^12)
sage: quotzm1 = X.H_fc(act(sg,z-1),m)/X.H_fc(z-1,m)
sage: assert X.H_fc(act(s0,z-1),m)/X.H_fc(z-1,m) == quotzm1

DK = Divisors(X.Cp)
fixed_points = [Infinity, X.Cp(0)] + list(X.fixed_points(m))
D = X.W.find_equivalent_divisor(DK([(1,o) for o in fixed_points]) + DK([(-5,X.Cp(1))]))
sg = X.sg()
w = X.gens_W[0]*X.gens_W[1]
iW = X.W.find_equivalent_divisor(DK([(1,X.good_a()), (-1,act_flt(w,X.good_a()))]))
HH = lambda D, z : X.W.theta(m,a = D,improve=True)(X.W.to_fundamental_domain(z)[0])
sage: HH(-iW,act(sg,z))/HH(iW,z) # not 1, as for Q3



### DEBUG
def define_D(self,m):
    DK = Divisors(self.Cp)
    fixed_points = [Infinity, 0, 1] + list(self.fixed_points(m))
    D = DK([(1, o) for o in fixed_points] + [(-len(fixed_points), 1)])
    return D

def theta_G(self, m):        
    D = define_D(self,m)
    D = self.W.find_equivalent_divisor(D)
    return self.W.theta(m, a=D, improve=True)

def H_fc(self, z, m, **kwargs):
    z = self.W.to_fundamental_domain(z)[0]
    w = kwargs.get('w', Infinity)
    DK = Divisors(self.Cp)
    D = DK([(1,z), (-1,w)])
    D = self.W.find_equivalent_divisor(D)
    u = prod(self.W.u_function(g, m, z=D) for g in self.gens_W)
    ans = u * self.theta_G(m)(D)
    return ans

def F_fc(self, z, m, a, b, **kwargs):
    generators = self.generators(m)
    fixed_points = self.fixed_points(m)
    z = self.W.to_fundamental_domain(z)[0]
    DK = Divisors(self.Cp)
    w = kwargs.get('w', Infinity)
    z = DK([(1,z), (-1, w)])
    if (a,b) == (0, 1):
        th = self.theta01
    else:
        th = self.W.theta(m, a, b, s=self.sg(generators), **kwargs)
        th = th.improve(m)
    return th(z)

def scaling_factor(self, m=None, a=ZZ(0), b=ZZ(1), z=None, w=Infinity):
    '''
    Returns c such that H^2 = c f(F)
    '''
    if z is None:
        z = self.good_a()
    return H_fc(self, z,m, w=w)**2 / self.polynomial()(F_fc(self,z,m,a,b, w=w))

z = X.W.to_fundamental_domain(X.good_a())[0]

####





M = Qq(7**2, prec, names='g')
Cp2.<u> = M.extension(x^2-p)

phi = Cp.hom([u], codomain=Cp2)
try:
    Cp2._unset_coercions_used()
    Cp2.register_conversion(phi)
    Cp2.register_coercion(phi)
except AssertionError: pass

X.change_ring(M, Cp = Cp2)
# jsm, 17-04-2025: ValueError: Fixed points do not satisfy Kadziela's condition

J = Jacobian(HyperellipticCurve(f))
reg = regulator_cyclotomic(J, X, M, m)[0]

gens = free_generators(J)
new_gens = [3*gens[0], -2*gens[1]]
reg_new = regulator_cyclotomic(J, X, L, m, gens=new_gens, index=6)[0]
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




