# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
from darmonpoints.padicperiods import *

p = 5
m = 30
prec = 60
x = polygen(QQ)
L = Qp(p,prec)
f = -351*x^6 + 918*x^5 - 837*x^4 + 394*x^3 - 119*x^2 + 20*x
Cp.<t> = L.extension(x^2-p)

# X, iso = MumfordCurve_from_polynomial(f, base=L, Cp = Cp)
# X.initialize_groups(m)
# X.save_fixed_points('fixed_points_gl2_example_Q5_sanity_30.sobj')

X, iso = MumfordCurve_from_polynomial(f, base=L, Cp = Cp, fixed_points_file='fixed_points_gl2_example_Q5_sanity_30.sobj')
X.initialize_groups(m)

P1 = (x^2 - 2/3*x + 1/9, 2*x - 5/3)
P2 = (x^2 - 11/15*x + 1/30, -189/50*x + 26/25)
s1 = 1
s2 = 2
s3 = 123
Div = Divisors(L.cartesian_product(L))

fL = f.change_ring(L)
assert len(fL.roots()) >= 5

D1 = 2 * Div((L(1/3),-1)) # computed in magma
D2 = mumford_rep_to_div(P2, L)
D1minus = minus(D1)
D2minus = minus(D2)

t1 = L(5)
t2 = fL(s2).sqrt()
t3 = fL(s3).sqrt()

a1 = P1[0].change_ring(L)
a2 = P2[0].change_ring(L)
b1 = P1[1].change_ring(L)
b2 = P2[1].change_ring(L)

can_div1 = Div((s1,t1)) + Div((s1,-t1))
can_div2 = Div((s2,t2)) + Div((s2,-t2))
can_div3 = Div((s3,t3)) + Div((s3,-t3))

a, b = 0, 1

h1 = X.height_list((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso)
h1prime = X.height_list((D1 - can_div3), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso)
h2 = X.height_list((can_div1 - can_div3), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso)

F = lambda x : (x - s1) / (x - s3)
eps = prod(F(P[0])**n for P, n in (D1minus-can_div2))


assert h1+eps.log() == h1prime # FAILS!


## Sanity check: test periods
j1, j2, j3 = igusa_clebsch_absolute_from_half_periods(*X.half_periods(m),prec=m)
j1g, j2g, j3g = HyperellipticCurve(f).absolute_igusa_invariants_wamelen()
assert j1g == j1
assert j2g == j2
assert j3g == j3
