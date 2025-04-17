# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
from darmonpoints.padicperiods import *

p = 23
m = 3
prec = 40
L.<a> = Qq(p**2,prec)
x = polygen(L)
f = x^6-14*x^5+57*x^4-106*x^3+90*x^2-16*x-19

X, iso = MumfordCurve_from_polynomial(f.change_ring(L), base=L)
#jsm, 17-04-2025: NotImplementedError: Base not extended automatically
X.initialize_groups(m)

C = HyperellipticCurve(f)
J = Jacobian(C)
reg = regulator_cyclotomic(J, X, L, m, iso)[0]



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

h1 = X.height_list((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20)
h1prime = X.height_list((D1 - can_div3), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20)


## DEBUG
a = L(2 + 5 + 5^2 + 5^4 + 4*5^5 + 3*5^6 + 4*5^7 + 4*5^9 + 4*5^10 + 5^11 + 5^12 + 2*5^13 + 5^15 + 4*5^16 + 4*5^18 + 2*5^20 + O(5^21))
b = L(4 + 5 + 4*5^2 + 2*5^3 + 3*5^4 + 3*5^5 + 3*5^6 + 2*5^8 + 5^9 + 3*5^10 + 3*5^11 + 4*5^12 + 2*5^14 + 2*5^15 + 2*5^16 + 2*5^18 + 3*5^19 + O(5^20))

###
F = (x - s1) / (x - s3)
eps = prod(F(P[0])**n for P, n in (D1minus-can_div2))

assert h1+eps.log() == h1prime


## Sanity check: test periods
[[rho11, rho12], [rho21, rho22]] = X.periods(20)
q1inv = (rho11**-1*rho12)**-1
q2inv = (rho12*rho22**-1)**-1
q3inv = (rho12**-1)**-1
p1 = q1inv.sqrt()
p2 = q2inv.sqrt()
p3 = q3inv.sqrt()
jlist = igusa_clebsch_absolute_from_xvec(xvec_padic(p1, p2, p3, q1inv, q2inv, q3inv, 20))

Hf = HyperellipticCurve(f)
j1g, j2g, j3g = Hf.absolute_igusa_invariants_kohel()
