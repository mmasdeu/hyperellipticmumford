# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *
from darmonpoints.padicperiods import *

p = 5
m = 20
prec = 40
L = Qp(p,prec)
x = polygen(L)
f = -351*x^6 + 918*x^5 - 837*x^4 + 394*x^3 - 119*x^2 + 20*x

X, iso = MumfordCurve_from_polynomial(f, base=L,fixed_points_file='fixed_points_gl2_example_Q5_sanity.sobj')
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

h1 = X.height_list((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20)
h1prime = X.height_list((D1 - can_div3), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso, m_periods=20)

### DEBUG
d_lift = X.lift_to_Omega(D1.apply_map(iso).support()[0],m)
e_lift = X.lift_to_Omega(can_div1.apply_map(iso).support()[0],m)
x_lift = X.lift_to_Omega(can_div1.apply_map(iso).support()[0],m)
y_lift = X.lift_to_Omega(can_div1.apply_map(iso).support()[1],m)
### DEBUG
a = L(2 + 5 + 5^2 + 5^4 + 4*5^5 + 3*5^6 + 4*5^7 + 4*5^9 + 4*5^10 + 5^11 + 5^12 + 2*5^13 + 5^15 + 4*5^16 + 4*5^18 + 2*5^20 + O(5^21))
b = L(4 + 5 + 4*5^2 + 2*5^3 + 3*5^4 + 3*5^5 + 3*5^6 + 2*5^8 + 5^9 + 3*5^10 + 3*5^11 + 4*5^12 + 2*5^14 + 2*5^15 + 2*5^16 + 2*5^18 + 3*5^19 + O(5^20))
gamma = X.W.generators()[0]
X.W.u_function(gamma,m,z=a,recursive=True) # DEBUG, it's broken
X.c_factor(m, a, b, gamma) # DEBUG, it's broken
###
F = (x - s1) / (x - s3)
eps = prod(F(P[0])**n for P, n in (D1minus-can_div2))

assert h1+eps.log() == h1prime


## Sanity check: test periods
[[rho11, rho12], [rho21, rho22]] = X.periods(20)
# q1inv = rho11*rho12**-1
# q2inv = rho12**-1*rho22
# q3inv = rho12

Hf = HyperellipticCurve(f)
j1g, j2g, j3g = Hf.absolute_igusa_invariants_kohel()

r1, r2, r3 = X.roots()
lam1 = r1
lam2 = (r2-1)/r2
lam3 = 1/(1-r3)
M.<t> = lam1.parent().extension(x^2-p)
lam1 = M(lam1)
lam2 = M(lam2)
lam3 = M(lam3)

p1,p2,p3 = HalfPeriodsInTermsOfLambdas(lam1,lam2,lam3, prec = 5)

rhovec = [rho11,rho12,rho22]
for e1 in tqdm(cartesian_product_iterator([range(-2,3) for _ in range(3)])):
    for e2 in cartesian_product_iterator([range(-2,3) for _ in range(3)]):
        for e3 in cartesian_product_iterator([range(-2,3) for _ in range(3)]):
            q1inv = prod(u**a for u, a in zip(rhovec, e1))
            q2inv = prod(u**a for u, a in zip(rhovec, e2))
            q3inv = prod(u**a for u, a in zip(rhovec, e3))
            p1 = q1inv.sqrt()
            p2 = q2inv.sqrt()
            p3 = q3inv.sqrt()
            try:
                jlist = igusa_clebsch_absolute_from_xvec(xvec_padic(p1, p2, p3, q1inv, q2inv, q3inv, 20))
                if (jlist[0] / j1g-1).valuation() > 5:
                    print('!!!')
                    print(e1,e2,e3)
                    break
            except:
                pass

