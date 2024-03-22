from discontinuous_groups import *

pp = 5
prec = 100
x = QQ['x'].gen()
K = Qp(pp, prec)
Cp.<t> = K.extension(x^2-pp)
m = 30
x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela

X = MumfordCurve(pol, K, Cp = Cp)
X.initialize_groups(m)

# First test: points defined over Qp, no Weierstrass points
D = [X.lift_x(7,m), X.lift_x(10,m)]
E = [X.lift_x(-3,m), X.lift_x(-18,m)]
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2
ht1 # 2*5 + 4*5^2 + 3*5^3 + 3*5^5 + 2*5^7 + O(5^8)

## Second test: points defined over Qp, no Weierstrass points --
## Computed but height not symmetric
x = (K(1),K(0))
y = (K(0),K(0))
E = [x,y]
# X.lift_to_Omega((K(-5),None), m, -5,a=0,b=1)
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht1 # 2*5 + 5^2 + 3*5^3 + 2*5^4 + O(5^5)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
ht2

## Third test: one point not defined over Qp
pp = 5
prec = 30
m = 6
L = Qq(pp**2, prec, names = 'b')
x = polygen(L)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
X = MumfordCurve(pol, L)
X.initialize_groups(m) # takes long
D = [X.lift_x(7), X.lift_x(10)]
E = [X.lift_x(L(3)), X.lift_x(-18)]
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)

## Sanity check 0: test equation
from darmonpoints.padicperiods import *
fp = X.fixed_points(m)
roots = [X.F_fc(z,m,0,1) for z in fp]

## Sanity check: test periods
# [[Ag, Bg], [_, Dg]] = X.periods(20)
# q1inv = (Bg * Dg) ** -1
# q2inv = (Bg * Ag) ** -1
# q3inv = Bg
[[q1, q2], [q22, q3]] = X.periods(15)
p1 = q1.sqrt()
p2 = q2.sqrt()
p3 = q3.sqrt()
xv = xvec_padic(p1, p2, p3, q1, q2, q3, 15)
j1, j2, j3 = igusa_clebsch_absolute_from_xvec(xv)

Hf = HyperellipticCurve(pol)
j1g, j2g, j3g = Hf.absolute_igusa_invariants_wamelen()
