# Example of conductor 165 from Guitart-Masdeu article.
from discontinuous_groups import *
from darmonpoints.padicperiods import *

p = 11
m = 10
prec = 40
x = QQ['x'].gen()
L.<i> = Qp(p,prec).extension(x^2+p)
f = x^6 + 6*x^5 + 11*x^4 + 14*x^3 + 5*x^2 - 12*x

X, iso = MumfordCurve_from_polynomial(f, base=L)
X.initialize_groups(m)
# jsm, 17-04-25: ValueError: Fixed points do not satisfy Kadziela's condition



## Test periods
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
