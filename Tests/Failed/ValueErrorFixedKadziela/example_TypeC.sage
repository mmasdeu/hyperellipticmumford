from discontinuous_groups import *

p = 5
prec = 200
x = QQ['x'].gen()
K.<t> = Qp(p, prec).extension(x^2-p)
# K = Qp(p, prec)
m = 20

x = polygen(K)
pol = x*(x-1)*(x-p)*(x-p^3)*(x-p^4)
Div = Divisors(K.cartesian_product(K))

X = MumfordCurve(pol, K)
X.initialize_groups(m)
# jsm, 17-04-25: ValueError: Fixed points do not satisfy Kadziela's condition


####
from discontinuous_groups import *

p = 5
prec = 100
x = QQ['x'].gen()
K = Qp(p, prec)
Cp.<t> = K.extension(x^2-p)
m = 10
x = polygen(K)
fp0 = Cp(p^4+1*p^5 + 2*p^6 + 3*p^7 + 4*p^8)
fp1 = Cp(p^3+2*p^4 +3*p^5+4*p^6+1*p^7)
fp2 = Cp(p^1+3*p^2 +4*p^3+1*p^4+2*p^5)
fixed_points = (fp0, fp1, fp2)
gens = fixed_points_to_gens(fixed_points)
sg = gens[-1]
gensW = (gens[0] * sg, gens[1] * sg)
G = SchottkyGroup(Cp, gensW, keep_generators=False)
Th = G.theta(60, a=0, b=1, s=sg, improve=True)

x0, x1, x2 = Th(fp0), Th(fp1), Th(fp2)
x0 = x0.trace() / 2
x1 = x1.trace() / 2
x2 = x2.trace() / 2
pol = x * (x-1) * (x-x0) * (x-x1) * (x-x2)

X = MumfordCurve(pol, base=K, Cp=Cp)
X.initialize_groups(m)
# jsm 17-04-25: AttributeError                            Traceback (most recent call last)
#File ~/code/sage/local/var/lib/sage/venv-python3.11.1/lib/python3.11/site-packages/darmonpoints/meromorphic.py:105, in MeromorphicFunctionsElement.evaluate(self, D)


## Check that old example still works
from discontinuous_groups import *

pp = 5
prec = 100
x = QQ['x'].gen()
K = Qp(pp, prec)
Cp.<t> = K.extension(x^2-pp)
m = 20
x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
Div = Divisors(K.cartesian_product(K))

X = MumfordCurve(pol, base=K, Cp = Cp)
X.initialize_groups(m)

# jsm, 17-04-25: ValueError: Fixed points do not satisfy Kadziela's condition

## Check another example
from discontinuous_groups import *

pp = 5
prec = 100
x = QQ['x'].gen()
K = Qp(pp, prec)
Cp.<t> = K.extension(x^2-pp)
m = 20
x = polygen(K)
pol = x*(x-1)*(x-5)*(x-5**2)*(x-5**3)
Div = Divisors(K.cartesian_product(K))

X = MumfordCurve(pol, base=Cp, Cp = Cp)
X.initialize_groups(m)
# jsm, 17-04-25: ValueError: Fixed points do not satisfy Kadziela's condition

# The example below uses two fields and works
# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 3
prec = 50
x = polygen(QQ)
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
g = f.change_ring(Qp(p,50)).factor()[3][0]
K.<w> = Qp(3,prec).extension(g) # deg 2
Cp.<u> = Qp(3,prec).extension(g(x**2)) # deg 4, contains K
phi = K.hom([u**2])
Cp.register_coercion(phi)
X, iso = MumfordCurve_from_polynomial(f, base=Cp, Cp = Cp)
X.initialize_groups(20)

# jsm, 17-04-25: Works
