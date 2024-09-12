from discontinuous_groups import *

p = 5
prec = 100
x = QQ['x'].gen()
K.<t> = Qp(p, prec).extension(x^2-p)
# K = Qp(p, prec)
m = 10

x = polygen(K)
pol = x*(x-1)*(x-p)*(x-p^3)*(x-p^4)
Div = Divisors(K.cartesian_product(K))

X = MumfordCurve(pol, K)
X.initialize_groups(m)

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

X = MumfordCurve(pol.change_ring(Cp), base=Cp, Cp = Cp)
X.initialize_groups(m)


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

X = MumfordCurve(pol.change_ring(Cp), base=Cp, Cp = Cp)
X.initialize_groups(m)
