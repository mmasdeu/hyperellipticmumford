from discontinuous_groups import *
from darmonpoints.util import our_lindep
p = 5
m = 40
prec = 200
x = QQ['x'].gen()
K.<π> = Qp(p,prec).extension(x^4 - p)
R = QQ['x']
X = HyperellipticCurve(R([5, 0, -4, 10, -8, 0, 1])) # LMFDB 3950.b.39500.1
f = X.hyperelliptic_polynomials()[0]
C =  HyperellipticCurve(f)
J = C.jacobian()
X = MumfordCurve_from_polynomial(f.change_ring(K), base=K, Cp=K, ncpus=1)
X.initialize_groups(m)

Div = Divisors(K.cartesian_product(K))
D = Div([(1, (K(1),K(2))), (-1,(K(1),K(-2)))])
Dl = D.apply_map(lambda x : X.lift_to_Omega(X.iso(x),m))

gens = X.W.generators()
b0 = (p^2/A).log() / 2
b1 = (p / B).log()
ans = [X.W.u_function(g, m, z=Dl).log(b) for g, b in zip(gens, [b0,b1])]
ans = [(o.trace() / 2).add_bigoh(14) for o in ans]

Lambda = [[A, B],[B, D]]

our_lindep(X.periods(m).row(0).apply_map(lambda x : x.log(b)).apply_map(lambda x : x.trace()/2).list() + [ans[0]]) # [-1, -1, 3]
our_lindep(X.periods(m).row(1).apply_map(lambda x : x.log(b)).apply_map(lambda x : x.trace()/2).list() + [ans[1]]) # [-1, -1, 3]

