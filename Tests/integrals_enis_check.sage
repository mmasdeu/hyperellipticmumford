from discontinuous_groups import *
from darmonpoints.util import our_lindep
p = 5
m = 40
prec = 200
x = QQ['x'].gen()
K.<π> = Qp(p,prec).extension(x^2 - p)
f = x^6 - 8*x^4 + 10*x^3 - 4*x^2 + 5
C =  HyperellipticCurve(f)
J = C.jacobian()
X = MumfordCurve_from_polynomial(f.change_ring(K), base=K, Cp=K, ncpus=1)
X.initialize_groups(m)

Div = Divisors(K.cartesian_product(K))
D = Div([(1, (K(1),K(2))), (-1,(K(1),K(-2)))])
Dl = D.apply_map(lambda x : X.lift_to_Omega(X.iso(x),m))

gens = X.W.generators()
ans = [X.W.u_function(g, m, z=Dl).log(0) for g in gens]
ans = [(o.trace() / 2).add_bigoh(14) for o in ans]


# 3 log(z) = log(A) + log(B)


our_lindep(X.periods(m).row(0).apply_map(lambda x : x.log(0)).apply_map(lambda x : x.trace()/2).list() + [ans[0]]) # [-1, -1, 3]
our_lindep(X.periods(m).row(1).apply_map(lambda x : x.log(0)).apply_map(lambda x : x.trace()/2).list() + [ans[1]]) # [-1, -1, 3]

P1 = J([x^2-2*x+1, -x+3])
P2 = J([x^2-2*x+1, -x+3])
ht = global_height(X, K, P1, P2, m, local_cyclotomic_hom) # Should be 0

