# SETTING
from discontinuous_groups import *

_.<x> = QQ[]
C = HyperellipticCurve(_([5, 0, -4, 10, -8, 0, 1])) # LMFDB 3950.b.39500.1
f = C.hyperelliptic_polynomials()[0]

K = Qp(5,100, print_mode='val-unit')
CK = C.change_ring(K)

L.<π> = K.extension(x^4-5)
Div = Divisors(L.cartesian_product(L))

m = 60
X = MumfordCurve_from_polynomial(f.change_ring(L), base=L, Cp=L)
X.initialize_groups(m)

fixed_points = X.fixed_points()
gens = X.W.generators()
Q_W = X.periods(m)
Q_W = Q_W.apply_map(lambda x : x.trace() / x.parent().degree())

################################################################################

# TEST I

P = (L(1),L(2))
Q = (L(1),L(-2))
D = Div([(1, Q), (-1,P)])

def rho(x):
    return x.log(0)

Q_W_log = Q_W.apply_map(rho)
Q_W_ord = Q_W.apply_map(lambda x : x.valuation())
Linv = Q_W_log * ~Q_W_ord

Dl = D.apply_map(lambda x : X.lift_to_Omega(X.iso(x),m))
u_vec = vector([X.W.u_function(g, m, z=Dl) for g in gens])
u_vec = u_vec.apply_map(lambda x : x.trace() / x.parent().degree())
u_vec_log = u_vec.apply_map(rho)
u_vec_ord = u_vec.apply_map(lambda x : x.valuation())

Abel_ints = u_vec_log - Linv*u_vec_ord
Abel_ints


################################################################################

# TEST II

P = (K(-1),f(K(-1)).sqrt())
Q = (K(6),f(K(6)).sqrt())
D = Div([(1, Q), (-1,P)])

Pprime = (K(4),f(K(4)).sqrt())
Qprime = (K(11),f(K(11)).sqrt())
DP = Div([(1, Pprime), (-1,P)])
DQ = Div([(1, Qprime), (-1,Q)])

def tiny_abelian_integrals(P,Q):
    assert CK(P) and CK(Q)
    assert (P[0] - Q[0]).residue() == 0 and (P[1] - Q[1]).residue() == 0

    _.<t> = PowerSeriesRing(K, 't', 100)
    xt = t + P[0]
    yt = f(xt).sqrt()
    assert (xt(0),yt(0)) == P # at t=0, we get P
    assert (xt(Q[0]-P[0]),yt(Q[0]-P[0])) == Q # at t=Q[0]-P[0], we get Q

    omega1 = xt.derivative()/(2*yt)
    omega2 = xt*omega1
    int1 = omega1.integral().truncate()
    int2 = omega2.integral().truncate()
    int1_fromPtoQ = int1(Q[0]-P[0]) - int1(0)
    int2_fromPtoQ = int2(Q[0]-P[0]) - int2(0)

    return [int1_fromPtoQ,int2_fromPtoQ]

Omega_DPDQ = Matrix([tiny_abelian_integrals(P,Pprime),tiny_abelian_integrals(Q,Qprime)]).transpose()
Eta_DPDQ = Matrix([X.abelian_integral(DP,m),X.abelian_integral(DQ,m)]).transpose()
M = Omega_DPDQ * ~Eta_DPDQ

Eta_D = Matrix([X.abelian_integral(D,m)]).transpose()
M*Eta_D