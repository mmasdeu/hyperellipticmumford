from discontinuous_groups import *

pp = 5
prec = 30
KK = Qp(pp,prec)
m = 10

x = polygen(KK)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela

X = MumfordCurve(KK, pol)
X.initialize_groups(m)
Wgens = X.W.generators()
g = X.genus()
a = 3 * good_ab(X.base_field())[0] - 2 # DEBUG
X.W.c_factor(m, a, act(Wgens[0], a), Wgens[1])  # works
lambdas = X.periods(m)
N = X.half_period_matrix(m)
