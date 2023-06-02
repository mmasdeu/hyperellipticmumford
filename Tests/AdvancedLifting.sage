from discontinuous_groups import *

pp = 5
prec = 30
KK = Qp(pp,prec)
m = 15

x = polygen(KK)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela

X = MumfordCurve(KK, pol)
X.initialize_groups(m)

a, b = good_ab(KK)
z = 7*a - 3*b

Fval = X.F_fc(z, m, 0, 1)
Hval = X.H_fc(z, m, 0, 1)

scaling = X.scaling_factor(m, 0, 1)


x0 = 7
y0 = KK(pol(x0)).sqrt()
z = X.lift_to_Omega((x0, y0), m)

x0 = 10
y0 = KK(pol(x0)).sqrt()
z = X.lift_to_Omega((x0, y0), m)
