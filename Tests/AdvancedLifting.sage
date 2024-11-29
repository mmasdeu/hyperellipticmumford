from discontinuous_groups import *

pp = 5
prec = 30
KK = Qp(pp,prec)
L.<a> = KK.extension(x^2-pp)
m = 15

x = polygen(KK)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela

X = MumfordCurve(pol, L)
X.initialize_groups(m)

x0 = 7
y0 = KK(pol(x0)).sqrt()
z = X.lift_to_Omega((x0, y0), m)

x0 = 10
y0 = KK(pol(x0)).sqrt()
z = X.lift_to_Omega((x0, y0), m)
