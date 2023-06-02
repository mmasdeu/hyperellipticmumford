from discontinuous_groups import *

pp = 5
prec = 30
K = Qp(pp,prec)
m = 10

x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela


## Second test: points defined over Qp, Weierstrass points
X = MumfordCurve(pol,base=K)
X.initialize_groups(m)

D = [[7, K(pol(7)).sqrt()],[10,K(pol(10)).sqrt()]]
E = [[1,0], [0,0]]

# X.lift_to_Omega((1,0),m) # does not work
# X.lift_to_Omega((5,0),m) # seems to work

ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht1


# Third test: one point not defined over Qp
pp = 5
prec = 30
K = Qp(pp,prec)
m = 5

x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela

L = Qq(pp**2, prec, names = 'b')
X = MumfordCurve(pol, base=L)
X.initialize_groups(m)

d0 = (7,L(pol(7)).sqrt())
d1 = (10, L(pol(10)).sqrt())
D = [d0, d1]

e0 = (4,L(pol(4)).sqrt())
e1 = (-3, L(pol(-3)).sqrt())
E = [e0, e1]

ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
