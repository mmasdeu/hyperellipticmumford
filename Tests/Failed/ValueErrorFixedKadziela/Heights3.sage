
# First Kadziela curve, modified.
# Compute height of principal divisor in different ways.

from discontinuous_groups import *

pp = 5
prec = 50
K = Qp(pp,prec)
L.<t> = K.extension(x^2-pp)
m = 15
x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela

X = MumfordCurve(pol, L)
X.initialize_groups(m)
# jsm, 17-04-25:  ValueError: Fixed points do not satisfy Kadziela's condition


x0 = 7
y0 = K(pol(x0)).sqrt()
x = [x0,y0]
xminus = [x0,-y0]
x0 = -3
y0 = K(pol(x0)).sqrt()
y = [x0,y0] 
yminus = [x0,-y0] 
E1 = [x,y]
E2 = [xminus,yminus]

x0 = 12
y0 = K(pol(x0)).sqrt()
d = [x0,y0]
x0 = -18  # works; in this case (D,E)_5=0 
x0 = 32  # works 
x0 = 10 # works
y0 = K(pol(x0)).sqrt()
e = [x0,y0]
D = [d,e]

ht1 = X.local_height(D, E1, m, local_cyclotomic_hom)
ht2 = X.local_height(E1, D, m, local_cyclotomic_hom)
assert ht1 == ht2
htDE1 = ht1
ht1 = X.local_height(D, E2, m, local_cyclotomic_hom)
ht2 = X.local_height(E2, D, m, local_cyclotomic_hom)
assert ht1 == ht2
htDE2 = ht1

htDE = htDE1 + htDE2 

g_value = (d[0] - E1[0][0])/(d[0] - E1[1][0]) / ((e[0] - E1[0][0])/(e[0] - E1[1][0]))
htDEcheck = local_cyclotomic_hom(K(g_value)) 
(htDE-htDEcheck).valuation()  # Should be high


#Let g = (x-7)/(x+3). Let y0 = sqrt(pol(7)) in Q5, y1 = sqrt(pol(-3)) in Q5.
#Then div(g) = ((7, y0) - (-3,y1))  +  ((7, -y0) - (-3,-y1)) = E1 + E2,
#i.e. [E2] = -[E1]. Let E = E1+E2 = div(g)
#Let D = d - e, where d, e in X(Q5)
#So  (D1, D)_5 + (D_2,D)_5 = (E,D)_5 = rho(g(d) - g(e)) 
# = rho((xd - 7)*(xe+3)/(xd + 3)/(xe-7))
