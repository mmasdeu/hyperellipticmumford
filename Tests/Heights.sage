from discontinuous_groups import *

pp = 5
prec = 30
K = Qp(pp,prec)
m = 11

x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela

X = MumfordCurve(K, pol)
X.initialize_groups(m)

# First test: points defined over Qp, no Weierstrass points
x0 = 7
y0 = K(pol(x0)).sqrt()
d = [x0,y0]

x0 = 10
y0 = K(pol(x0)).sqrt()
e = [x0,y0] #doesnt work 

#x0 = 12
#y0 = K(pol(x0)).sqrt()
#e = [x0,y0]

x0 = -3
y0 = K(pol(x0)).sqrt()
x = [x0,y0] 

x0 = -18
y0 = K(pol(x0)).sqrt()
y = [x0,y0]


D = [d,e]
E = [x,y]
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2
ht1

## Second test: points defined over Qp, no Weierstrass points
#x = [1,0]
#y = [0,0]
#E = [x,y]
#X.lift_to_Omega(5,0)
#ht1 = X.height(D, E, m, local_cyclotomic_hom)
#ht1



## Third test: one point not defined over Qp
#L = Qq(pp**2, prec, names = 'b')
##X = MumfordCurve(L, pol) 
##X.initialize_groups(m)# fails
#x0 = 3
#y0 = L(pol(x0)).sqrt()
#x = [x0,y0] 
#
#D = [d,e]
#E = [x,y]
#ht1 = X.height(D, E, m, local_cyclotomic_hom)
#ht2 = X.height(E, D, m, local_cyclotomic_hom)
