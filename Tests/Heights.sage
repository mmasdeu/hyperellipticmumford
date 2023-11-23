from discontinuous_groups import *

pp = 5
prec = 20
K = Qp(pp,prec)
m = 11

x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela

X = MumfordCurve(pol, K)
X.initialize_groups(m)


### Test lifting
z = X.lift_to_Omega(X.lift_x(7,m),m,max_length=8)

# z = 3 + 5^2 + 4*5^4 + 5^5 + 4*5^6 + 5^7 + 2*5^10 + 4*5^11 + 3*5^12 + O(5^13)
X._initial_lift_Omega(7)

# First test: points defined over Qp, no Weierstrass points
D = [X.lift_x(7), X.lift_x(10)]
E = [X.lift_x(-3), X.lift_x(-18)]
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2
ht1

## Second test: points defined over Qp, no Weierstrass points --
## Computed but height not symmetric
x = [1,0]
y = [0,0]
E = [x,y]
X.lift_to_Omega(m, -5,0) # Does not work now
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht1 # 2*5 + 5^2 + 3*5^3 + 2*5^4 + O(5^5)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
ht2

## Third test: one point not defined over Qp
pp = 5
prec = 30
m = 6
L = Qq(pp**2, prec, names = 'b')
x = polygen(L)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
X = MumfordCurve(pol, L)
X.initialize_groups(m) # takes long
D = [X.lift_x(7), X.lift_x(10)]
E = [X.lift_x(L(3)), X.lift_x(-18)]
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
