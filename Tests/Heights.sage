from discontinuous_groups import *

pp = 5
prec = 100
x = QQ['x'].gen()
K = Qp(pp, prec)
Cp.<t> = K.extension(x^2-pp)
m = 15
x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
Div = Divisors(K.cartesian_product(K))


tt = walltime()
X = MumfordCurve(pol, base=K, Cp = Cp,ncpus=4)
X.initialize_groups(m)
print(f'Time = {walltime(tt)}')

## Test periods
j1, j2, j3 = X.igusa_clebsch_absolute_from_half_periods(m)
j1g, j2g, j3g = HyperellipticCurve(pol).absolute_igusa_invariants_wamelen()
print((j1/j1g-1).valuation(), (j2/j2g-1).valuation(), (j3/j3g-1).valuation())

## Test principal divisors

# Consider the function (x - 7) / (x + 8), which has divisor:
f = lambda x, y : (x - K(5)) / (x + K(8))
divf = Div([(1,X.lift_x(5,m,1)), (1,X.lift_x(5,m,-1)), (-1, X.lift_x(-8,m,1)), (-1, X.lift_x(-8,m,-1))])
# Replace 5 by 7 in f --> works
f1 = lambda x, y : (x - K(7)) / (x + K(8))
divf1 = Div([(1,X.lift_x(7,m,1)), (1,X.lift_x(7,m,-1)), (-1, X.lift_x(-8,m,1)), (-1, X.lift_x(-8,m,-1))])
# Replace -8 by 7 in f --> doesn't work
f2 = lambda x, y : (x - K(5)) / (x - K(7))
divf2 = Div([(1,X.lift_x(5,m,1)), (1,X.lift_x(5,m,-1)), (-1, X.lift_x(7,m,1)), (-1, X.lift_x(7,m,-1))])

R = X.lift_x(K(-3),m)
S = X.lift_x(K(-18),m)
E = Div([(1,R)]) - Div([(1,S)])
h2 = X.height(divf, E, m, local_cyclotomic_hom)
h2prime = X.height(E, divf, m, local_cyclotomic_hom)
print(h2/ h2prime) # JSM, 03/12/24: works
h2good = local_cyclotomic_hom(K(prod(f(*P)**n for P, n in E)))
print('h2/h2good', h2/ h2good)
h21 = X.height(divf1, E1, m, local_cyclotomic_hom)
h21good = local_cyclotomic_hom(K(prod(f1(*P)**n for P, n in E1)))
print('h21/h21good', h21/ h21good)
h22 = X.height(divf2, E1, m, local_cyclotomic_hom)
h22good = local_cyclotomic_hom(K(prod(f2(*P)**n for P, n in E1)))
print('h22/h22good', h22/ h22good)
# JSM, 03/12/24: 5 + 5^2 + 5^3 + 2*5^5 + 4*5^6 + O(5^7)

#h2/h2good 5 + 5^2 + 5^3 + 2*5^5 + 4*5^6 + O(5^7)
#h21/h21good 1 + 3*5^6 + O(5^7)
#h22/h22good 3 + 5 + 3*5^3 + 3*5^4 + 5^5 + 3*5^6 + O(5^7)


R1 = X.lift_x(12,m)
S1 = X.lift_x(10,m)
E1 = Div([(1,R1), (-1,S1)])
h4 = X.height(divf, E1, m, local_cyclotomic_hom)
h4good = local_cyclotomic_hom(K(prod(f(*P)**n for P, n in E1)))
print('h4/h4good', h4/ h4good)
#h4/h4good 4 + 4*5^2 + 2*5^3 + 3*5^4 + O(5^7)

# JSM, 03/12/24: Works
h41 = X.height(divf1, E1, m, local_cyclotomic_hom)
h41good = local_cyclotomic_hom(K(prod(f1(*P)**n for P, n in E1)))
print('h41/h41good', h41/ h41good)
# h41/h41good 1 + 3*5^6 + O(5^7)

h42 = X.height(divf2, E1, m, local_cyclotomic_hom)
h42good = local_cyclotomic_hom(K(prod(f2(*P)**n for P, n in E1)))
print('h42/h42good', h42/ h42good)
# h42/h42good 3 + 5 + 3*5^3 + 3*5^4 + 5^5 + 3*5^6 + O(5^7)

# So the problem must be with the point(s) with x-coord 5.
# 
P = X.lift_x(5, m,1)
Pm = X.lift_x(5, m,-1)
z = X.lift_to_Omega(P, m)
assert P[0] == X.F_fc(z, m, 0,1)
zm = X.lift_to_Omega(Pm, m)
assert Pm[0] == X.F_fc(zm, m, 0,1)
# So the lifts seem to be correct. I checked that the lifts are also
# computed correctly in height()
# So the problem must be with u_function or theta in height()


###########################################################

# Consider the function (x + 4) / (x + 8), which has divisor:
f = lambda x, y : (x + 4) / (x + 8)
divf = Div([(1,X.lift_x(-4,m,1)), (1,X.lift_x(-4,m,-1)), (-1, X.lift_x(-8,m,1)), (-1, X.lift_x(-8,m,-1))])
h2 = X.height(divf, E, m, local_cyclotomic_hom)
h2good = local_cyclotomic_hom(K(prod(f(*P)**n for P, n in E)))
# There is one digit loss of precision!
# JSM, 03/12/24: Can't lift 

# First test: points defined over Qp, no Weierstrass points
for s0, s1, s2, s3 in product([-1,1], repeat=4):
    D = Div([(1,X.lift_x(7,m,s0))]) - Div([(1,X.lift_x(12,m,s1))])
    E = Div([(1,X.lift_x(-3,m,s2))]) - Div([(1,X.lift_x(-18,m,s3))])
    ht1 = X.height_list(D, E, m, local_cyclotomic_hom)
    ht2 = X.height_list(E, D, m, local_cyclotomic_hom)
    print(s0,s1,s2,s3,':::',ht1)
    assert ht1 == ht2

ht1 # 2*5 + 4*5^2 + 3*5^3 + 3*5^5 + 2*5^7 + 5^8 + 3*5^9 + 4*5^10 + 3*5^11 + 4*5^13 + 5^14 + 5^15 + 4*5^16 + 3*5^17 + 3*5^18 + 3*5^19 + O(5^20)


## Second test: points defined over Qp, involving Weierstrass points --
E = Div([(1,(K(1),K(0))), (-1,(K(0),K(0)))])

ht1 = X.height_list(D, E, m, local_cyclotomic_hom)
ht2 = X.height_list(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2
# ht1 = 2*5 + 5^3 + 5^4 + 2*5^5 + 4*5^6 + 2*5^7 + 5^8 + 4*5^9 + 4*5^10 + 3*5^11 + 5^13 + 5^14 + 2*5^15 + 2*5^16 + 3*5^17 + 4*5^18 + O(5^20) # Computed on March 31, 2024
ht1 # 2*5 + 5^2 + 3*5^3 + 2*5^4 + O(5^5)


## Third test: one point not defined over Qp
# pp = 5
# prec = 30
# m = 6
L = Qq(pp**2, prec, names = 'b')
# x = polygen(L)
# pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
# X = MumfordCurve(pol, L)
# X.initialize_groups(m) # takes long

Div = Divisors(L.cartesian_product(K))
D = Div([(1,X.lift_x(7)), (-1, X.lift_x(10))])
E = Div([(1,X.lift_x(L(3))),(-1, X.lift_x(-18))])
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)


# Test 2
p = 5
prec = 30
K = Qp(pp,prec)
m = 12

x = polygen(K)
pol = x*(x-1)*(x+180)*(x-295)*(x-650)

X = MumfordCurve(pol, base=K, Cp = K.extension(x^2-p,names='t'))
X.initialize_groups(m)

Div = Divisors(K.cartesian_product(K))
D = Div([(sgn, (x0, pol(x0).sqrt())) for sgn, x0 in zip([1,-1],[2,7])])
E = Div([(sgn, (x0, pol(x0).sqrt())) for sgn, x0 in zip([1,-1],[12,17])])
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2

