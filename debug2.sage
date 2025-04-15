from discontinuous_groups import *

pp = 5
prec = 60
x = QQ['x'].gen()
K = Qp(pp, prec)
Cp.<t> = K.extension(x^2-pp)
m = 23
x = polygen(K)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
Div = Divisors(K.cartesian_product(K))

X = MumfordCurve(pol, K, Cp = Cp)
X.initialize_groups(m)


# First test: points defined over Qp, no Weierstrass points
D = Div([(1,X.lift_x(7,m))]) - Div([(1,X.lift_x(10,m))])
E = Div([(1,X.lift_x(-3,m))]) - Div([(1,X.lift_x(-18,m))])
ht1 = X.height_list(D, E, m, local_cyclotomic_hom)
ht2 = X.height_list(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2
print(ht1) # 2*5 + 4*5^2 + 3*5^3 + 3*5^5 + 2*5^7 + 5^8 + 3*5^9 + 5^10 + 4*5^11 + O(5^12)
