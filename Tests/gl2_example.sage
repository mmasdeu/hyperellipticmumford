# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 3
prec = 100
x = polygen(QQ)
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
g = f.change_ring(Qp(p,50)).factor()[3][0]

F0 = Qp(3, prec)
M.<w> = F0.extension(g) # deg 2
F.<a> = Qq(9, prec)
L.<u> = F.extension(g)

phi = M.hom([u], codomain=L)
try:
     L.register_coercion(phi)
except AssertionError: pass


P1 = [x^2 - x - 2, -4*x - 1]
P2 = [x^2 + 4*x + 88/21, -9/7*x - 55/7]
s1 = 3
s2 = 5
Div = Divisors(L.cartesian_product(L))

fL = f.change_ring(L)
assert len(fL.roots()) == 6

D1 = mumford_rep_to_div(P1, L)
D2 = mumford_rep_to_div(P2, L)
D1minus = minus(D1)
D2minus = minus(D2)
assert fL(s1).is_square()
assert fL(s2).is_square()
t1 = fL(s1).square_root()
t2 = fL(s2).square_root()

a1 = P1[0].change_ring(L)
a2 = P2[0].change_ring(L)
b1 = P1[1].change_ring(L)
b2 = P2[1].change_ring(L)

can_div1 = Div((s1,t1)) + Div((s1,-t1))
can_div2 = Div((s2,t2)) + Div((s2,-t2))

X, iso = MumfordCurve_from_polynomial(f.change_ring(M), base=M, Cp = M, ncpus=64)

m = 25
X.initialize_groups(m)
X.change_ring(phi, Cp = L)
X.initialize_groups(m)

C = HyperellipticCurve(f)
J = Jacobian(C)

print("Automated regulator computation")
regulator(X, f, L, F0, m, local_cyclotomic_hom, iso)


Jpt1 = J(P1)
Jpt2 = J(P2)
ht11 = global_height(X, L, Jpt1, Jpt1, m, local_cyclotomic_hom, iso)
ht12 = global_height(X, L, Jpt1, Jpt2, m, local_cyclotomic_hom, iso)
ht22 = global_height(X, L, Jpt2, Jpt2, m, local_cyclotomic_hom, iso)
reg1 = ht11*ht22-ht12^2

Jpt3 = J(P1)
Jpt4 = -2*J(P2)
ht11 = global_height(X, L, Jpt3, Jpt3, m, local_cyclotomic_hom, iso)
ht12 = global_height(X, L, Jpt3, Jpt4, m, local_cyclotomic_hom, iso)
ht22 = global_height(X, L, Jpt4, Jpt4, m, local_cyclotomic_hom, iso)
reg2 = ht11*ht22-ht12^2
print("Compare regulator")
reg2/reg1-4


Jpt5 = 5*J(P1)
Jpt6 = 2*J(P2)
ht11 = global_height(X, L, Jpt5, Jpt5, m, local_cyclotomic_hom, iso)
ht12 = global_height(X, L, Jpt5, Jpt6, m, local_cyclotomic_hom, iso)
ht22 = global_height(X, L, Jpt6, Jpt6, m, local_cyclotomic_hom, iso)
reg3 = ht11*ht22-ht12^2
print("Compare regulator")
reg3/reg1-100


# For the regulator, we need the following heights:
# h1 = <D1 - can_div_1, D1minus - can_div2>
# h2 = <D1 - can_div_1, D2minus - can_div2>
# h3 = <D2 - can_div_1, D2minus - can_div2>
# Note that the heights are independent of changes of model.



#####
h1 = X.height((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom, iso=iso)
print(h1)
h2 = X.height((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso)
print(h2)
h3 = X.height((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom, iso=iso)
print(h3)



# The sum of the heights away from 3 are (up to consistent sign):
# [ -19874553409459*3 + O(3^30), 
#   -8232875016712*3^2 + O(3^30), 
#   -18036985125608*3 + O(3^30) ]
#
