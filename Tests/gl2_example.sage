# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 3
prec = 200
x = polygen(QQ)
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
g = f.change_ring(Qp(p,prec)).factor()[3][0]

F0 = Qp(3, prec)
M.<w> = F0.extension(g) # deg 2
F.<a> = Qq(9, prec)
L.<u> = F.extension(g)

phi = M.hom([u], codomain=L)
try:
    L.register_coercion(phi)
except AssertionError: pass

X = MumfordCurve_from_polynomial(f.change_ring(M), base=M, Cp = M, ncpus=1)

m = 30
X.initialize_groups(m)
X.change_ring(phi, Cp = L)

C = HyperellipticCurve(f)
J = Jacobian(C)

print("Automated regulator computation")
reg1 = regulator_cyclotomic(J, X, L, m)[0]
# 3^2 + 2*3^3 + 2*3^4 + 2*3^5 + 3^6 + 3^7 + 2*3^8 + 2*3^9 + 2*3^12 + O(3^13)



### DEBUG ThetaG
def theta_G(self, m):        
    DK = Divisors(self.Cp)
    fixed_points = [0] + list(o for o in self.fixed_points(m) if o != 1) + [Infinity, 1] 
    sg = self.sg()
    D = DK([(1, act(sg**(i % 2), o)) for i,o in enumerate(fixed_points)] + [(-len(fixed_points), 1)])
    D = self.W.find_equivalent_divisor(D)
    ThetaG = self.W.theta(2*m, a=D, improve=True) # DEBUG
    base = self.W.to_fundamental_domain(self.good_a()+7)[0]
    sgb = self.W.to_fundamental_domain(act(sg, base))[0]
    divtest = DK([(1, sgb), (-1, base)])
    minus_one = ThetaG(divtest)
    print(minus_one + 1)
    return ThetaG, D, divtest

T, D, divtest = theta_G(X,m)

###############################################



# Compare against regulator of finite index subgroups
# <P1,P2>_Q has index 36 in J(Q)_Q
P1 = [x^2 - x - 2, -4*x - 1]
P2 = [x^2 + 4*x + 88/21, -9/7*x - 55/7]

Jpt1 = J(P1)
Jpt2 = J(P2)
# ht11 = global_height(X, L, Jpt1, Jpt1, m, local_cyclotomic_hom)
# ht12 = global_height(X, L, Jpt1, Jpt2, m, local_cyclotomic_hom)
# ht22 = global_height(X, L, Jpt2, Jpt2, m, local_cyclotomic_hom)
# reg1 = ht11*ht22-ht12^2

reg11 = regulator_cyclotomic(J, X, L, m, gens=[Jpt1, Jpt2])[0]
print("Compare regulator")
reg1-reg11
reg1/reg-36

Jpt3 = J(P1)
Jpt4 = -2*J(P2)
ht11 = global_height(X, L, Jpt3, Jpt3, m, local_cyclotomic_hom)
ht12 = global_height(X, L, Jpt3, Jpt4, m, local_cyclotomic_hom)
ht22 = global_height(X, L, Jpt4, Jpt4, m, local_cyclotomic_hom)
reg2 = ht11*ht22-ht12^2
print("Compare regulator")
reg2/reg1-4


Jpt5 = 5*J(P1)
Jpt6 = 2*J(P2)
ht11 = global_height(X, L, Jpt5, Jpt5, m, local_cyclotomic_hom)
ht12 = global_height(X, L, Jpt5, Jpt6, m, local_cyclotomic_hom)
ht22 = global_height(X, L, Jpt6, Jpt6, m, local_cyclotomic_hom)
reg3 = ht11*ht22-ht12^2
print("Compare regulator")
reg3/reg1-100

#####
#h1 = X.height((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom)
#print(h1)
#h2 = X.height((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom)
#print(h2)
#h3 = X.height((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom)
#print(h3)
