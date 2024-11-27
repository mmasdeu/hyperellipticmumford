from discontinuous_groups import *

pp = 5
prec = 9
KK = Qp(pp,prec)
m = 15

# The first curve in Kadziela's thesis: X1 : f = x*(x-1)*(x-5)*(x-125)*(x-195)

g1 = Matrix(KK,[[-375001*5,938432*5],[2,78116]])
g2 = Matrix(KK,[[928593*5^3,95939*5^3],[2,839746]]) # [g1,g2]: gen's of corresp. Whittaker gp W

sinf = Matrix(KK,[[1,-2],[0,-1]])
s0 = g2*sinf
s1 = g1*sinf # [s0,s1,sinf]: gen's of corresp. discont's gp Γ

b0 = s0[0][0] # [0,b0]: fixed points of s0
_.<x> = PolynomialRing(KK)
pol = 2*x^2 - 2*(s1[0][0])*x - s1[0][1]
a1 = pol.roots()[0][0]
b1 = s1[0][0] - a1 #[a1,b1]: fixed points of s1

fixed_points = [b0,a1,b1]

generators = fixed_points_to_gens(fixed_points)
Gamma = DiscontinuousGroup(generators, 'Gamma')
for z in fixed_points:
    print(algdep(Gamma.theta(z, 7).add_bigoh(9),1).roots(QQ)[0][0]) # 125, 5, 195, respectively.

