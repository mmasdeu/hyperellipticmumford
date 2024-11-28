%runfile DiscontinuousGroups.sage

pp = 5
prec = 9
KK = Qp(pp,prec)
m = 5

# The second curve in Kadziela's thesis: X2 : f = x*(x-1)*(x-180)*(x-295)*(x-650)

g1 = Matrix(KK,[[-481331*5,-322158*5],[2,-453534]])
g2 = Matrix(KK,[[-480457*5^2,960914*5^2],[2,-292679]]) # [g1,g2]: gen's of corresp. Whittaker gp W

sinf = Matrix(KK,[[1,-2],[0,-1]])
s0 = g2*sinf
s1 = g1*sinf # [s0,s1,sinf]: gen's of corresp. discont's gp Γ

b0 = s0[0][0] # [0,b0]: fixed points of s0
_.<x> = PolynomialRing(KK)
pol = 2*x^2 - 2*(s1[0][0])*x - s1[0][1]
a1 = pol.roots()[0][0]
b1 = s1[0][0] - a1 #[a1,b1]: fixed points of s1

fixed_points = [b0,a1,b1]
dij(fixed_points,0,1) # 1/5
dij(fixed_points,1,0) # 1

generators = from_fixedpoints_to_generators_Gamma(fixed_points)
for z in fixed_points:
    theta_estimate(generators, z, 4) # 650, 295, 180, respectively.