from discontinuous_groups import *

pp = 5
prec = 20
KK = Qp(pp,prec)
_.<x> = PolynomialRing(KK)
pol = x*(x-1)*(x-5)*(x-125)*(x-195)
m = 7
roots = [125, 5, 195]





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


init_fixed_points = fixed_points

X = MumfordCurve(KK, x*(x-1)*(x-5)*(x-125)*(x-195),initial_fixed_points = init_fixed_points)
time X.initialize_groups(m)

init_fixed_points = [KK(ZZ(pt.add_bigoh(2))) for pt in fixed_points]
init_fixed_points[0] += pp^2 
print(init_fixed_points)
# the first initial fixed point can't be 0, 
# because that violates Kadziela's conditions

X = MumfordCurve(KK, x*(x-1)*(x-5)*(x-125)*(x-195),initial_fixed_points = init_fixed_points)
time X.initialize_groups(m)

# This doesn't work yet


init_fixed_points = [KK(5^2), KK(5), KK(4*5)]
## The following runs forever, because theta doesn't converge in improve.
## Stopping condition?
#X = MumfordCurve(KK, pol, initial_fixed_points = init_fixed_points)
#X.initialize_groups(m)

## The following doesn't work yet
##
#init_fixed_points_list = []
#for a in range(pp):
#    for b in range(pp):
#        init_fixed_points_list.append([KK(pp^2), KK(a*pp), KK(b*pp)])
#
#for init_fixed_points in init_fixed_points_list:
#    try:
#        X = MumfordCurve(KK, pol, initial_fixed_points = init_fixed_points)
#        X.initialize_groups(m)
#        ram = [X.Gamma.theta(z, m) for z in X.fixed_points()] 
#        print(f'ram={ram}')
#        print([(r1-r2).valuation() for r1,r2 in zip(roots, ram)])
#        if all[(r1-r2).valuation() > m-1 for r1,r2 in zip(roots, ram)]):
#            break
#    except: continue



