from discontinuous_groups import *

pp = 5
prec = 20
KK = Qp(pp,prec)

QQx.<x> = PolynomialRing(QQ)
pol = x*(x-1)*(x+180)*(x-295)*(x-650)

roots = roots_sorted(KK, pol)

fixed_points = [KK(-1/4 * roots[0])] + [KK(-1/2 * roots[i]) for i in range(1,len(roots))]


for t in range(3, 16):
    print(t)
    fixed_points = improve(roots, fixed_points, t)

print(f'{dij(fixed_points,0,1) = }')
print(f'{dij(fixed_points,1,0) = }')
