%runfile DiscontinuousGroups.sage

pp = 5
prec = 20
KK = Qp(pp,prec)
m = 8

QQx.<x> = PolynomialRing(QQ)
pol = x*(x-1)*(x+5)*(x-125)*(x-195)
roots = roots_sorted(KK, pol)

fixed_points = [KK(-1/4 * roots[0])] + [KK(-1/2 * roots[i]) for i in range(1,len(roots))]

for t in range(3, 16):
    fixed_points = improve(roots, fixed_points, t)
generators = from_fixedpoints_to_generators_Gamma(fixed_points)

pol_even, mtrx, sqrt_lc = even_degree_model(pol, KK)
roots_even = [act(mtrx^-1,z) for z in [0,1,Infinity]] + [act(mtrx^-1,root) for root in roots]
for z in roots_even:
    pol_even(z)

fixed_points_even = [act(mtrx^-1,z) for z in [KK(0)] + fixed_points + [KK(1), Infinity]]
generators_even = from_fixedpoints_to_generators_Gamma(fixed_points_even)

print('--------------------------------------------')
for z in roots_even:
    z

print('--------------------------------------------')
a = KK.integer_ring().random_element()
b = KK.integer_ring().random_element()
for z in fixed_points_even:
    for delta in generators_even:
        theta_delta_z = theta_estimate_Gamma(generators_even, act(delta,z), m, a, b)
        theta_z = theta_estimate_Gamma(generators_even, z, m, a, b)
        theta_delta_z - theta_z