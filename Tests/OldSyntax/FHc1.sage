%runfile DiscontinuousGroups.sage

pp = 3
prec = 45
KK = Qp(pp,prec)
m = 15

fixed_points = [KK(o) for o in [0,9,1,10,2,11]]
generators_Gamma = from_fixedpoints_to_generators_Gamma(fixed_points)

model = 'even'

a,b = good_ab(KK)
ram_points = [F_fc(model,fixed_points, z, m, a, b) for z in fixed_points]


# Test 1
for z in fixed_points:
    H_fc(model,fixed_points, z, m, a, b) == 0

# Test 2
z = 2*a^3 + b/a - 7
x_pt = F_fc(model, fixed_points, z, m, a, b)
y_pt = H_fc(model, fixed_points, z, m, a, b)
c = c_fc(model, fixed_points, m, a, b)
print((y_pt^2/(c * prod(x_pt - root for root in ram_points)) - 1).valuation())