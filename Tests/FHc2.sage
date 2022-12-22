%runfile DiscontinuousGroups.sage
a
pp = 3
prec = 25
KK = Qp(pp,prec)
m = 12

fixed_points = [KK(o) for o in [0,9,1,10,2,11]]
generators_Gamma = from_fixedpoints_to_generators_Gamma(fixed_points)

model = 'odd'

a,b = good_ab(KK)
ram_points = [0] + [F_fc(model, fixed_points, z, m, a, b) for z in [1,10,2,11]]

# Test 1
for z in [1,10,2,11]:
    H_fc(model,fixed_points, z, m, a, b) == 0

# Test 2
z = -1
x_pt = F_fc(model,fixed_points, z, m, a, b)
y_pt = H_fc(model,fixed_points, z, m, a, b)
c = c_fc(model,fixed_points, m, a, b)
print((y_pt^2/(c * prod(x_pt - root for root in ram_points)) - 1).valuation())
