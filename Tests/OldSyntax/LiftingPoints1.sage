from discontinuous_groups import *

pp = 3
prec = 45
KK = Qp(pp,prec)
m = 15

fixed_points = [KK(o) for o in [0,9,1,10,2,11]]
generators_Gamma = from_fixedpoints_to_generators_Gamma(fixed_points)

model = 'even'

a,b = good_ab(KK)
ram_points = [F_fc(model,fixed_points, z, m, a, b) for z in fixed_points]

z = 2*a^3 + b/a - 7
x_pt = F_fc(model, fixed_points, z, m, a, b)
y_pt = H_fc(model, fixed_points, z, m, a, b)
c = c_fc(model, fixed_points, m, a, b)

possible_init_pts = [c3*a^3 + c2*a^2 + c1*a + c0 for c0,c1,c2,c3 in cartesian_product_iterator([range(pp) for i in range(4)])]

found = False
for z in possible_init_pts:
    try:
        num = F_fc(model,fixed_points, z, m, a, b) - x_pt
    except PrecisionError: 
        continue
    try:
        den = theta_derivative_estimate_Gamma(generators_Gamma, z, m, a, b)
    except PrecisionError: 
        continue
    if num.abs() < 1 and den.abs() == 1:
        found = True
        break
assert found

while F_fc(model,fixed_points, z, m, a, b) - x_pt != 0:
    num = F_fc(model,fixed_points, z, m, a, b) - x_pt
    den = theta_derivative_estimate_Gamma(generators_Gamma, z, m, a, b)
    z = z - num/den   

Hz = H_fc(model,fixed_points, z, m, a, b)
if (Hz - y_pt).valuation() > (Hz + y_pt).valuation():
    z
elif (Hz - y_pt).valuation() < (Hz + y_pt).valuation():
    act(s0,z)
else:
    'Something is wrong'
