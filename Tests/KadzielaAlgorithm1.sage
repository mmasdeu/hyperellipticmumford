from discontinuous_groups import *

pp = 5
prec = 30
KK = Qp(pp,prec)
m = 15

x = polygen(KK)
pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela

X = MumfordCurve(KK, pol)
%time X.initialize_groups(m)

print(f'{X.dij(0,1) = }')
print(f'{X.dij(1,0) = }')

target_prec = m-1
for fp, root in zip(X.fixed_points(), X.roots()):
    assert X.Gamma.theta(fp, target_prec).is_equal_to(root, target_prec)

ram1 = [0, 1] + [X.Gamma.theta(z, 15) for z in X.fixed_points()]

all_fixed_points = [0, 1] + X.fixed_points()
ram2 = [X.Gamma.theta(z, 15,0,-5) for z in all_fixed_points]

a,b = good_ab(KK)
ram3 = [X.Gamma.theta(z, 15,a,b) for z in all_fixed_points]

igusa_invariants_from_ramification(ram1)
igusa_invariants_from_ramification(ram2+[1])
igusa_invariants_from_ramification(ram3+[1])

## Check cocycle invariance
z = 7*good_ab(KK)[0] - 2
a, b = good_ab(KK)
X.check_cocycle_invariance(z, a, b)
