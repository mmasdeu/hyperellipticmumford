p = 3
K = Qp(p,120, print_mode='val-unit')
x = polygen(K)
L.<i> = K.extension(x^2+1)
x = polygen(L)
Cp.<π> = L.extension(x^2-p)

f = (x^4-7*x^3+11*x^2-7*x+1)*(x^4+x^3-x^2+x+1)

fixed_points = [(i + 2)*π^3, (i + 2)*π, (i + 2)*π , (2*i + 1)*π, (2*i + 1)*π]
X = MumfordCurve_from_polynomial(f, base=Cp, val_condition=1, initialize_W=fixed_points)
set_verbose(1)
m = 60
X.initialize_groups(m)

P = X.iso([Cp(0),Cp(1), Cp(1)])[:2]
Q = X.iso([Cp(0),Cp(-1), Cp(1)])[:2]
ooplus = X.iso([Cp(1),Cp(1),Cp(0)])[:2]
oominus = X.iso([Cp(1),Cp(-1),Cp(0)])[:2]

Div = Divisors(Cp.cartesian_product(Cp))
D = Div(P)-Div(ooplus) 
E = Div(Q)-Div(oominus)

ht = X.local_height(D, E, m, local_cyclotomic_hom, apply_iso = False)
ht.add_bigoh(30)

################################################################################

fixed_points = X.fixed_points()
gens = X.W.generators()
Q_W = X.periods(m)

for fp in fixed_points:
    fp.add_bigoh(90)

for gen in gens:
    gen.apply_map(lambda x : x.add_bigoh(60))

Q_W.apply_map(lambda x : x.add_bigoh(60))

################################################################################

Dl = D.apply_map(lambda xy : X.lift_to_Omega(xy, m).lift_to_precision())
El = E.apply_map(lambda xy : X.lift_to_Omega(xy, m).lift_to_precision())

for i in range(2):
    list(Dl)[i][0].add_bigoh(60)

for i in range(2):
    list(El)[i][0].add_bigoh(60)
